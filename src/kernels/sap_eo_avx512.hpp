/*!
    @file    sap_eo_avx512.hpp
    @brief   4x4x4x4 SAP 块奇偶分离 16 宽 AVX-512 ZMM MINRES 求解器（单精度）
    @details
      针对 4x4x4x4 SAP 块（128 偶格点 + 128 奇格点 = 各 8 条完整 512-bit ZMM 向量）：
        1. 将规范场 U（含 ±mu 预聚集）及手征 Clover 矩阵 T_e / Tinv_o 预打包为块局域
           16 宽 SoA 布局，单块工作集 ~220 KB 完整驻留单核 1 MB L2 缓存；
        2. 奇偶完全分离，零无效掩码通道，全部 8 个跳跃方向 ±x/±y/±z/±t 均为单条
           AVX-512 向量加载/置换指令，零标量循环；
        3. 块内 4 步 EO-Schur 补 MINRES 向量仅 12 KB，全程驻留 L1 缓存。
*/

#ifndef SAP_EO_AVX512_HPP
#define SAP_EO_AVX512_HPP

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <vector>

#ifdef __AVX512F__
#include <immintrin.h>

#include "runtime/threadManager.h"

namespace SapEOAVX512 {

static constexpr int BLK_L = 4;
static constexpr int HALF_SITES = 128; // 4^4 / 2
static constexpr int NCHUNK = 8;       // 128 / 16
static constexpr int SAP_NVCD = 24;        // 3 colors * 4 spinors * 2 (re/im)
static constexpr int SAP_NDF = 18;         // 3 * 3 * 2
static constexpr int NCLV = 72;        // 36 upper + 36 lower (chiral Hermitian)

// 16 字节护栏填充，保证 loadu_ps(k ± 8) 永不越界
static constexpr int VEC_STRIDE = HALF_SITES + 32; // 160 floats per component
static constexpr int VEC_OFFSET = 16;              // data starts at +16

struct AlignedBuf {
    float *ptr = nullptr;
    size_t count = 0;

    AlignedBuf() = default;
    ~AlignedBuf() { free_buf(); }
    AlignedBuf(const AlignedBuf &) = delete;
    AlignedBuf &operator=(const AlignedBuf &) = delete;

    void resize(size_t n) {
        if (n == count && ptr)
            return;
        free_buf();
        count = n;
        if (n > 0) {
            void *p = nullptr;
            if (posix_memalign(&p, 64, n * sizeof(float)) != 0 || !p)
                std::abort();
            ptr = static_cast<float *>(p);
            std::memset(ptr, 0, n * sizeof(float));
        }
    }

    void free_buf() {
        if (ptr) {
            std::free(ptr);
            ptr = nullptr;
        }
        count = 0;
    }
};

// 预打包的块局域规范场与 Clover 矩阵
struct BlockPack {
    int Nxv = 0, Nyv = 0, Nz = 0, Nt = 0;
    int Nbx = 0, Nby = 0, Nbz = 0, Nbt = 0;
    int Nblock = 0;
    int Vlenx = 2, Vleny = 2, Vlen = 4;
    bool valid = false;

    // U_dir[ib][p][dir][v][18][16]: dir = 2*mu (+mu, U(s)), 2*mu+1 (-mu, U(s-mu))
    AlignedBuf u_blk;
    // T_e[ib][v][72][16] (偶格点), Tinv_o[ib][v][72][16] (奇格点)
    AlignedBuf te_blk;
    AlignedBuf tinvo_blk;

    static constexpr size_t U_BLK_STRIDE = 2 * 8 * NCHUNK * SAP_NDF * 16; // per block
    static constexpr size_t C_BLK_STRIDE = NCHUNK * NCLV * 16;        // per block

    // 从 QXS 布局 (VLEN=4, VLENX=2, VLENY=2) 预打包至块局域 16 宽 SoA
    // 在 OpenMP 并行区内由全部线程调用
    void build(const float *u_qxs, const float *ct_qxs, const float *ctinv_qxs, const int Nsize[4],
               const int block_size[4], int vlenx, int vleny) {
        const int ith = ThreadManager::get_thread_id();
        const int nth = ThreadManager::get_num_threads();

        if (block_size[0] != 4 || block_size[1] != 4 || block_size[2] != 4 || block_size[3] != 4) {
            return;
        }

#pragma omp master
        {
            Vlenx = vlenx;
            Vleny = vleny;
            Vlen = vlenx * vleny;
            Nxv = Nsize[0];
            Nyv = Nsize[1];
            Nz = Nsize[2];
            Nt = Nsize[3];
            Nbx = (Nxv * Vlenx) / 4;
            Nby = (Nyv * Vleny) / 4;
            Nbz = Nz / 4;
            Nbt = Nt / 4;
            Nblock = Nbx * Nby * Nbz * Nbt;
            u_blk.resize(static_cast<size_t>(Nblock) * U_BLK_STRIDE);
            te_blk.resize(static_cast<size_t>(Nblock) * C_BLK_STRIDE);
            tinvo_blk.resize(static_cast<size_t>(Nblock) * C_BLK_STRIDE);
            valid = false;
        }
#pragma omp barrier

        const size_t Nstv = static_cast<size_t>(Nxv) * Nyv * Nz * Nt;
        const size_t u_dir_stride = Nstv * Vlen * SAP_NDF;
        const size_t ct_site_stride = static_cast<size_t>(Vlen) * 144;

        auto qxs_site_lane = [&](int gx, int gy, int gz, int gt, size_t &site, int &lane) {
            int ixv = gx / Vlenx;
            int kx = gx % Vlenx;
            int iyv = gy / Vleny;
            int ky = gy % Vleny;
            site = static_cast<size_t>(ixv) +
                   static_cast<size_t>(Nxv) *
                       (iyv + static_cast<size_t>(Nyv) * (gz + static_cast<size_t>(Nz) * gt));
            lane = kx + Vlenx * ky;
        };

        for (int ib = ith; ib < Nblock; ib += nth) {
            int bx = ib % Nbx;
            int byzt = ib / Nbx;
            int by = byzt % Nby;
            int bzt = byzt / Nby;
            int bz = bzt % Nbz;
            int bt = bzt / Nbz;

            int x0 = bx * 4, y0 = by * 4, z0 = bz * 4, t0 = bt * 4;

            float *ub_base = u_blk.ptr + static_cast<size_t>(ib) * U_BLK_STRIDE;
            float *te_base = te_blk.ptr + static_cast<size_t>(ib) * C_BLK_STRIDE;
            float *ti_base = tinvo_blk.ptr + static_cast<size_t>(ib) * C_BLK_STRIDE;

            for (int lt = 0; lt < 4; ++lt) {
                for (int lz = 0; lz < 4; ++lz) {
                    for (int ly = 0; ly < 4; ++ly) {
                        for (int lx = 0; lx < 4; ++lx) {
                            int p = (lx + ly + lz + lt) & 1;
                            int k = (lx >> 1) + 2 * ly + 8 * lz + 32 * lt;
                            int v = k >> 4;
                            int lane16 = k & 15;

                            size_t qsite;
                            int qlane;
                            qxs_site_lane(x0 + lx, y0 + ly, z0 + lz, t0 + lt, qsite, qlane);

                            // 打包 Clover: 偶格点存 T_e，奇格点存 Tinv_o
                            if (p == 0) {
                                const float *src_c = ct_qxs + qsite * ct_site_stride;
                                float *dst_c = te_base + static_cast<size_t>(v) * (NCLV * 16);
                                for (int ic = 0; ic < NCLV; ++ic) {
                                    dst_c[ic * 16 + lane16] = src_c[ic * Vlen + qlane];
                                }
                            } else {
                                const float *src_c = ctinv_qxs + qsite * ct_site_stride;
                                float *dst_c = ti_base + static_cast<size_t>(v) * (NCLV * 16);
                                for (int ic = 0; ic < NCLV; ++ic) {
                                    dst_c[ic * 16 + lane16] = src_c[ic * Vlen + qlane];
                                }
                            }

                            // 打包 8 个方向的规范场 U
                            int lc[4] = {lx, ly, lz, lt};
                            int gc[4] = {x0 + lx, y0 + ly, z0 + lz, t0 + lt};
                            for (int mu = 0; mu < 4; ++mu) {
                                // +mu: U_mu(s)
                                float *dst_p =
                                    ub_base +
                                    ((static_cast<size_t>(p) * 8 + 2 * mu) * NCHUNK + v) *
                                        (SAP_NDF * 16);
                                if (lc[mu] < 3) {
                                    const float *src_u =
                                        u_qxs + mu * u_dir_stride + qsite * (Vlen * SAP_NDF);
                                    for (int j = 0; j < SAP_NDF; ++j) {
                                        dst_p[j * 16 + lane16] = src_u[j * Vlen + qlane];
                                    }
                                } else {
                                    for (int j = 0; j < SAP_NDF; ++j)
                                        dst_p[j * 16 + lane16] = 0.0f;
                                }

                                // -mu: U_mu(s - mu)
                                float *dst_m =
                                    ub_base +
                                    ((static_cast<size_t>(p) * 8 + 2 * mu + 1) * NCHUNK + v) *
                                        (SAP_NDF * 16);
                                if (lc[mu] > 0) {
                                    int gn[4] = {gc[0], gc[1], gc[2], gc[3]};
                                    gn[mu] -= 1;
                                    size_t nsite;
                                    int nlane;
                                    qxs_site_lane(gn[0], gn[1], gn[2], gn[3], nsite, nlane);
                                    const float *src_u =
                                        u_qxs + mu * u_dir_stride + nsite * (Vlen * SAP_NDF);
                                    for (int j = 0; j < SAP_NDF; ++j) {
                                        dst_m[j * 16 + lane16] = src_u[j * Vlen + nlane];
                                    }
                                } else {
                                    for (int j = 0; j < SAP_NDF; ++j)
                                        dst_m[j * 16 + lane16] = 0.0f;
                                }
                            }
                        }
                    }
                }
            }
        }
#pragma omp barrier
#pragma omp master
        { valid = true; }
#pragma omp barrier
    }
};

// --- 内部 AVX-512 辅助内核 ---

// SU(3) 矩阵乘 3-色复向量（2-spinor，同时对 16 个格点执行）
// u 按列主序存 18 个向量：u[2*ic + 6*jc] = U(ic, jc).re, u[2*ic + 6*jc + 1] = U(ic, jc).im
inline void su3_uv_16(const float *__restrict__ u, const __m512 vr[3], const __m512 vi[3],
                      __m512 yr[3], __m512 yi[3]) {
    for (int ic = 0; ic < 3; ++ic) {
        const __m512 u0r = _mm512_load_ps(u + (2 * ic + 0) * 16);
        const __m512 u0i = _mm512_load_ps(u + (2 * ic + 1) * 16);
        const __m512 u1r = _mm512_load_ps(u + (2 * ic + 6) * 16);
        const __m512 u1i = _mm512_load_ps(u + (2 * ic + 7) * 16);
        const __m512 u2r = _mm512_load_ps(u + (2 * ic + 12) * 16);
        const __m512 u2i = _mm512_load_ps(u + (2 * ic + 13) * 16);

        __m512 rr = _mm512_mul_ps(u0r, vr[0]);
        __m512 ri = _mm512_mul_ps(u0r, vi[0]);
        rr = _mm512_fnmadd_ps(u0i, vi[0], rr);
        ri = _mm512_fmadd_ps(u0i, vr[0], ri);

        rr = _mm512_fmadd_ps(u1r, vr[1], rr);
        ri = _mm512_fmadd_ps(u1r, vi[1], ri);
        rr = _mm512_fnmadd_ps(u1i, vi[1], rr);
        ri = _mm512_fmadd_ps(u1i, vr[1], ri);

        rr = _mm512_fmadd_ps(u2r, vr[2], rr);
        ri = _mm512_fmadd_ps(u2r, vi[2], ri);
        rr = _mm512_fnmadd_ps(u2i, vi[2], rr);
        ri = _mm512_fmadd_ps(u2i, vr[2], ri);

        yr[ic] = rr;
        yi[ic] = ri;
    }
}

// SU(3) 共轭转置 U^\dagger 乘 3-色复向量
inline void su3_udv_16(const float *__restrict__ u, const __m512 vr[3], const __m512 vi[3],
                       __m512 yr[3], __m512 yi[3]) {
    for (int ic = 0; ic < 3; ++ic) {
        const __m512 u0r = _mm512_load_ps(u + (6 * ic + 0) * 16);
        const __m512 u0i = _mm512_load_ps(u + (6 * ic + 1) * 16);
        const __m512 u1r = _mm512_load_ps(u + (6 * ic + 2) * 16);
        const __m512 u1i = _mm512_load_ps(u + (6 * ic + 3) * 16);
        const __m512 u2r = _mm512_load_ps(u + (6 * ic + 4) * 16);
        const __m512 u2i = _mm512_load_ps(u + (6 * ic + 5) * 16);

        __m512 rr = _mm512_mul_ps(u0r, vr[0]);
        __m512 ri = _mm512_mul_ps(u0r, vi[0]);
        rr = _mm512_fmadd_ps(u0i, vi[0], rr);
        ri = _mm512_fnmadd_ps(u0i, vr[0], ri);

        rr = _mm512_fmadd_ps(u1r, vr[1], rr);
        ri = _mm512_fmadd_ps(u1r, vi[1], ri);
        rr = _mm512_fmadd_ps(u1i, vi[1], rr);
        ri = _mm512_fnmadd_ps(u1i, vr[1], ri);

        rr = _mm512_fmadd_ps(u2r, vr[2], rr);
        ri = _mm512_fmadd_ps(u2r, vi[2], ri);
        rr = _mm512_fmadd_ps(u2i, vi[2], rr);
        ri = _mm512_fnmadd_ps(u2i, vr[2], ri);

        yr[ic] = rr;
        yi[ic] = ri;
    }
}

// 6x6 厄米矩阵乘 6-向量（16 格点并行），使用与 Bridge++ 一致的 36-float 紧凑索引
inline void clv6x6_herm_16(const float *__restrict__ c, const __m512 vr[6], const __m512 vi[6],
                           __m512 wr[6], __m512 wi[6]) {
    // 对角元（实数）：索引 0..5
    for (int i = 0; i < 6; ++i) {
        const __m512 d = _mm512_load_ps(c + i * 16);
        wr[i] = _mm512_mul_ps(d, vr[i]);
        wi[i] = _mm512_mul_ps(d, vi[i]);
    }
    // 15 个严格上三角元 (i, j) 对应索引表（来自 mult_Clover_parts_qxs-inc.h::clv_idx）
    static constexpr int pairs[15][3] = {
        {0, 1, 6},  {2, 3, 8},  {4, 5, 10}, {1, 2, 12}, {3, 4, 14},
        {0, 2, 16}, {1, 3, 18}, {2, 4, 20}, {3, 5, 22}, {0, 4, 24},
        {1, 5, 26}, {0, 3, 28}, {2, 5, 30}, {1, 4, 32}, {0, 5, 34},
    };
    for (int p = 0; p < 15; ++p) {
        const int i = pairs[p][0];
        const int j = pairs[p][1];
        const int idx = pairs[p][2];
        const __m512 ur = _mm512_load_ps(c + idx * 16);
        const __m512 ui = _mm512_load_ps(c + (idx + 1) * 16);

        // w[i] += U_ij * v[j]
        wr[i] = _mm512_fmadd_ps(ur, vr[j], wr[i]);
        wr[i] = _mm512_fnmadd_ps(ui, vi[j], wr[i]);
        wi[i] = _mm512_fmadd_ps(ur, vi[j], wi[i]);
        wi[i] = _mm512_fmadd_ps(ui, vr[j], wi[i]);

        // w[j] += conj(U_ij) * v[i]
        wr[j] = _mm512_fmadd_ps(ur, vr[i], wr[j]);
        wr[j] = _mm512_fmadd_ps(ui, vi[i], wr[j]);
        wi[j] = _mm512_fmadd_ps(ur, vi[i], wi[j]);
        wi[j] = _mm512_fnmadd_ps(ui, vr[i], wi[j]);
    }
}

// 手征旋转 Clover 乘加：out = a * (h_acc + T_chrot * v1) + v1 （16 格点并行）
// 若 has_h == false，则 h_acc 视为 0（用于 T_o^{-1} 乘法，a = 1.0）
inline void apply_clover_chrot_16(float *__restrict__ out_base, float a_scalar,
                                  const __m512 *__restrict__ h_acc, const float *__restrict__ ct,
                                  const float *__restrict__ v1_base, int v_off, bool has_h) {
    const __m512 va = _mm512_set1_ps(a_scalar);

    // 加载 v1 的 24 个分量
    __m512 v1[SAP_NVCD];
    for (int in = 0; in < SAP_NVCD; ++in) {
        v1[in] = _mm512_load_ps(v1_base + in * VEC_STRIDE + v_off);
    }

    // 上块：vt_up(id, ic) = v1(id+2, ic) - v1(id, ic), 顺序: (id=0,ic=0,1,2), (id=1,ic=0,1,2)
    __m512 vtr[6], vti[6], wtr_up[6], wti_up[6], wtr_dn[6], wti_dn[6];
    for (int id = 0; id < 2; ++id) {
        for (int ic = 0; ic < 3; ++ic) {
            int k = ic + 3 * id;
            int b0 = 2 * id + 8 * ic;
            int b2 = 2 * (id + 2) + 8 * ic;
            vtr[k] = _mm512_sub_ps(v1[b2], v1[b0]);
            vti[k] = _mm512_sub_ps(v1[b2 + 1], v1[b0 + 1]);
        }
    }
    clv6x6_herm_16(ct, vtr, vti, wtr_up, wti_up);

    // 下块：vt_dn(id, ic) = v1(id+2, ic) + v1(id, ic)
    for (int id = 0; id < 2; ++id) {
        for (int ic = 0; ic < 3; ++ic) {
            int k = ic + 3 * id;
            int b0 = 2 * id + 8 * ic;
            int b2 = 2 * (id + 2) + 8 * ic;
            vtr[k] = _mm512_add_ps(v1[b2], v1[b0]);
            vti[k] = _mm512_add_ps(v1[b2 + 1], v1[b0 + 1]);
        }
    }
    clv6x6_herm_16(ct + 36 * 16, vtr, vti, wtr_dn, wti_dn);

    // 旋转回 Dirac 表示并完成 out = a * (h_acc + clv) + v1
    for (int id = 0; id < 2; ++id) {
        for (int ic = 0; ic < 3; ++ic) {
            int k = ic + 3 * id;
            int b0 = 2 * id + 8 * ic;
            int b2 = 2 * (id + 2) + 8 * ic;

            __m512 r0 = _mm512_sub_ps(wtr_dn[k], wtr_up[k]);
            __m512 i0 = _mm512_sub_ps(wti_dn[k], wti_up[k]);
            __m512 r2 = _mm512_add_ps(wtr_dn[k], wtr_up[k]);
            __m512 i2 = _mm512_add_ps(wti_dn[k], wti_up[k]);

            if (has_h) {
                r0 = _mm512_add_ps(r0, h_acc[b0]);
                i0 = _mm512_add_ps(i0, h_acc[b0 + 1]);
                r2 = _mm512_add_ps(r2, h_acc[b2]);
                i2 = _mm512_add_ps(i2, h_acc[b2 + 1]);
            }

            _mm512_store_ps(out_base + b0 * VEC_STRIDE + v_off, _mm512_fmadd_ps(va, r0, v1[b0]));
            _mm512_store_ps(out_base + (b0 + 1) * VEC_STRIDE + v_off,
                            _mm512_fmadd_ps(va, i0, v1[b0 + 1]));
            _mm512_store_ps(out_base + b2 * VEC_STRIDE + v_off, _mm512_fmadd_ps(va, r2, v1[b2]));
            _mm512_store_ps(out_base + (b2 + 1) * VEC_STRIDE + v_off,
                            _mm512_fmadd_ps(va, i2, v1[b2 + 1]));
        }
    }
}

// 块内 Wilson 跳跃算符（仅 1 个目标奇偶性 dst_p，从 src_q 计算 8 方向跳跃累加至 h_acc[24]）
// 随后直接与可选操作融合（调用者拿到 h_acc[24] 在寄存器中零落地！）
inline void wilson_hop_chunk_16(int dst_p, int v, const float *__restrict__ src_q,
                                const float *__restrict__ ub_p, __m512 h[SAP_NVCD]) {
    for (int in = 0; in < SAP_NVCD; ++in)
        h[in] = _mm512_setzero_ps();

    const int k_base = VEC_OFFSET + v * 16;
    const int t = v >> 1;
    const int z_hi = v & 1;
    const int par_tp = (t + dst_p) & 1;

    // 预计算的 ±x 置换索引与 Dirichlet 掩码（仅 2 种 par_tp）
    // lane = kx + 2*y + 8*kz; parity_x = (y + kz + par_tp) & 1
    // +x: parity_x==0 -> same lane; parity_x==1 && kx==0 -> lane+1; parity_x==1 && kx==1 -> masked 0
    static const __m512i idx_xp0 =
        _mm512_setr_epi32(0, 1, 3, 3, 4, 5, 7, 7, 9, 9, 10, 11, 13, 13, 14, 15);
    static const __m512i idx_xp1 =
        _mm512_setr_epi32(1, 1, 2, 3, 5, 5, 6, 7, 8, 9, 11, 11, 12, 13, 15, 15);
    static constexpr __mmask16 mask_xp[2] = {0xDD77, 0x77DD};

    // -x: parity_x==1 -> same lane; parity_x==0 && kx==1 -> lane-1; parity_x==0 && kx==0 -> masked 0
    static const __m512i idx_xm0 =
        _mm512_setr_epi32(0, 0, 2, 3, 4, 4, 6, 7, 8, 9, 10, 10, 12, 13, 14, 14);
    static const __m512i idx_xm1 =
        _mm512_setr_epi32(0, 1, 2, 2, 4, 5, 6, 6, 8, 8, 10, 11, 12, 12, 14, 15);
    static constexpr __mmask16 mask_xm[2] = {0xBBEE, 0xEEBB};

    const __m512i ix_xp = (par_tp == 0) ? idx_xp0 : idx_xp1;
    const __m512i ix_xm = (par_tp == 0) ? idx_xm0 : idx_xm1;
    const __mmask16 mk_xp = mask_xp[par_tp];
    const __mmask16 mk_xm = mask_xm[par_tp];

    __m512 t1r[3], t1i[3], t2r[3], t2i[3];
    __m512 w1r[3], w1i[3], w2r[3], w2i[3];

    // --- 1. +x (dir = 0) ---
    {
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            const __m512 q0r = _mm512_maskz_permutexvar_ps(mk_xp, ix_xp, _mm512_load_ps(src_q + (b + 0) * VEC_STRIDE + k_base));
            const __m512 q0i = _mm512_maskz_permutexvar_ps(mk_xp, ix_xp, _mm512_load_ps(src_q + (b + 1) * VEC_STRIDE + k_base));
            const __m512 q1r = _mm512_maskz_permutexvar_ps(mk_xp, ix_xp, _mm512_load_ps(src_q + (b + 2) * VEC_STRIDE + k_base));
            const __m512 q1i = _mm512_maskz_permutexvar_ps(mk_xp, ix_xp, _mm512_load_ps(src_q + (b + 3) * VEC_STRIDE + k_base));
            const __m512 q2r = _mm512_maskz_permutexvar_ps(mk_xp, ix_xp, _mm512_load_ps(src_q + (b + 4) * VEC_STRIDE + k_base));
            const __m512 q2i = _mm512_maskz_permutexvar_ps(mk_xp, ix_xp, _mm512_load_ps(src_q + (b + 5) * VEC_STRIDE + k_base));
            const __m512 q3r = _mm512_maskz_permutexvar_ps(mk_xp, ix_xp, _mm512_load_ps(src_q + (b + 6) * VEC_STRIDE + k_base));
            const __m512 q3i = _mm512_maskz_permutexvar_ps(mk_xp, ix_xp, _mm512_load_ps(src_q + (b + 7) * VEC_STRIDE + k_base));
            t1r[ic] = _mm512_add_ps(q0r, q3i);
            t1i[ic] = _mm512_sub_ps(q0i, q3r);
            t2r[ic] = _mm512_add_ps(q1r, q2i);
            t2i[ic] = _mm512_sub_ps(q1i, q2r);
        }
        const float *u = ub_p + (0 * NCHUNK + v) * (SAP_NDF * 16);
        su3_uv_16(u, t1r, t1i, w1r, w1i);
        su3_uv_16(u, t2r, t2i, w2r, w2i);
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            h[b + 0] = _mm512_add_ps(h[b + 0], w1r[ic]);
            h[b + 1] = _mm512_add_ps(h[b + 1], w1i[ic]);
            h[b + 2] = _mm512_add_ps(h[b + 2], w2r[ic]);
            h[b + 3] = _mm512_add_ps(h[b + 3], w2i[ic]);
            h[b + 4] = _mm512_sub_ps(h[b + 4], w2i[ic]);
            h[b + 5] = _mm512_add_ps(h[b + 5], w2r[ic]);
            h[b + 6] = _mm512_sub_ps(h[b + 6], w1i[ic]);
            h[b + 7] = _mm512_add_ps(h[b + 7], w1r[ic]);
        }
    }

    // --- 2. -x (dir = 1) ---
    {
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            const __m512 q0r = _mm512_maskz_permutexvar_ps(mk_xm, ix_xm, _mm512_load_ps(src_q + (b + 0) * VEC_STRIDE + k_base));
            const __m512 q0i = _mm512_maskz_permutexvar_ps(mk_xm, ix_xm, _mm512_load_ps(src_q + (b + 1) * VEC_STRIDE + k_base));
            const __m512 q1r = _mm512_maskz_permutexvar_ps(mk_xm, ix_xm, _mm512_load_ps(src_q + (b + 2) * VEC_STRIDE + k_base));
            const __m512 q1i = _mm512_maskz_permutexvar_ps(mk_xm, ix_xm, _mm512_load_ps(src_q + (b + 3) * VEC_STRIDE + k_base));
            const __m512 q2r = _mm512_maskz_permutexvar_ps(mk_xm, ix_xm, _mm512_load_ps(src_q + (b + 4) * VEC_STRIDE + k_base));
            const __m512 q2i = _mm512_maskz_permutexvar_ps(mk_xm, ix_xm, _mm512_load_ps(src_q + (b + 5) * VEC_STRIDE + k_base));
            const __m512 q3r = _mm512_maskz_permutexvar_ps(mk_xm, ix_xm, _mm512_load_ps(src_q + (b + 6) * VEC_STRIDE + k_base));
            const __m512 q3i = _mm512_maskz_permutexvar_ps(mk_xm, ix_xm, _mm512_load_ps(src_q + (b + 7) * VEC_STRIDE + k_base));
            t1r[ic] = _mm512_sub_ps(q0r, q3i);
            t1i[ic] = _mm512_add_ps(q0i, q3r);
            t2r[ic] = _mm512_sub_ps(q1r, q2i);
            t2i[ic] = _mm512_add_ps(q1i, q2r);
        }
        const float *u = ub_p + (1 * NCHUNK + v) * (SAP_NDF * 16);
        su3_udv_16(u, t1r, t1i, w1r, w1i);
        su3_udv_16(u, t2r, t2i, w2r, w2i);
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            h[b + 0] = _mm512_add_ps(h[b + 0], w1r[ic]);
            h[b + 1] = _mm512_add_ps(h[b + 1], w1i[ic]);
            h[b + 2] = _mm512_add_ps(h[b + 2], w2r[ic]);
            h[b + 3] = _mm512_add_ps(h[b + 3], w2i[ic]);
            h[b + 4] = _mm512_add_ps(h[b + 4], w2i[ic]);
            h[b + 5] = _mm512_sub_ps(h[b + 5], w2r[ic]);
            h[b + 6] = _mm512_add_ps(h[b + 6], w1i[ic]);
            h[b + 7] = _mm512_sub_ps(h[b + 7], w1r[ic]);
        }
    }

    // --- 3. +y (dir = 2), mask 0x3F3F, offset +2 ---
    {
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            const __m512 q0r = _mm512_maskz_loadu_ps(0x3F3F, src_q + (b + 0) * VEC_STRIDE + k_base + 2);
            const __m512 q0i = _mm512_maskz_loadu_ps(0x3F3F, src_q + (b + 1) * VEC_STRIDE + k_base + 2);
            const __m512 q1r = _mm512_maskz_loadu_ps(0x3F3F, src_q + (b + 2) * VEC_STRIDE + k_base + 2);
            const __m512 q1i = _mm512_maskz_loadu_ps(0x3F3F, src_q + (b + 3) * VEC_STRIDE + k_base + 2);
            const __m512 q2r = _mm512_maskz_loadu_ps(0x3F3F, src_q + (b + 4) * VEC_STRIDE + k_base + 2);
            const __m512 q2i = _mm512_maskz_loadu_ps(0x3F3F, src_q + (b + 5) * VEC_STRIDE + k_base + 2);
            const __m512 q3r = _mm512_maskz_loadu_ps(0x3F3F, src_q + (b + 6) * VEC_STRIDE + k_base + 2);
            const __m512 q3i = _mm512_maskz_loadu_ps(0x3F3F, src_q + (b + 7) * VEC_STRIDE + k_base + 2);
            t1r[ic] = _mm512_sub_ps(q0r, q3r);
            t1i[ic] = _mm512_sub_ps(q0i, q3i);
            t2r[ic] = _mm512_add_ps(q1r, q2r);
            t2i[ic] = _mm512_add_ps(q1i, q2i);
        }
        const float *u = ub_p + (2 * NCHUNK + v) * (SAP_NDF * 16);
        su3_uv_16(u, t1r, t1i, w1r, w1i);
        su3_uv_16(u, t2r, t2i, w2r, w2i);
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            h[b + 0] = _mm512_add_ps(h[b + 0], w1r[ic]);
            h[b + 1] = _mm512_add_ps(h[b + 1], w1i[ic]);
            h[b + 2] = _mm512_add_ps(h[b + 2], w2r[ic]);
            h[b + 3] = _mm512_add_ps(h[b + 3], w2i[ic]);
            h[b + 4] = _mm512_add_ps(h[b + 4], w2r[ic]);
            h[b + 5] = _mm512_add_ps(h[b + 5], w2i[ic]);
            h[b + 6] = _mm512_sub_ps(h[b + 6], w1r[ic]);
            h[b + 7] = _mm512_sub_ps(h[b + 7], w1i[ic]);
        }
    }

    // --- 4. -y (dir = 3), mask 0xFCFC, offset -2 ---
    {
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            const __m512 q0r = _mm512_maskz_loadu_ps(0xFCFC, src_q + (b + 0) * VEC_STRIDE + k_base - 2);
            const __m512 q0i = _mm512_maskz_loadu_ps(0xFCFC, src_q + (b + 1) * VEC_STRIDE + k_base - 2);
            const __m512 q1r = _mm512_maskz_loadu_ps(0xFCFC, src_q + (b + 2) * VEC_STRIDE + k_base - 2);
            const __m512 q1i = _mm512_maskz_loadu_ps(0xFCFC, src_q + (b + 3) * VEC_STRIDE + k_base - 2);
            const __m512 q2r = _mm512_maskz_loadu_ps(0xFCFC, src_q + (b + 4) * VEC_STRIDE + k_base - 2);
            const __m512 q2i = _mm512_maskz_loadu_ps(0xFCFC, src_q + (b + 5) * VEC_STRIDE + k_base - 2);
            const __m512 q3r = _mm512_maskz_loadu_ps(0xFCFC, src_q + (b + 6) * VEC_STRIDE + k_base - 2);
            const __m512 q3i = _mm512_maskz_loadu_ps(0xFCFC, src_q + (b + 7) * VEC_STRIDE + k_base - 2);
            t1r[ic] = _mm512_add_ps(q0r, q3r);
            t1i[ic] = _mm512_add_ps(q0i, q3i);
            t2r[ic] = _mm512_sub_ps(q1r, q2r);
            t2i[ic] = _mm512_sub_ps(q1i, q2i);
        }
        const float *u = ub_p + (3 * NCHUNK + v) * (SAP_NDF * 16);
        su3_udv_16(u, t1r, t1i, w1r, w1i);
        su3_udv_16(u, t2r, t2i, w2r, w2i);
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            h[b + 0] = _mm512_add_ps(h[b + 0], w1r[ic]);
            h[b + 1] = _mm512_add_ps(h[b + 1], w1i[ic]);
            h[b + 2] = _mm512_add_ps(h[b + 2], w2r[ic]);
            h[b + 3] = _mm512_add_ps(h[b + 3], w2i[ic]);
            h[b + 4] = _mm512_sub_ps(h[b + 4], w2r[ic]);
            h[b + 5] = _mm512_sub_ps(h[b + 5], w2i[ic]);
            h[b + 6] = _mm512_add_ps(h[b + 6], w1r[ic]);
            h[b + 7] = _mm512_add_ps(h[b + 7], w1i[ic]);
        }
    }

    // --- 5. +z (dir = 4), offset +8, mask 0xFFFF (z_hi==0) or 0x00FF (z_hi==1) ---
    {
        const __mmask16 mk_zp = (z_hi == 0) ? 0xFFFF : 0x00FF;
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            const __m512 q0r = _mm512_maskz_loadu_ps(mk_zp, src_q + (b + 0) * VEC_STRIDE + k_base + 8);
            const __m512 q0i = _mm512_maskz_loadu_ps(mk_zp, src_q + (b + 1) * VEC_STRIDE + k_base + 8);
            const __m512 q1r = _mm512_maskz_loadu_ps(mk_zp, src_q + (b + 2) * VEC_STRIDE + k_base + 8);
            const __m512 q1i = _mm512_maskz_loadu_ps(mk_zp, src_q + (b + 3) * VEC_STRIDE + k_base + 8);
            const __m512 q2r = _mm512_maskz_loadu_ps(mk_zp, src_q + (b + 4) * VEC_STRIDE + k_base + 8);
            const __m512 q2i = _mm512_maskz_loadu_ps(mk_zp, src_q + (b + 5) * VEC_STRIDE + k_base + 8);
            const __m512 q3r = _mm512_maskz_loadu_ps(mk_zp, src_q + (b + 6) * VEC_STRIDE + k_base + 8);
            const __m512 q3i = _mm512_maskz_loadu_ps(mk_zp, src_q + (b + 7) * VEC_STRIDE + k_base + 8);
            t1r[ic] = _mm512_add_ps(q0r, q2i);
            t1i[ic] = _mm512_sub_ps(q0i, q2r);
            t2r[ic] = _mm512_sub_ps(q1r, q3i);
            t2i[ic] = _mm512_add_ps(q1i, q3r);
        }
        const float *u = ub_p + (4 * NCHUNK + v) * (SAP_NDF * 16);
        su3_uv_16(u, t1r, t1i, w1r, w1i);
        su3_uv_16(u, t2r, t2i, w2r, w2i);
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            h[b + 0] = _mm512_add_ps(h[b + 0], w1r[ic]);
            h[b + 1] = _mm512_add_ps(h[b + 1], w1i[ic]);
            h[b + 2] = _mm512_add_ps(h[b + 2], w2r[ic]);
            h[b + 3] = _mm512_add_ps(h[b + 3], w2i[ic]);
            h[b + 4] = _mm512_sub_ps(h[b + 4], w1i[ic]);
            h[b + 5] = _mm512_add_ps(h[b + 5], w1r[ic]);
            h[b + 6] = _mm512_add_ps(h[b + 6], w2i[ic]);
            h[b + 7] = _mm512_sub_ps(h[b + 7], w2r[ic]);
        }
    }

    // --- 6. -z (dir = 5), offset -8, mask 0xFF00 (z_hi==0) or 0xFFFF (z_hi==1) ---
    {
        const __mmask16 mk_zm = (z_hi == 0) ? 0xFF00 : 0xFFFF;
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            const __m512 q0r = _mm512_maskz_loadu_ps(mk_zm, src_q + (b + 0) * VEC_STRIDE + k_base - 8);
            const __m512 q0i = _mm512_maskz_loadu_ps(mk_zm, src_q + (b + 1) * VEC_STRIDE + k_base - 8);
            const __m512 q1r = _mm512_maskz_loadu_ps(mk_zm, src_q + (b + 2) * VEC_STRIDE + k_base - 8);
            const __m512 q1i = _mm512_maskz_loadu_ps(mk_zm, src_q + (b + 3) * VEC_STRIDE + k_base - 8);
            const __m512 q2r = _mm512_maskz_loadu_ps(mk_zm, src_q + (b + 4) * VEC_STRIDE + k_base - 8);
            const __m512 q2i = _mm512_maskz_loadu_ps(mk_zm, src_q + (b + 5) * VEC_STRIDE + k_base - 8);
            const __m512 q3r = _mm512_maskz_loadu_ps(mk_zm, src_q + (b + 6) * VEC_STRIDE + k_base - 8);
            const __m512 q3i = _mm512_maskz_loadu_ps(mk_zm, src_q + (b + 7) * VEC_STRIDE + k_base - 8);
            t1r[ic] = _mm512_sub_ps(q0r, q2i);
            t1i[ic] = _mm512_add_ps(q0i, q2r);
            t2r[ic] = _mm512_add_ps(q1r, q3i);
            t2i[ic] = _mm512_sub_ps(q1i, q3r);
        }
        const float *u = ub_p + (5 * NCHUNK + v) * (SAP_NDF * 16);
        su3_udv_16(u, t1r, t1i, w1r, w1i);
        su3_udv_16(u, t2r, t2i, w2r, w2i);
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            h[b + 0] = _mm512_add_ps(h[b + 0], w1r[ic]);
            h[b + 1] = _mm512_add_ps(h[b + 1], w1i[ic]);
            h[b + 2] = _mm512_add_ps(h[b + 2], w2r[ic]);
            h[b + 3] = _mm512_add_ps(h[b + 3], w2i[ic]);
            h[b + 4] = _mm512_add_ps(h[b + 4], w1i[ic]);
            h[b + 5] = _mm512_sub_ps(h[b + 5], w1r[ic]);
            h[b + 6] = _mm512_sub_ps(h[b + 6], w2i[ic]);
            h[b + 7] = _mm512_add_ps(h[b + 7], w2r[ic]);
        }
    }

    // --- 7. +t (dir = 6), Dirac: 2*(ID3, ID4) -> (ID3, ID4), offset +32 ---
    if (t < 3) {
        const __m512 v2 = _mm512_set1_ps(2.0f);
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            t1r[ic] = _mm512_mul_ps(v2, _mm512_load_ps(src_q + (b + 4) * VEC_STRIDE + k_base + 32));
            t1i[ic] = _mm512_mul_ps(v2, _mm512_load_ps(src_q + (b + 5) * VEC_STRIDE + k_base + 32));
            t2r[ic] = _mm512_mul_ps(v2, _mm512_load_ps(src_q + (b + 6) * VEC_STRIDE + k_base + 32));
            t2i[ic] = _mm512_mul_ps(v2, _mm512_load_ps(src_q + (b + 7) * VEC_STRIDE + k_base + 32));
        }
        const float *u = ub_p + (6 * NCHUNK + v) * (SAP_NDF * 16);
        su3_uv_16(u, t1r, t1i, w1r, w1i);
        su3_uv_16(u, t2r, t2i, w2r, w2i);
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            h[b + 4] = _mm512_add_ps(h[b + 4], w1r[ic]);
            h[b + 5] = _mm512_add_ps(h[b + 5], w1i[ic]);
            h[b + 6] = _mm512_add_ps(h[b + 6], w2r[ic]);
            h[b + 7] = _mm512_add_ps(h[b + 7], w2i[ic]);
        }
    }

    // --- 8. -t (dir = 7), Dirac: 2*(ID1, ID2) -> (ID1, ID2), offset -32 ---
    if (t > 0) {
        const __m512 v2 = _mm512_set1_ps(2.0f);
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            t1r[ic] = _mm512_mul_ps(v2, _mm512_load_ps(src_q + (b + 0) * VEC_STRIDE + k_base - 32));
            t1i[ic] = _mm512_mul_ps(v2, _mm512_load_ps(src_q + (b + 1) * VEC_STRIDE + k_base - 32));
            t2r[ic] = _mm512_mul_ps(v2, _mm512_load_ps(src_q + (b + 2) * VEC_STRIDE + k_base - 32));
            t2i[ic] = _mm512_mul_ps(v2, _mm512_load_ps(src_q + (b + 3) * VEC_STRIDE + k_base - 32));
        }
        const float *u = ub_p + (7 * NCHUNK + v) * (SAP_NDF * 16);
        su3_udv_16(u, t1r, t1i, w1r, w1i);
        su3_udv_16(u, t2r, t2i, w2r, w2i);
        for (int ic = 0; ic < 3; ++ic) {
            const int b = 8 * ic;
            h[b + 0] = _mm512_add_ps(h[b + 0], w1r[ic]);
            h[b + 1] = _mm512_add_ps(h[b + 1], w1i[ic]);
            h[b + 2] = _mm512_add_ps(h[b + 2], w2r[ic]);
            h[b + 3] = _mm512_add_ps(h[b + 3], w2i[ic]);
        }
    }
}

// 执行全部 eo 颜色块的 4 步 EO-Schur 补 MINRES 求解
// 与 sap_minres_dd_eo_chrot_impl 数学等价，直接读写 QXS 场 x_qxs / b_qxs
inline void solve_eo_blocks(float *__restrict__ x_qxs, const float *__restrict__ b_qxs,
                            const BlockPack &pack, float kappa, int niter, int eo) {
    const int ith = ThreadManager::get_thread_id();
    const int nth = ThreadManager::get_num_threads();

    const int Nxv = pack.Nxv, Nyv = pack.Nyv, Nz = pack.Nz;
    const int Nbx = pack.Nbx, Nby = pack.Nby, Nbz = pack.Nbz;
    const int Vlenx = pack.Vlenx, Vleny = pack.Vleny, Vlen = pack.Vlen;
    const int Nblock = pack.Nblock;

    // 线程栈上工作区（仅 5 × 15 KB = 75 KB，全程驻留 L1/L2！）
    alignas(64) float xe[SAP_NVCD * VEC_STRIDE];
    alignas(64) float re[SAP_NVCD * VEC_STRIDE];
    alignas(64) float pe[SAP_NVCD * VEC_STRIDE];
    alignas(64) float bo[SAP_NVCD * VEC_STRIDE];
    alignas(64) float to[SAP_NVCD * VEC_STRIDE];

    // 清零护栏区域（只需初始化一次）
    for (int in = 0; in < SAP_NVCD; ++in) {
        std::memset(xe + in * VEC_STRIDE, 0, VEC_OFFSET * sizeof(float));
        std::memset(xe + in * VEC_STRIDE + VEC_OFFSET + HALF_SITES, 0, 16 * sizeof(float));
        std::memset(re + in * VEC_STRIDE, 0, VEC_OFFSET * sizeof(float));
        std::memset(re + in * VEC_STRIDE + VEC_OFFSET + HALF_SITES, 0, 16 * sizeof(float));
        std::memset(pe + in * VEC_STRIDE, 0, VEC_OFFSET * sizeof(float));
        std::memset(pe + in * VEC_STRIDE + VEC_OFFSET + HALF_SITES, 0, 16 * sizeof(float));
        std::memset(bo + in * VEC_STRIDE, 0, VEC_OFFSET * sizeof(float));
        std::memset(bo + in * VEC_STRIDE + VEC_OFFSET + HALF_SITES, 0, 16 * sizeof(float));
        std::memset(to + in * VEC_STRIDE, 0, VEC_OFFSET * sizeof(float));
        std::memset(to + in * VEC_STRIDE + VEC_OFFSET + HALF_SITES, 0, 16 * sizeof(float));
    }

    // 遍历全部块（仅处理颜色为 eo 的块；另一颜色块清零 x_qxs 以匹配原接口语义）
    // 按 (bx+by+bz+bt)&1 == eo 筛选活跃块
    const int b_per_th = (Nblock + nth - 1) / nth;
    const int ib_s = ith * b_per_th;
    const int ib_e = (ib_s + b_per_th < Nblock) ? (ib_s + b_per_th) : Nblock;

    const __m512 vmkappa = _mm512_set1_ps(-kappa);
    const __m512 vkappa = _mm512_set1_ps(kappa);

    for (int ib = ib_s; ib < ib_e; ++ib) {
        const int bx = ib % Nbx;
        const int byzt = ib / Nbx;
        const int by = byzt % Nby;
        const int bzt = byzt / Nby;
        const int bz = bzt % Nbz;
        const int bt = bzt / Nbz;

        const int x0 = bx * 4, y0 = by * 4, z0 = bz * 4, t0 = bt * 4;
        const int block_color = (bx + by + bz + bt) & 1;

        if (block_color != eo) {
            // 非活跃块清零 x_qxs
            const int ix0 = x0 / Vlenx, iy0 = y0 / Vleny;
            const int Bxv = 4 / Vlenx, Byv = 4 / Vleny;
            for (int lt = 0; lt < 4; ++lt) {
                for (int lz = 0; lz < 4; ++lz) {
                    for (int ky = 0; ky < Byv; ++ky) {
                        const size_t sb =
                            static_cast<size_t>(ix0) +
                            static_cast<size_t>(Nxv) *
                                ((iy0 + ky) + static_cast<size_t>(Nyv) *
                                                  ((z0 + lz) + static_cast<size_t>(Nz) * (t0 + lt)));
                        std::memset(x_qxs + sb * (Vlen * SAP_NVCD), 0,
                                    static_cast<size_t>(Bxv) * Vlen * SAP_NVCD * sizeof(float));
                    }
                }
            }
            continue;
        }

        const float *ub_e = pack.u_blk.ptr + static_cast<size_t>(ib) * BlockPack::U_BLK_STRIDE;
        const float *ub_o = ub_e + 8 * NCHUNK * SAP_NDF * 16;
        const float *te_base = pack.te_blk.ptr + static_cast<size_t>(ib) * BlockPack::C_BLK_STRIDE;
        const float *ti_base =
            pack.tinvo_blk.ptr + static_cast<size_t>(ib) * BlockPack::C_BLK_STRIDE;

        // 1. 从 QXS 布局打包 b_qxs 到偶/奇 16 宽 SoA (re = b_e, bo = b_o)，同时清零 xe
        for (int lt = 0; lt < 4; ++lt) {
            for (int lz = 0; lz < 4; ++lz) {
                for (int ly = 0; ly < 4; ++ly) {
                    const int iyv = (y0 + ly) / Vleny;
                    const int ky = (y0 + ly) % Vleny;
                    const size_t row_base =
                        static_cast<size_t>(x0 / Vlenx) +
                        static_cast<size_t>(Nxv) *
                            (iyv + static_cast<size_t>(Nyv) *
                                       ((z0 + lz) + static_cast<size_t>(Nz) * (t0 + lt)));
                    for (int lx = 0; lx < 4; ++lx) {
                        const size_t qsite = row_base + (lx / Vlenx);
                        const int qlane = (lx % Vlenx) + Vlenx * ky;
                        const int p = (lx + ly + lz + lt) & 1;
                        const int k = VEC_OFFSET + (lx >> 1) + 2 * ly + 8 * lz + 32 * lt;
                        const float *src = b_qxs + qsite * (Vlen * SAP_NVCD) + qlane;
                        float *dst = (p == 0) ? re : bo;
                        for (int in = 0; in < SAP_NVCD; ++in) {
                            dst[in * VEC_STRIDE + k] = src[in * Vlen];
                        }
                    }
                }
            }
        }
        for (int in = 0; in < SAP_NVCD; ++in) {
            std::memset(xe + in * VEC_STRIDE + VEC_OFFSET, 0, HALF_SITES * sizeof(float));
        }

        // 2. 构造 Schur 补右端项：
        //    to = T_o^{-1} b_o
        //    re = b_e - (-kappa * H_eo * to) = b_e + kappa * H_eo * to
        for (int v = 0; v < NCHUNK; ++v) {
            apply_clover_chrot_16(to, 1.0f, nullptr, ti_base + v * (NCLV * 16), bo,
                                  VEC_OFFSET + v * 16, false);
        }
        for (int v = 0; v < NCHUNK; ++v) {
            __m512 h[SAP_NVCD];
            wilson_hop_chunk_16(0, v, to, ub_e, h);
            const int off = VEC_OFFSET + v * 16;
            for (int in = 0; in < SAP_NVCD; ++in) {
                float *rp = re + in * VEC_STRIDE + off;
                _mm512_store_ps(rp, _mm512_fmadd_ps(vkappa, h[in], _mm512_load_ps(rp)));
            }
        }

        // 3. 偶格点 MINRES 迭代（niter = 4 步，全程 L1 缓存驻留）
        for (int it = 0; it < niter; ++it) {
            // (a) to = T_o^{-1} (H_oe * re)
            for (int v = 0; v < NCHUNK; ++v) {
                __m512 h[SAP_NVCD];
                wilson_hop_chunk_16(1, v, re, ub_o, h);
                const int off = VEC_OFFSET + v * 16;
                // 暂存 h 到 pe (或直接写入 to 再乘 T_o^{-1}，用 pe 暂存避免额外缓冲)
                for (int in = 0; in < SAP_NVCD; ++in) {
                    _mm512_store_ps(pe + in * VEC_STRIDE + off, h[in]);
                }
                apply_clover_chrot_16(to, 1.0f, nullptr, ti_base + v * (NCLV * 16), pe, off, false);
            }

            // (b) pe = D_ee * re = T_e * re - kappa^2 * H_eo * to
            //     注意：T_e * re = (-kappa) * (T_chrot * re) + re，
            //     合并 H_eo * to: h_total = kappa * (H_eo * to)，
            //     则 (-kappa) * (h_total + T_chrot * re) + re = T_e * re - kappa^2 * H_eo * to!
            //     同时融合内积 <pe, re> 和 <pe, pe>！
            __m512 acc_pr = _mm512_setzero_ps();
            __m512 acc_pi = _mm512_setzero_ps();
            __m512 acc_pp = _mm512_setzero_ps();

            for (int v = 0; v < NCHUNK; ++v) {
                __m512 h[SAP_NVCD];
                wilson_hop_chunk_16(0, v, to, ub_e, h);
                for (int in = 0; in < SAP_NVCD; ++in)
                    h[in] = _mm512_mul_ps(vkappa, h[in]);
                const int off = VEC_OFFSET + v * 16;
                apply_clover_chrot_16(pe, -kappa, h, te_base + v * (NCLV * 16), re, off, true);

                for (int ic = 0; ic < SAP_NVCD; ic += 2) {
                    const __m512 pr = _mm512_load_ps(pe + ic * VEC_STRIDE + off);
                    const __m512 pi = _mm512_load_ps(pe + (ic + 1) * VEC_STRIDE + off);
                    const __m512 rr = _mm512_load_ps(re + ic * VEC_STRIDE + off);
                    const __m512 ri = _mm512_load_ps(re + (ic + 1) * VEC_STRIDE + off);

                    acc_pp = _mm512_fmadd_ps(pr, pr, acc_pp);
                    acc_pp = _mm512_fmadd_ps(pi, pi, acc_pp);
                    acc_pr = _mm512_fmadd_ps(pr, rr, acc_pr);
                    acc_pr = _mm512_fmadd_ps(pi, ri, acc_pr);
                    acc_pi = _mm512_fmadd_ps(pr, ri, acc_pi);
                    acc_pi = _mm512_fnmadd_ps(pi, rr, acc_pi);
                }
            }

            const float pp = _mm512_reduce_add_ps(acc_pp);
            if (pp <= 1e-30f)
                break;
            const float alpha_r = _mm512_reduce_add_ps(acc_pr) / pp;
            const float alpha_i = _mm512_reduce_add_ps(acc_pi) / pp;
            const __m512 var = _mm512_set1_ps(alpha_r);
            const __m512 vai = _mm512_set1_ps(alpha_i);

            // (c) xe += alpha * re; re -= alpha * pe
            for (int v = 0; v < NCHUNK; ++v) {
                const int off = VEC_OFFSET + v * 16;
                for (int ic = 0; ic < SAP_NVCD; ic += 2) {
                    float *xrp = xe + ic * VEC_STRIDE + off;
                    float *xip = xe + (ic + 1) * VEC_STRIDE + off;
                    float *rrp = re + ic * VEC_STRIDE + off;
                    float *rip = re + (ic + 1) * VEC_STRIDE + off;
                    const __m512 rr = _mm512_load_ps(rrp);
                    const __m512 ri = _mm512_load_ps(rip);
                    const __m512 pr = _mm512_load_ps(pe + ic * VEC_STRIDE + off);
                    const __m512 pi = _mm512_load_ps(pe + (ic + 1) * VEC_STRIDE + off);

                    __m512 xr = _mm512_load_ps(xrp);
                    __m512 xi = _mm512_load_ps(xip);
                    xr = _mm512_fmadd_ps(var, rr, xr);
                    xr = _mm512_fnmadd_ps(vai, ri, xr);
                    xi = _mm512_fmadd_ps(var, ri, xi);
                    xi = _mm512_fmadd_ps(vai, rr, xi);
                    _mm512_store_ps(xrp, xr);
                    _mm512_store_ps(xip, xi);

                    __m512 nr = _mm512_fnmadd_ps(var, pr, rr);
                    nr = _mm512_fmadd_ps(vai, pi, nr);
                    __m512 ni = _mm512_fnmadd_ps(var, pi, ri);
                    ni = _mm512_fnmadd_ps(vai, pr, ni);
                    _mm512_store_ps(rrp, nr);
                    _mm512_store_ps(rip, ni);
                }
            }
        }

        // 4. 精确回代奇格点：x_o = T_o^{-1} (b_o + kappa * H_oe * x_e)
        for (int v = 0; v < NCHUNK; ++v) {
            __m512 h[SAP_NVCD];
            wilson_hop_chunk_16(1, v, xe, ub_o, h);
            const int off = VEC_OFFSET + v * 16;
            for (int in = 0; in < SAP_NVCD; ++in) {
                __m512 rhs_o = _mm512_fmadd_ps(vkappa, h[in],
                                               _mm512_load_ps(bo + in * VEC_STRIDE + off));
                _mm512_store_ps(pe + in * VEC_STRIDE + off, rhs_o);
            }
            apply_clover_chrot_16(to, 1.0f, nullptr, ti_base + v * (NCLV * 16), pe, off, false);
        }

        // 5. 解包写回 QXS 场 x_qxs (xe -> 偶格点, to -> 奇格点)
        for (int lt = 0; lt < 4; ++lt) {
            for (int lz = 0; lz < 4; ++lz) {
                for (int ly = 0; ly < 4; ++ly) {
                    const int iyv = (y0 + ly) / Vleny;
                    const int ky = (y0 + ly) % Vleny;
                    const size_t row_base =
                        static_cast<size_t>(x0 / Vlenx) +
                        static_cast<size_t>(Nxv) *
                            (iyv + static_cast<size_t>(Nyv) *
                                       ((z0 + lz) + static_cast<size_t>(Nz) * (t0 + lt)));
                    for (int lx = 0; lx < 4; ++lx) {
                        const size_t qsite = row_base + (lx / Vlenx);
                        const int qlane = (lx % Vlenx) + Vlenx * ky;
                        const int p = (lx + ly + lz + lt) & 1;
                        const int k = VEC_OFFSET + (lx >> 1) + 2 * ly + 8 * lz + 32 * lt;
                        float *dst = x_qxs + qsite * (Vlen * SAP_NVCD) + qlane;
                        const float *src = (p == 0) ? xe : to;
                        for (int in = 0; in < SAP_NVCD; ++in) {
                            dst[in * Vlen] = src[in * VEC_STRIDE + k];
                        }
                    }
                }
            }
        }
    }
#pragma omp barrier
}

} // namespace SapEOAVX512

#endif // __AVX512F__
#endif // SAP_EO_AVX512_HPP
