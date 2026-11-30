/*!
    @file    coarse_eo_avx512.hpp
    @brief   借鉴 QUDA 的粗格点奇偶预处理 + Yhat = C^{-1} H 预计算 + AVX-512 ZMM 求解器
    @details
      将粗格点方程 D x = b 约化为偶格点 Schur 补方程：
          D_ee x_e = b_tilde_e,  其中 D_ee = I - Yhat_eo Yhat_oe,
          Yhat = C^{-1} H。
      核心优化：
        1. build_yhat() 预计算 8 个方向的 Yhat = C^{-1} H（包含跨节点 -mu 边界），
           消除 BiCGStab 迭代内全部 C^{-1} 乘法及发送端矩阵乘；
        2. 按列主序 SoA (re/im 分离、64 字节对齐) 存储 Yhat，内层 ncol=48 恰好
           装入 3 个 AVX-512 ZMM 寄存器，全流式 unit-stride FMA；
        3. 仅在半格点 (Nst/2 = 216) 上运行紧凑 BiCGStab，向量仅 ~83 KB 驻留 L1/L2，
           并融合内积归约减少 MPI_Allreduce 次数；
        4. 与已有 OpenMP 线程域无缝协作（由外部 #pragma omp parallel 调用）。
*/

#ifndef COARSE_EO_AVX512_HPP
#define COARSE_EO_AVX512_HPP

#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <vector>

#ifdef __AVX512F__
#include <immintrin.h>
#endif

#include "field/afield.h"
#include "field/aindex_coarse_lex.h"
#include "runtime/channel.h"
#include "runtime/communicator.h"
#include "runtime/threadManager.h"

namespace CoarseEO {

struct AlignedFloatBuf {
    float *ptr = nullptr;
    size_t count = 0;

    AlignedFloatBuf() = default;
    ~AlignedFloatBuf() { free_buf(); }
    AlignedFloatBuf(const AlignedFloatBuf &) = delete;
    AlignedFloatBuf &operator=(const AlignedFloatBuf &) = delete;

    void resize(size_t n) {
        if (n == count && ptr != nullptr)
            return;
        free_buf();
        count = n;
        if (n > 0) {
            void *p = nullptr;
            if (posix_memalign(&p, 64, n * sizeof(float)) != 0 || p == nullptr) {
                std::abort();
            }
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

struct AlignedU16Buf {
    uint16_t *ptr = nullptr;
    size_t count = 0;

    AlignedU16Buf() = default;
    ~AlignedU16Buf() { free_buf(); }
    AlignedU16Buf(const AlignedU16Buf &) = delete;
    AlignedU16Buf &operator=(const AlignedU16Buf &) = delete;

    void resize(size_t n) {
        if (n == count && ptr != nullptr)
            return;
        free_buf();
        count = n;
        if (n > 0) {
            void *p = nullptr;
            if (posix_memalign(&p, 64, n * sizeof(uint16_t)) != 0 || p == nullptr)
                std::abort();
            ptr = static_cast<uint16_t *>(p);
            std::memset(ptr, 0, n * sizeof(uint16_t));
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

#ifdef __AVX512F__
// FP16 权重 + FP32 寄存器累加器 (ncol_pad == 48 快速路径)：
// 将 Yhat 体积减半 (31.8 MB -> 15.9 MB/奇偶)，且 6 个 ZMM 累加器跨方向全程驻留寄存器！
inline void matvec_accum_48_fp16_reg(__m512 &ar0, __m512 &ar1, __m512 &ar2,
                                     __m512 &ai0, __m512 &ai1, __m512 &ai2,
                                     const uint16_t *__restrict__ M_re,
                                     const uint16_t *__restrict__ M_im,
                                     const float *__restrict__ x_re,
                                     const float *__restrict__ x_im,
                                     int ncol) {
    for (int c = 0; c < ncol; ++c) {
        const __m512 xr = _mm512_set1_ps(x_re[c]);
        const __m512 xi = _mm512_set1_ps(x_im[c]);
        const uint16_t *mr = M_re + static_cast<size_t>(c) * 48;
        const uint16_t *mi = M_im + static_cast<size_t>(c) * 48;

        const __m512 mr0 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mr)));
        const __m512 mi0 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mi)));
        ar0 = _mm512_fmadd_ps(mr0, xr, ar0);
        ar0 = _mm512_fnmadd_ps(mi0, xi, ar0);
        ai0 = _mm512_fmadd_ps(mr0, xi, ai0);
        ai0 = _mm512_fmadd_ps(mi0, xr, ai0);

        const __m512 mr1 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mr + 16)));
        const __m512 mi1 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mi + 16)));
        ar1 = _mm512_fmadd_ps(mr1, xr, ar1);
        ar1 = _mm512_fnmadd_ps(mi1, xi, ar1);
        ai1 = _mm512_fmadd_ps(mr1, xi, ai1);
        ai1 = _mm512_fmadd_ps(mi1, xr, ai1);

        const __m512 mr2 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mr + 32)));
        const __m512 mi2 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mi + 32)));
        ar2 = _mm512_fmadd_ps(mr2, xr, ar2);
        ar2 = _mm512_fnmadd_ps(mi2, xi, ar2);
        ai2 = _mm512_fmadd_ps(mr2, xi, ai2);
        ai2 = _mm512_fmadd_ps(mi2, xr, ai2);
    }
}

// 4-RHS 融合 FP16 权重矩阵-向量乘加 (ncol_pad == 48)：
// 单次读取 FP16 Yhat 权重，同时乘累加至 nrhs (<=4) 列（占用 6*nrhs <= 24 个 ZMM 寄存器，零溢出！）
inline void matvec_accum_48_fp16_batch(float *__restrict__ acc_re[4], float *__restrict__ acc_im[4],
                                       const uint16_t *__restrict__ M_re,
                                       const uint16_t *__restrict__ M_im,
                                       const float *__restrict__ x_re[4],
                                       const float *__restrict__ x_im[4],
                                       int nrhs, int ncol) {
    if (nrhs == 4) {
        __m512 ar0[4], ar1[4], ar2[4], ai0[4], ai1[4], ai2[4];
        for (int r = 0; r < 4; ++r) {
            ar0[r] = _mm512_load_ps(acc_re[r]);
            ar1[r] = _mm512_load_ps(acc_re[r] + 16);
            ar2[r] = _mm512_load_ps(acc_re[r] + 32);
            ai0[r] = _mm512_load_ps(acc_im[r]);
            ai1[r] = _mm512_load_ps(acc_im[r] + 16);
            ai2[r] = _mm512_load_ps(acc_im[r] + 32);
        }
        for (int c = 0; c < ncol; ++c) {
            const uint16_t *mr = M_re + static_cast<size_t>(c) * 48;
            const uint16_t *mi = M_im + static_cast<size_t>(c) * 48;
            const __m512 mr0 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mr)));
            const __m512 mi0 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mi)));
            const __m512 mr1 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mr + 16)));
            const __m512 mi1 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mi + 16)));
            const __m512 mr2 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mr + 32)));
            const __m512 mi2 = _mm512_cvtph_ps(_mm256_load_si256(reinterpret_cast<const __m256i *>(mi + 32)));
            for (int r = 0; r < 4; ++r) {
                const __m512 xr = _mm512_set1_ps(x_re[r][c]);
                const __m512 xi = _mm512_set1_ps(x_im[r][c]);
                ar0[r] = _mm512_fmadd_ps(mr0, xr, ar0[r]);
                ar0[r] = _mm512_fnmadd_ps(mi0, xi, ar0[r]);
                ai0[r] = _mm512_fmadd_ps(mr0, xi, ai0[r]);
                ai0[r] = _mm512_fmadd_ps(mi0, xr, ai0[r]);

                ar1[r] = _mm512_fmadd_ps(mr1, xr, ar1[r]);
                ar1[r] = _mm512_fnmadd_ps(mi1, xi, ar1[r]);
                ai1[r] = _mm512_fmadd_ps(mr1, xi, ai1[r]);
                ai1[r] = _mm512_fmadd_ps(mi1, xr, ai1[r]);

                ar2[r] = _mm512_fmadd_ps(mr2, xr, ar2[r]);
                ar2[r] = _mm512_fnmadd_ps(mi2, xi, ar2[r]);
                ai2[r] = _mm512_fmadd_ps(mr2, xi, ai2[r]);
                ai2[r] = _mm512_fmadd_ps(mi2, xr, ai2[r]);
            }
        }
        for (int r = 0; r < 4; ++r) {
            _mm512_store_ps(acc_re[r], ar0[r]);
            _mm512_store_ps(acc_re[r] + 16, ar1[r]);
            _mm512_store_ps(acc_re[r] + 32, ar2[r]);
            _mm512_store_ps(acc_im[r], ai0[r]);
            _mm512_store_ps(acc_im[r] + 16, ai1[r]);
            _mm512_store_ps(acc_im[r] + 32, ai2[r]);
        }
        return;
    }
    for (int r = 0; r < nrhs; ++r) {
        __m512 ar0 = _mm512_load_ps(acc_re[r]), ar1 = _mm512_load_ps(acc_re[r] + 16), ar2 = _mm512_load_ps(acc_re[r] + 32);
        __m512 ai0 = _mm512_load_ps(acc_im[r]), ai1 = _mm512_load_ps(acc_im[r] + 16), ai2 = _mm512_load_ps(acc_im[r] + 32);
        matvec_accum_48_fp16_reg(ar0, ar1, ar2, ai0, ai1, ai2, M_re, M_im, x_re[r], x_im[r], ncol);
        _mm512_store_ps(acc_re[r], ar0); _mm512_store_ps(acc_re[r] + 16, ar1); _mm512_store_ps(acc_re[r] + 32, ar2);
        _mm512_store_ps(acc_im[r], ai0); _mm512_store_ps(acc_im[r] + 16, ai1); _mm512_store_ps(acc_im[r] + 32, ai2);
    }
}
#endif

// AVX-512 / 标量统一矩阵-向量乘加：
//   out_re[0..ncol_pad-1] += sum_c (M_re[c, r] * x_re[c] - M_im[c, r] * x_im[c])
//   out_im[0..ncol_pad-1] += sum_c (M_re[c, r] * x_im[c] + M_im[c, r] * x_re[c])
// M 按列主序 SoA 存储：M_re[c * ncol_pad + r], M_im[c * ncol_pad + r]
inline void matvec_accum_48_or_gen(float *__restrict__ acc_re, float *__restrict__ acc_im,
                                   const float *__restrict__ M_re, const float *__restrict__ M_im,
                                   const float *__restrict__ x_re, const float *__restrict__ x_im,
                                   int ncol, int ncol_pad) {
#ifdef __AVX512F__
    if (ncol_pad == 48) {
        __m512 ar0 = _mm512_load_ps(acc_re);
        __m512 ar1 = _mm512_load_ps(acc_re + 16);
        __m512 ar2 = _mm512_load_ps(acc_re + 32);
        __m512 ai0 = _mm512_load_ps(acc_im);
        __m512 ai1 = _mm512_load_ps(acc_im + 16);
        __m512 ai2 = _mm512_load_ps(acc_im + 32);

        for (int c = 0; c < ncol; ++c) {
            const __m512 xr = _mm512_set1_ps(x_re[c]);
            const __m512 xi = _mm512_set1_ps(x_im[c]);
            const float *mr = M_re + static_cast<size_t>(c) * 48;
            const float *mi = M_im + static_cast<size_t>(c) * 48;

            const __m512 mr0 = _mm512_load_ps(mr);
            const __m512 mi0 = _mm512_load_ps(mi);
            ar0 = _mm512_fmadd_ps(mr0, xr, ar0);
            ar0 = _mm512_fnmadd_ps(mi0, xi, ar0);
            ai0 = _mm512_fmadd_ps(mr0, xi, ai0);
            ai0 = _mm512_fmadd_ps(mi0, xr, ai0);

            const __m512 mr1 = _mm512_load_ps(mr + 16);
            const __m512 mi1 = _mm512_load_ps(mi + 16);
            ar1 = _mm512_fmadd_ps(mr1, xr, ar1);
            ar1 = _mm512_fnmadd_ps(mi1, xi, ar1);
            ai1 = _mm512_fmadd_ps(mr1, xi, ai1);
            ai1 = _mm512_fmadd_ps(mi1, xr, ai1);

            const __m512 mr2 = _mm512_load_ps(mr + 32);
            const __m512 mi2 = _mm512_load_ps(mi + 32);
            ar2 = _mm512_fmadd_ps(mr2, xr, ar2);
            ar2 = _mm512_fnmadd_ps(mi2, xi, ar2);
            ai2 = _mm512_fmadd_ps(mr2, xi, ai2);
            ai2 = _mm512_fmadd_ps(mi2, xr, ai2);
        }

        _mm512_store_ps(acc_re, ar0);
        _mm512_store_ps(acc_re + 16, ar1);
        _mm512_store_ps(acc_re + 32, ar2);
        _mm512_store_ps(acc_im, ai0);
        _mm512_store_ps(acc_im + 16, ai1);
        _mm512_store_ps(acc_im + 32, ai2);
        return;
    }

    for (int r = 0; r < ncol_pad; r += 16) {
        __m512 ar = _mm512_load_ps(acc_re + r);
        __m512 ai = _mm512_load_ps(acc_im + r);
        for (int c = 0; c < ncol; ++c) {
            const __m512 xr = _mm512_set1_ps(x_re[c]);
            const __m512 xi = _mm512_set1_ps(x_im[c]);
            const __m512 mr = _mm512_load_ps(M_re + static_cast<size_t>(c) * ncol_pad + r);
            const __m512 mi = _mm512_load_ps(M_im + static_cast<size_t>(c) * ncol_pad + r);
            ar = _mm512_fmadd_ps(mr, xr, ar);
            ar = _mm512_fnmadd_ps(mi, xi, ar);
            ai = _mm512_fmadd_ps(mr, xi, ai);
            ai = _mm512_fmadd_ps(mi, xr, ai);
        }
        _mm512_store_ps(acc_re + r, ar);
        _mm512_store_ps(acc_im + r, ai);
    }
#else
    for (int c = 0; c < ncol; ++c) {
        const float xr = x_re[c];
        const float xi = x_im[c];
        const float *mr = M_re + static_cast<size_t>(c) * ncol_pad;
        const float *mi = M_im + static_cast<size_t>(c) * ncol_pad;
        for (int r = 0; r < ncol; ++r) {
            acc_re[r] += mr[r] * xr - mi[r] * xi;
            acc_im[r] += mr[r] * xi + mi[r] * xr;
        }
    }
#endif
}

// 粗格点偶-偶 Schur 补 AVX-512 求解器（单精度）
class CoarseEOSchurAVX512 {
public:
    static constexpr int Ndim = 4;
    static constexpr int Ndir = 8; // 2*mu: +mu, 2*mu+1: -mu

    CoarseEOSchurAVX512() = default;

    bool is_ready() const { return m_ready; }

    // 检查是否满足偶-偶预处理几何条件（每维全局粗格点数为偶数）
    static bool can_use(const int L[4]) {
        for (int mu = 0; mu < 4; ++mu) {
            int gL = L[mu] * Communicator::npe(mu);
            if ((gL & 1) != 0)
                return false;
        }
        int nst = L[0] * L[1] * L[2] * L[3];
        return (nst > 0) && ((nst & 1) == 0);
    }

    // 初始化几何索引表、通信通道与工作缓冲区（必须在单线程或 master 下调用）
    void init(const int L[4], int ncol) {
        m_L[0] = L[0];
        m_L[1] = L[1];
        m_L[2] = L[2];
        m_L[3] = L[3];
        m_Nst = L[0] * L[1] * L[2] * L[3];
        m_Nst_half = m_Nst / 2;
        m_ncol = ncol;
        m_ncol_pad = ((ncol + 15) / 16) * 16;
        m_mat_stride = static_cast<size_t>(m_ncol) * m_ncol_pad;

        m_rank_par = (Communicator::ipe(0) * L[0] + Communicator::ipe(1) * L[1] +
                      Communicator::ipe(2) * L[2] + Communicator::ipe(3) * L[3]) &
                     1;

        for (int mu = 0; mu < Ndim; ++mu) {
            m_do_comm[mu] = (Communicator::npe(mu) > 1) ? 1 : 0;
        }

        // 建立偶/奇格点与词典序格点的双向映射
        m_site_of_eo[0].clear();
        m_site_of_eo[1].clear();
        m_site_of_eo[0].reserve(m_Nst_half);
        m_site_of_eo[1].reserve(m_Nst_half);
        m_par_of_site.resize(m_Nst);
        m_eo_of_site.resize(m_Nst);

        for (int t = 0; t < L[3]; ++t) {
            for (int z = 0; z < L[2]; ++z) {
                for (int y = 0; y < L[1]; ++y) {
                    for (int x = 0; x < L[0]; ++x) {
                        int s = site_lex(x, y, z, t);
                        int p = (m_rank_par + x + y + z + t) & 1;
                        int idx = static_cast<int>(m_site_of_eo[p].size());
                        m_site_of_eo[p].push_back(s);
                        m_par_of_site[s] = p;
                        m_eo_of_site[s] = idx;
                    }
                }
            }
        }

        // 构造邻居表与边界面发送/接收列表
        for (int p = 0; p < 2; ++p) {
            m_nei[p].assign(static_cast<size_t>(m_Nst_half) * Ndir, -1);
            m_halo_idx[p].assign(static_cast<size_t>(m_Nst_half) * Ndir, -1);
            for (int dir = 0; dir < Ndir; ++dir) {
                m_send_list[p][dir].clear();
                m_bnd_sites[p][dir].clear();
            }
        }

        // 按词典序遍历每个方向的边界面，保证发送端 (parity q) 与接收端 (parity p=1-q) 一一对应
        for (int mu = 0; mu < Ndim; ++mu) {
            int c[4];
            for (c[3] = 0; c[3] < L[3]; ++c[3]) {
                for (c[2] = 0; c[2] < L[2]; ++c[2]) {
                    for (c[1] = 0; c[1] < L[1]; ++c[1]) {
                        for (c[0] = 0; c[0] < L[0]; ++c[0]) {
                            int s = site_lex(c[0], c[1], c[2], c[3]);
                            int p = m_par_of_site[s];
                            int eo = m_eo_of_site[s];

                            // +mu 邻居 (dir = 2*mu)
                            if (c[mu] + 1 < L[mu]) {
                                int cn[4] = {c[0], c[1], c[2], c[3]};
                                cn[mu] += 1;
                                int sn = site_lex(cn[0], cn[1], cn[2], cn[3]);
                                m_nei[p][eo * Ndir + 2 * mu] = m_eo_of_site[sn];
                            } else if (m_do_comm[mu] == 0) {
                                int cn[4] = {c[0], c[1], c[2], c[3]};
                                cn[mu] = 0;
                                int sn = site_lex(cn[0], cn[1], cn[2], cn[3]);
                                m_nei[p][eo * Ndir + 2 * mu] = m_eo_of_site[sn];
                            } else {
                                int hidx = static_cast<int>(m_bnd_sites[p][2 * mu].size());
                                m_bnd_sites[p][2 * mu].push_back(eo);
                                m_halo_idx[p][eo * Ndir + 2 * mu] = hidx;
                            }

                            // -mu 邻居 (dir = 2*mu + 1)
                            if (c[mu] > 0) {
                                int cn[4] = {c[0], c[1], c[2], c[3]};
                                cn[mu] -= 1;
                                int sn = site_lex(cn[0], cn[1], cn[2], cn[3]);
                                m_nei[p][eo * Ndir + 2 * mu + 1] = m_eo_of_site[sn];
                            } else if (m_do_comm[mu] == 0) {
                                int cn[4] = {c[0], c[1], c[2], c[3]};
                                cn[mu] = L[mu] - 1;
                                int sn = site_lex(cn[0], cn[1], cn[2], cn[3]);
                                m_nei[p][eo * Ndir + 2 * mu + 1] = m_eo_of_site[sn];
                            } else {
                                int hidx = static_cast<int>(m_bnd_sites[p][2 * mu + 1].size());
                                m_bnd_sites[p][2 * mu + 1].push_back(eo);
                                m_halo_idx[p][eo * Ndir + 2 * mu + 1] = hidx;
                            }

                            // 发送列表：
                            // 当接收端需要 +mu 邻居 (dir = 2*mu) 且目标奇偶性为 p_dst 时，
                            // 发送端 (rank +mu) 在 c[mu]==0 处打包奇偶性 q = 1 - p_dst 的格点，
                            // 发送给 rank -mu (dir = -1)。
                            if (m_do_comm[mu] && c[mu] == 0) {
                                m_send_list[p][2 * mu].push_back(eo);
                            }
                            // 当接收端需要 -mu 邻居 (dir = 2*mu + 1) 时，
                            // 发送端 (rank -mu) 在 c[mu]==L[mu]-1 处打包奇偶性 q 的格点，
                            // 发送给 rank +mu (dir = +1)。
                            if (m_do_comm[mu] && c[mu] == L[mu] - 1) {
                                m_send_list[p][2 * mu + 1].push_back(eo);
                            }
                        }
                    }
                }
            }
        }

        // 建立 MPI 通信通道（按源奇偶性 q ∈ {0, 1} 与方向 dir ∈ {0..7}）
        for (int q = 0; q < 2; ++q) {
            int p = 1 - q;
            m_chsend[q].resize(Ndir);
            m_chrecv[p].resize(Ndir);
            for (int mu = 0; mu < Ndim; ++mu) {
                if (!m_do_comm[mu])
                    continue;
                // dir = 2*mu (+mu halo): 发送端打包 q @ c[mu]==0 -> 发往 -1；接收端从 +1 接收给 p
                size_t send_bytes_p =
                    m_send_list[q][2 * mu].size() * static_cast<size_t>(2 * m_ncol_pad) * sizeof(float);
                size_t recv_bytes_p =
                    m_bnd_sites[p][2 * mu].size() * static_cast<size_t>(2 * m_ncol_pad) * sizeof(float);
                if (send_bytes_p > 0)
                    m_chsend[q][2 * mu].send_init(send_bytes_p, mu, -1);
                if (recv_bytes_p > 0)
                    m_chrecv[p][2 * mu].recv_init(recv_bytes_p, mu, 1);

                // dir = 2*mu+1 (-mu halo): 发送端打包 q @ c[mu]==L-1 -> 发往 +1；接收端从 -1 接收给 p
                size_t send_bytes_m =
                    m_send_list[q][2 * mu + 1].size() * static_cast<size_t>(2 * m_ncol_pad) * sizeof(float);
                size_t recv_bytes_m =
                    m_bnd_sites[p][2 * mu + 1].size() * static_cast<size_t>(2 * m_ncol_pad) * sizeof(float);
                if (send_bytes_m > 0)
                    m_chsend[q][2 * mu + 1].send_init(send_bytes_m, mu, 1);
                if (recv_bytes_m > 0)
                    m_chrecv[p][2 * mu + 1].recv_init(recv_bytes_m, mu, -1);
            }
            m_chsend_b[q].resize(Ndir);
            m_chrecv_b[p].resize(Ndir);
            for (int mu = 0; mu < Ndim; ++mu) {
                if (!m_do_comm[mu])
                    continue;
                size_t sb_p = 4 * m_send_list[q][2 * mu].size() * static_cast<size_t>(2 * m_ncol_pad) * sizeof(float);
                size_t rb_p = 4 * m_bnd_sites[p][2 * mu].size() * static_cast<size_t>(2 * m_ncol_pad) * sizeof(float);
                if (sb_p > 0) m_chsend_b[q][2 * mu].send_init(sb_p, mu, -1);
                if (rb_p > 0) m_chrecv_b[p][2 * mu].recv_init(rb_p, mu, 1);
                size_t sb_m = 4 * m_send_list[q][2 * mu + 1].size() * static_cast<size_t>(2 * m_ncol_pad) * sizeof(float);
                size_t rb_m = 4 * m_bnd_sites[p][2 * mu + 1].size() * static_cast<size_t>(2 * m_ncol_pad) * sizeof(float);
                if (sb_m > 0) m_chsend_b[q][2 * mu + 1].send_init(sb_m, mu, 1);
                if (rb_m > 0) m_chrecv_b[p][2 * mu + 1].recv_init(rb_m, mu, -1);
            }
        }

        // 分配 Yhat 和 C^{-1} 存储（按奇偶分离）
        const size_t yhat_elems = static_cast<size_t>(m_Nst_half) * Ndir * m_mat_stride;
        const size_t cinv_elems = static_cast<size_t>(m_Nst_half) * m_mat_stride;
        for (int p = 0; p < 2; ++p) {
            m_yhat_re[p].resize(yhat_elems);
            m_yhat_im[p].resize(yhat_elems);
            m_yhat_re_h[p].resize(yhat_elems);
            m_yhat_im_h[p].resize(yhat_elems);
            m_cinv_re[p].resize(cinv_elems);
            m_cinv_im[p].resize(cinv_elems);
        }

        // 分配 BiCGStab 工作向量（仅半格点，每向量 ~83 KB）
        const size_t vec_elems = static_cast<size_t>(m_Nst_half) * m_ncol_pad;
        m_be_re.resize(vec_elems);
        m_be_im.resize(vec_elems);
        m_bo_re.resize(vec_elems);
        m_bo_im.resize(vec_elems);
        m_tmp_o_re.resize(vec_elems);
        m_tmp_o_im.resize(vec_elems);
        m_xe_re.resize(vec_elems);
        m_xe_im.resize(vec_elems);
        m_xo_re.resize(vec_elems);
        m_xo_im.resize(vec_elems);

        m_r_re.resize(vec_elems);
        m_r_im.resize(vec_elems);
        m_r0_re.resize(vec_elems);
        m_r0_im.resize(vec_elems);
        m_p_re.resize(vec_elems);
        m_p_im.resize(vec_elems);
        m_v_re.resize(vec_elems);
        m_v_im.resize(vec_elems);
        m_s_re.resize(vec_elems);
        m_s_im.resize(vec_elems);
        m_t_re.resize(vec_elems);
        m_t_im.resize(vec_elems);
        for (int r = 0; r < 4; ++r) {
            m_b_be_re[r].resize(vec_elems); m_b_be_im[r].resize(vec_elems);
            m_b_bo_re[r].resize(vec_elems); m_b_bo_im[r].resize(vec_elems);
            m_b_tmp_o_re[r].resize(vec_elems); m_b_tmp_o_im[r].resize(vec_elems);
            m_b_xe_re[r].resize(vec_elems); m_b_xe_im[r].resize(vec_elems);
            m_b_xo_re[r].resize(vec_elems); m_b_xo_im[r].resize(vec_elems);
            m_b_r_re[r].resize(vec_elems); m_b_r_im[r].resize(vec_elems);
            m_b_r0_re[r].resize(vec_elems); m_b_r0_im[r].resize(vec_elems);
            m_b_p_re[r].resize(vec_elems); m_b_p_im[r].resize(vec_elems);
            m_b_v_re[r].resize(vec_elems); m_b_v_im[r].resize(vec_elems);
            m_b_s_re[r].resize(vec_elems); m_b_s_im[r].resize(vec_elems);
            m_b_t_re[r].resize(vec_elems); m_b_t_im[r].resize(vec_elems);
        }

        m_ready = false;
    }

    // 预计算 C^{-1} (SoA) 与 8 方向 Yhat = C^{-1} H (SoA)
    // 由 OpenMP 并行区内全部线程共同调用
    void build_yhat(const AField<float, QXS> &U_field, const AField<float, QXS> &Clov_inv_field) {
        const int ith = ThreadManager::get_thread_id();
        const int nth = ThreadManager::get_num_threads();

        AIndex_coarse_lex<float, QXS> idx(m_L[0], m_L[1], m_L[2], m_L[3], m_ncol / 2, 2);
        const float *u_ptr = const_cast<AField<float, QXS> &>(U_field).ptr(0);
        const float *ci_ptr = const_cast<AField<float, QXS> &>(Clov_inv_field).ptr(0);

        // 1. 提取 C^{-1} 为列主序 SoA，并按方向交换边界 U_mu 供 -mu 方向预计算
        // 先在 master 上交换各方向 c[mu]==L[mu]-1 处的 U_mu 到 +mu 邻接进程
        const size_t nmat_c = static_cast<size_t>(m_ncol) * m_ncol;
#pragma omp master
        {
            for (int mu = 0; mu < Ndim; ++mu) {
                m_u_halo_re[mu].clear();
                m_u_halo_im[mu].clear();
                if (!m_do_comm[mu])
                    continue;
                int face_n = m_Nst / m_L[mu];
                std::vector<float> send_buf(static_cast<size_t>(face_n) * nmat_c * 2);
                m_u_halo_re[mu].resize(static_cast<size_t>(face_n) * nmat_c);
                m_u_halo_im[mu].resize(static_cast<size_t>(face_n) * nmat_c);
                std::vector<float> recv_buf(static_cast<size_t>(face_n) * nmat_c * 2);

                // 按词典序打包 c[mu] == L[mu] - 1 处的 U_mu
                int f = 0;
                int c[4];
                for (c[3] = 0; c[3] < m_L[3]; ++c[3]) {
                    for (c[2] = 0; c[2] < m_L[2]; ++c[2]) {
                        for (c[1] = 0; c[1] < m_L[1]; ++c[1]) {
                            for (c[0] = 0; c[0] < m_L[0]; ++c[0]) {
                                if (c[mu] != m_L[mu] - 1)
                                    continue;
                                int s = site_lex(c[0], c[1], c[2], c[3]);
                                float *dst = &send_buf[static_cast<size_t>(f) * nmat_c * 2];
                                for (int r = 0; r < m_ncol; ++r) {
                                    for (int col = 0; col < m_ncol; ++col) {
                                        size_t off = static_cast<size_t>(r) * m_ncol + col;
                                        dst[2 * off] = u_ptr[idx.idx_Gr(r, col, s, mu)];
                                        dst[2 * off + 1] = u_ptr[idx.idx_Gi(r, col, s, mu)];
                                    }
                                }
                                ++f;
                            }
                        }
                    }
                }

                Channel_aligned<64> ch_send, ch_recv;
                size_t bytes = send_buf.size() * sizeof(float);
                ch_send.send_init(bytes, mu, 1);
                ch_recv.recv_init(bytes, mu, -1);
                std::memcpy(ch_send.ptr(), send_buf.data(), bytes);
                ch_recv.start();
                ch_send.start();
                ch_recv.wait();
                ch_send.wait();
                std::memcpy(recv_buf.data(), ch_recv.ptr(), bytes);

                for (int fi = 0; fi < face_n; ++fi) {
                    const float *src = &recv_buf[static_cast<size_t>(fi) * nmat_c * 2];
                    float *hr = &m_u_halo_re[mu][static_cast<size_t>(fi) * nmat_c];
                    float *hi = &m_u_halo_im[mu][static_cast<size_t>(fi) * nmat_c];
                    for (size_t k = 0; k < nmat_c; ++k) {
                        hr[k] = src[2 * k];
                        hi[k] = src[2 * k + 1];
                    }
                }
            }
        }
#pragma omp barrier

        // 2. 并行填充 C^{-1} 与 8 方向 Yhat = C^{-1} H（线程按格点划分）
        std::vector<float> ci_r(nmat_c), ci_i(nmat_c);
        std::vector<float> h_r(nmat_c), h_i(nmat_c);

        for (int s = ith; s < m_Nst; s += nth) {
            const int p = m_par_of_site[s];
            const int eo = m_eo_of_site[s];

            // 提取行主序 C^{-1}(s) 并存入列主序 SoA m_cinv
            float *cinv_re = m_cinv_re[p].ptr + static_cast<size_t>(eo) * m_mat_stride;
            float *cinv_im = m_cinv_im[p].ptr + static_cast<size_t>(eo) * m_mat_stride;
            for (int r = 0; r < m_ncol; ++r) {
                for (int c = 0; c < m_ncol; ++c) {
                    float vr = ci_ptr[idx.idx_Gr(r, c, s, 0)];
                    float vi = ci_ptr[idx.idx_Gi(r, c, s, 0)];
                    ci_r[static_cast<size_t>(r) * m_ncol + c] = vr;
                    ci_i[static_cast<size_t>(r) * m_ncol + c] = vi;
                    cinv_re[static_cast<size_t>(c) * m_ncol_pad + r] = vr;
                    cinv_im[static_cast<size_t>(c) * m_ncol_pad + r] = vi;
                }
            }

            // 反解格点坐标 (x, y, z, t)
            int x = s % m_L[0];
            int yzt = s / m_L[0];
            int y = yzt % m_L[1];
            int zt = yzt / m_L[1];
            int z = zt % m_L[2];
            int t = zt / m_L[2];
            int coord[4] = {x, y, z, t};

            for (int mu = 0; mu < Ndim; ++mu) {
                // --- +mu 方向: H_{+mu}(s) = U_mu(s) ---
                for (int r = 0; r < m_ncol; ++r) {
                    for (int c = 0; c < m_ncol; ++c) {
                        size_t off = static_cast<size_t>(r) * m_ncol + c;
                        h_r[off] = u_ptr[idx.idx_Gr(r, c, s, mu)];
                        h_i[off] = u_ptr[idx.idx_Gi(r, c, s, mu)];
                    }
                }
                multiply_store_colmajor(
                    m_yhat_re[p].ptr + (static_cast<size_t>(eo) * Ndir + 2 * mu) * m_mat_stride,
                    m_yhat_im[p].ptr + (static_cast<size_t>(eo) * Ndir + 2 * mu) * m_mat_stride,
                    ci_r.data(), ci_i.data(), h_r.data(), h_i.data());

                // --- -mu 方向: H_{-mu}(s) = gamma_5 U_mu^\dagger(s - mu) gamma_5 ---
                if (coord[mu] > 0 || m_do_comm[mu] == 0) {
                    int cn[4] = {coord[0], coord[1], coord[2], coord[3]};
                    cn[mu] = (cn[mu] - 1 + m_L[mu]) % m_L[mu];
                    int sn = site_lex(cn[0], cn[1], cn[2], cn[3]);
                    for (int r = 0; r < m_ncol; ++r) {
                        for (int c = 0; c < m_ncol; ++c) {
                            float sgn = (((r ^ c) & 1) == 0) ? 1.0f : -1.0f;
                            size_t off = static_cast<size_t>(r) * m_ncol + c;
                            h_r[off] = sgn * u_ptr[idx.idx_Gr(c, r, sn, mu)];
                            h_i[off] = -sgn * u_ptr[idx.idx_Gi(c, r, sn, mu)];
                        }
                    }
                } else {
                    int fi = face_index_lex(coord, mu);
                    const float *hr = &m_u_halo_re[mu][static_cast<size_t>(fi) * nmat_c];
                    const float *hi = &m_u_halo_im[mu][static_cast<size_t>(fi) * nmat_c];
                    for (int r = 0; r < m_ncol; ++r) {
                        for (int c = 0; c < m_ncol; ++c) {
                            float sgn = (((r ^ c) & 1) == 0) ? 1.0f : -1.0f;
                            size_t off_rc = static_cast<size_t>(r) * m_ncol + c;
                            size_t off_cr = static_cast<size_t>(c) * m_ncol + r;
                            h_r[off_rc] = sgn * hr[off_cr];
                            h_i[off_rc] = -sgn * hi[off_cr];
                        }
                    }
                }
                multiply_store_colmajor(
                    m_yhat_re[p].ptr + (static_cast<size_t>(eo) * Ndir + 2 * mu + 1) * m_mat_stride,
                    m_yhat_im[p].ptr + (static_cast<size_t>(eo) * Ndir + 2 * mu + 1) * m_mat_stride,
                    ci_r.data(), ci_i.data(), h_r.data(), h_i.data());
            }
        }
#pragma omp barrier
#ifdef __AVX512F__
        // 将 Yhat 压缩存储为 FP16（精度 ~5e-4 << 粗求解容差 0.05），体积减半提升 L3 命中率
        {
            const size_t total_chunks = (static_cast<size_t>(m_Nst_half) * Ndir * m_mat_stride) / 16;
            for (int p = 0; p < 2; ++p) {
                const float *sr = m_yhat_re[p].ptr;
                const float *si = m_yhat_im[p].ptr;
                uint16_t *dr = m_yhat_re_h[p].ptr;
                uint16_t *di = m_yhat_im_h[p].ptr;
                for (size_t ch = static_cast<size_t>(ith); ch < total_chunks; ch += static_cast<size_t>(nth)) {
                    __m256i hr = _mm512_cvtps_ph(_mm512_load_ps(sr + ch * 16), _MM_FROUND_TO_NEAREST_INT);
                    __m256i hi = _mm512_cvtps_ph(_mm512_load_ps(si + ch * 16), _MM_FROUND_TO_NEAREST_INT);
                    _mm256_store_si256(reinterpret_cast<__m256i *>(dr + ch * 16), hr);
                    _mm256_store_si256(reinterpret_cast<__m256i *>(di + ch * 16), hi);
                }
            }
        }
#pragma omp barrier
#endif
#pragma omp master
        {
            for (int mu = 0; mu < Ndim; ++mu) {
                m_u_halo_re[mu].clear();
                m_u_halo_re[mu].shrink_to_fit();
                m_u_halo_im[mu].clear();
                m_u_halo_im[mu].shrink_to_fit();
            }
            m_ready = true;
        }
#pragma omp barrier
    }

    // 完整粗格点求解入口：解 D x = b
    // 由 OpenMP 并行区内全部线程共同调用
    void solve(AField<float, QXS> &x_out, const AField<float, QXS> &b_in, int max_iter,
               double tol2, int &nconv, float &diff) {
        const int ith = ThreadManager::get_thread_id();
        const int nth = ThreadManager::get_num_threads();

        // 1. 将输入 AField b 拆分打包到紧凑偶/奇 SoA 向量 (m_be, m_bo)
        pack_from_afield(b_in, ith, nth);
#pragma omp barrier

        // 2. 构造 Schur 补右端项：
        //    m_tmp_o = C_o^{-1} b_o
        //    m_r0    = Yhat_eo * m_tmp_o  (= C_e^{-1} H_eo C_o^{-1} b_o)
        //    m_r     = C_e^{-1} b_e - m_r0  (= b_tilde_e)
        apply_cinv(m_tmp_o_re.ptr, m_tmp_o_im.ptr, m_bo_re.ptr, m_bo_im.ptr, 1, ith, nth);
#pragma omp barrier
        apply_yhat(m_r0_re.ptr, m_r0_im.ptr, m_tmp_o_re.ptr, m_tmp_o_im.ptr, 0, ith, nth);
        apply_cinv(m_r_re.ptr, m_r_im.ptr, m_be_re.ptr, m_be_im.ptr, 0, ith, nth);

        double loc_bnorm2 = 0.0;
        for (int eo = ith; eo < m_Nst_half; eo += nth) {
            float *rr = m_r_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            float *ri = m_r_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            float *r0r = m_r0_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            float *r0i = m_r0_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            float *pr = m_p_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            float *pi = m_p_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            float *xr = m_xe_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            float *xi = m_xe_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            for (int c = 0; c < m_ncol; ++c) {
                float br = rr[c] - r0r[c];
                float bi = ri[c] - r0i[c];
                rr[c] = br;
                ri[c] = bi;
                r0r[c] = br;
                r0i[c] = bi;
                pr[c] = br;
                pi[c] = bi;
                xr[c] = 0.0f;
                xi[c] = 0.0f;
                loc_bnorm2 += static_cast<double>(br) * br + static_cast<double>(bi) * bi;
            }
        }
        double bnorm2 = loc_bnorm2;
        ThreadManager::reduce_sum_global(bnorm2, ith, nth);

        if (bnorm2 == 0.0) {
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                float *xoe = m_xo_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                float *xoi = m_xo_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                for (int c = 0; c < m_ncol; ++c) {
                    xoe[c] = 0.0f;
                    xoi[c] = 0.0f;
                }
            }
#pragma omp barrier
            unpack_to_afield(x_out, ith, nth);
#pragma omp barrier
            nconv = 0;
            diff = 0.0f;
            return;
        }

        // 3. 216 格点紧凑 BiCGStab 求解 (I - Yhat_eo Yhat_oe) x_e = b_tilde_e
        const double stop_r2 = tol2 * bnorm2;
        std::complex<double> rho(bnorm2, 0.0);
        int iter_done = 0;
        double final_r2 = bnorm2;

        for (int iter = 1; iter <= max_iter; ++iter) {
            iter_done = iter;

            // v = D_ee p = p - Yhat_eo (Yhat_oe p)
            apply_D_ee(m_v_re.ptr, m_v_im.ptr, m_p_re.ptr, m_p_im.ptr, ith, nth);

            // <r0, v>
            double loc_r0v[2] = {0.0, 0.0};
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                const float *r0r = m_r0_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *r0i = m_r0_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *vr = m_v_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *vi = m_v_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                for (int c = 0; c < m_ncol; ++c) {
                    loc_r0v[0] += static_cast<double>(r0r[c]) * vr[c] + static_cast<double>(r0i[c]) * vi[c];
                    loc_r0v[1] += static_cast<double>(r0r[c]) * vi[c] - static_cast<double>(r0i[c]) * vr[c];
                }
            }
            ThreadManager::reduce_sum_global(loc_r0v, 2, ith, nth);
            std::complex<double> r0v(loc_r0v[0], loc_r0v[1]);
            if (std::norm(r0v) < 1e-60)
                break;

            std::complex<double> alpha = rho / r0v;
            const float ar = static_cast<float>(alpha.real());
            const float ai = static_cast<float>(alpha.imag());

            // s = r - alpha * v
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                const float *rr = m_r_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *ri = m_r_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *vr = m_v_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *vi = m_v_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                float *sr = m_s_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                float *si = m_s_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                for (int c = 0; c < m_ncol; ++c) {
                    sr[c] = rr[c] - (ar * vr[c] - ai * vi[c]);
                    si[c] = ri[c] - (ar * vi[c] + ai * vr[c]);
                }
            }
#pragma omp barrier

            // t = D_ee s
            apply_D_ee(m_t_re.ptr, m_t_im.ptr, m_s_re.ptr, m_s_im.ptr, ith, nth);

            // 融合归约：<t, s> 与 <t, t>
            double loc_ts[3] = {0.0, 0.0, 0.0};
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                const float *tr = m_t_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *ti = m_t_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *sr = m_s_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *si = m_s_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                for (int c = 0; c < m_ncol; ++c) {
                    loc_ts[0] += static_cast<double>(tr[c]) * sr[c] + static_cast<double>(ti[c]) * si[c];
                    loc_ts[1] += static_cast<double>(tr[c]) * si[c] - static_cast<double>(ti[c]) * sr[c];
                    loc_ts[2] += static_cast<double>(tr[c]) * tr[c] + static_cast<double>(ti[c]) * ti[c];
                }
            }
            ThreadManager::reduce_sum_global(loc_ts, 3, ith, nth);
            if (loc_ts[2] < 1e-60)
                break;

            std::complex<double> omega(loc_ts[0] / loc_ts[2], loc_ts[1] / loc_ts[2]);
            const float wr = static_cast<float>(omega.real());
            const float wi = static_cast<float>(omega.imag());

            // 融合更新 x += alpha*p + omega*s, r = s - omega*t，并同时累积 <r0, r> 与 ||r||^2
            double loc_rr[3] = {0.0, 0.0, 0.0};
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                float *xr = m_xe_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                float *xi = m_xe_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *pr = m_p_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *pi = m_p_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *sr = m_s_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *si = m_s_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *tr = m_t_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *ti = m_t_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *r0r = m_r0_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *r0i = m_r0_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                float *rr = m_r_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                float *ri = m_r_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                for (int c = 0; c < m_ncol; ++c) {
                    xr[c] += (ar * pr[c] - ai * pi[c]) + (wr * sr[c] - wi * si[c]);
                    xi[c] += (ar * pi[c] + ai * pr[c]) + (wr * si[c] + wi * sr[c]);
                    float nr = sr[c] - (wr * tr[c] - wi * ti[c]);
                    float ni = si[c] - (wr * ti[c] + wi * tr[c]);
                    rr[c] = nr;
                    ri[c] = ni;
                    loc_rr[0] += static_cast<double>(r0r[c]) * nr + static_cast<double>(r0i[c]) * ni;
                    loc_rr[1] += static_cast<double>(r0r[c]) * ni - static_cast<double>(r0i[c]) * nr;
                    loc_rr[2] += static_cast<double>(nr) * nr + static_cast<double>(ni) * ni;
                }
            }
            ThreadManager::reduce_sum_global(loc_rr, 3, ith, nth);

            final_r2 = loc_rr[2];
            if (final_r2 <= stop_r2) {
                break;
            }

            std::complex<double> rho_new(loc_rr[0], loc_rr[1]);
            if (std::norm(rho) < 1e-60 || std::norm(omega) < 1e-60)
                break;

            std::complex<double> beta = (rho_new / rho) * (alpha / omega);
            rho = rho_new;
            const float br = static_cast<float>(beta.real());
            const float bi = static_cast<float>(beta.imag());

            // p = r + beta * (p - omega * v)
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                const float *rr = m_r_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *ri = m_r_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                float *pr = m_p_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                float *pi = m_p_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *vr = m_v_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                const float *vi = m_v_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
                for (int c = 0; c < m_ncol; ++c) {
                    float dr = pr[c] - (wr * vr[c] - wi * vi[c]);
                    float di = pi[c] - (wr * vi[c] + wi * vr[c]);
                    pr[c] = rr[c] + (br * dr - bi * di);
                    pi[c] = ri[c] + (br * di + bi * dr);
                }
            }
#pragma omp barrier
        }

        // 4. 精确回代奇格点：x_o = C_o^{-1} b_o - Yhat_oe x_e
        //    注意：m_tmp_o 已保存了 C_o^{-1} b_o！
#pragma omp barrier
        apply_yhat(m_xo_re.ptr, m_xo_im.ptr, m_xe_re.ptr, m_xe_im.ptr, 1, ith, nth);
        for (int eo = ith; eo < m_Nst_half; eo += nth) {
            float *xor_p = m_xo_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            float *xoi_p = m_xo_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            const float *t_r = m_tmp_o_re.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            const float *t_i = m_tmp_o_im.ptr + static_cast<size_t>(eo) * m_ncol_pad;
            for (int c = 0; c < m_ncol; ++c) {
                xor_p[c] = t_r[c] - xor_p[c];
                xoi_p[c] = t_i[c] - xoi_p[c];
            }
        }
#pragma omp barrier

        // 5. 解包写回 AField x_out
        unpack_to_afield(x_out, ith, nth);
#pragma omp barrier

        nconv = iter_done;
        diff = static_cast<float>(std::sqrt(final_r2 / bnorm2));
    }

    // 4-RHS 批处理粗格点求解（nrhs <= 4）：
    // 单次加载 FP16 Yhat 权重同时作用于多列，融合 MPI 通信与归约！
    void solve_batch(AField<float, QXS> *const *x_out, const AField<float, QXS> *const *b_in,
                     int nrhs, int max_iter, double tol2) {
#ifdef __AVX512F__
        if (nrhs < 2 || nrhs > 4 || m_ncol_pad != 48) {
            for (int r = 0; r < nrhs; ++r) {
                int nc = 0;
                float df = 0.0f;
                solve(*x_out[r], *b_in[r], max_iter, tol2, nc, df);
            }
            return;
        }
        const int ith = ThreadManager::get_thread_id();
        const int nth = ThreadManager::get_num_threads();

        // 1. 打包全部 nrhs 个右端项
        AIndex_coarse_lex<float, QXS> idx(m_L[0], m_L[1], m_L[2], m_L[3], m_ncol / 2, 2);
        const int nin = 2 * m_ncol;
        for (int r = 0; r < nrhs; ++r) {
            const float *fp = const_cast<AField<float, QXS> *>(b_in[r])->ptr(0);
            for (int s = ith; s < m_Nst; s += nth) {
                int p = m_par_of_site[s];
                int eo = m_eo_of_site[s];
                float *dr = (p == 0 ? m_b_be_re[r].ptr : m_b_bo_re[r].ptr) + static_cast<size_t>(eo) * 48;
                float *di = (p == 0 ? m_b_be_im[r].ptr : m_b_bo_im[r].ptr) + static_cast<size_t>(eo) * 48;
                for (int c = 0; c < m_ncol; ++c) {
                    dr[c] = fp[idx.idx(2 * c, nin, s, 0)];
                    di[c] = fp[idx.idx(2 * c + 1, nin, s, 0)];
                }
            }
        }
#pragma omp barrier

        // 2. 构造 Schur 右端项
        float *tmp_o_r[4], *tmp_o_i[4], *r0_r[4], *r0_i[4], *r_r[4], *r_i[4];
        float *p_r[4], *p_i[4], *v_r[4], *v_i[4], *s_r[4], *s_i[4], *t_r[4], *t_i[4];
        float *xe_r[4], *xe_i[4], *xo_r[4], *xo_i[4];
        for (int r = 0; r < nrhs; ++r) {
            apply_cinv(m_b_tmp_o_re[r].ptr, m_b_tmp_o_im[r].ptr, m_b_bo_re[r].ptr, m_b_bo_im[r].ptr, 1, ith, nth);
            apply_cinv(m_b_r_re[r].ptr, m_b_r_im[r].ptr, m_b_be_re[r].ptr, m_b_be_im[r].ptr, 0, ith, nth);
            tmp_o_r[r] = m_b_tmp_o_re[r].ptr; tmp_o_i[r] = m_b_tmp_o_im[r].ptr;
            r0_r[r] = m_b_r0_re[r].ptr; r0_i[r] = m_b_r0_im[r].ptr;
            r_r[r] = m_b_r_re[r].ptr; r_i[r] = m_b_r_im[r].ptr;
            p_r[r] = m_b_p_re[r].ptr; p_i[r] = m_b_p_im[r].ptr;
            v_r[r] = m_b_v_re[r].ptr; v_i[r] = m_b_v_im[r].ptr;
            s_r[r] = m_b_s_re[r].ptr; s_i[r] = m_b_s_im[r].ptr;
            t_r[r] = m_b_t_re[r].ptr; t_i[r] = m_b_t_im[r].ptr;
            xe_r[r] = m_b_xe_re[r].ptr; xe_i[r] = m_b_xe_im[r].ptr;
            xo_r[r] = m_b_xo_re[r].ptr; xo_i[r] = m_b_xo_im[r].ptr;
        }
#pragma omp barrier
        apply_yhat_batch(r0_r, r0_i, const_cast<const float **>(tmp_o_r),
                         const_cast<const float **>(tmp_o_i), nrhs, 0, ith, nth);

        double bnorm2[4] = {0.0, 0.0, 0.0, 0.0};
        for (int r = 0; r < nrhs; ++r) {
            double loc = 0.0;
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                float *rr = r_r[r] + static_cast<size_t>(eo) * 48;
                float *ri = r_i[r] + static_cast<size_t>(eo) * 48;
                float *r0r = r0_r[r] + static_cast<size_t>(eo) * 48;
                float *r0i = r0_i[r] + static_cast<size_t>(eo) * 48;
                float *pr = p_r[r] + static_cast<size_t>(eo) * 48;
                float *pi = p_i[r] + static_cast<size_t>(eo) * 48;
                float *xr = xe_r[r] + static_cast<size_t>(eo) * 48;
                float *xi = xe_i[r] + static_cast<size_t>(eo) * 48;
                for (int c = 0; c < m_ncol; ++c) {
                    float br = rr[c] - r0r[c];
                    float bi = ri[c] - r0i[c];
                    rr[c] = r0r[c] = pr[c] = br;
                    ri[c] = r0i[c] = pi[c] = bi;
                    xr[c] = xi[c] = 0.0f;
                    loc += static_cast<double>(br) * br + static_cast<double>(bi) * bi;
                }
            }
            bnorm2[r] = loc;
        }
        ThreadManager::reduce_sum_global(bnorm2, nrhs, ith, nth);

        double stop_r2[4];
        std::complex<double> rho[4], alpha[4], omega[4];
        bool active[4] = {false, false, false, false};
        int n_active = 0;
        for (int r = 0; r < nrhs; ++r) {
            stop_r2[r] = tol2 * bnorm2[r];
            rho[r] = std::complex<double>(bnorm2[r], 0.0);
            if (bnorm2[r] > 0.0) {
                active[r] = true;
                ++n_active;
            }
        }

        // 3. 同步批处理 BiCGStab（单次读取 Yhat + 单次融合 MPI 归约）
        for (int iter = 1; iter <= max_iter && n_active > 0; ++iter) {
            apply_D_ee_batch(v_r, v_i, const_cast<const float **>(p_r),
                             const_cast<const float **>(p_i), nrhs, ith, nth);

            double red_r0v[8] = {0};
            for (int r = 0; r < nrhs; ++r) {
                if (!active[r]) continue;
                double d0 = 0.0, d1 = 0.0;
                for (int eo = ith; eo < m_Nst_half; eo += nth) {
                    const float *r0r = r0_r[r] + static_cast<size_t>(eo) * 48;
                    const float *r0i = r0_i[r] + static_cast<size_t>(eo) * 48;
                    const float *vr = v_r[r] + static_cast<size_t>(eo) * 48;
                    const float *vi = v_i[r] + static_cast<size_t>(eo) * 48;
                    for (int c = 0; c < m_ncol; ++c) {
                        d0 += static_cast<double>(r0r[c]) * vr[c] + static_cast<double>(r0i[c]) * vi[c];
                        d1 += static_cast<double>(r0r[c]) * vi[c] - static_cast<double>(r0i[c]) * vr[c];
                    }
                }
                red_r0v[2 * r] = d0;
                red_r0v[2 * r + 1] = d1;
            }
            ThreadManager::reduce_sum_global(red_r0v, 2 * nrhs, ith, nth);

            for (int r = 0; r < nrhs; ++r) {
                if (!active[r]) continue;
                std::complex<double> r0v(red_r0v[2 * r], red_r0v[2 * r + 1]);
                if (std::norm(r0v) < 1e-60) {
                    active[r] = false;
                    --n_active;
                    continue;
                }
                alpha[r] = rho[r] / r0v;
                const float ar = static_cast<float>(alpha[r].real());
                const float ai = static_cast<float>(alpha[r].imag());
                for (int eo = ith; eo < m_Nst_half; eo += nth) {
                    const float *rr = r_r[r] + static_cast<size_t>(eo) * 48;
                    const float *ri = r_i[r] + static_cast<size_t>(eo) * 48;
                    const float *vr = v_r[r] + static_cast<size_t>(eo) * 48;
                    const float *vi = v_i[r] + static_cast<size_t>(eo) * 48;
                    float *sr = s_r[r] + static_cast<size_t>(eo) * 48;
                    float *si = s_i[r] + static_cast<size_t>(eo) * 48;
                    for (int c = 0; c < m_ncol; ++c) {
                        sr[c] = rr[c] - (ar * vr[c] - ai * vi[c]);
                        si[c] = ri[c] - (ar * vi[c] + ai * vr[c]);
                    }
                }
            }
#pragma omp barrier
            if (n_active == 0) break;

            apply_D_ee_batch(t_r, t_i, const_cast<const float **>(s_r),
                             const_cast<const float **>(s_i), nrhs, ith, nth);

            double red_ts[12] = {0};
            for (int r = 0; r < nrhs; ++r) {
                if (!active[r]) continue;
                double d0 = 0.0, d1 = 0.0, d2 = 0.0;
                for (int eo = ith; eo < m_Nst_half; eo += nth) {
                    const float *tr = t_r[r] + static_cast<size_t>(eo) * 48;
                    const float *ti = t_i[r] + static_cast<size_t>(eo) * 48;
                    const float *sr = s_r[r] + static_cast<size_t>(eo) * 48;
                    const float *si = s_i[r] + static_cast<size_t>(eo) * 48;
                    for (int c = 0; c < m_ncol; ++c) {
                        d0 += static_cast<double>(tr[c]) * sr[c] + static_cast<double>(ti[c]) * si[c];
                        d1 += static_cast<double>(tr[c]) * si[c] - static_cast<double>(ti[c]) * sr[c];
                        d2 += static_cast<double>(tr[c]) * tr[c] + static_cast<double>(ti[c]) * ti[c];
                    }
                }
                red_ts[3 * r] = d0;
                red_ts[3 * r + 1] = d1;
                red_ts[3 * r + 2] = d2;
            }
            ThreadManager::reduce_sum_global(red_ts, 3 * nrhs, ith, nth);

            double red_rr[12] = {0};
            for (int r = 0; r < nrhs; ++r) {
                if (!active[r]) continue;
                if (red_ts[3 * r + 2] < 1e-60) {
                    active[r] = false;
                    --n_active;
                    continue;
                }
                omega[r] = std::complex<double>(red_ts[3 * r] / red_ts[3 * r + 2],
                                                red_ts[3 * r + 1] / red_ts[3 * r + 2]);
                const float ar = static_cast<float>(alpha[r].real());
                const float ai = static_cast<float>(alpha[r].imag());
                const float wr = static_cast<float>(omega[r].real());
                const float wi = static_cast<float>(omega[r].imag());
                double d0 = 0.0, d1 = 0.0, d2 = 0.0;
                for (int eo = ith; eo < m_Nst_half; eo += nth) {
                    float *xr = xe_r[r] + static_cast<size_t>(eo) * 48;
                    float *xi = xe_i[r] + static_cast<size_t>(eo) * 48;
                    const float *pr = p_r[r] + static_cast<size_t>(eo) * 48;
                    const float *pi = p_i[r] + static_cast<size_t>(eo) * 48;
                    const float *sr = s_r[r] + static_cast<size_t>(eo) * 48;
                    const float *si = s_i[r] + static_cast<size_t>(eo) * 48;
                    const float *tr = t_r[r] + static_cast<size_t>(eo) * 48;
                    const float *ti = t_i[r] + static_cast<size_t>(eo) * 48;
                    const float *r0r = r0_r[r] + static_cast<size_t>(eo) * 48;
                    const float *r0i = r0_i[r] + static_cast<size_t>(eo) * 48;
                    float *rr = r_r[r] + static_cast<size_t>(eo) * 48;
                    float *ri = r_i[r] + static_cast<size_t>(eo) * 48;
                    for (int c = 0; c < m_ncol; ++c) {
                        xr[c] += (ar * pr[c] - ai * pi[c]) + (wr * sr[c] - wi * si[c]);
                        xi[c] += (ar * pi[c] + ai * pr[c]) + (wr * si[c] + wi * sr[c]);
                        float nr = sr[c] - (wr * tr[c] - wi * ti[c]);
                        float ni = si[c] - (wr * ti[c] + wi * tr[c]);
                        rr[c] = nr;
                        ri[c] = ni;
                        d0 += static_cast<double>(r0r[c]) * nr + static_cast<double>(r0i[c]) * ni;
                        d1 += static_cast<double>(r0r[c]) * ni - static_cast<double>(r0i[c]) * nr;
                        d2 += static_cast<double>(nr) * nr + static_cast<double>(ni) * ni;
                    }
                }
                red_rr[3 * r] = d0;
                red_rr[3 * r + 1] = d1;
                red_rr[3 * r + 2] = d2;
            }
            ThreadManager::reduce_sum_global(red_rr, 3 * nrhs, ith, nth);

            for (int r = 0; r < nrhs; ++r) {
                if (!active[r]) continue;
                if (red_rr[3 * r + 2] <= stop_r2[r]) {
                    active[r] = false;
                    --n_active;
                    continue;
                }
                std::complex<double> rho_new(red_rr[3 * r], red_rr[3 * r + 1]);
                if (std::norm(rho[r]) < 1e-60 || std::norm(omega[r]) < 1e-60) {
                    active[r] = false;
                    --n_active;
                    continue;
                }
                std::complex<double> beta = (rho_new / rho[r]) * (alpha[r] / omega[r]);
                rho[r] = rho_new;
                const float br = static_cast<float>(beta.real());
                const float bi = static_cast<float>(beta.imag());
                const float wr = static_cast<float>(omega[r].real());
                const float wi = static_cast<float>(omega[r].imag());
                for (int eo = ith; eo < m_Nst_half; eo += nth) {
                    const float *rr = r_r[r] + static_cast<size_t>(eo) * 48;
                    const float *ri = r_i[r] + static_cast<size_t>(eo) * 48;
                    float *pr = p_r[r] + static_cast<size_t>(eo) * 48;
                    float *pi = p_i[r] + static_cast<size_t>(eo) * 48;
                    const float *vr = v_r[r] + static_cast<size_t>(eo) * 48;
                    const float *vi = v_i[r] + static_cast<size_t>(eo) * 48;
                    for (int c = 0; c < m_ncol; ++c) {
                        float dr = pr[c] - (wr * vr[c] - wi * vi[c]);
                        float di = pi[c] - (wr * vi[c] + wi * vr[c]);
                        pr[c] = rr[c] + (br * dr - bi * di);
                        pi[c] = ri[c] + (br * di + bi * dr);
                    }
                }
            }
#pragma omp barrier
        }

        // 4. 回代奇格点：x_o = tmp_o - Yhat_oe x_e
        apply_yhat_batch(xo_r, xo_i, const_cast<const float **>(xe_r),
                         const_cast<const float **>(xe_i), nrhs, 1, ith, nth,
                         const_cast<const float **>(tmp_o_r), const_cast<const float **>(tmp_o_i));

        // 5. 解包写回 AField x_out[0..nrhs-1]
        for (int r = 0; r < nrhs; ++r) {
            float *fp = x_out[r]->ptr(0);
            for (int s = ith; s < m_Nst; s += nth) {
                int p = m_par_of_site[s];
                int eo = m_eo_of_site[s];
                const float *sr = (p == 0 ? xe_r[r] : xo_r[r]) + static_cast<size_t>(eo) * 48;
                const float *si = (p == 0 ? xe_i[r] : xo_i[r]) + static_cast<size_t>(eo) * 48;
                for (int c = 0; c < m_ncol; ++c) {
                    fp[idx.idx(2 * c, nin, s, 0)] = sr[c];
                    fp[idx.idx(2 * c + 1, nin, s, 0)] = si[c];
                }
            }
        }
#pragma omp barrier
#else
        for (int r = 0; r < nrhs; ++r) {
            int nc = 0;
            float df = 0.0f;
            solve(*x_out[r], *b_in[r], max_iter, tol2, nc, df);
        }
#endif
    }

private:
    int m_L[4] = {0, 0, 0, 0};
    int m_Nst = 0;
    int m_Nst_half = 0;
    int m_ncol = 0;
    int m_ncol_pad = 0;
    size_t m_mat_stride = 0;
    int m_rank_par = 0;
    int m_do_comm[4] = {0, 0, 0, 0};
    bool m_ready = false;

    std::vector<int> m_site_of_eo[2];
    std::vector<int> m_par_of_site;
    std::vector<int> m_eo_of_site;

    // 邻居表：[eo * Ndir + dir] -> 邻接格点在另一奇偶性的 eo 索引，跨进程时为 -1
    std::vector<int> m_nei[2];
    std::vector<int> m_halo_idx[2];
    std::vector<int> m_send_list[2][Ndir];
    std::vector<int> m_bnd_sites[2][Ndir];

    std::vector<Channel_aligned<64>> m_chsend[2];
    std::vector<Channel_aligned<64>> m_chrecv[2];
    std::vector<Channel_aligned<64>> m_chsend_b[2];
    std::vector<Channel_aligned<64>> m_chrecv_b[2];

    AlignedFloatBuf m_yhat_re[2], m_yhat_im[2];
    AlignedU16Buf m_yhat_re_h[2], m_yhat_im_h[2];
    AlignedFloatBuf m_cinv_re[2], m_cinv_im[2];

    // 临时边界规范场（仅在 build_yhat 期间使用）
    std::vector<float> m_u_halo_re[Ndim], m_u_halo_im[Ndim];

    // BiCGStab 工作向量
    AlignedFloatBuf m_be_re, m_be_im, m_bo_re, m_bo_im;
    AlignedFloatBuf m_tmp_o_re, m_tmp_o_im;
    AlignedFloatBuf m_xe_re, m_xe_im, m_xo_re, m_xo_im;
    AlignedFloatBuf m_r_re, m_r_im, m_r0_re, m_r0_im;
    AlignedFloatBuf m_p_re, m_p_im, m_v_re, m_v_im;
    AlignedFloatBuf m_s_re, m_s_im, m_t_re, m_t_im;
    AlignedFloatBuf m_b_be_re[4], m_b_be_im[4], m_b_bo_re[4], m_b_bo_im[4];
    AlignedFloatBuf m_b_tmp_o_re[4], m_b_tmp_o_im[4];
    AlignedFloatBuf m_b_xe_re[4], m_b_xe_im[4], m_b_xo_re[4], m_b_xo_im[4];
    AlignedFloatBuf m_b_r_re[4], m_b_r_im[4], m_b_r0_re[4], m_b_r0_im[4];
    AlignedFloatBuf m_b_p_re[4], m_b_p_im[4], m_b_v_re[4], m_b_v_im[4];
    AlignedFloatBuf m_b_s_re[4], m_b_s_im[4], m_b_t_re[4], m_b_t_im[4];

    inline int site_lex(int x, int y, int z, int t) const {
        return x + m_L[0] * (y + m_L[1] * (z + m_L[2] * t));
    }

    inline int face_index_lex(const int coord[4], int mu) const {
        int idx = 0;
        int stride = 1;
        for (int d = 0; d < 4; ++d) {
            if (d == mu)
                continue;
            idx += coord[d] * stride;
            stride *= m_L[d];
        }
        return idx;
    }

    // 计算 Out = A * B 并以列主序 SoA 写入 out_re/out_im
    void multiply_store_colmajor(float *out_re, float *out_im, const float *A_re,
                                 const float *A_im, const float *B_re, const float *B_im) const {
        const int N = m_ncol;
        for (int c = 0; c < N; ++c) {
            float *or_col = out_re + static_cast<size_t>(c) * m_ncol_pad;
            float *oi_col = out_im + static_cast<size_t>(c) * m_ncol_pad;
            for (int r = 0; r < N; ++r) {
                double sr = 0.0, si = 0.0;
                const float *ar = A_re + static_cast<size_t>(r) * N;
                const float *ai = A_im + static_cast<size_t>(r) * N;
                for (int k = 0; k < N; ++k) {
                    const double a_r = ar[k], a_i = ai[k];
                    const double b_r = B_re[static_cast<size_t>(k) * N + c];
                    const double b_i = B_im[static_cast<size_t>(k) * N + c];
                    sr += a_r * b_r - a_i * b_i;
                    si += a_r * b_i + a_i * b_r;
                }
                or_col[r] = static_cast<float>(sr);
                oi_col[r] = static_cast<float>(si);
            }
            for (int r = N; r < m_ncol_pad; ++r) {
                or_col[r] = 0.0f;
                oi_col[r] = 0.0f;
            }
        }
    }

    // 应用 C_p^{-1}：y_p = C_p^{-1} x_p
    void apply_cinv(float *y_re, float *y_im, const float *x_re, const float *x_im, int p, int ith,
                    int nth) const {
        for (int eo = ith; eo < m_Nst_half; eo += nth) {
            float *yr = y_re + static_cast<size_t>(eo) * m_ncol_pad;
            float *yi = y_im + static_cast<size_t>(eo) * m_ncol_pad;
            std::memset(yr, 0, static_cast<size_t>(m_ncol_pad) * sizeof(float));
            std::memset(yi, 0, static_cast<size_t>(m_ncol_pad) * sizeof(float));
            matvec_accum_48_or_gen(
                yr, yi, m_cinv_re[p].ptr + static_cast<size_t>(eo) * m_mat_stride,
                m_cinv_im[p].ptr + static_cast<size_t>(eo) * m_mat_stride,
                x_re + static_cast<size_t>(eo) * m_ncol_pad,
                x_im + static_cast<size_t>(eo) * m_ncol_pad, m_ncol, m_ncol_pad);
        }
    }

    // 应用 Yhat_{p, q}：y_p = sum_{dir=0..7} Yhat(p, dir) x_q(nei)
    // 通信与内部计算重叠：先发起 MPI 非阻塞收发，再算内部邻居，等待后再补边界邻居。
    void apply_yhat(float *y_re, float *y_im, const float *x_re, const float *x_im, int dst_p,
                    int ith, int nth, const float *sub_re = nullptr, const float *sub_im = nullptr) {
        const int src_q = 1 - dst_p;

        // 1-2. master 直接打包极小边界（~94 KB）并发起非阻塞收发，省去打包后屏障，
        //      其余 31 线程立即进入内部方向计算与通信完全重叠！
#pragma omp master
        {
            for (int dir = 0; dir < Ndir; ++dir) {
                int mu = dir / 2;
                if (!m_do_comm[mu])
                    continue;
                if (!m_bnd_sites[dst_p][dir].empty())
                    m_chrecv[dst_p][dir].start();
                const auto &slist = m_send_list[src_q][dir];
                const int nsend = static_cast<int>(slist.size());
                if (nsend > 0) {
                    float *sbuf = reinterpret_cast<float *>(m_chsend[src_q][dir].ptr());
                    for (int k = 0; k < nsend; ++k) {
                        int seo = slist[k];
                        const float *xr = x_re + static_cast<size_t>(seo) * m_ncol_pad;
                        const float *xi = x_im + static_cast<size_t>(seo) * m_ncol_pad;
                        float *dst = sbuf + static_cast<size_t>(k) * (2 * m_ncol_pad);
                        std::memcpy(dst, xr, static_cast<size_t>(m_ncol_pad) * sizeof(float));
                        std::memcpy(dst + m_ncol_pad, xi, static_cast<size_t>(m_ncol_pad) * sizeof(float));
                    }
                    m_chsend[src_q][dir].start();
                }
            }
        }

        // 3. 计算全部内部方向（6 ZMM 累加器全程驻留寄存器 + FP16 Yhat）
        const int *nei_tbl = m_nei[dst_p].data();
        const float *yh_re_base = m_yhat_re[dst_p].ptr;
        const float *yh_im_base = m_yhat_im[dst_p].ptr;
#ifdef __AVX512F__
        const uint16_t *yh_re_h = m_yhat_re_h[dst_p].ptr;
        const uint16_t *yh_im_h = m_yhat_im_h[dst_p].ptr;
        if (m_ncol_pad == 48) {
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                __m512 ar0 = _mm512_setzero_ps(), ar1 = _mm512_setzero_ps(), ar2 = _mm512_setzero_ps();
                __m512 ai0 = _mm512_setzero_ps(), ai1 = _mm512_setzero_ps(), ai2 = _mm512_setzero_ps();
                const int *neis = nei_tbl + eo * Ndir;
                for (int dir = 0; dir < Ndir; ++dir) {
                    int n_eo = neis[dir];
                    if (n_eo < 0)
                        continue;
                    const size_t moff = (static_cast<size_t>(eo) * Ndir + dir) * m_mat_stride;
                    matvec_accum_48_fp16_reg(ar0, ar1, ar2, ai0, ai1, ai2,
                                             yh_re_h + moff, yh_im_h + moff,
                                             x_re + static_cast<size_t>(n_eo) * 48,
                                             x_im + static_cast<size_t>(n_eo) * 48, m_ncol);
                }
                float *yr = y_re + static_cast<size_t>(eo) * 48;
                float *yi = y_im + static_cast<size_t>(eo) * 48;
                _mm512_store_ps(yr, ar0);
                _mm512_store_ps(yr + 16, ar1);
                _mm512_store_ps(yr + 32, ar2);
                _mm512_store_ps(yi, ai0);
                _mm512_store_ps(yi + 16, ai1);
                _mm512_store_ps(yi + 32, ai2);
            }
        } else
#endif
        {
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                float *yr = y_re + static_cast<size_t>(eo) * m_ncol_pad;
                float *yi = y_im + static_cast<size_t>(eo) * m_ncol_pad;
                std::memset(yr, 0, static_cast<size_t>(m_ncol_pad) * sizeof(float));
                std::memset(yi, 0, static_cast<size_t>(m_ncol_pad) * sizeof(float));
                const int *neis = nei_tbl + eo * Ndir;
                for (int dir = 0; dir < Ndir; ++dir) {
                    int n_eo = neis[dir];
                    if (n_eo < 0)
                        continue;
                    const size_t moff = (static_cast<size_t>(eo) * Ndir + dir) * m_mat_stride;
                    matvec_accum_48_or_gen(yr, yi, yh_re_base + moff, yh_im_base + moff,
                                           x_re + static_cast<size_t>(n_eo) * m_ncol_pad,
                                           x_im + static_cast<size_t>(n_eo) * m_ncol_pad, m_ncol,
                                           m_ncol_pad);
                }
            }
        }

        // 4. 等待通信完成
#pragma omp barrier
#pragma omp master
        {
            for (int dir = 0; dir < Ndir; ++dir) {
                int mu = dir / 2;
                if (!m_do_comm[mu])
                    continue;
                if (!m_bnd_sites[dst_p][dir].empty())
                    m_chrecv[dst_p][dir].wait();
                if (!m_send_list[src_q][dir].empty())
                    m_chsend[src_q][dir].wait();
            }
        }
#pragma omp barrier

        // 5. 累加边界方向贡献并融合 y = sub - y（如指定）
        const int *halo_tbl = m_halo_idx[dst_p].data();
#ifdef __AVX512F__
        if (m_ncol_pad == 48) {
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                const int *hidx = halo_tbl + eo * Ndir;
                float *yr = y_re + static_cast<size_t>(eo) * 48;
                float *yi = y_im + static_cast<size_t>(eo) * 48;
                __m512 ar0 = _mm512_load_ps(yr), ar1 = _mm512_load_ps(yr + 16), ar2 = _mm512_load_ps(yr + 32);
                __m512 ai0 = _mm512_load_ps(yi), ai1 = _mm512_load_ps(yi + 16), ai2 = _mm512_load_ps(yi + 32);
                for (int dir = 0; dir < Ndir; ++dir) {
                    int hi = hidx[dir];
                    if (hi < 0)
                        continue;
                    const float *rbuf = reinterpret_cast<const float *>(m_chrecv[dst_p][dir].ptr()) +
                                        static_cast<size_t>(hi) * 96;
                    const size_t moff = (static_cast<size_t>(eo) * Ndir + dir) * m_mat_stride;
                    matvec_accum_48_fp16_reg(ar0, ar1, ar2, ai0, ai1, ai2,
                                             yh_re_h + moff, yh_im_h + moff, rbuf, rbuf + 48, m_ncol);
                }
                if (sub_re) {
                    const float *sr = sub_re + static_cast<size_t>(eo) * 48;
                    const float *si = sub_im + static_cast<size_t>(eo) * 48;
                    ar0 = _mm512_sub_ps(_mm512_load_ps(sr), ar0);
                    ar1 = _mm512_sub_ps(_mm512_load_ps(sr + 16), ar1);
                    ar2 = _mm512_sub_ps(_mm512_load_ps(sr + 32), ar2);
                    ai0 = _mm512_sub_ps(_mm512_load_ps(si), ai0);
                    ai1 = _mm512_sub_ps(_mm512_load_ps(si + 16), ai1);
                    ai2 = _mm512_sub_ps(_mm512_load_ps(si + 32), ai2);
                }
                _mm512_store_ps(yr, ar0);
                _mm512_store_ps(yr + 16, ar1);
                _mm512_store_ps(yr + 32, ar2);
                _mm512_store_ps(yi, ai0);
                _mm512_store_ps(yi + 16, ai1);
                _mm512_store_ps(yi + 32, ai2);
            }
        } else
#endif
        {
            for (int eo = ith; eo < m_Nst_half; eo += nth) {
                const int *hidx = halo_tbl + eo * Ndir;
                float *yr = y_re + static_cast<size_t>(eo) * m_ncol_pad;
                float *yi = y_im + static_cast<size_t>(eo) * m_ncol_pad;
                for (int dir = 0; dir < Ndir; ++dir) {
                    int hi = hidx[dir];
                    if (hi < 0)
                        continue;
                    const float *rbuf = reinterpret_cast<const float *>(m_chrecv[dst_p][dir].ptr()) +
                                        static_cast<size_t>(hi) * (2 * m_ncol_pad);
                    const size_t moff = (static_cast<size_t>(eo) * Ndir + dir) * m_mat_stride;
                    matvec_accum_48_or_gen(yr, yi, yh_re_base + moff, yh_im_base + moff, rbuf,
                                           rbuf + m_ncol_pad, m_ncol, m_ncol_pad);
                }
                if (sub_re) {
                    const float *sr = sub_re + static_cast<size_t>(eo) * m_ncol_pad;
                    const float *si = sub_im + static_cast<size_t>(eo) * m_ncol_pad;
                    for (int c = 0; c < m_ncol; ++c) {
                        yr[c] = sr[c] - yr[c];
                        yi[c] = si[c] - yi[c];
                    }
                }
            }
        }
#pragma omp barrier
    }

    // 应用偶-偶 Schur 补算符：y_e = (I - Yhat_eo Yhat_oe) x_e
    void apply_D_ee(float *y_re, float *y_im, const float *x_re, const float *x_im, int ith,
                    int nth) {
        apply_yhat(m_xo_re.ptr, m_xo_im.ptr, x_re, x_im, 1, ith, nth);
        apply_yhat(y_re, y_im, m_xo_re.ptr, m_xo_im.ptr, 0, ith, nth, x_re, x_im);
    }

#ifdef __AVX512F__
    void apply_yhat_batch(float *y_re[4], float *y_im[4], const float *x_re[4], const float *x_im[4],
                          int nrhs, int dst_p, int ith, int nth,
                          const float *sub_re[4] = nullptr, const float *sub_im[4] = nullptr) {
        const int src_q = 1 - dst_p;

#pragma omp master
        {
            for (int dir = 0; dir < Ndir; ++dir) {
                int mu = dir / 2;
                if (!m_do_comm[mu]) continue;
                if (!m_bnd_sites[dst_p][dir].empty())
                    m_chrecv_b[dst_p][dir].start();
                const auto &slist = m_send_list[src_q][dir];
                const int nsend = static_cast<int>(slist.size());
                if (nsend > 0) {
                    float *sbuf = reinterpret_cast<float *>(m_chsend_b[src_q][dir].ptr());
                    for (int k = 0; k < nsend; ++k) {
                        int seo = slist[k];
                        for (int r = 0; r < nrhs; ++r) {
                            float *dst = sbuf + (static_cast<size_t>(k) * 4 + r) * 96;
                            std::memcpy(dst, x_re[r] + static_cast<size_t>(seo) * 48, 48 * sizeof(float));
                            std::memcpy(dst + 48, x_im[r] + static_cast<size_t>(seo) * 48, 48 * sizeof(float));
                        }
                    }
                    m_chsend_b[src_q][dir].start();
                }
            }
        }

        const int *nei_tbl = m_nei[dst_p].data();
        const uint16_t *yh_re_h = m_yhat_re_h[dst_p].ptr;
        const uint16_t *yh_im_h = m_yhat_im_h[dst_p].ptr;

        for (int eo = ith; eo < m_Nst_half; eo += nth) {
            float *yr[4], *yi[4];
            for (int r = 0; r < nrhs; ++r) {
                yr[r] = y_re[r] + static_cast<size_t>(eo) * 48;
                yi[r] = y_im[r] + static_cast<size_t>(eo) * 48;
                std::memset(yr[r], 0, 48 * sizeof(float));
                std::memset(yi[r], 0, 48 * sizeof(float));
            }
            const int *neis = nei_tbl + eo * Ndir;
            for (int dir = 0; dir < Ndir; ++dir) {
                int n_eo = neis[dir];
                if (n_eo < 0) continue;
                const float *xr[4], *xi[4];
                for (int r = 0; r < nrhs; ++r) {
                    xr[r] = x_re[r] + static_cast<size_t>(n_eo) * 48;
                    xi[r] = x_im[r] + static_cast<size_t>(n_eo) * 48;
                }
                const size_t moff = (static_cast<size_t>(eo) * Ndir + dir) * m_mat_stride;
                matvec_accum_48_fp16_batch(yr, yi, yh_re_h + moff, yh_im_h + moff, xr, xi, nrhs, m_ncol);
            }
        }

#pragma omp barrier
#pragma omp master
        {
            for (int dir = 0; dir < Ndir; ++dir) {
                int mu = dir / 2;
                if (!m_do_comm[mu]) continue;
                if (!m_bnd_sites[dst_p][dir].empty())
                    m_chrecv_b[dst_p][dir].wait();
                if (!m_send_list[src_q][dir].empty())
                    m_chsend_b[src_q][dir].wait();
            }
        }
#pragma omp barrier

        const int *halo_tbl = m_halo_idx[dst_p].data();
        for (int eo = ith; eo < m_Nst_half; eo += nth) {
            const int *hidx = halo_tbl + eo * Ndir;
            float *yr[4], *yi[4];
            for (int r = 0; r < nrhs; ++r) {
                yr[r] = y_re[r] + static_cast<size_t>(eo) * 48;
                yi[r] = y_im[r] + static_cast<size_t>(eo) * 48;
            }
            for (int dir = 0; dir < Ndir; ++dir) {
                int hi = hidx[dir];
                if (hi < 0) continue;
                const float *rbuf = reinterpret_cast<const float *>(m_chrecv_b[dst_p][dir].ptr()) +
                                    static_cast<size_t>(hi) * 4 * 96;
                const float *xr[4], *xi[4];
                for (int r = 0; r < nrhs; ++r) {
                    xr[r] = rbuf + r * 96;
                    xi[r] = rbuf + r * 96 + 48;
                }
                const size_t moff = (static_cast<size_t>(eo) * Ndir + dir) * m_mat_stride;
                matvec_accum_48_fp16_batch(yr, yi, yh_re_h + moff, yh_im_h + moff, xr, xi, nrhs, m_ncol);
            }
            if (sub_re) {
                for (int r = 0; r < nrhs; ++r) {
                    const float *sr = sub_re[r] + static_cast<size_t>(eo) * 48;
                    const float *si = sub_im[r] + static_cast<size_t>(eo) * 48;
                    for (int c = 0; c < m_ncol; ++c) {
                        yr[r][c] = sr[c] - yr[r][c];
                        yi[r][c] = si[c] - yi[r][c];
                    }
                }
            }
        }
#pragma omp barrier
    }

    void apply_D_ee_batch(float *y_re[4], float *y_im[4], const float *x_re[4], const float *x_im[4],
                          int nrhs, int ith, int nth) {
        float *xo_r[4], *xo_i[4];
        for (int r = 0; r < nrhs; ++r) {
            xo_r[r] = m_b_xo_re[r].ptr;
            xo_i[r] = m_b_xo_im[r].ptr;
        }
        apply_yhat_batch(xo_r, xo_i, x_re, x_im, nrhs, 1, ith, nth);
        apply_yhat_batch(y_re, y_im, const_cast<const float **>(xo_r),
                         const_cast<const float **>(xo_i), nrhs, 0, ith, nth, x_re, x_im);
    }
#endif

    // 从 AField<float, QXS> 打包至 m_be / m_bo
    void pack_from_afield(const AField<float, QXS> &f, int ith, int nth) {
        AIndex_coarse_lex<float, QXS> idx(m_L[0], m_L[1], m_L[2], m_L[3], m_ncol / 2, 2);
        const float *fp = const_cast<AField<float, QXS> &>(f).ptr(0);
        const int nin = 2 * m_ncol;
        for (int s = ith; s < m_Nst; s += nth) {
            int p = m_par_of_site[s];
            int eo = m_eo_of_site[s];
            float *dr = (p == 0 ? m_be_re.ptr : m_bo_re.ptr) + static_cast<size_t>(eo) * m_ncol_pad;
            float *di = (p == 0 ? m_be_im.ptr : m_bo_im.ptr) + static_cast<size_t>(eo) * m_ncol_pad;
            for (int c = 0; c < m_ncol; ++c) {
                dr[c] = fp[idx.idx(2 * c, nin, s, 0)];
                di[c] = fp[idx.idx(2 * c + 1, nin, s, 0)];
            }
            for (int c = m_ncol; c < m_ncol_pad; ++c) {
                dr[c] = 0.0f;
                di[c] = 0.0f;
            }
        }
    }

    // 将 m_xe / m_xo 解包写回 AField<float, QXS>
    void unpack_to_afield(AField<float, QXS> &f, int ith, int nth) {
        AIndex_coarse_lex<float, QXS> idx(m_L[0], m_L[1], m_L[2], m_L[3], m_ncol / 2, 2);
        float *fp = f.ptr(0);
        const int nin = 2 * m_ncol;
        for (int s = ith; s < m_Nst; s += nth) {
            int p = m_par_of_site[s];
            int eo = m_eo_of_site[s];
            const float *sr =
                (p == 0 ? m_xe_re.ptr : m_xo_re.ptr) + static_cast<size_t>(eo) * m_ncol_pad;
            const float *si =
                (p == 0 ? m_xe_im.ptr : m_xo_im.ptr) + static_cast<size_t>(eo) * m_ncol_pad;
            for (int c = 0; c < m_ncol; ++c) {
                fp[idx.idx(2 * c, nin, s, 0)] = sr[c];
                fp[idx.idx(2 * c + 1, nin, s, 0)] = si[c];
            }
        }
    }
};

} // namespace CoarseEO

#endif // COARSE_EO_AVX512_HPP
