/*!
    @file    afopr_Clover_dd.h
    @brief  域分解 Clover 费米子算符类的声明。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef QXS_AFOPR_CLOVER_DD_INCLUDED
#define QXS_AFOPR_CLOVER_DD_INCLUDED

#include <cstdio>
#include <cstdlib>

#include <string>
using std::string;

#include <vector>
using std::vector;

#include "operator/afopr_dd.h"
#include "kernels/sap_eo_simd512.hpp"
#include "kernels/bridgeQXS_Wilson.h"

#include "runtime/commonParameters.h"
#include "runtime/parameters.h"
#include "io/bridgeIO.h"
using Bridge::vout;

#include "runtime/communicator.h"
#include "runtime/communicator_mpi.h"

#include "operator/fopr_CloverTerm.h"

#include "field/afield.h"
#include "field/aindex_lex.h"

class Field;

/*!
    QXS 分支中域分解 Clover 费米子算符的实现（词典序索引）。
                                        [25 Dec 2022 H.Matsufuru]
*/
template <typename AFIELD> class AFopr_Clover_dd : public AFopr_dd<AFIELD> {
public:
    typedef typename AFIELD::real_t real_t;
    static const std::string class_name;

protected:
    int m_Nc, m_Nd, m_Nvc, m_Ndf, m_Ndim;
    int m_Nx, m_Ny, m_Nz, m_Nt, m_Nst;
    int m_Nxv, m_Nyv, m_Nstv;

    real_t m_CKs;                //!< 跃迁参数
    real_t m_csw;                //!< Clover 系数
    std::vector<int> m_boundary; //!< 边界条件指针
    std::string m_repr;          //!< gamma 矩阵表示

    Bridge::VerboseLevel m_vl; //!< 输出详细级别

    std::vector<int> m_block_size; //!< 块大小

    int m_Ieo; //!< 以块为单位的原点的奇偶标记

    Field *m_conf;   //!< 原始规范场配置
    AFIELD m_U;      //!< 带边界条件的规范场配置副本
    AFIELD m_Ublock; //!< 带块条件的规范场配置副本

    std::string m_mode; //!< mult 模式

    Fopr_CloverTerm *m_fopr_csw; //!< clover 项（核心库）

    AFIELD m_v2;

    AFIELD m_T;
    AFIELD m_Tinv; //!< clover 项

    Field_F m_w1, m_w2;

    int m_Nsize[4];       //!< 格点尺寸（x 方向上为 Nxv）
    int m_block_sizev[4]; //!< 以 SIMD 向量为单位的块大小

    int do_comm[4];  // 通信开关（4=Ndim）：(0: n, 1: y)。
    int do_comm_any; // 通信开关（若需要通信）：(0: n, 1: y)。

    std::vector<int> m_bdsize;
    using allocator_t = typename AFIELD::template aligned_allocator<char>;
    using Channel = Channel_impl<allocator_t>;
    std::vector<Channel> chsend_up, chrecv_up, chsend_dn, chrecv_dn;
    ChannelSet chset_send, chset_recv;

public:
    //! 构造函数。
    AFopr_Clover_dd(const Parameters &params) : AFopr_dd<AFIELD>() { init(params); }

    //! 析构函数。
    ~AFopr_Clover_dd() { tidyup(); }

    //! 通过 Parameter 对象设置参数。
    void set_parameters(const Parameters &params);

    //! 直接以数值设置参数。
    void set_parameters(real_t CKs, real_t csw, std::vector<int> bc, std::vector<int> block_size);

    //! 通过 Parameter 对象获取参数
    void get_parameters(Parameters &params) const;

    //! 设置规范场配置（通用接口）。
    void set_config(Field *u);

    //! QXS 版本需要转换旋量场。
    bool needs_convert() { return true; }

    //! 旋量场的转换。
    void convert(AFIELD &v, const Field &w);

    //! 旋量场的逆向转换。
    void reverse(Field &v, const AFIELD &w);

    //! 返回规范场配置的指针。
    inline Field *get_conf(void) { return m_conf; }

    //! 设置 mult 模式。
    // void set_mode(std::string mode){ m_mode = mode; }
    void set_mode(std::string mode);

    //! 返回 mult 模式。
    std::string get_mode() const;

    void mult(AFIELD &, const AFIELD &);
    void mult_dag(AFIELD &, const AFIELD &);
    void mult_gm5(AFIELD &, const AFIELD &);

    void project_chiral(AFIELD &, const AFIELD &, int ch);

    void mult_up(int mu, AFIELD &, const AFIELD &);
    void mult_dn(int mu, AFIELD &, const AFIELD &);

    void mult_sap(AFIELD &, const AFIELD &, const int ieo);
    void mult_eo_blocks(AFIELD &v, const AFIELD &w, const int eo_out) override;
    bool solve_sap_minres(AFIELD &x, const AFIELD &b, AFIELD &r, AFIELD &p, const int ieo,
                          const int niter);
    bool solve_sap_rb(AFIELD &x, const AFIELD &b, AFIELD &r, AFIELD &dx,
                      const int niter, const int minres_niter) override {
        return solve_sap_rb_impl(x, b, r, dx, niter, minres_niter);
    }

    bool solve_sap_rb_batch(AFIELD *const *xs, const AFIELD *const *bs, AFIELD *rs, AFIELD *dxs,
                            int nrhs, const int niter, const int minres_niter) override {
        return solve_sap_rb_batch_impl(xs, bs, rs, dxs, nrhs, niter, minres_niter);
    }
    void mult_dd(AFIELD &, const AFIELD &);
    void mult_dup(AFIELD &, const AFIELD &, const int mu);
    void mult_ddn(AFIELD &, const AFIELD &, const int mu);

    // 待废弃
    void mult_block_hop(AFIELD &v, const AFIELD &w, const int mu) { mult_dup(v, w, mu); }

    //! 返回内部自由度大小参数。
    int field_nin() { return 2 * m_Nc * m_Nd; }

    //! 返回局域体积大小参数。
    int field_nvol() { return m_Nst; }

    //! 返回外部自由度大小参数。
    int field_nex() { return 1; }

    //! 返回浮点运算次数。
    double flop_count() { return flop_count(m_mode); }

    //! 返回 mult_sap 的浮点运算次数。
    double flop_count_sap();

    //! 返回指定模式下的浮点运算次数。
    double flop_count(const std::string mode);

private:
    //! 初始化设置。
    void init(const Parameters &params);

    //! 收尾清理。
    void tidyup();

    //! 建立通信用通道。
    void setup_channels();

    //! 设置规范场配置（在 OpenMP 并行区内）。
    void set_config_omp(Field *u);

    //! 设置规范场配置（具体实现）。
    void set_config_impl(Field *u);

    //! 对链接变量施加块条件。
    void set_block_config(AFIELD &);

    //! set_csw 现在假定为 Dirac 表示。
    void set_csw();

    //! 旋转到手征表示的 set_csw。
    void set_csw_chrot();

    //! set_csw 现在假定为 Dirac 表示。
    void mult_csw(real_t *, real_t *);

    void DdagD(AFIELD &, const AFIELD &);
    void Ddag(AFIELD &, const AFIELD &);
    void H(AFIELD &, const AFIELD &);
    void D(AFIELD &, const AFIELD &);

    void mult_gm4(AFIELD &, const AFIELD &);

    //! 标准的 D mult。
    void mult_D(AFIELD &, const AFIELD &);

    //! 使用 mult_xp 等的 D mult。
    void mult_D_alt(AFIELD &, const AFIELD &);

    void mult_xp(real_t *, real_t *, int);
    void mult_xm(real_t *, real_t *, int);
    void mult_yp(real_t *, real_t *, int);
    void mult_ym(real_t *, real_t *, int);
    void mult_zp(real_t *, real_t *, int);
    void mult_zm(real_t *, real_t *, int);
    void mult_tp(real_t *, real_t *, int);
    void mult_tm(real_t *, real_t *, int);

    void mult_gm5(real_t *, real_t *);

    void clear(real_t *);

    void scal_local(real_t *, real_t);
    void aypx(real_t, real_t *, real_t *);
#if defined(CLOVER_SAP_SIMD512)
    unique_ptr<SapEOSimd512::BlockPack> m_sap_pack;
    void build_sap_eo_simd512(AField<float, QXS> &ub, AField<float, QXS> &t, AField<float, QXS> &tinv) {
        if (m_block_size[0] != 4 || m_block_size[1] != 4 || m_block_size[2] != 4 || m_block_size[3] != 4)
            return;
#pragma omp master
        {
            if (!m_sap_pack)
                m_sap_pack.reset(new SapEOSimd512::BlockPack());
        }
#pragma omp barrier
        m_sap_pack->build(ub.ptr(0), t.ptr(0), tinv.ptr(0), m_Nsize, &m_block_size[0], VLENXS, VLENYS);
    }
    template <typename OTHER_FIELD>
    void build_sap_eo_simd512(OTHER_FIELD &, OTHER_FIELD &, OTHER_FIELD &) {}
    bool run_sap_eo_simd512(AField<float, QXS> &x, const AField<float, QXS> &b, int jeo, int niter) {
        if (!m_sap_pack || !m_sap_pack->valid || jeo < 0)
            return false;
        SapEOSimd512::solve_eo_blocks(x.ptr(0), const_cast<AField<float, QXS> &>(b).ptr(0),
                                     *m_sap_pack, m_CKs, niter, jeo);
        return true;
    }
    template <typename OTHER_FIELD>
    bool run_sap_eo_simd512(OTHER_FIELD &, const OTHER_FIELD &, int, int) { return false; }
    void add_hop_eo_blocks_float(AField<float, QXS> &r, const AField<float, QXS> &dx,
                                 int target_eo) {
        float *rp = r.ptr(0);
        float *dxp = const_cast<AField<float, QXS> &>(dx).ptr(0);
        float *up = m_U.ptr(0);
        const int ith = ThreadManager::get_thread_id();
        const int target_jeo = (target_eo + m_Ieo) % 2;

        if (do_comm_any > 0) {
            if (ith == 0)
                chset_recv.start();
            float *buf1_xp = reinterpret_cast<float *>(chsend_dn[0].ptr());
            float *buf1_xm = reinterpret_cast<float *>(chsend_up[0].ptr());
            float *buf1_yp = reinterpret_cast<float *>(chsend_dn[1].ptr());
            float *buf1_ym = reinterpret_cast<float *>(chsend_up[1].ptr());
            float *buf1_zp = reinterpret_cast<float *>(chsend_dn[2].ptr());
            float *buf1_zm = reinterpret_cast<float *>(chsend_up[2].ptr());
            float *buf1_tp = reinterpret_cast<float *>(chsend_dn[3].ptr());
            float *buf1_tm = reinterpret_cast<float *>(chsend_up[3].ptr());
            BridgeQXS::mult_wilson_1_dirac(buf1_xp, buf1_xm, buf1_yp, buf1_ym, buf1_zp, buf1_zm,
                                           buf1_tp, buf1_tm, up, dxp, &m_boundary[0], m_Nsize,
                                           do_comm);
#pragma omp barrier
            if (ith == 0)
                chset_send.start();
        }

        SapEOSimd512::add_hop_eo_blocks_local(rp, up, dxp, *m_sap_pack, m_CKs, do_comm, target_jeo);

        if (do_comm_any > 0) {
            if (ith == 0)
                chset_recv.wait();
#pragma omp barrier
            float *buf2_xp = reinterpret_cast<float *>(chrecv_up[0].ptr());
            float *buf2_xm = reinterpret_cast<float *>(chrecv_dn[0].ptr());
            float *buf2_yp = reinterpret_cast<float *>(chrecv_up[1].ptr());
            float *buf2_ym = reinterpret_cast<float *>(chrecv_dn[1].ptr());
            float *buf2_zp = reinterpret_cast<float *>(chrecv_up[2].ptr());
            float *buf2_zm = reinterpret_cast<float *>(chrecv_dn[2].ptr());
            float *buf2_tp = reinterpret_cast<float *>(chrecv_up[3].ptr());
            float *buf2_tm = reinterpret_cast<float *>(chrecv_dn[3].ptr());
            BridgeQXS::mult_wilson_2_dirac(rp, up, dxp, buf2_xp, buf2_xm, buf2_yp, buf2_ym,
                                           buf2_zp, buf2_zm, buf2_tp, buf2_tm, -m_CKs,
                                           &m_boundary[0], m_Nsize, do_comm);
            if (ith == 0)
                chset_send.wait();
        }
#pragma omp barrier
    }

    bool solve_sap_rb_impl(AField<float, QXS> &x, const AField<float, QXS> &b,
                           AField<float, QXS> &r, AField<float, QXS> &dx, const int niter,
                           const int minres_niter) {
        if (!m_sap_pack || !m_sap_pack->valid)
            return false;
        {
            const int ith = ThreadManager::get_thread_id();
            const int nth = ThreadManager::get_num_threads();
            const int ntot = x.ntot();
            const int is = (ntot * ith) / nth;
            const int ns = (ntot * (ith + 1)) / nth;
            float *xp = x.ptr(0);
            float *rp = r.ptr(0);
            const float *bp = const_cast<AField<float, QXS> &>(b).ptr(0);
            for (int i = is; i < ns; ++i) {
                xp[i] = 0.0f;
                rp[i] = -bp[i];
            }
        }
#pragma omp barrier
        const int jeo0 = (0 + m_Ieo) % 2;
        const int jeo1 = (1 + m_Ieo) % 2;
        for (int it = 0; it < niter; ++it) {
            SapEOSimd512::solve_eo_blocks_rb(x.ptr(0), r.ptr(0), dx.ptr(0), *m_sap_pack, m_CKs,
                                            minres_niter, jeo0, true);
            add_hop_eo_blocks_float(r, dx, 1);
            const bool need_next = (it + 1 < niter);
            SapEOSimd512::solve_eo_blocks_rb(x.ptr(0), r.ptr(0), dx.ptr(0), *m_sap_pack, m_CKs,
                                            minres_niter, jeo1, need_next);
            if (need_next) {
                add_hop_eo_blocks_float(r, dx, 0);
            }
        }
        return true;
    }
    bool solve_sap_rb_batch_impl(AField<float, QXS> *const *xs,
                                 const AField<float, QXS> *const *bs, AField<float, QXS> *rs,
                                 AField<float, QXS> *dxs, int nrhs, const int niter,
                                 const int minres_niter) {
        if (!m_sap_pack || !m_sap_pack->valid || nrhs < 1 || nrhs > 4)
            return false;
        {
            const int ith = ThreadManager::get_thread_id();
            const int nth = ThreadManager::get_num_threads();
            const int ntot = xs[0]->ntot();
            const int is = (ntot * ith) / nth;
            const int ns = (ntot * (ith + 1)) / nth;
            for (int r = 0; r < nrhs; ++r) {
                float *xp = xs[r]->ptr(0);
                float *rp = rs[r].ptr(0);
                const float *bp = const_cast<AField<float, QXS> *>(bs[r])->ptr(0);
                for (int i = is; i < ns; ++i) {
                    xp[i] = 0.0f;
                    rp[i] = -bp[i];
                }
            }
        }
#pragma omp barrier
        float *x_ptrs[4], *r_ptrs[4], *dx_ptrs[4];
        for (int r = 0; r < nrhs; ++r) {
            x_ptrs[r] = xs[r]->ptr(0);
            r_ptrs[r] = rs[r].ptr(0);
            dx_ptrs[r] = dxs[r].ptr(0);
        }
        const int jeo0 = (0 + m_Ieo) % 2;
        const int jeo1 = (1 + m_Ieo) % 2;
        for (int it = 0; it < niter; ++it) {
            SapEOSimd512::solve_eo_blocks_rb_batch(x_ptrs, r_ptrs, dx_ptrs, nrhs, *m_sap_pack,
                                                  m_CKs, minres_niter, jeo0, true);
            for (int r = 0; r < nrhs; ++r)
                add_hop_eo_blocks_float(rs[r], dxs[r], 1);
            const bool need_next = (it + 1 < niter);
            SapEOSimd512::solve_eo_blocks_rb_batch(x_ptrs, r_ptrs, dx_ptrs, nrhs, *m_sap_pack,
                                                  m_CKs, minres_niter, jeo1, need_next);
            if (need_next) {
                for (int r = 0; r < nrhs; ++r)
                    add_hop_eo_blocks_float(rs[r], dxs[r], 0);
            }
        }
        return true;
    }
    template <typename OTHER_FIELD>
    bool solve_sap_rb_batch_impl(OTHER_FIELD *const *, const OTHER_FIELD *const *, OTHER_FIELD *,
                                 OTHER_FIELD *, int, const int, const int) { return false; }
    template <typename OTHER_FIELD>
    bool solve_sap_rb_impl(OTHER_FIELD &, const OTHER_FIELD &, OTHER_FIELD &, OTHER_FIELD &,
                           const int, const int) { return false; }
#else
    template <typename OTHER_FIELD>
    void build_sap_eo_simd512(OTHER_FIELD &, OTHER_FIELD &, OTHER_FIELD &) {}
    template <typename OTHER_FIELD>
    bool run_sap_eo_simd512(OTHER_FIELD &, const OTHER_FIELD &, int, int) { return false; }
    template <typename OTHER_FIELD>
    bool solve_sap_rb_impl(OTHER_FIELD &, const OTHER_FIELD &, OTHER_FIELD &, OTHER_FIELD &, const int, const int) { return false; }
    template <typename OTHER_FIELD>
    bool solve_sap_rb_batch_impl(OTHER_FIELD *const *, const OTHER_FIELD *const *, OTHER_FIELD *, OTHER_FIELD *, int, const int, const int) { return false; }
#endif
    void gm5_aypx(real_t, real_t *, real_t *);

#ifdef USE_FACTORY
private:
    static AFopr<AFIELD> *create_object_with_params(const Parameters &params) {
        return new AFopr_Clover_dd(params);
    }

public:
    static bool register_factory() {
        bool init1 =
            AFopr<AFIELD>::Factory_params::Register("Clover_dd", create_object_with_params);
        return init1;
    }
#endif
};

#endif
