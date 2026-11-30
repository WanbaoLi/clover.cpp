/*!
    @file    afopr_Clover_coarse.h
    @brief  粗格点 Clover 费米子算符类的声明。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef QXS_AFOPR_CLOVER_COARSE_INCLUDED
#define QXS_AFOPR_CLOVER_COARSE_INCLUDED

#include <cstdio>
#include <cstdlib>
#include <memory>

#include <string>
using std::string;

#include <vector>
using std::vector;

#include "operator/afopr.h"

#include "runtime/commonParameters.h"
#include "io/bridgeIO.h"
using Bridge::vout;

#include "runtime/communicator.h"
#include "runtime/communicator_mpi.h"

#include "runtime/timer.h"

#include "field/afield.h"
#include "field/aindex_lex.h"
#include "operator/afopr_Clover_dd.h"
#include "operator/coarse_eo_avx512.hpp"

class Field;

template <typename AFIELD> class AFopr_Clover_coarse : public AFopr<AFIELD> {
public:
    typedef typename AFIELD::real_t real_t;
    typedef typename AFIELD::complex_t complex_t;
    static const std::string class_name;

protected:
    int m_Nx, m_Ny, m_Nz, m_Nt, m_Nst;
    int m_Nxv, m_Nyv, m_Nstv;

    int m_num_testvectors;
    int m_ncol;
    int m_Nc, m_Nc2;
    int m_Nvc, m_Ndf; //!< 注意！这不是色自由度，而只是内部自由度。

    size_t m_coarse_lvol;

    AFIELD m_U;
    AFIELD m_Clov;
    AFIELD m_Clov_inv;
    std::shared_ptr<AFIELD> m_basis_gram;
    AFIELD m_v1;

    std::string m_repr; //!< gamma 矩阵表示

    Bridge::VerboseLevel m_vl; //!< 输出详细级别

    AFIELD workvec1, workvec2, workvec3, workvec4;

    std::string m_mode; //!< mult 模式

    AFIELD m_v2;

    AFIELD m_T; //!< clover 项

    int do_comm[4];  // 通信开关（4=Ndim）：(0: n, 1: y)。
    int do_comm_any; // 通信开关（若需要通信）：(0: n, 1: y)。

    std::vector<int> m_bdsize;
    using allocator_t = typename AFIELD::template aligned_allocator<char>;
    using Channel = Channel_impl<allocator_t>;
    std::vector<Channel> chsend_up, chrecv_up, chsend_dn, chrecv_dn;
    ChannelSet chset_send, chset_recv;

    std::vector<complex_t> tmp_buffer1;
    std::vector<complex_t> tmp_buffer2;
    std::vector<complex_t> tmp_buffer3;
    std::vector<real_t *> work_shifted;

public:
    //! 构造函数。
    AFopr_Clover_coarse(const Parameters &params) : AFopr<AFIELD>() {
        init();
        set_parameters(params);
    }

    AFopr_Clover_coarse() : AFopr<AFIELD>() { init(); }

    //! 析构函数。
    ~AFopr_Clover_coarse() { tidyup(); }

    //! 通过 Parameter 对象设置参数。
    void set_parameters(const Parameters &params);

    //! 直接以数值设置参数。
    void set_parameters(const int num_testvectors, const std::vector<int> &coarse_lattice);

    //! 设置规范场配置。
    void set_config(Field *u);

    //! QXS 版本需要转换旋量场。
    bool needs_convert() { return true; }

    //! 旋量场的转换。
    void convert(AFIELD &v, const Field &w);

    //! 旋量场的逆向转换。
    void reverse(Field &v, const AFIELD &w);

    //! 返回规范场配置的指针。
    //  inline Field* get_conf(void){return &m_U.ptr();};

    //! 设置 mult 模式。
    //  void set_mode(std::string mode){ m_mode = mode; }
    void set_mode(std::string mode);

    //! 返回 mult 模式。
    std::string get_mode() const;

    void mult(AFIELD &, const AFIELD &);
    void mult_dag(AFIELD &, const AFIELD &);
    void mult_gm5(AFIELD &, const AFIELD &);

    void mult_csw(AFIELD &, const AFIELD &);
    void mult_hop(AFIELD &v, const AFIELD &w);
    void mult_clov_inv(AFIELD &v, const AFIELD &w);
    void mask_parity(AFIELD &v, int parity) const;
    bool can_eo_precond() const;

    void mult_up(int mu, AFIELD &, const AFIELD &);
    void mult_dn(int mu, AFIELD &, const AFIELD &);

    void generate_coarse_op(AFopr_dd<AFIELD> *fine_afopr, const std::vector<AFIELD> &testvec);

    void retarget_mass(const AFopr_Clover_coarse &source, AFopr_dd<AFIELD> *fine,
                       const std::vector<AFIELD> &testvec, double ratio);

    //! 返回内部自由度大小参数。
    int field_nin() { return 2 * m_Nc; }

    //! 返回局域体积大小参数。
    int field_nvol() { return m_Nst; }

    //! 返回外部自由度大小参数。
    int field_nex() { return 1; }

    //! 返回浮点运算次数。
    double flop_count() { return flop_count(m_mode); }

    //! 返回指定模式下的浮点运算次数。
    double flop_count(const std::string mode);

    // 用于调试
    void dump();

    // AVX-512 Yhat 绮楁牸鐐瑰伓-鍋跺揩閫熸眰瑙ｆ帴鍙ｏ紙鍗曠簿搴﹀惎鐢級
    bool has_fast_eo_solver() const {
        return m_eo_avx512 && m_eo_avx512->is_ready();
    }
    void solve_eo_fast(AFIELD &x, const AFIELD &b, int max_iter, double tol2, int &nconv,
                       real_t &diff) {
        solve_eo_fast_impl(x, b, max_iter, tol2, nconv, diff);
    }
    void solve_eo_fast_batch(AFIELD *const *x, const AFIELD *const *b, int nrhs, int max_iter,
                             double tol2) {
        solve_eo_fast_batch_impl(x, b, nrhs, max_iter, tol2);
    }

private:
    void finish_coarse_op();

    //! 初始化设置。
    void init();

    //! 收尾清理。
    void tidyup();

    //! 建立通信用通道。
    void setup_channels();

    //! 对链接变量施加边界条件。
    void set_boundary();

    //! set_csw 现在假定为 Dirac 表示。
    void set_csw();

    //! set_csw 现在假定为 Dirac 表示。
    void mult_csw(real_t *, real_t *);

    void DdagD(AFIELD &, const AFIELD &);
    void Ddag(AFIELD &, const AFIELD &);
    void H(AFIELD &, const AFIELD &);
    void D(AFIELD &, const AFIELD &);

    void mult_gm4(AFIELD &, const AFIELD &);

    //! 标准的 D mult。
    void mult_D(AFIELD &, const AFIELD &);

    //! 使用 QWS 库的 D mult。
    // void mult_D_qws(AFIELD&, const AFIELD&);

    //! 使用 mult_xp 等的 D mult。
    void mult_D_alt(AFIELD &, const AFIELD &);
    void mult_D_alt_keep(AFIELD &, const AFIELD &);
    void mult_D_alt_keep2(AFIELD &, const AFIELD &);

    void mult_xp(real_t *, real_t *);
    void mult_xm(real_t *, real_t *);
    void mult_yp(real_t *, real_t *);
    void mult_ym(real_t *, real_t *);
    void mult_zp(real_t *, real_t *);
    void mult_zm(real_t *, real_t *);
    void mult_tp(real_t *, real_t *);
    void mult_tm(real_t *, real_t *);

    void mult_xp1(real_t *, real_t *);
    void mult_xm1(real_t *, real_t *);
    void mult_yp1(real_t *, real_t *);
    void mult_ym1(real_t *, real_t *);
    void mult_zp1(real_t *, real_t *);
    void mult_zm1(real_t *, real_t *);
    void mult_tp1(real_t *, real_t *);
    void mult_tm1(real_t *, real_t *);

    void mult_xpb2(real_t *, real_t *);
    void mult_xmb2(real_t *, real_t *);
    void mult_ypb2(real_t *, real_t *);
    void mult_ymb2(real_t *, real_t *);
    void mult_zpb2(real_t *, real_t *);
    void mult_zmb2(real_t *, real_t *);
    void mult_tpb2(real_t *, real_t *);
    void mult_tmb2(real_t *, real_t *);

    void mult_gm5(real_t *, real_t *);

    void clear(real_t *);

    void aypx(complex_t, real_t *, real_t *);
    void gm5_aypx(complex_t, real_t *, real_t *);

    void set_list();

    unique_ptr<CoarseEO::CoarseEOSchurAVX512> m_eo_avx512;
    void build_fast_eo_yhat(AField<float, QXS> &u, AField<float, QXS> &cinv) {
        const int L[4] = {m_Nx, m_Ny, m_Nz, m_Nt};
        if (!CoarseEO::CoarseEOSchurAVX512::can_use(L))
            return;
#pragma omp master
        {
            if (!m_eo_avx512) {
                m_eo_avx512.reset(new CoarseEO::CoarseEOSchurAVX512());
                m_eo_avx512->init(L, m_ncol);
            }
        }
#pragma omp barrier
        m_eo_avx512->build_yhat(u, cinv);
    }
    template <typename OTHER_FIELD>
    void build_fast_eo_yhat(OTHER_FIELD &, OTHER_FIELD &) {}
    void solve_eo_fast_impl(AField<float, QXS> &x, const AField<float, QXS> &b, int max_iter,
                            double tol2, int &nconv, float &diff) {
        m_eo_avx512->solve(x, b, max_iter, tol2, nconv, diff);
    }
    template <typename OTHER_FIELD, typename OTHER_REAL>
    void solve_eo_fast_impl(OTHER_FIELD &, const OTHER_FIELD &, int, double, int &,
                            OTHER_REAL &) {}
    void solve_eo_fast_batch_impl(AField<float, QXS> *const *x, const AField<float, QXS> *const *b,
                                  int nrhs, int max_iter, double tol2) {
        m_eo_avx512->solve_batch(x, b, nrhs, max_iter, tol2);
    }
    template <typename OTHER_FIELD>
    void solve_eo_fast_batch_impl(OTHER_FIELD *const *, const OTHER_FIELD *const *, int, int,
                                  double) {}

    std::vector<std::vector<int>> m_list_boundary;
    unique_ptr<Timer> timer_pack;
    unique_ptr<Timer> timer_bulk;
    unique_ptr<Timer> timer_boundary;
    unique_ptr<Timer> timer_comm;
    unique_ptr<Timer> timer_comm_recv_wait;
    unique_ptr<Timer> timer_comm_send_wait;
    unique_ptr<Timer> timer_comm_send_start;
    unique_ptr<Timer> timer_comm_recv_start;
    unique_ptr<Timer> timer_comm_test_all;
    unique_ptr<Timer> timer_mult;
    unique_ptr<Timer> timer_clear;

#ifdef USE_FACTORY
private:
    static AFopr<AFIELD> *create_object_with_params(const Parameters &params) {
        return new AFopr_Clover_coarse(params);
    }

public:
    static bool register_factory() {
        bool init1 =
            AFopr<AFIELD>::Factory_params::Register("Clover_coarse", create_object_with_params);
        return init1;
    }
#endif
};


// 借鉴 QUDA coarse_op_preconditioned：粗格点偶-偶 Schur 补预条件算符
//   D_ee = I - C_e^{-1} H_eo C_o^{-1} H_oe
// 将粗格点 BiCGStab 求解限制在偶格点上，大幅降低条件数与迭代次数。
template <typename AFIELD> class AFopr_Clover_coarse_eo : public AFopr<AFIELD> {
public:
    typedef typename AFIELD::real_t real_t;

    explicit AFopr_Clover_coarse_eo(AFopr_Clover_coarse<AFIELD> *base) : m_base(base) {
        const int nin = base->field_nin();
        const int nvol = base->field_nvol();
        const int nex = base->field_nex();
        m_t1.reset(nin, nvol, nex);
        m_t2.reset(nin, nvol, nex);
    }

    void set_config(Field *u) override { m_base->set_config(u); }
    void set_mode(std::string mode) override { m_base->set_mode(mode); }
    std::string get_mode() const override { return m_base->get_mode(); }

    void mult(AFIELD &v, const AFIELD &w) override {
        m_base->mult_hop(m_t1, w);
        m_base->mult_clov_inv(m_t2, m_t1);
        m_base->mult_hop(m_t1, m_t2);
        m_base->mult_clov_inv(v, m_t1);
        aypx(real_t(-1.0), v, w);
    }

    void mult_dag(AFIELD &v, const AFIELD &w) override { mult(v, w); }

    // 构造偶格点 Schur 右端项：b_tilde_e = C_e^{-1} (b_e - H_eo C_o^{-1} b_o)
    void prepare_rhs(AFIELD &b_tilde, const AFIELD &b) {
        copy(m_t1, b);
        m_base->mask_parity(m_t1, 1);
        m_base->mult_clov_inv(m_t2, m_t1);
        m_base->mult_hop(m_t1, m_t2);
        aypx(real_t(-1.0), m_t1, b);
        m_base->mask_parity(m_t1, 0);
        m_base->mult_clov_inv(b_tilde, m_t1);
        m_base->mask_parity(b_tilde, 0);
    }

    // 精确回代奇格点：x_o = C_o^{-1} (b_o - H_oe x_e)，拼装完整粗格点解 x = x_e + x_o
    void reconstruct(AFIELD &x, const AFIELD &x_e, const AFIELD &b) {
        copy(m_t2, x_e);
        m_base->mask_parity(m_t2, 0);
        m_base->mult_hop(m_t1, m_t2);
        aypx(real_t(-1.0), m_t1, b);
        m_base->mask_parity(m_t1, 1);
        m_base->mult_clov_inv(x, m_t1);
        m_base->mask_parity(x, 1);
        axpy(x, real_t(1.0), m_t2);
    }

    int field_nin() override { return m_base->field_nin(); }
    int field_nvol() override { return m_base->field_nvol(); }
    int field_nex() override { return m_base->field_nex(); }
    double flop_count() override { return 2.0 * m_base->flop_count(); }

    void set_fast_params(int max_iter, double tol2) {
        m_fast_max_iter = max_iter;
        m_fast_tol2 = tol2;
    }
    bool has_fast_solver() const { return m_base->has_fast_eo_solver(); }
    void solve_fast(AFIELD &x, const AFIELD &b, int &nconv, real_t &diff) {
        m_base->solve_eo_fast(x, b, m_fast_max_iter, m_fast_tol2, nconv, diff);
    }
    void solve_fast_batch(AFIELD *const *x, const AFIELD *const *b, int nrhs) {
        m_base->solve_eo_fast_batch(x, b, nrhs, m_fast_max_iter, m_fast_tol2);
    }

private:
    AFopr_Clover_coarse<AFIELD> *m_base;
    AFIELD m_t1;
    AFIELD m_t2;
    int m_fast_max_iter = 100;
    double m_fast_tol2 = 2.5e-3;
};

#endif
