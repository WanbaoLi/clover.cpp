/*!
        @file    asolver_BiCGStab_Cmplx.h

        @brief   复数 BiCGStab 求解器

        @author  Yusuke Namekawa (namekawa)
*/

#ifndef ASOLVER_BICGSTAB_Cmplx_H
#define ASOLVER_BICGSTAB_Cmplx_H

#include <string>
using std::string;

#include "solver/asolver.h"
#include "operator/afopr.h"

/*!
    本类实现非厄米矩阵的 BiCGStab 算法。
    向量内积按复数处理。
                                   [12 Feb 2012 Y.Namekawa]
    （编码历史将从 trac 恢复。）
    支持 YAML 配置。               [14 Nov 2012 Y.Namekawa]
    多线程化。                     [10 Jul 2014 H.Matsufuru]
    引入 unique_ptr，避免内存泄漏。
                                   [21 Mar 2015 Y.Namekawa]
    增加 restart。                 [22 Feb 2016 Y.Namekawa]
    增加 flop_count。              [ 8 Aug 2016 Y.Namekawa]
    增加 use_init_guess。          [ 7 Jul 2017 Y.Namekawa]
    增加提高 BiCGStab 稳定性的方案（由 Kanamori 建议）。
    参见 G.L.G.Sleijpen 与 H.A.van der Vorst，
    Numerical Algorithms 10(1995)203-22。
                                   [26 Apr 2018 Y.Namekawa]
    类模板版本。                   [27 Jul 2019 H.Matsufuru]
    增加初始猜测与 coeff_t。       [ 4 Jun 2020 I.Kanamori]
 */

/*
    采用提高 BiCGStab 稳定性的方案。
    参见 G.L.G.Sleijpen 与 H.A.van der Vorst，
    Numerical Algorithms 10(1995)203-22。
 */

template <typename AFIELD> class ASolver_BiCGStab_Cmplx : public ASolver<AFIELD> {
  public:
    typedef typename AFIELD::real_t real_t;
    using ASolver<AFIELD>::m_vl;
    static const std::string class_name;
    using InitialGuess = typename ASolver<AFIELD>::InitialGuess;

  private:
    AFopr<AFIELD> *m_fopr; //!< 费米子算符。

    bool m_use_fused;
    int m_Niter;        //!< 最大迭代次数。
    real_t m_Stop_cond; //!< 停止判据（平方）。

    real_t m_Omega_tolerance; //!< 稳定性容差

    real_t m_ecrit; //!< 避免分母过小。

    //! Matsufuru 添加：新的 AField_dev 实现
    //! Kanamori 修改：m_x 现通过指针引用
    AFIELD *m_px;
    AFIELD m_r, m_p, m_rh, m_v, m_t;

    struct coeff_t {
        std::complex<real_t> rho;
        std::complex<real_t> alpha;
        std::complex<real_t> omega;
    };

  protected:
    //! 记录收敛时的迭代次数，用于计算浮点运算次数。
    int m_nconv;

    //! 记录收敛时的迭代次数，用于计算浮点运算次数。
    int m_init_mult;

    //! 初始猜测模式开关
    InitialGuess m_initial_mode;

    //! 禁止调用不带费米子算符的构造函数。
    ASolver_BiCGStab_Cmplx() {}

  public:
    //! 构造函数。
    ASolver_BiCGStab_Cmplx(AFopr<AFIELD> *fopr)
        : m_fopr(fopr), m_Niter(0), m_Stop_cond(0.0L), m_initial_mode(InitialGuess::RHS) {
        vout.paranoiac("setting fopr to ASolver_BiCGStab_Cmplx: fopr=%p\n", fopr);
        this->init();
    }

    //! 析构函数。
    ~ASolver_BiCGStab_Cmplx() { this->tidyup(); }

    //! 通过 Parameter 对象设置参数。
    void set_parameters(const Parameters &params);

    //! 设置参数。
    void set_parameters(const int Niter, const real_t Stop_cond);

    //! 设置参数。
    void set_parameters(const int Niter, const real_t Stop_cond, const InitialGuess init_guess);

    void set_init_mode(const InitialGuess init_guess) { m_initial_mode = init_guess; }

    //! 设置 BiCGStab 专用参数。
    void set_parameters_BiCGStab_series(const real_t Omega_tolerance);

    //! 求解主流程。
    void solve(AFIELD &xq, const AFIELD &b, int &nconv, real_t &diff);

    //! 返回费米子算符指针。
    AFopr<AFIELD> *get_fopr() { return m_fopr; }

    //! 返回浮点运算次数。
    double flop_count();

  protected:
    void init(void);

    void tidyup(void);

    void solve_init(const AFIELD &b, real_t &rr, coeff_t &, const real_t scale, const InitialGuess);
    void solve_init_RHS(const AFIELD &b, real_t &rr, coeff_t &);
    void solve_init_ZERO(const AFIELD &b, real_t &rr, coeff_t &);
    void solve_init_GIVEN(const AFIELD &b, real_t &rr, coeff_t &, const real_t);

    void solve_step(real_t &rr, int &iflg, coeff_t &);

#ifdef USE_FACTORY
  private:
    static ASolver<AFIELD> *create_object_with_fopr(AFopr<AFIELD> *fopr) {
        return new ASolver_BiCGStab_Cmplx<AFIELD>(fopr);
    }

  public:
    static bool register_factory() {
        return ASolver<AFIELD>::Factory_fopr::Register("BiCGStab_Cmplx", create_object_with_fopr);
    }
#endif
};

#endif // ASOLVER_BICGSTAB_Cmplx_H
