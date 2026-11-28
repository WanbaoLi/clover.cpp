/*!
        @file    solver_BiCGStab_Cmplx.h

        @brief   复数 BiCGStab 求解器

        @author  Yusuke Namekawa (namekawa)
*/

#ifndef SOLVER_BICGSTAB_CMPLX_INCLUDED
#define SOLVER_BICGSTAB_CMPLX_INCLUDED

#include "solver/solver.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 复变量 BiCGStab 算法。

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
 */

class Solver_BiCGStab_Cmplx : public Solver {
  public:
    static const std::string class_name;

  private:
    Bridge::VerboseLevel m_vl;

    Fopr *m_fopr;

    int m_Niter, m_Nrestart;
    double m_Stop_cond;
    bool m_use_init_guess;

    double m_Omega_tolerance;

    //- 工作区
    dcomplex m_rho_prev, m_alpha_prev, m_omega_prev;
    Field m_r, m_rh, m_p, m_v, m_t, m_private_x;

    int m_Nrestart_count;
    int m_Nconv_count;

  public:
    Solver_BiCGStab_Cmplx(Fopr *fopr) : m_vl(CommonParameters::Vlevel()), m_fopr(fopr) {
        m_use_init_guess = false;
        //- BiCGStab 中 m_Omega_tolerance 的默认值为 0.7
        m_Omega_tolerance = 0.7;
        m_Nrestart_count = 0;
        m_Nconv_count = 0;
    }

    Solver_BiCGStab_Cmplx(Fopr *fopr, const Parameters &params)
        : m_vl(CommonParameters::Vlevel()), m_fopr(fopr) {
        m_use_init_guess = false;
        //- BiCGStab 中 m_Omega_tolerance 的默认值为 0.7
        m_Omega_tolerance = 0.7;
        m_Nrestart_count = 0;
        m_Nconv_count = 0;

        set_parameters(params);
    }

    ~Solver_BiCGStab_Cmplx() {}

    void set_parameters(const Parameters &params);

    void set_parameters(const int Niter, const int Nrestart, const double Stop_cond);
    DEPRECATED
    void set_parameters(const int Niter, const int Nrestart, const double Stop_cond,
                        const bool use_init_guess);
    DEPRECATED
    void set_parameters_BiCGStab_series(const double Omega_tolerance);

    void set_parameters(const int Niter, const int Nrestart, const double Stop_cond,
                        const bool use_init_guess, const double Omega_tolerance);

    void get_parameters(Parameters &params) const;

    void solve(Field &solution, const Field &source, int &Nconv, double &diff);

    // 即使迭代预算耗尽，也返回最后迭代值与实测残差。
    bool try_solve(Field &solution, const Field &source, int &Nconv, double &diff);

    Fopr *get_fopr() { return m_fopr; }

    double flop_count();

  private:
    void reset_field(const Field &, bool);

    void solve_init(const Field &, const Field &, double &);
    void solve_step(Field &, double &);

#ifdef USE_FACTORY
  private:
    static Solver *create_object(Fopr *fopr) { return new Solver_BiCGStab_Cmplx(fopr); }

    static Solver *create_object_with_params(Fopr *fopr, const Parameters &params) {
        return new Solver_BiCGStab_Cmplx(fopr, params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= Solver::Factory::Register("BiCGStab_Cmplx", create_object);
        init &= Solver::Factory_params::Register("BiCGStab_Cmplx", create_object_with_params);
        return init;
    }
#endif
};
#endif
