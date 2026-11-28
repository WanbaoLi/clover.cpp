/*!
        @file    solver_CG.h

        @brief   共轭梯度求解器

        @author  Hideo Matsufuru (matsufuru)
*/

#ifndef SOLVER_CG_INCLUDED
#define SOLVER_CG_INCLUDED

#include "solver/solver.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 标准共轭梯度求解算法。

/*!
    本求解器类实现标准共轭梯度算法。
                                   [22 Dec H.Matsufuru]
    （编码历史将从 trac 恢复。）
    支持 YAML 配置。               [14 Nov 2012 Y.Namekawa]
    多线程化。                     [17 Jul 2014 Y.Namekawa]
    引入 unique_ptr，避免内存泄漏。
                                   [21 Mar 2015 Y.Namekawa]
    增加 restart。                 [22 Feb 2016 Y.Namekawa]
    增加 flop_count。              [ 8 Aug 2016 Y.Namekawa]
    增加 use_init_guess。          [ 7 Jul 2017 Y.Namekawa]
 */

class Solver_CG : public Solver {
  public:
    static const std::string class_name;

  protected:
    Bridge::VerboseLevel m_vl;

  private:
    Fopr *m_fopr;

    int m_Niter;
    int m_Nrestart;
    double m_Stop_cond;
    bool m_use_init_guess;

    //- 工作区
    Field m_s, m_r, m_x, m_p;

    int m_Nrestart_count;
    int m_Nconv_count;

  public:
    Solver_CG(Fopr *fopr) : m_vl(CommonParameters::Vlevel()), m_fopr(fopr) {
        m_use_init_guess = false;
        m_Nrestart_count = 0;
        m_Nconv_count = 0;
    }

    Solver_CG(Fopr *fopr, const Parameters &params)
        : m_vl(CommonParameters::Vlevel()), m_fopr(fopr) {
        m_use_init_guess = false;
        m_Nrestart_count = 0;
        m_Nconv_count = 0;

        set_parameters(params);
    }

    ~Solver_CG() {}

    void set_parameters(const Parameters &params);

    void set_parameters(const int Niter, const int Nrestart, const double Stop_cond);

    void set_parameters(const int Niter, const int Nrestart, const double Stop_cond,
                        const bool use_init_guess);

    void get_parameters(Parameters &params) const;

    void solve(Field &solution, const Field &source, int &Nconv, double &diff);

    Fopr *get_fopr() { return m_fopr; }

    double flop_count();

  private:
    void reset_field(const Field &);

    void solve_init(const Field &, double &);
    void solve_step(double &);

#ifdef USE_FACTORY
  private:
    static Solver *create_object(Fopr *fopr) { return new Solver_CG(fopr); }

    static Solver *create_object_with_params(Fopr *fopr, const Parameters &params) {
        return new Solver_CG(fopr, params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= Solver::Factory::Register("CG", create_object);
        init &= Solver::Factory_params::Register("CG", create_object_with_params);
        return init;
    }
#endif
};
#endif
