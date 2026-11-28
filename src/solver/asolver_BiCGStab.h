#ifndef ASOLVER_BICGSTAB_H
#define ASOLVER_BICGSTAB_H

#include <cstdio>
#include <cstdlib>
#include <vector>
using std::vector;
#include <string>
using std::string;

#include "solver/asolver.h"
#include "operator/afopr.h"

template <typename AFIELD> class ASolver_BiCGStab : public ASolver<AFIELD> {
  public:
    typedef typename AFIELD::real_t real_t;
    using ASolver<AFIELD>::m_vl;
    static const std::string class_name;
    using InitialGuess = typename ASolver<AFIELD>::InitialGuess;

  private:
    AFopr<AFIELD> *m_fopr; //!< 费米子算符。

    int m_Niter;        //!< 最大迭代次数。
    real_t m_Stop_cond; //!< 停止判据（平方）。

    real_t m_Omega_tolerance; //!< 稳定性容差

    real_t m_ecrit; //!< 避免分母过小。

    //! Matsufuru 添加：新的 AField_dev 实现
    AFIELD m_x, m_r, m_p, m_s, m_rh, m_v, m_t;
    //  real_t  m_rho_prev, m_alpha_prev, m_omega_prev;

  protected:
    //! 记录收敛时的迭代次数，用于计算浮点运算次数。
    int m_nconv;

    //! 记录收敛时的迭代次数，用于计算浮点运算次数。
    int m_init_mult;

    //! 初始猜测模式开关
    InitialGuess m_initial_mode;

    //! 禁止调用不带费米子算符的构造函数。
    ASolver_BiCGStab() {}

  public:
    //! 构造函数。
    ASolver_BiCGStab(AFopr<AFIELD> *fopr) : m_Niter(0), m_Stop_cond(0.0L) {
        m_fopr = fopr;
        this->init();
    }

    //! 析构函数。
    ~ASolver_BiCGStab() { this->tidyup(); }

    //! 通过 Parameter 对象设置参数。
    void set_parameters(const Parameters &params);

    //! 设置参数。
    void set_parameters(const int Niter, const real_t Stop_cond);

    //! 设置参数。
    void set_parameters(const int Niter, const real_t Stop_cond, const InitialGuess init_mode);

    //! 设置初始猜测模式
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

    void solve_init(const AFIELD &b, real_t &rr, real_t &alpha_prev, real_t &rho_prev,
                    real_t &omega_prev, const InitialGuess init_mode);

    void solve_step(real_t &rr, int &iflg, real_t &alpha_prev, real_t &rho_prev,
                    real_t &omega_prev);

#ifdef USE_FACTORY
  private:
    static ASolver<AFIELD> *create_object_with_fopr(AFopr<AFIELD> *fopr) {
        return new ASolver_BiCGStab<AFIELD>(fopr);
    }

  public:
    static bool register_factory() {
        bool init = ASolver<AFIELD>::Factory_fopr::Register("BiCGStab", create_object_with_fopr);
        return init;
    }
#endif
};

#endif // ASOLVER_BICGSTAB_H
