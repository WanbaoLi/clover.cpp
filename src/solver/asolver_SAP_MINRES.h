/*!
        @file    asolver_SAP_MINRES.h
        @brief   MinRes solver inside a SAP solver (Alt-version)
        @author  KANAMORI Issaku (kanamori)
 */

#ifndef ASOLVER_SAP_MINRES_H
#define ASOLVER_SAP_MINRES_H

#include <cstdio>
#include <cstdlib>
#include <vector>
using std::vector;
#include <string>
using std::string;

#include "solver/asolver.h"
#include "operator/afopr_dd.h"
#include "field/aindex_block_lex_base.h"

template <typename AFIELD> class ASolver_SAP_MINRES : public ASolver<AFIELD> {
  public:
    typedef typename AFIELD::real_t real_t;
    typedef AIndex_block_lex<real_t, AFIELD::IMPL> block_index_t;
    using ASolver<AFIELD>::m_vl;
    static const std::string class_name;

  protected:
    const block_index_t *m_block_index;

    AFopr_dd<AFIELD> *m_fopr; //!< 需要 mult_sap()

    int m_Niter;        //!< 最大迭代次数。
    real_t m_Stop_cond; //!< 停止判据（平方）。

    //! 记录收敛时的迭代次数，用于计算浮点运算次数。
    int m_nconv;

    //! 禁止调用不带费米子算符的构造函数。
    ASolver_SAP_MINRES() {}

    //! 工作向量。
    AFIELD m_r, m_p;

    using complex_t = typename AFIELD::complex_t;

    //  aligned_vector<real_t> m_r2_block;
    //  aligned_vector<real_t> m_p2_block;
    //  aligned_vector<complex_t> m_alpha_block;
    std::vector<real_t> m_r2_block;
    std::vector<real_t> m_p2_block;
    std::vector<complex_t> m_alpha_block;

  public:
    //! 构造函数。
    ASolver_SAP_MINRES(AFopr_dd<AFIELD> *fopr, const block_index_t *block_index)
        : m_Niter(0), m_Stop_cond(-1.0) {
        m_fopr = fopr;
        m_block_index = block_index;
        this->init();
    }

    ASolver_SAP_MINRES(AFopr<AFIELD> *fopr) : m_Niter(0), m_Stop_cond(-1.0) {
        vout.crucial(m_vl, "partial construct is not allowed for Asolver_SAP_MINRES\n");
        abort();
        m_fopr = nullptr;
        m_block_index = nullptr;
    }

    //! 析构函数。
    ~ASolver_SAP_MINRES() { this->tidyup(); }

    //! 设置块。
    void set_block(block_index_t *block_index) {
        m_block_index = block_index;
        this->init();
    }

    //! 通过 Parameter 对象设置参数。
    void set_parameters(const Parameters &params);

    //! 设置参数。
    void set_parameters(const int Niter, const real_t Stop_cond);

    //! 求解主流程。
    void solve(AFIELD &xq, const AFIELD &b, int &nconv, real_t &diff, const int eo);

    //! 返回费米子算符指针。
    AFopr<AFIELD> *get_afopr() { return m_fopr; }

    //! 返回浮点运算次数。
    double flop_count();

  protected:
    void init(void);

    void tidyup(void);

  private:
    double m_flop_each;
    void calc_flop_each();

#ifdef USE_FACTORY
  private:
    static ASolver<AFIELD> *create_object(AFopr<AFIELD> *afopr) {
        return new ASolver_SAP_MINRES<AFIELD>(afopr);
    }

  public:
    static bool register_factory() {
        return ASolver<AFIELD>::Factory_fopr::Register("SAP_MINRES", create_object);
    }
#endif
};

#endif // ASOLVER_SAP_MINRES_H
