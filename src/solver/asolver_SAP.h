/*!
    @file    asolver_SAP.h
    @brief   SAP 求解器
    @author  KANAMORI Issaku (kanamori)
*/

#ifndef ASOLVER_SAP_H
#define ASOLVER_SAP_H

/*!
    结合 MINRES 的乘性 SAP 求解器。
*/

#include <cstdio>
#include <cstdlib>
#include <vector>
using std::vector;
#include <string>
using std::string;

#include "solver/asolver.h"
#include "operator/afopr_dd.h"
#include "solver/asolver_SAP_MINRES.h"

template <typename AFIELD> class ASolver_SAP : public ASolver<AFIELD> {
public:
    typedef typename AFIELD::real_t real_t;
    typedef AIndex_block_lex<real_t, AFIELD::IMPL> block_index_t;
    using ASolver<AFIELD>::m_vl;
    static const std::string class_name;

protected:
    const block_index_t *m_block_index;
    AFopr_dd<AFIELD> *m_fopr; // 由外部传入
    unique_ptr<ASolver_SAP_MINRES<AFIELD>> m_sap_minres;

    int m_Niter;        //!< 最大迭代次数。
    real_t m_Stop_cond; //!< 停止判据（平方）。
    int m_Nconv;        //!< 用于计算浮点运算次数的迭代数

    const int m_min_res_iter = 4;
    // const int m_min_res_iter = 4;

    //! 记录收敛时的迭代次数，用于计算浮点运算次数。
    int m_nconv;

    //! 禁止调用不带费米子算符的构造函数。
    ASolver_SAP() {}

    //! 工作向量。
    AFIELD m_x, m_r, m_p;
    AFIELD m_b_r[4], m_b_p[4];
    bool m_b_ready = false;

public:
    //! 构造函数。
    //  ASolver_SAP(AFopr<AFIELD>* fopr, const block_index_t *block_index)
    ASolver_SAP(AFopr_dd<AFIELD> *fopr, const block_index_t *block_index)
        : m_Niter(0), m_Stop_cond(0.0L) {
        m_fopr = fopr;
        m_block_index = block_index;
        this->init();
    }

    //! 析构函数。
    ~ASolver_SAP() { this->tidyup(); }

    //! 通过 Parameter 对象设置参数。
    void set_parameters(const Parameters &params);

    //! 设置参数。
    void set_parameters(const int Niter, const real_t Stop_cond);

    //! 求解主流程。
    void solve(AFIELD &xq, const AFIELD &b, int &nconv, real_t &diff);

    void solve_batch(AFIELD *const *xs, const AFIELD *const *bs, int nrhs, int *nconvs,
                     real_t *diffs, int *iters_out = 0) override;

    //! 返回费米子算符指针。
    AFopr<AFIELD> *get_fopr() { return m_fopr; }

    //! 返回浮点运算次数。
    double flop_count();

protected:
    void init(void);

    void tidyup(void);
};

#endif // ASOLVER_SAP_H
