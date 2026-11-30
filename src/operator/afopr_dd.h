/*!
    @file    afopr_dd.h
    @brief  域分解费米子算符基类 AFopr_dd 的声明。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef AFOPR_DD_INCLUDED
#define AFOPR_DD_INCLUDED

#include "operator/afopr.h"

//! 费米子算符族的基类。

/*!
    本类定义域分解（domain decomposition）费米子算符的接口。
                                     [10 Apr 2021 H.Matsufuru]
*/

template <typename AFIELD> class AFopr_dd : public AFopr<AFIELD> {
public:
    // using AFopr<AFIELD>::m_vl;

    virtual ~AFopr_dd() {}

    //! SAP 算符
    virtual void mult_sap(AFIELD &, const AFIELD &, const int eo) = 0;
    virtual void mult_eo_blocks(AFIELD &v, const AFIELD &w, const int) { this->mult(v, w); }
    virtual bool solve_sap_minres(AFIELD &, const AFIELD &, AFIELD &, AFIELD &,
                                  const int, const int) { return false; }
    virtual bool solve_sap_rb(AFIELD &, const AFIELD &, AFIELD &, AFIELD &,
                              const int, const int) { return false; }
    virtual bool solve_sap_rb_batch(AFIELD *const *, const AFIELD *const *, AFIELD *, AFIELD *,
                                    int, const int, const int) { return false; }

    //! 仅在域内做 mult
    virtual void mult_dd(AFIELD &, const AFIELD &) = 0;

    //! mult 中的上行跃迁项
    virtual void mult_dup(AFIELD &, const AFIELD &, const int mu) = 0;

    //! mult 中的下行跃迁项
    virtual void mult_ddn(AFIELD &, const AFIELD &, const int mu) = 0;

    //! 返回 SAP mult 的浮点运算次数。
    virtual double flop_count_sap() = 0;
};
#endif
