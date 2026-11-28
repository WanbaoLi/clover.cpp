/*!
        @file    gammaMatrix.h

        @brief   Gamma 矩阵的接口定义

        @author  Hideo Matsufuru (matsufuru)
 */

#ifndef GAMMAMATRIX_INCLUDED
#define GAMMAMATRIX_INCLUDED

// #include <complex>

#include "runtime/commonParameters.h"

#include "bridge_complex.h"
// typedef std::complex<double> dcomplex;
// typedef std::complex<int> icomplex;

//! Gamma 矩阵类。

/*!
    定义 Gamma 矩阵。
    本类只规定 gamma 矩阵的作用，具体形式由类外部给出。
                                        [4 Feb 2012 H.Matsufuru]
    修复 bug：
    此前 mult() 与 mult_i() 中两个 gamma 矩阵乘积的索引定义有误，
    因 gamma 矩阵自身的性质，该问题此前未暴露。
                                        [9 May 2012 H.Matsufuru]
 */

/*!
 \f$\gamma_{ab}\f$ = m_gmval_i[a], b=m_gmindex[a]  or
 \f$\gamma_{ab}\f$ = m_gmvalue[a], b=m_gmindex[a]
 [8 May 2012 S. Aoki]
 */
class GammaMatrix {
  public:
    static const std::string class_name;

  private:
    int m_Nd;
    std::vector<int> m_gmindex;      // b=m_gmindex[a] if \gamma_{ab} \not=0 (SA)
    std::vector<icomplex> m_gmval_i; // \gamma_{ab} in complex<int> (SA)
    std::vector<dcomplex> m_gmvalue; // \gamma_{ab} in complex<double> (SA)
    std::vector<int> m_gmindex_c;    // 若 m_gmval_i[a] 为纯虚数（实部为 0）则为 1，否则为 0  (SA)
    std::vector<double> m_gmvalue_r;
    std::vector<double> m_gmvalue_i;

  protected:
    Bridge::VerboseLevel m_vl;

  public:
    GammaMatrix() : m_vl(CommonParameters::Vlevel()) {
        m_Nd = CommonParameters::Nd();
        m_gmindex.resize(m_Nd);
        m_gmval_i.resize(m_Nd);
        m_gmvalue.resize(m_Nd);
        m_gmindex_c.resize(m_Nd);
        m_gmvalue_r.resize(m_Nd);
        m_gmvalue_i.resize(m_Nd);
    }

    void set(int row, int index, icomplex val_i);

    void set_values(int row);

    void print();

    GammaMatrix mult(GammaMatrix) const;

    GammaMatrix mult_i(GammaMatrix) const;

    GammaMatrix mult(int) const;

    int index(int row) const { return m_gmindex[row]; }

    dcomplex value(int row) const { return m_gmvalue[row]; }

    int index_c(int row) const { return m_gmindex_c[row]; }

    double value_r(int row) const { return m_gmvalue_r[row]; }

    double value_i(int row) const { return m_gmvalue_i[row]; }
};
#endif
