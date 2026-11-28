/*!
        @file    decompose_QR_Cmplx.h

        @brief   复数矩阵的 QR 分解（Householder 变换）

        @author  Satoru Ueda  (sueda)
 */

#ifndef DECOMPOSE_QR_CMPLX_INCLUDED
#define DECOMPOSE_QR_CMPLX_INCLUDED

#include <cmath>
#include <cfloat>
#include <valarray>

/*
  基于 Householder 变换的 QR 分解类
  Householder 变换的记号与 GSL 相同。
  H = I - tau vv^\dag
  H^\dag x = - |x| sign(Re(x_1)) e_1
 */

class Decompose_QR_Cmplx {
  public:
    Decompose_QR_Cmplx(const size_t &Nin)
        : N(Nin), N2(2 * N), size(N * N2), m_qr(size), m_tau(N2) {}

    void set_matrix(const double *mat);
    void get_R(double *mat);
    void solve(double *vec);
    void get_inverse(double *mat);
    void mult_inverse(double *mat);
    void get_Q(double *mat);
    void get_Qu(double *mat);
    void mult_Q(double *mat);

  private:
    size_t N;
    size_t N2;
    size_t size;

    // 存储 R 与 Householder 向量
    std::valarray<double> m_qr;
    std::valarray<double> m_tau;

    // 矩阵索引 [i,j]
    inline size_t re(const size_t i, const size_t j) { return N2 * i + 2 * j; }

    inline size_t im(const size_t i, const size_t j) { return N2 * i + 2 * j + 1; }

    // 向量索引 [i]
    inline size_t re(const size_t i) { return 2 * i; }

    inline size_t im(const size_t i) { return 2 * i + 1; }
};
#endif
