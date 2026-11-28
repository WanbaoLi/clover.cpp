/*!
        @file    fopr_CloverTerm_eo.h

        @brief  奇偶预条件 Clover 项类 Fopr_CloverTerm_eo 的声明。

        @author  UEDA, Satoru (maintained by H.Matsufuru)
*/

#ifndef FOPR_CLOVERTERM_EO_IMPL_IMP_INCLUDED
#define FOPR_CLOVERTERM_EO_IMPL_IMP_INCLUDED

#include "operator/fopr.h"

#include "field/index_eo.h"
#include "field/field_F.h"
#include "math/gammaMatrix.h"

#include "io/bridgeIO.h"
using Bridge::vout;

class Staple_eo;
class ShiftField_eo;
class Solver_CG;
class Fopr_Clover_eo;

//! Clover 项算符。

/*!
    本类是 clover 项算符的奇偶版本。
    调用 set_config() 时计算场强，并确定格点对角项的逆。
    设置费米子算符模式的 `mode' 目前只定义了 'D' 这一种情况。
    原始代码由 Satoru Ueda 于 2012 年 6 月实现。

    修改代码使其可用。            [03 Mar 2013 Y.Namekawa]
    D() 与 mult_csw_inv() 已应用多线程。
    旧版本显式实现了 gamma 矩阵的 Dirac 表示，因而对其他表示不适用。
    在 Imp/ 下的 cpp 文件及其他性能改进版本中，
    现在除 Dirac 表示外也支持手征表示。
    这些实现还做了性能调优。
                                     [31 Jul 2014 H.Matsufuru]
    引入 unique_ptr 以避免内存泄漏
                                   [21 Mar 2015 Y.Namekawa]

    注意：以模式 'even' 或 'odd' 调用 mult 时，乘的是

      1 - csw kappa sigma_{mu nu} F_{mu nu}.

    （这与 fopr_CloverTerm 中模式 'D' 的做法不同，
     那里乘的是 csw kappa sigma_{mu nu} F_{mu nu}。）
                                        [22 Jan 2019 I.Kanamori]
    set_config 已应用多线程。
                                       [02 Dec 2021 H.Matsufuru]
 */

namespace Imp {
class Fopr_CloverTerm_eo : public Fopr {
    // 本类返回 D_ee = 1-f_ee 或 D_oo = 1-f_oo

  public:
    static const std::string class_name;

  private:
    // 输入参数
    double m_kappa;
    double m_cSW;
    std::vector<int> m_boundary;
    std::string m_repr;
    Bridge::VerboseLevel m_vl;

    // 内部数据成员
    std::string m_mode;

    int m_Nvol, m_Nvol2, m_Ndim;
    int m_Nc, m_Nd, m_Ndm2;
    int m_NinF;

    //! Gamma 矩阵与 Sigma_{mu,nu} = -i [Gamma_mu, Gamma_nu] /2
    std::vector<GammaMatrix> m_GM, m_SG;

    Index_eo m_idx;
    // 只有外层的 Schur 算符才能请求仅存逆的存储方式。
    friend class ::Fopr_Clover_eo;
    bool m_inverse_only = false;
    Fopr_CloverTerm_eo(const Parameters &params, bool inverse_only) : m_inverse_only(inverse_only) {
        init(params);
    }

    Staple_eo *m_staple = nullptr;
    ShiftField_eo *m_shift_eo = nullptr;
    Solver_CG *m_solver = nullptr;

    Field_G m_Ueo{0, 0}; //!< 奇偶规范场配置
    Field_G m_T{0, 0};   //!< m_T = 1 - kappa c_SW sigma F / 2

    Field_F m_Fee_inv{0, 0}, m_Foo_inv{0, 0};      //!< 格点对角部分的逆
    Field_F m_w1{0, 0}, m_w2{0, 0};                //!< 工作向量
    Field_G m_Ft{0, 0};                            //!< 工作向量
    Field_G m_Cup{0, 0}, m_Cdn{0, 0}, m_Umu{0, 0}; //!< 工作向量
    Field_G m_ut1{0, 0}, m_ut2{0, 0}, m_ut3{0, 0}; //!< 工作向量
    // 设法减少 set_fieldstrength 中工作向量的数量！

  public:
    DEPRECATED
    Fopr_CloverTerm_eo(std::string repr) { init(repr); }

    //! 标准构造函数。
    Fopr_CloverTerm_eo(const Parameters &params) { init(params); }

    ~Fopr_CloverTerm_eo() { tidyup(); }

    void set_parameters(const Parameters &params);
    void set_parameters(const double kappa, const double cSW, const std::vector<int> bc);

    void get_parameters(Parameters &params) const;

    void set_config(Field *U);

    void set_mode(const std::string mode);

    std::string get_mode() const { return m_mode; }

    //! 返回 D = D^dag = 1-f_ee 或 1-f_oo
    void mult(Field &v, const Field &f);

    void mult_dag(Field &v, const Field &f);

    void mult_isigma(Field_F &, const Field_F &, const int mu, const int nu);

    //! 乘以 1-csw kappa sigma_{mu nu} F_{mu nu}
    void D(Field &v, const Field &f, const int ieo);

    //! Dirac 表示的显式实现（Imp 版本用）。
    void D_dirac(Field &v, const Field &f, const int ieo);

    //! 手征表示的显式实现（Imp 版本用）。
    void D_chiral(Field &v, const Field &f, const int ieo);

    //! 乘以 [ 1-csw kappa sigma_{mu nu} F_{mu nu} ]^{-1}
    void mult_csw_inv(Field &, const Field &, const int ieo);

    void mult_csw_inv_dirac(Field &, const Field &, const int ieo);

    void mult_csw_inv_chiral(Field &, const Field &, const int ieo);

    //   std::vector<double> csmatrix(const int&);

    int field_nvol() { return m_Nvol2; }

    int field_nin() { return 2 * m_Nc * m_Nd; }

    int field_nex() { return 1; }

    //! 返回浮点运算次数。
    double flop_count();

  private:
    void init(const std::string repr);

    void init(const Parameters &params);

    void tidyup();

    void setup();
    void allocate_fieldstrength_workspace();
    void release_fieldstrength_workspace();
    void allocate_inverse_workspace();

    void setup_gamma_matrices();

    void set_config_omp(Field *U);

    void set_config_impl(Field *U);

    void solve_csw_inv();

    void set_csw();

    //! Dirac 表示的显式实现（Imp 版本用）。
    void set_csw_dirac();

    //! 手征表示的显式实现（Imp 版本用）。
    void set_csw_chiral();

    void mult_csw(Field_F &, const Field_F &, const int ieo);

    void set_fieldstrength(Field_G &, const int, const int);

    int sg_index(const int mu, const int nu) { return mu * m_Ndim + nu; }
};
} // namespace Imp 结束

using Fopr_CloverTerm_eo = Imp::Fopr_CloverTerm_eo;

#endif /* FOPR_CLOVERTERM_EO_IMPL_IMP_INCLUDED */
