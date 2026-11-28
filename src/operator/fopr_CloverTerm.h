/*!
        @file    fopr_CloverTerm.h

        @brief  Clover 项类 Fopr_CloverTerm 的声明。

        @author  Hideo Matsufuru (matufuru)
*/

#ifndef FOPR_CLOVERTERM_IMPL_IMP_INCLUDED
#define FOPR_CLOVERTERM_IMPL_IMP_INCLUDED

#include "operator/fopr_Wilson.h"
#include "field/field_F.h"

#include "gauge/staple_lex.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! Clover 项算符。

/*!
    本类实现 clover（改进 Wilson）费米子算符的 clover 项。
    这部分是从 Fopr_Clover 类中分离出来的。
    调用 set_config() 时计算场强。
    设置费米子算符模式的 `mode' 目前只定义了 'D' 这一种情况。
                [30 Sep 2012 H.Matsufuru,
                 original clover operator: 24 Dec 2011 H.M.]
    （编码历史可从 trac 恢复。）
    YAML 已实现。            [14 Nov 2012 Y.Namekawa]
    Selector 已实现。        [03 Mar 2013 Y.Namekawa]
    （Selector 已由 Aoyama 先生替换为工厂。）
    引入 unique_ptr 以避免内存泄漏
                                    [21 Mar 2015 Y.Namekawa]
    新增模式 'F'。
    注意：以模式 'D' 或 'F' 调用 mult 时，乘的是

      csw kappa sigma_{mu nu} F_{mu nu}.

    （这与 fopr_CloverTerm_eo 中的做法不同，
     那里乘的是 1 - csw kappa sigma_{mu nu} F_{mu nu}。）
                            [12 Jan, 22 Jan 2019 I.Kanamori]
    set_config 已应用多线程。
                                    [1 Dec 2021 H.Matsufuru]
 */

namespace Imp {
class Fopr_CloverTerm : public Fopr {
  public:
    static const std::string class_name;

  private:
    Bridge::VerboseLevel m_vl;

    double m_kappa;
    double m_cSW;
    std::vector<int> m_boundary;
    std::string m_repr;

    std::string m_mode;

    //  void (Fopr_CloverTerm::*m_csw)(Field&, const Field&);
    //    void (Fopr_CloverTerm::*m_gm5)(Field&, const Field&);

    int m_Nc, m_Nd, m_NinF, m_Ndim;
    int m_Nvol;

    const Field_G *m_U; //!< 规范场配置的指针

    ShiftField_lex *m_shift;
    Staple_lex m_staple;

    Field_G m_Bx, m_By, m_Bz; //!< 场强（磁分量）
    // Bx = -iF(1,2), By = -iF(2,0), Bz = -iF(0,1)

    Field_G m_Ex, m_Ey, m_Ez; //!< 场强（电分量）
    // Ex = -iF(3,0), Ey = -iF(3,1), Ez = -iF(3,2)

    Field_G m_Cup, m_Cdn, m_v1, m_v2; //!< 工作向量

    std::vector<GammaMatrix> m_SG;
    GammaMatrix m_GM5;

  public:
    DEPRECATED
    Fopr_CloverTerm() { init("Dirac"); }

    DEPRECATED
    Fopr_CloverTerm(const std::string repr) { init(repr); }

    //! ver.2.0 及之后版本的标准构造函数。
    Fopr_CloverTerm(const Parameters &params) { init(params); }

    ~Fopr_CloverTerm() { tidyup(); }

    void set_parameters(const Parameters &params);

    void set_parameters(const double kappa, const double cSW, const std::vector<int> bc);

    void get_parameters(Parameters &params) const;

    void set_config(Field *U);

    void set_mode(const std::string mode);

    std::string get_mode() const { return m_mode; }

    void mult(Field &v, const Field &f);

    void mult_dag(Field &v, const Field &f);

    void mult_sigmaF(Field &, const Field &);

    void mult_gm5(Field &v, const Field &w);

    void mult_isigma(Field_F &, const Field_F &, const int mu, const int nu);

    int field_nvol() { return m_Nvol; }
    int field_nin() { return 2 * m_Nc * m_Nd; }
    int field_nex() { return 1; }

    //! 返回浮点运算次数。
    double flop_count();

  private:
    void init(const std::string repr);

    void init(const Parameters &params);

    void setup_gamma_matrices();

    void tidyup();

    void set_config_omp(Field *U);

    void set_config_impl(Field *U);

    void set_csw();
    void set_fieldstrength(Field_G &, const int, const int);

    void gm5_dirac(Field &, const Field &);
    void gm5_chiral(Field &, const Field &);

    // 乘以 csw kappa sigma_{mu nu} F_{mu nu}
    // 注意：这里乘的不是 1 - csw kappa sigma_{mu nu} F_{mu nu}
    void mult_csw(Field &, const Field &);
    void mult_csw_dirac(Field &, const Field &);
    void mult_csw_chiral(Field &, const Field &);

    void mult_csw_dirac(Field_F &, const Field_F &);
    void mult_csw_chiral(Field_F &, const Field_F &);

    int sg_index(const int mu, const int nu) { return mu * m_Ndim + nu; }
};
} // namespace Imp 结束

using Fopr_CloverTerm = Imp::Fopr_CloverTerm;

#endif /* FOPR_CLOVERTERM_IMPL_IMP_INCLUDED */
