/*!
        @file    fopr_Wilson_eo.h

        @brief  奇偶预条件 Wilson 费米子算符类 Fopr_Wilson_eo 的声明。

        @author  Satoru UEDA (maintailed by H.Matsufuru)
*/

#ifndef FOPR_WILSON_EO_IMPL_IMP_INCLUDED
#define FOPR_WILSON_EO_IMPL_IMP_INCLUDED

#include "operator/fopr_eo.h"
#include "field/index_eo.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 奇偶 Wilson 费米子算符的实现。

/*!
    本类是 Fopr_Wilson_eo 的子类，实现 Wilson 费米子算符的奇偶版本。
    这是 S.Ueda 编写的较直白、易读但较慢的版本 [20 Jun 2012 S.UEDA]。
    实现类已分离出来。
                                     [07 Jul 2014 H.Matsufuru]
    多线程方式有改动，并应用到 mult 以外的方法。
                                     [03 Jul 2021 H.Matsufuru]
 */

namespace Imp {
class Fopr_Wilson_eo : public Fopr_eo {
  public:
    static const std::string class_name;

  private:
    // 输入参数
    double m_kappa;              //!< 跃迁参数
    std::vector<int> m_boundary; //!< 边界条件
    std::string m_repr;          //!< Dirac 矩阵表示
    Bridge::VerboseLevel m_vl;   //!< 输出详细级别

    std::string m_mode; //!< mult 模式。

    // 内部数据成员
    int m_Nc, m_Nd, m_Nvc, m_Ndf;
    int m_Nvol, m_Nvol2, m_Ndim;
    int m_Nx, m_Ny, m_Nz, m_Nt, m_Nx2;

    std::vector<double> m_boundary_each_node; //!< 各节点的边界条件。

    Index_eo m_index;
    Field_G m_Ueo;

    std::vector<int> m_yzt_eo; //!< yzt 宇称
    Field m_v1, m_v2;          //!< 工作场
    Field m_w1, m_w2;          //!< 工作场

    //! 通信缓冲区
    double *vcp1_xp, *vcp2_xp, *vcp1_xm, *vcp2_xm;
    double *vcp1_yp, *vcp2_yp, *vcp1_ym, *vcp2_ym;
    double *vcp1_zp, *vcp2_zp, *vcp1_zm, *vcp2_zm;
    double *vcp1_tp, *vcp2_tp, *vcp1_tm, *vcp2_tm;

  public:
    DEPRECATED
    Fopr_Wilson_eo() { init("Dirac"); }

    DEPRECATED
    Fopr_Wilson_eo(const std::string repr) { init(repr); }

    Fopr_Wilson_eo(const Parameters &params) { init(params); }

    ~Fopr_Wilson_eo() { tidyup(); }

    void set_parameters(const Parameters &params);

    void set_parameters(const double kappa, const std::vector<int> bc);

    void get_parameters(Parameters &params) const;

    void set_config(Field *U);
    void set_config_omp(Field *U);
    void set_config_impl(Field *U);

    void set_mode(const std::string mode);

    std::string get_mode() const { return m_mode; }

    // 奇偶费米子算符相关方法
    void preProp(Field &Be, Field &bo, const Field &b);

    void postProp(Field &x, const Field &xe, const Field &bo);

    void mult(Field &v, const Field &w);

    void mult_dag(Field &v, const Field &w);

    void mult(Field &v, const Field &w, const std::string mode);

    void mult_dag(Field &v, const Field &w, const std::string mode);

    void D(Field &v, const Field &w);
    void Ddag(Field &v, const Field &w);
    void DdagD(Field &v, const Field &w);
    void DDdag(Field &v, const Field &w);
    void H(Field &v, const Field &w);

    // Meo：ieo = 0：even <- odd，1：odd <- even
    void Meo(Field &, const Field &, const int ieo);

    void Mdageo(Field &, const Field &, const int ieo);

    //  void MeoMoe(Field&, const Field&);
    void Meo_gm5(Field &, const Field &, const int ieo);

    void mult_gm5(Field &, const Field &);
    void mult_gm5(Field &);
    void gm5_dirac(Field &, const Field &);
    void gm5_chiral(Field &, const Field &);

    //! 用于力计算的 gamma_5 (1 - gamma_mu) v(x + mu)。
    void gm5p(const int mu, Field &, const Field &v);

    int field_nvol() { return m_Nvol2; }
    int field_nin() { return m_Nvc * m_Nd; }
    int field_nex() { return 1; }

    //! 返回 Meo 的浮点运算次数。
    double flop_count();

  private:
    void init(const std::string);

    void init(const Parameters &);

    void setup();

    void tidyup();

    void Meo_dirac(Field &, const Field &, const int ieo);
    void Meo_chiral(Field &, const Field &, const int ieo);

    void mult_xp(Field &, const Field &, const int ieo);
    void mult_xm(Field &, const Field &, const int ieo);
    void mult_yp(Field &, const Field &, const int ieo);
    void mult_ym(Field &, const Field &, const int ieo);
    void mult_zp(Field &, const Field &, const int ieo);
    void mult_zm(Field &, const Field &, const int ieo);
    void mult_tp_dirac(Field &, const Field &, const int ieo);
    void mult_tm_dirac(Field &, const Field &, const int ieo);
    void mult_tp_chiral(Field &, const Field &, const int ieo);
    void mult_tm_chiral(Field &, const Field &, const int ieo);

#ifdef USE_FACTORY
  private:
    static Fopr *create_object() { return new Fopr_Wilson_eo(); }

    static Fopr *create_object_with_repr(const std::string &repr) {
        return new Fopr_Wilson_eo(repr);
    }

    static Fopr *create_object_with_params(const Parameters &params) {
        return new Fopr_Wilson_eo(params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= Fopr::Factory_noarg::Register("Wilson_eo/Imp", create_object);
        init &= Fopr::Factory_string::Register("Wilson_eo/Imp", create_object_with_repr);
        init &= Fopr::Factory_params::Register("Wilson_eo/Imp", create_object_with_params);
        return init;
    }
#endif
};
} // namespace Imp 结束

using Fopr_Wilson_eo = Imp::Fopr_Wilson_eo;

#endif /* FOPR_WILSON_EO_IMPL_IMP_INCLUDED */
