/*!
        @file    forceSmear_APE.h
        @brief   APE 涂抹费米子力的递推计算。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef FORCESMEAR_APE_INCLUDED
#define FORCESMEAR_APE_INCLUDED

#include "gauge/forceSmear.h"
#include "field/shiftField_lex.h"
#include "gauge/projection.h"
#include "gauge/smear_APE.h"
#include "io/bridgeIO.h"
using Bridge::vout;

//! APE 涂抹费米子力的递推计算。

/*!
    APE 涂抹费米子力的递推计算。
                                [08 Apr 2012 H.Matsufuru]
    实现 YAML。
    [14 Nov 2012 Y.Namekawa]
                                引入 unique_ptr 以避免内存泄漏。
    [21 Mar 2015 Y.Namekawa]
 应用多线程。
 [10 Jun 2026 H.Matsufuru]
 */

class ForceSmear_APE : public ForceSmear {
  public:
    static const std::string class_name;

  private:
    int m_Ndim, m_Nvol; //!< 时空维度与体积
    std::vector<double> m_rho;
    Bridge::VerboseLevel m_vl;

    Projection *m_proj;

    ShiftField_lex *m_shift;

    std::vector<Field_G> m_U;
    std::vector<Field_G> m_iTheta;

    Field_G *m_v1;
    Field_G *m_v2;
    Field_G *m_vt1;
    Field_G *m_vt2;
    Field_G *m_vt3;

    Field_G *m_ct1;
    Field_G *m_ct2;
    Field_G *m_xi;

  public:
    ForceSmear_APE(Projection *proj, const Parameters &params) : m_proj(proj) { init(params); }

    ~ForceSmear_APE() { tidyup(); }

    // 用 Parameters 对象设置参数。
    void set_parameters(const Parameters &params);

    // 用均匀涂抹参数设置参数。
    void set_parameters(const double rho1);

    // 用各向异性涂抹参数设置参数。
    void set_parameters(const std::vector<double> &rho);

    // 用 Parameters 对象获取参数。
    void get_parameters(Parameters &params) const;

    // 力计算。
    void force_udiv(Field_G &Sigma, const Field_G &Sigma_p, const Field_G &U);

  private:
    void init(const Parameters &params);

    void tidyup();

    int index(int mu, int nu) { return (mu + nu * m_Ndim); }

    void force_each(Field_G &, const Field_G &, const Field_G &, const Field_G &, const Field_G &,
                    const int mu, const int nu);

    void staple(Field_G &, const Field_G &, const Field_G &, const int mu, const int nu);

#ifdef USE_FACTORY
  private:
    static ForceSmear *create_object_with_params(Projection *proj, const Parameters &params) {
        return new ForceSmear_APE(proj, params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= ForceSmear::Factory_params::Register("APE", create_object_with_params);
        return init;
    }
#endif
};
#endif
