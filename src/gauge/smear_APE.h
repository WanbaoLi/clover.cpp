/*!
        @file    smear_APE.h
        @brief   APE 型链接变量涂抹的声明。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef SMEAR_APE_INCLUDED
#define SMEAR_APE_INCLUDED

#include "gauge/smear.h"
#include "gauge/staple_lex.h"
#include "io/bridgeIO.h"
using Bridge::vout;

//! 链接变量的 APE 型涂抹。

/*!
    该类用给定投影算符把链接变量按 APE 型构造涂抹为 SU(N) 群元素。
    参数为 \rho(\mu,\nu)，通常依赖于被修改链接与 staple 的方向。
    显式给出 \rho(\mu,\nu)（std::vector 对象）可作各向异性设置；
    各向同性设置只需一个 double 参数 `rho_uniform'。
    [08 Apr 2012/15 Jul 2012 H.Matsufuru]
    （编码历史将从 trac 恢复。）
    实现 YAML。
    [14 Nov 2012 Y.Namekawa]
                       引入 unique_ptr 以避免内存泄漏。
    [21 Mar 2015 Y.Namekawa]
    应用多线程。
    [07 Jan 2026 H.Matsufuru]
                                    */

class Smear_APE : public Smear {
  public:
    static const std::string class_name;

  private:
    int m_Ndim;                //!< 时空维度
    int m_Nvol;                //!< 时空体积
    std::vector<double> m_rho; //!< 涂抹参数
    Bridge::VerboseLevel m_vl;

    Projection *m_proj; //!< 到群元素的投影器

    Staple_lex *m_staple;

    Field_G *m_ct;
    Field_G *m_ut1;
    Field_G *m_ut2;

  public:
    DEPRECATED
    Smear_APE(Projection *proj) : m_proj(proj) { init(); }

    //! 带参构造函数。
    Smear_APE(Projection *proj, const Parameters &params) : m_proj(proj) { init(params); }

    //! 析构函数。
    ~Smear_APE() { tidyup(); }

    //! 用 Parameters 对象设置参数。
    void set_parameters(const Parameters &params);

    //! 用各向同性参数设置参数。
    void set_parameters(const double rho1);

    //! 用各向异性参数设置参数。
    void set_parameters(const std::vector<double> &rho);

    //! 用 Parameters 对象获取参数。
    void get_parameters(Parameters &params) const;

    //! 对给定规范场做涂抹。
    void smear(Field_G &Usmear, const Field_G &U);

  private:
    //! 用参数初始化。
    void init(const Parameters &params);

    //! 已过时的初始化。
    void init();

    //! 清理收尾。
    void tidyup();

    int index(const int mu, const int nu) { return mu + m_Ndim * nu; }

#ifdef USE_FACTORY
  private:
    static Smear *create_object(Projection *proj) { return new Smear_APE(proj); }

    static Smear *create_object_with_params(Projection *proj, const Parameters &params) {
        return new Smear_APE(proj, params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= Smear::Factory::Register("APE", create_object);
        init &= Smear::Factory_params::Register("APE", create_object_with_params);
        return init;
    }
#endif
};
#endif
