/*!
    @file    force_F_Wilson_Nf2.h
    @brief   Nf=2 Wilson 费米子力的计算。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef FORCE_F_WILSON_NF2_INCLUDED
#define FORCE_F_WILSON_NF2_INCLUDED

#include <string>
#include <vector>

#include "force/force_F.h"
#include "operator/fopr_Wilson.h"
#include "field/field_F.h"
#include "io/bridgeIO.h"
using Bridge::vout;

//! 标准 Wilson 费米子算符的力

/*!
       该类计算标准 Wilson 费米子的力。
       构造时以控制字符串 "Dirac"（默认）或 "Chiral" 给出 gamma 矩阵表示，
       用于构造 Fopr_Wilson 实例。
       [23 Dec 2011 H.Matusfuru]
                                        实现 YAML。
       [14 Nov 2012 Y.Namekawa]
       应用多线程。
    [05 Jan 2026 H.Matsufuru]
*/

class Force_F_Wilson_Nf2 : public Force {
public:
    static const std::string class_name;

private:
    double m_kappa;              //!< 跃迁参数
    std::vector<int> m_boundary; //!< 边界条件
    std::string m_repr;          //!< gamma 矩阵表示
    Bridge::VerboseLevel m_vl;   //!< 详细输出级别

    Fopr_Wilson *m_fopr_w; //!< 费米子算符

    Field_F *m_zeta;
    Field_F *m_eta;
    Field_F *m_eta2;
    Field_F *m_eta3;

    Field_G *m_force1;

public:
    DEPRECATED
    Force_F_Wilson_Nf2() { init("Dirac"); }

    DEPRECATED
    Force_F_Wilson_Nf2(const std::string repr) { init(repr); }

    //! 带参构造函数。
    Force_F_Wilson_Nf2(const Parameters &params) { init(params); }

    //! 析构函数。
    ~Force_F_Wilson_Nf2() { tidyup(); }

    void set_parameters(const Parameters &params);

    void set_parameters(const double kappa, const std::vector<int> bc);

    void get_parameters(Parameters &params) const;

    void set_config(Field *U);

    void force_udiv(Field &force, const Field &eta);

    void force_udiv1(Field &force, const Field &zeta, const Field &eta);

private:
    //! 标准初始化。
    void init(const Parameters &params);

    //! 已过时的初始化（待废弃）。
    void init(const std::string repr);

    //! 清理收尾。
    void tidyup();

    //! 用 Parameters 设置参数，不做参数传播。
    void set_parameters_impl(const Parameters &params);

    //! 用数值设置参数，不做参数传播。
    void set_parameters_impl(const double kappa, const std::vector<int> bc);

    //! 力计算的实现。
    void force_udiv1_impl(Field_G &force, const Field_F &zeta, const Field_F &eta);
};
#endif
