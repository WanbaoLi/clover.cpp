/*!
    @file    force_F_Clover_Nf2.h
    @brief   Nf=2 Clover 夸克作用量力的计算。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef FORCE_F_CLOVER_NF2_INCLUDED
#define FORCE_F_CLOVER_NF2_INCLUDED

#include "operator/fopr_Clover.h"
#include "force/force_F_Wilson_Nf2.h"
#include "force/force_F_CloverTerm.h"
#include "gauge/staple_lex.h"
#include "io/bridgeIO.h"
using Bridge::vout;

//! Clover 夸克作用量的力计算。

/*!
       目前 gamma 矩阵仅支持 Dirac 表示。
       [28 Dec 2011 H.Matsufuru]
       （编码历史将从 trac 恢复。）
       实现 YAML。
       [14 Nov 2012 Y.Namekawa]
    应用多线程。
    [03 Jan 2026 H.Matsufuru]
*/

class Force_F_Clover_Nf2 : public Force {
public:
    static const std::string class_name;

private:
    int m_Ndim;                  //!< 时空维度
    double m_kappa;              //!< 跃迁参数
    double m_cSW;                //!< clover 系数
    std::vector<int> m_boundary; //!< 边界条件
    std::string m_repr;          //!< gamma 矩阵表示
    Bridge::VerboseLevel m_vl;   //!< 详细输出级别

    Fopr_Clover *m_fopr_c;           //!< 费米子算符
    Force_F_Wilson_Nf2 *m_force_w;   //!< Wilson 费米子力
    Force_F_CloverTerm *m_force_csw; //!< Clover 项力

    Staple_lex *m_staple;

    Field_G *m_force1;
    Field_G *m_force2;
    Field_G *m_Cmu_ud;

    Field_F *m_zeta;
    Field_F *m_eta;

public:
    DEPRECATED
    Force_F_Clover_Nf2() { init("Dirac"); /* 默认 gamma 矩阵表示 */ }

    DEPRECATED
    Force_F_Clover_Nf2(const std::string repr) { init(repr); }

    //! 带参构造函数。
    Force_F_Clover_Nf2(const Parameters &params) { init(params); }

    //! 析构函数
    ~Force_F_Clover_Nf2() { tidyup(); }

    //! 设置 clover 费米子力的参数。
    void set_parameters(const Parameters &params);

    //! 用 Clover 费米子参数设置参数。
    void set_parameters(const double kappa, const double cSW, const std::vector<int> bc);

    //! 获取 clover 费米子力的参数。
    void get_parameters(Parameters &params) const;

    //! 设置规范场组态
    void set_config(Field *U);

    //! 用于涂抹力的递推计算。
    void force_udiv(Field &force, const Field &eta);

    //! 用于涂抹力的递推计算。
    void force_udiv1(Field &force, const Field &zeta, const Field &eta);

    // Same-parity spinors contribute only the local Clover term. Opposite
    // parities contribute only the Wilson hopping term.
    void force_udiv1_hopping(Field &force, const Field &zeta, const Field &eta);
    Force_F_CloverTerm &clover_term() { return *m_force_csw; }

private:
    //! 已过时的初始化。
    void init(const std::string);

    //! 用参数初始化。
    void init(const Parameters &params);

    //! 清理收尾。
    void tidyup();

    //! 设置 clover 费米子力的参数。
    void set_parameters_impl(const Parameters &params);

    //! 用 Clover 费米子参数设置参数。
    void set_parameters_impl(const double kappa, const double cSW, const std::vector<int> bc);

    //! clover 力计算的核心实现。
    void force_udiv1_impl(Field_G &force, const Field_F &zeta, const Field_F &eta);
};
#endif
