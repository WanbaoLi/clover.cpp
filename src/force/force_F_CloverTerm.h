/*!
    @file    force_F_CloverTerm.h
    @brief   Clover 项力的计算。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef FORCE_F_CLOVERTERM_INCLUDED
#define FORCE_F_CLOVERTERM_INCLUDED

#include "force/force_F.h"
#include "force/tensorProd.h"
#include "operator/fopr_CloverTerm.h"
#include "field/shiftField_lex.h"
#include "gauge/staple_lex.h"
#include "io/bridgeIO.h"
using Bridge::vout;

//! Clover 费米子中 clover 项的力计算。

/*!
       该类计算 clover 项对 Clover 费米子作用量的贡献。
       [28 Dec 2011 H.Matsufuru]
                                   实现 YAML。
       [14 Nov 2012 Y.Namekawa]
       应用多线程。
    [03 Jan 2026 H.Matsufuru]
*/

class Force_F_CloverTerm : public Force {
public:
    static const std::string class_name;

private:
    int m_Ndim;                  //!< 时空维度
    double m_kappa;              //!< 跃迁参数
    double m_cSW;                //!< clover 系数
    std::vector<int> m_boundary; //!< 边界条件
    Bridge::VerboseLevel m_vl;   //!< 详细输出级别

    std::string m_repr; //!< gamma 矩阵表示

    Fopr_CloverTerm *m_fopr_csw; //!< 费米子算符

    Field_G *m_Cud; //!< 用于力计算

    ShiftField_lex *m_shift; //!< 场移位器
    Staple_lex *m_staple;    //!< staple 构造器

    Field_F *m_eta;
    Field_F *m_zeta;

    Field_G *m_force1;
    Field_G *m_force2;

    Field_G *m_Ut1;
    Field_G *m_Ut2;
    Field_G *m_Unu;

    Field_F *m_eta2;
    Field_F *m_eta3;
    Field_F *m_zeta_mu;
    Field_F *m_U_zeta_mu;

    Field_F *m_vt1;
    Field_F *m_vt2;
    Field_F *m_vt3;
    Field_F *m_vt4;

public:
    //! 构造函数
    DEPRECATED
    Force_F_CloverTerm() { init("Dirac"); /* 默认 gamma 矩阵表示 */ }

    DEPRECATED
    Force_F_CloverTerm(const std::string repr) { init(repr); }

    Force_F_CloverTerm(const Parameters &params) { init(params); }

    //! 析构函数
    ~Force_F_CloverTerm() { tidyup(); }

    //! 设置 clover 费米子力的参数。
    void set_parameters(const Parameters &params);

    //! 用 Clover 费米子参数设置参数。
    void set_parameters(const double kappa, const double cSW, const std::vector<int> bc);

    //! 获取 clover 费米子力的参数。
    void get_parameters(Parameters &params) const;

    //! 设置规范场组态
    void set_config(Field *U);

    //! 确定 Clover 费米子的力。
    void force_core(Field &force, const Field &eta); // 覆盖默认实现

    //! 用于涂抹力的递推计算。
    void force_udiv(Field &force, const Field &eta);

    //! 用于涂抹力的递推计算。
    void force_udiv1(Field &force, const Field &zeta, const Field &eta);

    // Accumulate one color tensor per unordered Clover plane.
    void accumulate_tensor(Field_G &tensor, const Field_F &zeta, const Field_F &eta, double weight);
    void add_tensor_force(Field_G &force, const Field_G &tensor);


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

    //! 设置力计算的构建组件。
    void set_component();

    int index_dir(const int mu, const int nu) { return mu + m_Ndim * nu; }
};
#endif
