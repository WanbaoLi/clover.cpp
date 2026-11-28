/*!
        @file    fopr_Clover.h

        @brief  Clover 费米子算符类 Fopr_Clover 的声明。

        @author  Hideo Matsufuru (matufuru)
*/

#ifndef FOPR_CLOVER_INCLUDED
#define FOPR_CLOVER_INCLUDED

#include "operator/fopr_Wilson.h"
#include "operator/fopr_CloverTerm.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! Clover 费米子算符。

/*!
    本类实现 clover（改进 Wilson）费米子算符。
    Wilson 核与 clover 项分别在别的类中实现，本类以对象形式持有它们。
    （修订 645 之后实现方式有改动：此前 clover 项是在本类内实现的。）
    `mode' 决定调用 mult 或 mult_dag 时相乘的是 D、Ddag、H、DdagD 中的哪一个。
       [first ver. 24 Dec 2011/ modified 28 Aug 2012 H.Matsufuru]
    （编码历史可从 trac 恢复。）
    YAML 已实现。                 [14 Nov 2012 Y.Namekawa]
    引入 unique_ptr 以避免内存泄漏
                                         [21 Mar 2015 Y.Namekawa]
    为 ver.2.0 做了修改。
                                        [04 Dec 2021 H.Matsufuru]
 */

class Fopr_Clover : public Fopr {
  public:
    static const std::string class_name;

  private:
    double m_kappa;              //!< 跃迁参数
    double m_cSW;                //!< clover 系数
    std::vector<int> m_boundary; //!< 边界条件
    std::string m_repr;          //!< gamma 矩阵表示
    Bridge::VerboseLevel m_vl;   //!< 输出详细级别

    std::string m_mode; //!<  乘法模式

    // 内部数据成员
    int m_Nc, m_Nd, m_NinF; //!< 内部参数
    int m_Nvol, m_Ndim;     //!< 内部参数

    Fopr_Wilson *m_fopr_w;       //!< Wilson 费米子核
    Fopr_CloverTerm *m_fopr_csw; //!< Clover 项算符
    const Field_G *m_U;          //!< 规范场配置（指针）

    Field m_v1, m_v2; //!< 工作场。

    bool m_is_initial_step; //!< 避免重复设置

  public:
    DEPRECATED
    Fopr_Clover() { init("Dirac"); }

    DEPRECATED
    Fopr_Clover(const std::string repr) { init(repr); }

    Fopr_Clover(const Parameters &params) { init(params); }

    ~Fopr_Clover() { tidyup(); }

    void set_parameters(const Parameters &params);

    void set_parameters(const double kappa, const double cSW, const std::vector<int> bc);

    void get_parameters(Parameters &params) const;

    void set_config(Field *U);

    void set_mode(const std::string mode);

    std::string get_mode() const { return m_mode; }

    void mult(Field &v, const Field &f);

    void mult_dag(Field &v, const Field &f);

    void D(Field &, const Field &);
    void Ddag(Field &, const Field &);
    void DdagD(Field &, const Field &);
    void DDdag(Field &, const Field &);
    void H(Field &, const Field &);

    void mult_gm5(Field &v, const Field &w);

    void mult_up(const int mu, Field &v, const Field &w);

    void mult_dn(const int mu, Field &v, const Field &w);

    void mult_isigma(Field_F &, const Field_F &, const int mu, const int nu);

    int field_nin() { return 2 * m_Nc * m_Nd; }
    int field_nvol() { return m_Nvol; }
    int field_nex() { return 1; }

    //! 返回浮点运算次数。
    double flop_count();

  private:
    void init(const std::string repr);

    void init(const Parameters &params);

    void setup();

    void tidyup();

#ifdef USE_FACTORY
  private:
    static Fopr *create_object() { return new Fopr_Clover(); }

    static Fopr *create_object_with_arg(const std::string &repr) { return new Fopr_Clover(repr); }

    static Fopr *create_object_with_params(const Parameters &params) {
        return new Fopr_Clover(params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= Fopr::Factory_noarg::Register("Clover", create_object);
        init &= Fopr::Factory_string::Register("Clover", create_object_with_arg);
        init &= Fopr::Factory_params::Register("Clover", create_object_with_params);
        return init;
    }
#endif
};
#endif
