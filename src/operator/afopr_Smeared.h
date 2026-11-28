/*!
        @file    afopr_Smeared.h

        @brief  涂抹费米子算符类 AFopr_Smeared 的声明。

        @author  Hideo Matsufuru (matufuru)
*/

#ifndef AFOPR_SMEARED_INCLUDED
#define AFOPR_SMEARED_INCLUDED

#include "operator/afopr.h"
#include "gauge/director_Smear.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 涂抹费米子算符：另一种实现。

/*!
    本类基于给定的基础费米子算符和涂抹 director，构造涂抹费米子算符。
    两者都必须先在本类之外构造好，再传给构造函数。
    涂抹链接变量由调用 set_config() 触发：它先调用 smearing
    director 的 set_config()，再取得涂抹后配置的指针，
    并将其设为基类费米子算符的配置。
    调用 mult() 时，本类只转调基类的 mult()。
                                  [24 Dec 2011 H.Matsufuru]
    引入 unique_ptr 以避免内存泄漏。
                                  [21 Mar 2015 Y.Namekawa]
 */
template <typename AFIELD> class AFopr_Smeared : public AFopr<AFIELD> {
  public:
    static const std::string class_name;

  private:
    Bridge::VerboseLevel m_vl;

    AFopr<AFIELD> *m_fopr;
    Director_Smear *m_dr_smear;

  public:
    //! 构造函数需要 Fopr 与 Director_Smear 对象
    AFopr_Smeared(AFopr<AFIELD> *fopr, Director_Smear *dr_smear)
        : m_vl(CommonParameters::Vlevel()), m_fopr(fopr), m_dr_smear(dr_smear) {}

    AFopr_Smeared(AFopr<AFIELD> *fopr, Director_Smear *dr_smear, const Parameters &params)
        : m_vl(CommonParameters::Vlevel()), m_fopr(fopr), m_dr_smear(dr_smear) {
        set_parameters(params);
    }

    void set_parameters(const Parameters &);

    void get_parameters(Parameters &) const;

    //! 设置原始链接变量的指针
    void set_config(Field *U);

    //! 涂抹费米子算符的乘法
    void mult(AFIELD &v, const AFIELD &f) { m_fopr->mult(v, f); }

    //! 涂抹费米子算符的乘法
    void mult_dag(AFIELD &v, const AFIELD &f) { m_fopr->mult_dag(v, f); }

    //! 涂抹费米子算符的乘法
    void mult(AFIELD &v, const AFIELD &f, const std::string mode) { m_fopr->mult(v, f, mode); }

    //! 涂抹费米子算符的乘法
    void mult_dag(AFIELD &v, const AFIELD &f, const std::string mode) {
        m_fopr->mult_dag(v, f, mode);
    }

    //! 乘以 gamma_5 矩阵。
    void mult_gm5(AFIELD &v, const AFIELD &f) { m_fopr->mult_gm5(v, f); }

    //! 设置费米子算符的模式。
    void set_mode(const std::string mode) { m_fopr->set_mode(mode); }

    //! 是否需要旋量场转换。
    bool needs_convert() { return m_fopr->needs_convert(); }

    //! 旋量场的转换。
    void convert(AFIELD &v, const Field &w) { m_fopr->convert(v, w); }

    //! 旋量场的逆向转换。
    void reverse(Field &v, const AFIELD &w) { m_fopr->reverse(v, w); }

    std::string get_mode() const { return m_fopr->get_mode(); }

    void mult_up(const int mu, AFIELD &v, const AFIELD &w) { m_fopr->mult_up(mu, v, w); }

    void mult_dn(const int mu, AFIELD &v, const AFIELD &w) { m_fopr->mult_dn(mu, v, w); }

    int field_nvol() { return m_fopr->field_nvol(); }
    int field_nin() { return m_fopr->field_nin(); }
    int field_nex() { return m_fopr->field_nex(); }

    //! 返回浮点运算次数。
    double flop_count();

#ifdef USE_FACTORY
  private:
    static AFopr<AFIELD> *create_object(AFopr<AFIELD> *fopr, Director *director) {
        return new AFopr_Smeared(fopr, dynamic_cast<Director_Smear *>(director));
    }

    static AFopr<AFIELD> *create_object_with_params(AFopr<AFIELD> *fopr, Director *director,
                                                    const Parameters &params) {
        return new AFopr_Smeared(fopr, dynamic_cast<Director_Smear *>(director), params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= AFopr<AFIELD>::Factory_fopr_director::Register("Smeared", create_object);
        init &= AFopr<AFIELD>::Factory_fopr_director_params::Register("Smeared",
                                                                      create_object_with_params);
        return init;
    }
#endif
};
#endif
