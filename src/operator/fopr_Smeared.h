/*!
        @file    fopr_Smeared.h
        @brief  涂抹费米子算符类 Fopr_Smeared 的声明。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef FOPR_SMEARED_INCLUDED
#define FOPR_SMEARED_INCLUDED

#include "operator/afopr_Smeared.h"
#include "field/field.h"
// #include "gauge/director_Smear.h"
#include "io/bridgeIO.h"
using Bridge::vout;

//! 涂抹费米子算符。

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

typedef AFopr_Smeared<Field> Fopr_Smeared;

/*
class Fopr_Smeared : public Fopr
{
 public:
  static const std::string class_name;

 private:
  Bridge::VerboseLevel m_vl;

  Fopr *m_fopr;
  Director_Smear *m_dr_smear;

 public:
  //! constructor requires Fopr and Director_Smear objects
  Fopr_Smeared(Fopr *fopr, Director_Smear *dr_smear)
    : m_vl(CommonParameters::Vlevel()), m_fopr(fopr), m_dr_smear(dr_smear) {}

  Fopr_Smeared(Fopr *fopr, Director_Smear *dr_smear, const Parameters& params)
    : m_vl(CommonParameters::Vlevel()), m_fopr(fopr), m_dr_smear(dr_smear)
  {
    set_parameters(params);
  }

  void set_parameters(const Parameters&);

  void get_parameters(Parameters&) const;

  //! set pointer to original thin link variable
  void set_config(Field *U);

  //! multiply smeared fermion operator
  void mult(Field& v, const Field& f)
  {
    m_fopr->mult(v, f);
  }

  //! multiply smeared fermion operator
  void mult_dag(Field& v, const Field& f)
  {
    m_fopr->mult_dag(v, f);
  }

  //! set the mode of fermion operator
  void set_mode(const std::string mode)
  {
    m_fopr->set_mode(mode);
  }

  std::string get_mode() const
  {
    return m_fopr->get_mode();
  }

  void mult_up(const int mu, Field& v, const Field& w)
  {
    m_fopr->mult_up(mu, v, w);
  }

  void mult_dn(const int mu, Field& v, const Field& w)
  {
    m_fopr->mult_dn(mu, v, w);
  }

  int field_nvol() { return m_fopr->field_nvol(); }
  int field_nin() { return m_fopr->field_nin(); }
  int field_nex() { return m_fopr->field_nex(); }

  //! this returns the number of floating point operations.
  double flop_count();

#ifdef USE_FACTORY
 private:
  static Fopr *create_object(Fopr *fopr, Director *director)
  {
    return new Fopr_Smeared(fopr, dynamic_cast<Director_Smear *>(director));
  }

  static Fopr *create_object_with_params(Fopr *fopr, Director *director, const Parameters& params)
  {
    return new Fopr_Smeared(fopr, dynamic_cast<Director_Smear *>(director), params);
  }

 public:
  static bool register_factory()
  {
    bool init = true;
    init &= Fopr::Factory_fopr_director::Register("Smeared", create_object);
    // init &= Fopr::Factory_fopr_director_params::Register("Smeared", create_object_with_params);
    return init;
  }
#endif


};

*/
#endif
