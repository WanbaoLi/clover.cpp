/*!
        @file    fopr_eo.h

        @brief  奇偶预条件费米子算符基类 Fopr_eo 的接口声明。

        @author  Satoru Ueda  (sueda)
*/

#ifndef FOPR_EO_INCLUDED
#define FOPR_EO_INCLUDED

// #include "operator/fopr.h"
#include "operator/afopr_eo.h"
#include "field/field.h"
#include "operator/fopr.h"

//! 费米子算符族的基类。

/*!
    在 Bridge-OF 中，费米子算符指把场变换为另一个场的算符，
    与具体物理形式无关。
    本类定义费米子算符的接口。
    目前，mult(v,w) 与 mult_dag(v,w) 这两个返回 void 的函数
    并非纯虚函数，因为有些子类尚未实现。
                          [20 Dec 2011  H.Matsufuru]
    引入 unique_ptr 以避免内存泄漏。
                          [21 Mar 2015  Y.Namekawa]
*/

typedef AFopr_eo<Field> Fopr_eo;

/*
class Fopr_eo : public Fopr
{
 public:
  virtual ~Fopr_eo() {}

  // methods for even odd fermion operator
  virtual void preProp(Field&, Field&, const Field&)        = 0;
  virtual void postProp(Field&, const Field&, const Field&) = 0;

  //! setting pointer to the gauge configuration.
  virtual void set_config(Field *) = 0;

  //! \brief multiplies fermion operator to a given field (2nd argument)
  //   and set the resultant field to the 1st argument.
  virtual void mult(Field&, const Field&) {}

  //! hermitian conjugate of mult(Field&, const Field&).
  virtual void mult_dag(Field&, const Field&) {}

  //! \brief setting the mode of multiplication if necessary.
  //!  Default implementation here is just to avoid irrelevant call.
  virtual void set_mode(const std::string mode)
  {
    vout.general(m_vl, "Fopr_eo: set_mode not implemented.\n");
  }

  std::string get_mode() const
  {
    vout.general(m_vl, "Fopr_eo: get_mode not implemented.\n");
    return std::string();
  }

  //! returns the volume for which the fermion operator is defined.
  virtual int field_nvol() = 0;

  //! returns the on-site d.o.f. for which the fermion operator is defined.
  virtual int field_nin() = 0;

  //! returns the external d.o.f. for which the fermion operator is defined.
  virtual int field_nex() = 0;
};
*/

#endif
