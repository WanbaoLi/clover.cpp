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

      // 偶奇费米子算符的方法
      virtual void preProp(Field&, Field&, const Field&)        = 0;
      virtual void postProp(Field&, const Field&, const Field&) = 0;

      //! 设置指向规范场配置的指针。
      virtual void set_config(Field *) = 0;

      //! \brief 将费米子算符作用于给定场（第 2 个参数），
      //   并把结果场写入第 1 个参数。
      virtual void mult(Field&, const Field&) {}

      //! mult(Field&, const Field&) 的厄米共轭。
      virtual void mult_dag(Field&, const Field&) {}

      //! \brief 如有必要，设置乘法模式。
      //!  这里的默认实现只是为了避免无关的调用。
      virtual void set_mode(const std::string mode)
      {
        vout.general(m_vl, "Fopr_eo: set_mode not implemented.\n");
      }

      std::string get_mode() const
      {
        vout.general(m_vl, "Fopr_eo: get_mode not implemented.\n");
        return std::string();
      }

      //! 返回定义该费米子算符所用的体积。
      virtual int field_nvol() = 0;

      //! 返回定义该费米子算符所用的在位自由度（d.o.f.）。
      virtual int field_nin() = 0;

      //! 返回定义该费米子算符所用的外部自由度（d.o.f.）。
      virtual int field_nex() = 0;
    };
*/

#endif
