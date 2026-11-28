/*!
        @file    afopr_eo.h

        @brief  奇偶预条件费米子算符基类 AFopr_eo 的声明。

        @author  Satoru Ueda  (sueda)
*/

#ifndef AFOPR_EO_INCLUDED
#define AFOPR_EO_INCLUDED

#include "operator/afopr.h"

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

template <typename AFIELD> class AFopr_eo : public AFopr<AFIELD> {
  protected:
    static const std::string class_name;

  public:
    virtual ~AFopr_eo() {}

    // 奇偶费米子算符相关方法
    virtual void preProp(AFIELD &, AFIELD &, const AFIELD &) = 0;
    virtual void postProp(AFIELD &, const AFIELD &, const AFIELD &) = 0;

    //! 设置规范场配置的指针。
    virtual void set_config(Field *) = 0;

    //! \brief 将费米子算符作用于给定场（第二个参数）
    //   并把结果场存入第一个参数。
    virtual void mult(AFIELD &, const AFIELD &) {}

    //! mult(Field&, const Field&) 的厄米共轭。
    virtual void mult_dag(AFIELD &, const AFIELD &) {}

    virtual void mult(AFIELD &, const AFIELD &, const std::string) {}

    virtual void mult_dag(AFIELD &, const AFIELD &, const std::string) {}

    //! \brief 必要时设置乘法模式。
    //!  这里的默认实现仅用于避免无关调用。
    virtual void set_mode(const std::string mode) {
        vout.general("AFopr_eo: set_mode not implemented.\n");
    }

    std::string get_mode() const {
        vout.general("AFopr_eo: get_mode not implemented.\n");
        return std::string();
    }

    //! 返回费米子算符定义所在的体积。
    virtual int field_nvol() = 0;

    //! 返回费米子算符定义处的格点内自由度。
    virtual int field_nin() = 0;

    //! 返回费米子算符定义处的外部自由度。
    virtual int field_nex() = 0;
};
#endif
