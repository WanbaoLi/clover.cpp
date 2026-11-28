/*!
        @file    director.h

        @brief   HMC 中常用数据对象的管理者

        @author  Hideo Matsufuru (matsufuru)
 */

#ifndef DIRECTOR_INCLUDED
#define DIRECTOR_INCLUDED

#include "bridge_defs.h"
#include "runtime/commonParameters.h"
#include "runtime/parameters.h"

#include "field/field_G.h"

#include "io/bridgeIO.h"

//! HMC 中常用数据对象的管理者。

/*!
    Director 型类管理那些若由多个对象各自持有则会耗费
    内存和/或计算量的数据。
    例如涂抹后的规范场组态与特征向量。
    该机制主要用于 HMC，也适用于定义涂抹费米子算子等场合。
                                    [28 Dec 2011 H.Matsufuru]
 */

class Director {
  public:
    Director() {}
    virtual ~Director() {}

  private:
    // 禁止拷贝
    Director(const Director &);
    Director &operator=(const Director &);

  public:
    // 链接变量更新时调用。
    virtual void notify_linkv() = 0;

    virtual void set_parameters(const Parameters &params) = 0;

    virtual void get_parameters(Parameters &params) const = 0;

    virtual void set_config(Field *U) = 0;
};
#endif
