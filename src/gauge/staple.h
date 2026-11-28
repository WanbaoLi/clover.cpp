/*!
        @file    staple.h

        @brief   staple 构造的基类。

        @author  Yusuke Namekawa (namekawa)


*/

#ifndef STAPLE_INCLUDED
#define STAPLE_INCLUDED

#include "runtime/parameters.h"
#include "field/field_G.h"

#include "io/bridgeIO.h"

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! staple 构造的基类。

/*!
    该类定义 Staple 型类的接口。
                                    [24 Jan 2017 Y.Namekawa]
 */

class Staple {
  public:
    Staple() {}
    virtual ~Staple() {}

  private:
    // 不可复制
    Staple(const Staple &);
    Staple &operator=(const Staple &);

  public:
    //! 设置参数。
    virtual void set_parameters(const Parameters &params) = 0;

    //! 获取参数。
    virtual void get_parameters(Parameters &params) const = 0;

    //! 构造 mu-nu 平面中的上 staple。
    virtual void upper(Field_G &, const Field_G &, const int mu, const int nu) = 0;

    //! 构造 mu-nu 平面中的下 staple。
    virtual void lower(Field_G &, const Field_G &, const int mu, const int nu) = 0;

    //! 构造 mu 方向的 staple（对 nu 方向求和）。
    virtual void staple(Field_G &, const Field_G &, const int mu) = 0;

    //! 计算 plaquette 值。
    virtual double plaquette(const Field_G &) = 0;

    //! 计算空间 plaquette 值。
    virtual double plaq_s(const Field_G &) = 0;

    //! 计算时间方向 plaquette 值。
    virtual double plaq_t(const Field_G &) = 0;

#ifdef USE_FACTORY
  public:
    typedef Staple *(*ProductCreator)();
    typedef FactoryTemplate<Staple, ProductCreator> Factory;

    static Staple *New(const IdentifierType &subtype) {
        ProductCreator p = Factory::Find(subtype);

        return p ? (*p)() : 0;
    }

#ifdef USE_FACTORY_AUTOREGISTER
#else
    static bool init_factory();
#endif
#endif
};
#endif
