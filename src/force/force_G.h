/*!
        @file    force_G.h

        @brief   规范力计算基类的声明。

        @author  Yusuke Namekawa (namekawa)


*/

#ifndef FORCE_G_INCLUDED
#define FORCE_G_INCLUDED

#include "field/field_G.h"
#include "runtime/parameters.h"

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! 规范力计算的基类。

/*!
    该类定义规范力计算的接口。
                                       [3 Mar 2016 Y.Namekawa]
*/

class Force_G {
  protected:
    Field_G *m_U;

  public:
    Force_G() : m_U(0) {}

    virtual ~Force_G() {}

  private:
    // 不可复制
    Force_G(const Force_G &);
    Force_G &operator=(const Force_G &);

  public:
    virtual void set_parameters(const Parameters &) = 0;

    virtual void get_parameters(Parameters &) const = 0;

    void set_config(Field *U) { m_U = (Field_G *)U; }

    void set_config(Field_G *U) { m_U = U; }

    virtual void force_core(Field &) = 0;

    virtual void force_core(Field &v, Field *U) {
        set_config(U);
        force_core(v);
    }

    virtual void force_core(Field &v, Field_G *U) {
        set_config(U);
        force_core(v);
    }

#ifdef USE_FACTORY
  public:
    typedef Force_G *(*ProductCreator)();
    typedef Force_G *(*ProductCreator_params)(const Parameters &);

    typedef FactoryTemplate<Force_G, ProductCreator> Factory;
    typedef FactoryTemplate<Force_G, ProductCreator_params> Factory_params;

    static Force_G *New(const IdentifierType &subtype) {
        ProductCreator p = Factory::Find(subtype);

        return p ? (*p)() : 0;
    }

    static Force_G *New(const IdentifierType &subtype, const Parameters &params) {
        ProductCreator_params p = Factory_params::Find(subtype);

        return p ? (*p)(params) : 0;
    }

#ifdef USE_FACTORY_AUTOREGISTER
#else
    static bool init_factory();
#endif
#endif
};
#endif
