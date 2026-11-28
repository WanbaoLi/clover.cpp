/*!
        @file    aprojection.h
        @brief   投影到规范群的模板基类。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef APROJECTION_INCLUDED
#define APROJECTION_INCLUDED

#include "field/field_G.h"
#include "runtime/parameters.h"

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! 投影到规范群的投影算符模板基类。

/*!
  该模板类提供到 SU(N) 规范场的投影基类，假定与涂抹算符配合使用。
  - 原始版本                     [07 Apr 2012 H.Matsufuru]
  - 模板基类                     [07 Feb 2023 H.Matsufuru]
*/
template <typename AFIELD> class AProjection {
  public:
    AProjection() {}
    virtual ~AProjection() {}

  private:
    // 不可复制
    AProjection(const AProjection &);
    AProjection &operator=(const AProjection &);

  public:
    //! 投影 V = P[alpha, C, U]
    virtual void project(Field_G &v, const double alpha, const Field_G &C, const Field_G &U) = 0;

    virtual void project(AFIELD &v, const double alpha, const AFIELD &C, const AFIELD &U) {};

    //! 为力计算确定场
    virtual void force_recursive(Field_G &Xi, Field_G &iTheta, const double alpha,
                                 const Field_G &Sigmap, const Field_G &C, const Field_G &U) = 0;

    virtual void set_parameters(const Parameters &param) = 0;

    virtual void get_parameters(Parameters &param) const = 0;

#ifdef USE_FACTORY
  public:
    typedef AProjection *(*ProductCreator)();
    typedef AProjection *(*ProductCreator_params)(const Parameters &);

    typedef FactoryTemplate<AProjection, ProductCreator> Factory;
    typedef FactoryTemplate<AProjection, ProductCreator_params> Factory_params;

    static AProjection *New(const IdentifierType &subtype) {
        ProductCreator p = Factory::Find(subtype);
        return p ? (*p)() : 0;
    }

    static AProjection *New(const IdentifierType &subtype, const Parameters &params) {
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
