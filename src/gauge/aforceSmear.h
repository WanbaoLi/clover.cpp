/*!
        @file    aforceSmear.h
        @brief   涂抹算符力计算的模板基类。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef AFORCESMEAR_INCLUDED
#define AFORCESMEAR_INCLUDED

#include "gauge/projection.h"
#include "field/field_G.h"

#include "io/bridgeIO.h"

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! 涂抹算符力计算的基类。

/*!
   涂抹算符力计算的基类。
                                     [28 Dec 2011 H.Matsufuru]
   - 改为模板基类。
                                     [21 Mar 2023 H.Matsufuru]
 */

template <typename AFIELD> class AForceSmear {
  public:
    AForceSmear() {}

    virtual ~AForceSmear() {}

  private:
    // 不可复制
    AForceSmear(const AForceSmear &);
    AForceSmear &operator=(const AForceSmear &);

  public:
    virtual void set_parameters(const Parameters &) = 0;

    virtual void get_parameters(Parameters &) const = 0;

    virtual void force_udiv(Field_G &, const Field_G &, const Field_G &) {}

#ifdef USE_FACTORY
  public:
    typedef AForceSmear *(*ProductCreator)(AProjection<AFIELD> *);
    typedef AForceSmear *(*ProductCreator_params)(AProjection<AFIELD> *, const Parameters &params);

    typedef FactoryTemplate<AForceSmear, ProductCreator> Factory;
    typedef FactoryTemplate<AForceSmear, ProductCreator_params> Factory_params;

    static AForceSmear *New(const IdentifierType &subtype, AProjection<AFIELD> *proj) {
        ProductCreator p = Factory::Find(subtype);
        return p ? (*p)(proj) : 0;
    }

    static AForceSmear *New(const IdentifierType &subtype, AProjection<AFIELD> *proj,
                            const Parameters &params) {
        ProductCreator_params p = Factory_params::Find(subtype);
        return p ? (*p)(proj, params) : 0;
    }

#ifdef USE_FACTORY_AUTOREGISTER
#else
    static bool init_factory();
#endif
#endif
};
#endif
