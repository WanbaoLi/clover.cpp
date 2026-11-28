/*!
        @file    asmear.h
        @brief   链接变量涂抹的模板基类。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef ASMEAR_INCLUDED
#define ASMEAR_INCLUDED

#include "gauge/aprojection.h"
#include "io/bridgeIO.h"

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! 链接变量涂抹的模板基类。

/*!
   该模板类提供涂抹的基类。
- 原始版本                     [28 Dec 2011 H.Matsufuru]
   - 模板基类                     [20 Feb 2023 H.Matsufuru]
   */

template <typename AFIELD> class ASmear {
  public:
    ASmear() {}
    virtual ~ASmear() {}

  private:
    ASmear(const ASmear &);
    ASmear &operator=(const ASmear &);

  public:
    virtual void smear(Field_G &, const Field_G &) = 0;

    virtual void set_parameters(const Parameters &) = 0;

    virtual void get_parameters(Parameters &) const = 0;

#ifdef USE_FACTORY
  public:
    typedef ASmear *(*ProductCreator)(AProjection<AFIELD> *);
    typedef ASmear *(*ProductCreator_params)(AProjection<AFIELD> *, const Parameters &);

    typedef FactoryTemplate<ASmear, ProductCreator> Factory;
    typedef FactoryTemplate<ASmear, ProductCreator_params> Factory_params;

    static ASmear *New(const IdentifierType &subtype, AProjection<AFIELD> *proj) {
        ProductCreator p = Factory::Find(subtype);
        return p ? (*p)(proj) : 0;
    }

    static ASmear *New(const IdentifierType &subtype, AProjection<AFIELD> *proj,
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
