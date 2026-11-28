/*!
        @file    action.h

        @brief   HMC 作用量类族的基类。

        @author  Hideo Matsufuru (matsufuru)


*/

#ifndef ACTION_INCLUDED
#define ACTION_INCLUDED

#include "field/field_G.h"
#include "runtime/randomNumbers.h"
#include "runtime/parameters.h"
#include "io/bridgeIO.h"

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! HMC 作用量类族的基类。

/*!
   该类定义 Action 型类的接口。
                                   [28 Dec 2011 H.Matsufuru]
   引入工厂。
 [21 Mar 2015 Y.Namekawa]
 */

class Action {
  public:
    Action() {}

    virtual ~Action() {}

  private:
    // 不可复制
    Action(const Action &);
    Action &operator=(const Action &);

  public:
    virtual void set_parameters(const Parameters &param) = 0;

    virtual void get_parameters(Parameters &param) const = 0;

    //! 设置指向规范场组态的指针。
    virtual void set_config(Field *U) = 0;

    //! Langevin 步。
    virtual double langevin(RandomNumbers *) = 0;

    //! 计算该作用量项的哈密顿量。
    virtual double calcH() = 0;

    //! 返回用于分子动力学更新共轭动量的力。
    // virtual const Field force() = 0;
    virtual void force(Field &) = 0;

    virtual void force(Field &v, Field &U) {
        set_config(&U);
        force(v);
    }

#ifdef USE_FACTORY
  public:
    typedef Action *(*ProductCreator)();
    typedef Action *(*ProductCreator_params)(const Parameters &);

    typedef FactoryTemplate<Action, ProductCreator> Factory;
    typedef FactoryTemplate<Action, ProductCreator_params> Factory_params;

    static Action *New(const IdentifierType &subtype) {
        ProductCreator p = Factory::Find(subtype);
        return p ? (*p)() : 0;
    }

    static Action *New(const IdentifierType &subtype, const Parameters &params) {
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
