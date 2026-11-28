/*!
        @file    gammaMatrixSet.h

        @brief   Gamma 矩阵集合的基类

        @author  Hideo Matsufuru (matsufuru)
 */

#ifndef GAMMAMATRIXSET_INCLUDED
#define GAMMAMATRIXSET_INCLUDED

#include <cassert>

#include "runtime/commonParameters.h"
#include "math/gammaMatrix.h"

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! Gamma 矩阵集合：基类。

/*!
   本类定义一组 gamma 矩阵。
   当前实现仅适用于 Ndim=4。
   本类只枚举 gamma 矩阵可能的种类，
   具体形式由子类实现虚函数 init_GM() 给出。
                                        [4 Feb 2012 H.Matsufuru]
 */

class GammaMatrixSet {
  protected:
    int m_Nspecies;
    std::vector<GammaMatrix> m_gm;

    Bridge::VerboseLevel m_vl;

  public:
    enum GMspecies {
        UNITY,
        GAMMA1,
        GAMMA2,
        GAMMA3,
        GAMMA4,
        GAMMA5,
        GAMMA51,
        GAMMA52,
        GAMMA53,
        GAMMA54,
        GAMMA15,
        GAMMA25,
        GAMMA35,
        GAMMA45,
        SIGMA12,
        SIGMA23,
        SIGMA31,
        SIGMA41,
        SIGMA42,
        SIGMA43,
        CHARGECONJG
    };

    GammaMatrixSet() : m_vl(CommonParameters::Vlevel()) {
        int Nd = CommonParameters::Nd();

        assert(Nd == 4);
        m_Nspecies = Nd * (Nd + 1) + 1; // 必须为 21。
        m_gm.resize(m_Nspecies);
    }

    virtual ~GammaMatrixSet() {}

  private:
    // 禁止拷贝
    GammaMatrixSet(const GammaMatrixSet &);
    GammaMatrixSet &operator=(const GammaMatrixSet &);

  public:
    virtual void init_GM() = 0;

    GammaMatrix get_GM(GMspecies spec) {
        assert(spec < m_Nspecies);
        return m_gm[spec];
    }

    virtual void print() = 0;

#ifdef USE_FACTORY
  public:
    typedef GammaMatrixSet *(*ProductCreator)();
    typedef FactoryTemplate<GammaMatrixSet, ProductCreator> Factory;

    static GammaMatrixSet *New(const IdentifierType &subtype) {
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
