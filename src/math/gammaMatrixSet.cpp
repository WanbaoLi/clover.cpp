/*!
        @file    gammaMatrixSet.cpp

        @brief   Gamma 矩阵集合子类的工厂注册

        @author  Hideo Matsufuru (matsufuru)
 */

#include "math/gammaMatrixSet.h"

#ifdef USE_FACTORY

#ifdef USE_FACTORY_AUTOREGISTER
#else
// 为所有子类设置工厂

#include "math/gammaMatrixSet_Dirac.h"
#include "math/gammaMatrixSet_Chiral.h"

bool GammaMatrixSet::init_factory() {
    bool result = true;

    result &= GammaMatrixSet_Dirac::register_factory();
    result &= GammaMatrixSet_Chiral::register_factory();

    return result;
}

#endif /* USE_FACTORY_AUTOREGISTER */

#endif /* USE_FACTORY */
