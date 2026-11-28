/*!
        @file    gammaMatrixSet_Dirac.h

        @brief   Dirac 表示的 Gamma 矩阵集合

        @author  Hideo Matsufuru  (matsufuru)
 */

#ifndef GAMMAMATRIXSET_DIRAC_INCLUDED
#define GAMMAMATRIXSET_DIRAC_INCLUDED

#include "math/gammaMatrixSet.h"

//! Gamma 矩阵集合：Dirac 表示。

/*!
                                        [4 Feb 2012 H.Matsufuru]
 */
class GammaMatrixSet_Dirac : public GammaMatrixSet {
  public:
    static const std::string class_name;

  public:
    GammaMatrixSet_Dirac() { init_GM(); }

    void print();

  private:
    void init_GM();

#ifdef USE_FACTORY
  private:
    static GammaMatrixSet *create_object() { return new GammaMatrixSet_Dirac(); }

  public:
    static bool register_factory() {
        return GammaMatrixSet::Factory::Register("Dirac", create_object);
    }
#endif
};
#endif
