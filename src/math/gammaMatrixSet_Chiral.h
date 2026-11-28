/*!
        @file    gammaMatrixSet_Chiral.h

        @brief   手征表示的 Gamma 矩阵集合

        @author  Hideo Matsufuru  (matsufuru)
 */

#ifndef GAMMAMATRIXSET_CHIRAL_INCLUDED
#define GAMMAMATRIXSET_CHIRAL_INCLUDED

#include "math/gammaMatrixSet.h"

//! Gamma 矩阵集合：手征表示。

/*!
                                        [4 Feb 2012 H.Matsufuru]
 */

class GammaMatrixSet_Chiral : public GammaMatrixSet {
  public:
    static const std::string class_name;

  public:
    GammaMatrixSet_Chiral() { init_GM(); }

    void print();

  private:
    void init_GM();

#ifdef USE_FACTORY
  private:
    static GammaMatrixSet *create_object() { return new GammaMatrixSet_Chiral(); }

  public:
    static bool register_factory() {
        return GammaMatrixSet::Factory::Register("Chiral", create_object);
    }
#endif
};
#endif
