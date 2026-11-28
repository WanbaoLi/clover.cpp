/*!
        @file    complexTraits.h
        @brief   复数类型特性（traits）定义
        @author  Hideo Matsufuru (matufuru)
 */

#ifndef COMPLEX_TRAITS_INCLUDED
#define COMPLEX_TRAITS_INCLUDED

#include "bridge_complex.h"

template <typename REALTYPE> class ComplexTraits;

template <> class ComplexTraits<double> {
  public:
    typedef dcomplex complex_t;
};

template <> class ComplexTraits<float> {
  public:
    typedef fcomplex complex_t;
};

#endif
