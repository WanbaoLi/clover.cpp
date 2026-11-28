/*!
     @file    vsimd_double-inc.h
     @brief   SIMD 后端的双精度基本类型与操作
     @author  Hideo Matsufuru (matufuru)
*/

#ifndef QXS_VSIMD_INCLUDED
#define QXS_VSIMD_INCLUDED

typedef unsigned int uint_t;

typedef struct {
    double v[VLEND];
} Vsimd_t;

typedef struct {
    int v[VLEND];
} Isimd_t;

typedef struct {
    unsigned int v[VLEND];
} Usimd_t;

typedef struct {
    bool v[VLEND];
} svbool_t;

typedef Vsimd_t svreal_t;

typedef Isimd_t svint_t;

typedef Usimd_t svuint_t;

typedef int int_t;

#endif
