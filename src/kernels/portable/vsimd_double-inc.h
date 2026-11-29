/*!
    @file    vsimd_double-inc.h
    @brief   SIMD 后端的双精度基本类型与向量寄存器定义（支持 AVX-512 向量化）
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef QXS_VSIMD_INCLUDED
#define QXS_VSIMD_INCLUDED

#include <cstring>

typedef unsigned int uint_t;

typedef double vreal_t __attribute__((vector_size(sizeof(double) * VLEND)));
typedef long long vmask_t __attribute__((vector_size(sizeof(long long) * VLEND)));

typedef struct alignas(sizeof(double) * VLEND) {
    union {
        double v[VLEND];
        vreal_t vec;
    };
} Vsimd_t;

typedef struct alignas(sizeof(int) * VLEND) {
    int v[VLEND];
} Isimd_t;

typedef struct alignas(sizeof(unsigned int) * VLEND) {
    unsigned int v[VLEND];
} Usimd_t;

typedef struct alignas(sizeof(long long) * VLEND) {
    union {
        long long v[VLEND];
        vmask_t vec;
    };
} svbool_t;

typedef Vsimd_t svreal_t;
typedef Isimd_t svint_t;
typedef Usimd_t svuint_t;
typedef int int_t;

#endif
