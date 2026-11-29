/*!
    @file    vsimd_float-inc.h
    @brief   SIMD 后端的单精度基本类型与向量寄存器定义（支持 GCC 向量化）
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef QXS_VSIMD_INCLUDED
#define QXS_VSIMD_INCLUDED

#include <cstring>

typedef unsigned int uint_t;

typedef float vreal_t __attribute__((vector_size(sizeof(float) * VLENS)));
typedef int vmask_t __attribute__((vector_size(sizeof(int) * VLENS)));

typedef struct alignas(sizeof(float) * VLENS) {
    union {
        float v[VLENS];
        vreal_t vec;
    };
} Vsimd_t;

typedef struct alignas(sizeof(int) * VLENS) {
    int v[VLENS];
} Isimd_t;

typedef struct alignas(sizeof(unsigned int) * VLENS) {
    unsigned int v[VLENS];
} Usimd_t;

typedef struct alignas(sizeof(int) * VLENS) {
    union {
        int v[VLENS];
        vmask_t vec;
    };
} svbool_t;

typedef Vsimd_t svreal_t;
typedef Isimd_t svint_t;
typedef Usimd_t svuint_t;
typedef int int_t;

#endif
