#ifndef CLOVER_SAP_SIMD512_H
#define CLOVER_SAP_SIMD512_H

#if defined(__AVX512F__)
#include <immintrin.h>
#define CLOVER_SAP_SIMD512 1
#elif defined(__ARM_FEATURE_SVE_BITS) && __ARM_FEATURE_SVE_BITS == 512
#include <arm_sve.h>
#define CLOVER_SAP_SIMD512 1
#endif

#if defined(CLOVER_SAP_SIMD512)
namespace SapSimd512 {

#if defined(__AVX512F__)
using Float = __m512;
using Index = __m512i;
using Mask = __mmask16;

inline Mask mask(unsigned bits) { return static_cast<Mask>(bits); }
inline Index index(const unsigned (&values)[16]) { return _mm512_loadu_si512(values); }
inline Float load(const float *p) { return _mm512_load_ps(p); }
inline Float load_masked(Mask active, const float *p) { return _mm512_maskz_loadu_ps(active, p); }
inline Float permute_masked(Mask active, Index i, Float x) {
    return _mm512_maskz_permutexvar_ps(active, i, x);
}
inline void store(float *p, Float x) { _mm512_store_ps(p, x); }
inline Float broadcast(float x) { return _mm512_set1_ps(x); }
inline Float zero() { return _mm512_setzero_ps(); }
inline Float add(Float a, Float b) { return _mm512_add_ps(a, b); }
inline Float sub(Float a, Float b) { return _mm512_sub_ps(a, b); }
inline Float mul(Float a, Float b) { return _mm512_mul_ps(a, b); }
inline Float fma(Float a, Float b, Float c) { return _mm512_fmadd_ps(a, b, c); }
inline Float fnma(Float a, Float b, Float c) { return _mm512_fnmadd_ps(a, b, c); }
inline float sum(Float x) { return _mm512_reduce_add_ps(x); }
#else
typedef svfloat32_t Float __attribute__((arm_sve_vector_bits(512)));
typedef svuint32_t Index __attribute__((arm_sve_vector_bits(512)));
typedef svbool_t Mask __attribute__((arm_sve_vector_bits(512)));

inline Mask mask(unsigned bits) {
    const auto all = svptrue_b32();
    const auto bit = svlsr_u32_x(all, svdup_n_u32(bits), svindex_u32(0, 1));
    return svcmpne_n_u32(all, svand_n_u32_x(all, bit, 1), 0);
}
inline Index index(const unsigned (&values)[16]) { return svld1_u32(svptrue_b32(), values); }
inline Float load(const float *p) { return svld1_f32(svptrue_b32(), p); }
inline Float load_masked(Mask active, const float *p) { return svld1_f32(active, p); }
inline Float permute_masked(Mask active, Index i, Float x) {
    return svsel_f32(active, svtbl_f32(x, i), svdup_n_f32(0));
}
inline void store(float *p, Float x) { svst1_f32(svptrue_b32(), p, x); }
inline Float broadcast(float x) { return svdup_n_f32(x); }
inline Float zero() { return svdup_n_f32(0); }
inline Float add(Float a, Float b) { return svadd_f32_x(svptrue_b32(), a, b); }
inline Float sub(Float a, Float b) { return svsub_f32_x(svptrue_b32(), a, b); }
inline Float mul(Float a, Float b) { return svmul_f32_x(svptrue_b32(), a, b); }
inline Float fma(Float a, Float b, Float c) { return svmla_f32_x(svptrue_b32(), c, a, b); }
inline Float fnma(Float a, Float b, Float c) { return svmls_f32_x(svptrue_b32(), c, a, b); }
inline float sum(Float x) { return svaddv_f32(svptrue_b32(), x); }
#endif

} // namespace SapSimd512
#endif

#endif
