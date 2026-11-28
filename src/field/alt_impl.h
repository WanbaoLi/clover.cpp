/*!
        @file    alt_impl.h
        @brief   各 IMPL 的对齐大小。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef ALT_IMPL_INCLUDED
#define ALT_IMPL_INCLUDED

enum Impl { CORELIB, SIMD, SIMD2, VECTOR, QXS, ACCEL, OPENACC };

// 各 IMPL 的对齐大小
template <Impl IMPL> constexpr int alignment_size();

#endif
