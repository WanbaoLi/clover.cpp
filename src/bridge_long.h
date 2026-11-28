/*!
        @file    bridge_long.h

        @brief   Bridge++ 中 long 类型的定义

        @author  Yusuke Namekawa  (namekawa)
 */

#ifndef BRIDGE_LONG_INCLUDED
#define BRIDGE_LONG_INCLUDED

//! Bridge++ 的 long 类型定义

/*!
    本头文件为 Bridge++ 定义 32/64 位机器上使用的 long 类型。
                                   [15 Mar 2018 Y.Namekawa]
    增加按 WORDSIZE 选择系统位宽，感谢 Aoyama 先生
                                   [18 May 2018 Y.Namekawa]
 */

//-- 选择 long 类型
//- 注：size_t 依赖具体环境，不建议使用

#include <cstdint>

#if (__WORDSIZE == 64)
typedef int64_t long_t;
#elif (__WORDSIZE == 32)
#warning 32bit environment may overflow for int variables
typedef int32_t long_t;
#else
#error unknown environment, not 32bit nor 64bit ?
#endif

// 注：Lvol 等变量可能溢出
//   例：Lvol = 256^3 x 128 = 2147483648（max_int = 2147483647）

#endif // BRIDGE_LONG_INCLUDED
