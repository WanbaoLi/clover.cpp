/*!
        @file    bridge_defs.h

        @brief   全局枚举、方向标签等基础定义

        @author  Tatsumi Aoyama  (aoym)
 */

#ifndef DEFS_INCLUDED
#define DEFS_INCLUDED

#include <string>

// 调试用
// #define LOG printf(">>> %s\n", __PRETTY_FUNCTION__)
#define LOG

// 方向标签
enum Direction { XDIR = 0, YDIR = 1, ZDIR = 2, TDIR = 3, WDIR = 4 };

enum ForwardBackward {
    Forward = 1,  // +mu
    Backward = -1 // -mu
};

namespace Element_type {
enum type { REAL = 1, COMPLEX = 2 };
}

// restrict 关键字
#ifdef __GNUC__
#define RESTRICT __restrict__
#else
#ifdef PC_NVIDIA
#define RESTRICT restrict
#endif
#endif

#endif /* DEFS_INCLUDED */
