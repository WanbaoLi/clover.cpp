/*!
        @file    define_params.h
        @brief   QXS 分支的编译期参数与预处理开关
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef DEFINE_PARAMS_INCLUDED
#define DEFINE_PARAMS_INCLUDED

// QXS 仅适用于 SU(3) 情形。
#if defined USE_GROUP_SU3
#include "kernels/define_params_SU3.h"
#endif

// #define USE_QXSLIB  // 该宏现由 Makefile 定义

// #define USE_QXSLIB  // 不使用 QXS 库时注释掉

// #define USE_BENCHMARK  // 单独编译 BridgeQXS 库时使用

#endif
