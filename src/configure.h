/*!
        @file    configure.h

        @brief   编译配置选项与平台相关宏

        @author  Tatsumi Aoyama  (aoym)
 */

#ifndef CONFIGURE_INCLUDED
#define CONFIGURE_INCLUDED

#include "version.h"

// 部分 #define 选项由 Makefile 以编译选项方式传入

// #define USE_MPI
#define ENABLE_MULTI_INSTANCE

// 智能指针支持
#include <memory>
using std::unique_ptr;

#define DEPRECATED [[deprecated]]
// #define DEPRECATED __attribute__((deprecated))
// #define DEPRECATED

#endif /* CONFIGURE_INCLUDED */
