/*!
        @file    evalexpr_global.h

        @brief   表达式解析器使用的全局符号表

        @author  Tatsumi Aoyama (aoym)
 */

#ifndef EVALEXPR_GLOBAL_INCLUDED
#define EVALEXPR_GLOBAL_INCLUDED

#include <cmath>

// 全局符号定义。
namespace {
const _init_function arithmetic_functions[] = {
    {
        "cos",
        cos,
    },
    {
        "sin",
        sin,
    },
    {
        "tan",
        tan,
    },
    {
        "atan",
        atan,
    },
    {
        "log",
        log,
    },
    {
        "exp",
        exp,
    },
    {
        "sqrt",
        sqrt,
    },
    {
        0,
        0,
    }, // 哨兵
};

const _init_variable predefined_constants[] = {
    {
        "pi",
        atan(1.0) * 4,
    },
    {
        0,
        0,
    }, // 哨兵
};
} // namespace
#endif
