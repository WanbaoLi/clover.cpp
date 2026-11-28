/*!
        @file    parameterCheck.h

        @brief   输入参数检查

        @author  Tatsumi Aoyama  (aoym)
 */

//! 输入参数检查器。

/*!
    本检查器判断参数是否满足指定条件（例如非零）。
    与原 Aoyama 先生代码中用 bool 不同，本检查器返回
    EXIT_SUCCESS 或 EXIT_FAILURE。
                                      [16 Jun 2013 Y.Namekawa]
 */

#ifndef PARAMETERCHECK_INCLUDED
#define PARAMETERCHECK_INCLUDED

#include "runtime/commonParameters.h"

#include "io/bridgeIO.h"
using Bridge::vout;

namespace ParameterCheck {
typedef bool (*valid_double)(const double);
typedef bool (*valid_int)(const int);
typedef bool (*valid_double_vector)(const std::vector<double> &);
typedef bool (*valid_int_vector)(const std::vector<int> &);
typedef bool (*valid_string)(const std::string &);

int non_negative(const int v);
int non_zero(const int v);
int non_zero(const double v);
int square_non_zero(const double v);
int non_NULL(const std::string v);

int is_satisfied(const bool cond);
} // namespace ParameterCheck
#endif
