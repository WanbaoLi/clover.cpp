/*!
        @file    afield.cpp
        @brief   AField 模板在 QXS 后端下的显式实例化
        @author  Hideo Matsufuru (matufuru)
*/

#include "field/afield.h"

#include <cassert>

#include "runtime/threadManager.h"

#include "define_vlen.h"

#include "kernels/qxs_precision.h"

// 模板定义
#include "field/afield-tmpl.h"

template <>
const std::string AField<real_t, QXS>::class_name = "AField<" QXS_PRECISION_NAME ", QXS>";

// 显式实例化
template class AField<real_t, QXS>;
