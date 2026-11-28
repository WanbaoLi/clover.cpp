/*!
      @file    afopr_Clover.cpp
      @brief   Clover 费米子算符的 QXS 实现
      @author  Hideo Matsufuru (matufuru)
*/

#include "operator/afopr_Clover.h"

#include "define_vlen.h"
#include "kernels/define_params.h"

#include "kernels/qxs_precision.h"

#define CHIRAL_ROTATION // Clover 项的手征旋转

#include QXS_WILSON_INTRINSICS

#include "field/aindex_lex.h"
#include "field/afield.h"
#include "field/afield-inc.h"
#include "field/afield_Gauge-inc.h"

#include "operator/mult_common_th-inc.h"
#include "operator/mult_Wilson_parts_qxs_org-inc.h"

#include "kernels/bridgeQXS_Wilson.h"
#include "kernels/bridgeQXS_Clover.h"

// 模板定义
#include "operator/afopr_Clover-tmpl.h"

template <>
const std::string AFopr_Clover<AField<real_t, QXS>>::class_name =
    "AFopr_Clover<AField<" QXS_PRECISION_NAME ",QXS> >";

// 显式实例化
template class AFopr_Clover<AField<real_t, QXS>>;
