/*!
      @file    bridgeQXS_Wilson.cpp
      @brief   BridgeQXS 的 Wilson 内核封装（QXS 版本）
      @author  Hideo Matsufuru (matufuru)
*/

#include "define_vlen.h"
#include "kernels/define_params.h"

#include "kernels/qxs_precision.h"

#include QXS_WILSON_INTRINSICS

#include "kernels/bridgeQXS_Wilson.h"

#include "kernels/mult_common_parts_qxs-inc.h"
#include "kernels/mult_Wilson_parts_qxs-inc.h"
#include "kernels/mult_Wilson_parts_qxs2-inc.h"
#include "kernels/mult_Wilson_eo_parts_qxs-inc.h"

#include "kernels/mult_Wilson_qxs-inc.h"
#include "kernels/mult_Wilson_eo_qxs-inc.h"

//}
