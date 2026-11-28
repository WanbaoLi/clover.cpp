/*!
      @file    afopr_Clover_coarse_float.cpp
      @brief   粗格点 Clover 算符的单精度 QXS 实现
      @author  Hideo Matsufuru (matufuru)
*/

#include "operator/afopr_Clover_coarse.h"

#include "runtime/threadManager.h"
#include "complexTraits.h"

#include "define_vlen.h"
#include "kernels/define_params.h"

#define VLEN VLENS
#define VLENX VLENXS
#define VLENY VLENYS

typedef float real_t;
typedef typename ComplexTraits<float>::complex_t complex_t;

#include "vsimd_float-inc.h"
#include "vsimd_common_float-inc.h"
#include "vsimd_Wilson_SU3_float-inc.h"

#include "field/aindex_lex.h"
#include "field/afield.h"
#include "field/afield-inc.h"

#include "operator/mult_common_th-inc.h"

#include "kernels/bridgeQXS_Clover_coarse.h"

// 模板定义
#include "operator/afopr_Clover_coarse-tmpl.h"

template <>
const std::string AFopr_Clover_coarse<AField<float, QXS>>::class_name =
    "AFopr_Clover_coarse<AField<float,QXS> >";

#ifdef USE_FACTORY_AUTOREGISTER
namespace {
bool init2 =
    AFopr<AField<float, QXS>>::Factory_params::Register("Clover_coarse", create_object_with_params);
}
#endif

// 显式实例化
template class AFopr_Clover_coarse<AField<float, QXS>>;
