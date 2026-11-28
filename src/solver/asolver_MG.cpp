/*!

        @file    asolver_MG.cpp

        @brief   多重网格求解器（QXS 版本）

        @author  KANAMORI Issaku (kanamori)
 */
#include "solver/asolver_MG.h"

#include "runtime/threadManager.h"
#include "runtime/randomNumberManager.h"
#include "field/afield.h"
#include "field/afield-inc.h"
#include "field/aindex_block_lex.h" // 粗/细格点的匹配

// Clover 专用
#include "operator/afopr_Clover.h"
#include "operator/afopr_Clover_dd.h"
#include "operator/afopr_Clover_coarse.h"
#include "solver/MultiGrid_Clover.h"

#include "solver/asolver_SAP_MINRES.h"
#include "solver/asolver_SAP.h"

typedef AField<float, QXS> AField_f;
typedef AField<double, QXS> AField_d;

// 多重网格
using MultiGrid_t = MultiGrid_Clover<AField_f, AField_f>;

// 算符
template <class Field> using FoprD_t = AFopr_Clover<Field>;
using FoprF_t = AFopr_Clover_dd<AField_f>;
using FoprCoarse_t = AFopr_Clover_coarse<AField_f>;

// 求解器类型
using CoarseSolver_t = ASolver_BiCGStab_Cmplx<AField_f>;
using Smoother_t = ASolver_SAP<AField_f>;

#include "solver/asolver_GCR.h"
#include "solver/asolver_MG-tmpl.h"

template <> const std::string ASolver_MG<AField_d>::class_name = "ASolver_MG";

template class ASolver_MG<AField_d>;

template <> const std::string ASolver_MG<AField_f>::class_name = "ASolver_MG";
template class ASolver_MG<AField_f>;
