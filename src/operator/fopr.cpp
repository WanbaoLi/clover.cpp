/*!
        @file    fopr.cpp

        @brief  费米子算符子类的工厂注册与模板显式实例化。

        @author  Hideo Matsufuru (matufuru)
*/

#include "operator/fopr.h"
#include "operator/fopr_eo.h"
#include "field/field.h"

#ifdef USE_FACTORY

#ifdef USE_FACTORY_AUTOREGISTER
#else
// 为所有子类注册工厂

#include "operator/fopr_Clover.h"

template <> bool Fopr::init_factory() { return Fopr_Clover::register_factory(); }

#endif /* USE_FACTORY_AUTOREGISTER */

#endif /* USE_FACTORY */

// 显式实例化。
template <> const std::string AFopr<Field>::class_name = "Fopr";
template class AFopr<Field>;

template <> const std::string AFopr_eo<Field>::class_name = "Fopr_eo";
template class AFopr_eo<Field>;
