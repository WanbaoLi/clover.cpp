/*!
        @file    projection.h
        @brief   投影到规范群的基类。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef PROJECTION_INCLUDED
#define PROJECTION_INCLUDED

#include "gauge/aprojection.h"

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! 投影到规范群的投影算符基类。

/*!
  投影到规范群的投影算符基类。
- 原始版本                       [07 Apr 2012 H.Matsufuru]
 - AProjection<Field> 的类型别名  [07 Feb 2023 H.Matsufuru]
 */

typedef AProjection<Field> Projection;

#endif
