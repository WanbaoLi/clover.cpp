/*!
        @file    forceSmear.h
        @brief   涂抹算符力计算的基类。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef FORCESMEAR_INCLUDED
#define FORCESMEAR_INCLUDED

#include "gauge/aforceSmear.h"
#include "field/field.h"
#include "io/bridgeIO.h"

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! 涂抹算符力计算的基类。

/*!
    涂抹算符力计算的基类。
                                     [28 Dec 2011 H.Matsufuru]
    引入 unique_ptr 以避免内存泄漏。
                                     [21 Mar 2015 Y.Namekawa]
    模板基类的类型别名。
                                     [21 Mar 2023 H.Matsufuru]
 */

typedef AForceSmear<Field> ForceSmear;

#endif
