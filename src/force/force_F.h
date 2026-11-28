/*!
    @file    force_F.h

    @brief   费米子力计算基类的声明。

    @author  Hideo Matsufuru (matufuru)
*/

#ifndef FORCE_F_INCLUDED
#define FORCE_F_INCLUDED

#include "force/aforce_F.h"
#include "field/field.h"

//! 费米子力计算的基类。

/*!
        该类定义费米子力计算的接口。
        force_udiv() 与 force_udiv1() 递归使用，以确定涂抹后的费米子力。
        [28 Dec 2011 HM]
    - 新增 set_mode()，用于力计算为非厄米的情形。
        [18 Jan 2012 HM]
        - 改为模板类的实例。
        [17 Apr 2023 HM]
*/

typedef AForce_F<Field> Force;

#endif
