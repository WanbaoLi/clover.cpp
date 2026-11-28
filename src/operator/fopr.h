/*!
        @file    fopr.h

        @brief  费米子算符基类 Fopr 的声明。

        @author  Hideo Matsufuru (matufuru)
*/

#ifndef FOPR_INCLUDED
#define FOPR_INCLUDED

#include "operator/afopr.h"

//! 费米子算符族的基类。

/*!
    本类定义费米子算符的接口。
    目前，mult(v,w) 与 mult_dag(v,w) 这两个返回 void 的函数
    并非纯虚函数，因为有些子类尚未实现。
                                      [20 Dec 2011 H.Matsufuru]
    引入 unique_ptr 以避免内存泄漏。
                                      [21 Mar 2015 Y.Namekawa]
    引入参数工厂（parameters factory）。[21 Apr 2015 Y.Namekawa]
    实现移至模板类 AFopr。
                                      [21 Jan 2023 H.Matsufuru]
*/

typedef AFopr<Field> Fopr;

#endif
