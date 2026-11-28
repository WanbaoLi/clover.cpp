/*!
        @file    define_vlen.h
        @brief   SIMD 后端的向量长度定义
        @author  Hideo Matsufuru (matufuru)
*/

/*!
    本文件给出 Bridge++ 中替代代码的 QXS 分支
    所需的 VLEN 定义。
                                 [H.Matsufuru 23 Feb 2021]
*/

#ifndef QXS_DEFINE_VLEN_INCLUDED
#define QXS_DEFINE_VLEN_INCLUDED

#define VLEND_QXS 8
#define VLENS_QXS 16

#define VLENXD 4
#define VLENYD 2

#define VLENXS 4
#define VLENYS 4

#define VLENS VLENS_QXS
#define VLEND VLEND_QXS

#if (VLEND != VLENXD * VLENYD)
#error bad VLENXD * VLENYD
#endif

#if (VLENS != VLENXS * VLENYS)
#error bad VLENXD * VLENYD
#endif

#endif
