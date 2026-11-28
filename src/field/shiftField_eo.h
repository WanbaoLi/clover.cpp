/*!
        @file    shiftField_eo.h

        @brief   奇偶场移位的声明。

        @author  Hideo Matsufuru (matufuru)


*/

#ifndef SHIFTFIELD_EO_INCLUDED
#define SHIFTFIELD_EO_INCLUDED

#include <iostream>

#include "field/field.h"
#include "field/index_eo.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 奇偶场的移位方法。

/*!
    该类定义将具有奇偶格点索引的 Field 实例沿指定方向移位的方法。
    场的大小必须是节点内格点数的一半；偶（奇）格点上的场被移到奇（偶）格点上的场。
    因此调用方法时需用参数 ieo 指定方向：0 为 even<-odd，1 为 odd<-even。
    前向移位指（例如 mu 方向）v(site) = w(site-\hat{mu})，
    其中 v 为移位后的场（输出，第一个参数），w 为原始场（输入，第二个参数）。
    目前尚未实现同时包含偶、奇分量的场（这应当补上）。
    私有函数的命名可能仍不易理解。
    [25 Dec 2011 H.Matsufuru]
    面向 ver.2.0 做了较大修改。
    若构造时提供 Nin，则启用多线程。
    [27 Nov 2021 H.Matsufuru]
    */

class ShiftField_eo {
  public:
    static const std::string class_name;

  private:
    int m_Nin;
    int m_Nx, m_Ny, m_Nz, m_Nt;
    int m_Nvol;
    int m_Nx2, m_Nvol2;

    Index_eo m_index_eo;

    Bridge::VerboseLevel m_vl;

    std::vector<int> m_yzt_eo;

    Field m_wt_x, m_vt_x; //!< x 方向通信缓冲区
    Field m_wt_y, m_vt_y; //!< y 方向通信缓冲区
    Field m_wt_z, m_vt_z; //!< z 方向通信缓冲区
    Field m_wt_t, m_vt_t; //!< t 方向通信缓冲区

    Field m_we, m_wo; //!< 工作场（偶/奇）
    Field m_ve, m_vo; //!< 工作场（偶/奇）
    Field m_w1;       //!< 工作场（词典序）

  public:
    ShiftField_eo(const int Nin) { init(Nin); }

    ShiftField_eo() { init(); }

  private:
    // 不可复制
    ShiftField_eo(const ShiftField_eo &);
    ShiftField_eo &operator=(const ShiftField_eo &);

  public:
    // 前向移位（mu：方向；ieo = 0：even<-odd，1：odd<-even）
    void forward_h(Field &, const Field &, const int mu, const int ieo);

    // 后向移位（mu：方向；ieo = 0：even<-odd，1：odd<-even）
    void backward_h(Field &, const Field &, const int mu, const int ieo);

    // 带边界条件的前向移位
    void forward_h(Field &, const Field &, const int boundary_condition, const int mu,
                   const int ieo);

    // 带边界条件的后向移位
    void backward_h(Field &, const Field &, const int boundary_condition, const int mu,
                    const int ieo);

    void forward(Field &, const Field &, const int mu);
    void backward(Field &, const Field &, const int mu);

    void forward(Field &, const Field &, const int boundary_condition, const int mu);
    void backward(Field &, const Field &, const int boundary_condition, const int mu);

  private:
    void init(const int Nin = 0);

    void up_xh(Field &, const Field &, const int, const int);
    void up_yh(Field &, const Field &, const int, const int);
    void up_zh(Field &, const Field &, const int, const int);
    void up_th(Field &, const Field &, const int, const int);

    void dn_xh(Field &, const Field &, const int, const int);
    void dn_yh(Field &, const Field &, const int, const int);
    void dn_zh(Field &, const Field &, const int, const int);
    void dn_th(Field &, const Field &, const int, const int);
};
#endif
