/*!
        @file    shiftField_lex.h

        @brief   词典序场移位的声明。

        @author  Hideo Matsufuru (matufuru)


*/

#ifndef SHIFTFIELD_LEX_INCLUDED
#define SHIFTFIELD_LEX_INCLUDED

#include "field/field.h"
#include "field/index_lex.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 在词典序格点索引下移动场的方法。

/*!
   该类定义将给定 Field 实例沿指定方向移位的方法。
   前向移位指（例如 mu 方向）v(site) = w(site-\hat{mu})，
   其中 v 为移位后的场（输出，第一个参数），w 为原始场（输入，第二个参数）。
   [25 Dec 2011 H.Matsufuru]
   面向 ver.2.0 做了较大修改。
   若构造时提供 Nin，则启用多线程。
                                   [27 Nov 2021 H.Matsufuru]
   */

class ShiftField_lex {
  public:
    static const std::string class_name;

  private:
    int m_Nin;
    int m_Nx, m_Ny, m_Nz, m_Nt;
    int m_Nvol;

    Bridge::VerboseLevel m_vl;

    Field m_wt_x, m_vt_x; //!< x 方向通信缓冲区
    Field m_wt_y, m_vt_y; //!< y 方向通信缓冲区
    Field m_wt_z, m_vt_z; //!< z 方向通信缓冲区
    Field m_wt_t, m_vt_t; //!< t 方向通信缓冲区

  public:
    ShiftField_lex() { init(); }

    ShiftField_lex(const int Nin) { init(Nin); }

  private:
    // 不可复制
    ShiftField_lex(const ShiftField_lex &);
    ShiftField_lex &operator=(const ShiftField_lex &);

  public:
    void forward(Field &, const Field &, const int mu);
    void backward(Field &, const Field &, const int mu);

    void forward(Field &, const Field &, const int boundary_condition, const int mu);
    void backward(Field &, const Field &, const int boundary_condition, const int mu);

  private:
    // 初始化：Nin > 0 时重置工作向量。
    void init(const int Nin = 0);

    void up_x(Field &, const Field &, const int boundary_condition);
    void up_y(Field &, const Field &, const int boundary_condition);
    void up_z(Field &, const Field &, const int boundary_condition);
    void up_t(Field &, const Field &, const int boundary_condition);

    void dn_x(Field &, const Field &, const int boundary_condition);
    void dn_y(Field &, const Field &, const int boundary_condition);
    void dn_z(Field &, const Field &, const int boundary_condition);
    void dn_t(Field &, const Field &, const int boundary_condition);
};

#endif
