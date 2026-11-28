/*!
        @file    index_lex.h

        @brief   词典序格点索引的声明。

        @author  Hideo Matsufuru (matsufuru)


*/

#ifndef INDEX_LEX_INCLUDED
#define INDEX_LEX_INCLUDED

#include "runtime/commonParameters.h"

//! 词典序格点索引。

/*!
  该类定义词典序格点索引，只涉及格点自由度。
  当前实现没有超类结构，因此不支持多态。
  是否应改名为 Index_lex，并从通用 Index 类派生？
  [25 Dec 2011 H.Matsufuru]
  构造时已可指定 Nx、Ny、Nz、Nt。
  [26 May 2012 H.Matsufuru]
                                       */
class Index_lex {
  protected:
    int m_Nx, m_Ny, m_Nz, m_Nt;
    Bridge::VerboseLevel m_vl;

  public:
    Index_lex()
        : m_Nx(CommonParameters::Nx()), m_Ny(CommonParameters::Ny()), m_Nz(CommonParameters::Nz()),
          m_Nt(CommonParameters::Nt()), m_vl(CommonParameters::Vlevel()) {}

    Index_lex(const int Nx, const int Ny, const int Nz, const int Nt) {
        m_Nx = Nx;
        m_Ny = Ny;
        m_Nz = Nz;
        m_Nt = Nt;
    }

    int site(const int &x, const int &y, const int &z, const int &t) const {
        return x + m_Nx * (y + m_Ny * (z + m_Nz * t));
    }
};
#endif
