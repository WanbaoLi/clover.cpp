/*!
        @file    index_eo.h

        @brief   奇偶格点索引的声明。

        @author  Hideo Matsufuru (matufuru)


*/

#ifndef INDEX_EO_INCLUDED
#define INDEX_EO_INCLUDED

#include <vector>

#include "field/index_lex.h"
#include "field/field.h"

#include "runtime/communicator.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 奇偶格点索引。

/*!
    该类定义奇偶格点索引，只涉及格点自由度。
    当前实现要求 Nx（节点内的 x 方向长度）为偶数。
    与词典序格点索引之间的相互转换由本类的成员函数实现。
    当前实现没有超类结构，因此不支持多态。
    部分方法名可能不易理解，重新组织或许更好。
    [25 Dec 2011 H.Matsufuru]
    各方法已支持多线程。
    [29 Nov 2021 H.Matsufuru]
    */
class Index_eo {
  public:
    static const std::string class_name;

  private:
    Bridge::VerboseLevel m_vl;

    int m_Nx, m_Ny, m_Nz, m_Nt, m_Nvol;
    int m_Nx2, m_Nvol2;
    int m_node_eo; //!< {0, 1}：局域原点位于奇/偶侧

    std::vector<int> m_yzt_eo;
    std::vector<int> m_site_up;
    std::vector<int> m_site_dn;

    Index_lex m_index_lex;

  public:
    Index_eo() { init(); }

    int leo(const int y, const int z, const int t) const {
        return m_yzt_eo[y + m_Ny * (z + m_Nz * t)];
    }

    int site(const int x2, const int y, const int z, const int t, const int ieo) const {
        return x2 + m_Nx2 * (y + m_Ny * (z + m_Nz * t)) + m_Nvol2 * ieo;
    }

    int site(const int is, const int ieo) const { return is + m_Nvol2 * ieo; }

    int site_up(const int x2, const int y, const int z, const int t, const int ieo) const {
        int s = x2 + m_Nx2 * (y + m_Ny * (z + m_Nz * t)) + m_Nvol2 * ieo;
        return m_site_up[s] + m_Nvol2 * (1 - ieo);
    }

    int site_xup(const int x2, const int y, const int z, const int t, const int ieo) const {
        int s = x2 + m_Nx2 * (y + m_Ny * (z + m_Nz * t)) + m_Nvol2 * ieo;
        return m_site_up[s] + m_Nvol2 * (1 - ieo);
    }

    int site_dn(const int x2, const int y, const int z, const int t, const int ieo) const {
        int s = x2 + m_Nx2 * (y + m_Ny * (z + m_Nz * t)) + m_Nvol2 * ieo;
        return m_site_dn[s] + m_Nvol2 * (1 - ieo);
    }

    int site_xdn(const int x2, const int y, const int z, const int t, const int ieo) const {
        int s = x2 + m_Nx2 * (y + m_Ny * (z + m_Nz * t)) + m_Nvol2 * ieo;
        return m_site_dn[s] + m_Nvol2 * (1 - ieo);
    }

    int siteh(const int x2, const int y, const int z, const int t) const {
        return x2 + m_Nx2 * (y + m_Ny * (z + m_Nz * t));
    }

    int siteh_up(const int x2, const int y, const int z, const int t, const int ieo) const {
        int s = x2 + m_Nx2 * (y + m_Ny * (z + m_Nz * t)) + m_Nvol2 * ieo;
        return m_site_up[s];
    }

    int siteh_xup(const int x2, const int y, const int z, const int t, const int ieo) const {
        int s = x2 + m_Nx2 * (y + m_Ny * (z + m_Nz * t)) + m_Nvol2 * ieo;
        return m_site_up[s];
    }

    int siteh_dn(const int x2, const int y, const int z, const int t, const int ieo) const {
        int s = x2 + m_Nx2 * (y + m_Ny * (z + m_Nz * t)) + m_Nvol2 * ieo;
        return m_site_dn[s];
    }

    int siteh_xdn(const int x2, const int y, const int z, const int t, const int ieo) const {
        int s = x2 + m_Nx2 * (y + m_Ny * (z + m_Nz * t)) + m_Nvol2 * ieo;
        return m_site_dn[s];
    }

    //! 初始化。
    void init();

    void convertField(Field &eo, const Field &lex);
    void convertField(Field &eo, const Field &lex, const int ieo);

    void reverseField(Field &lex, const Field &eo);
    void reverseField(Field &lex, const Field &eo, const int ieo);

    void splitField(Field &e, Field &o, const Field &eo);

    void mergeField(Field &eo, const Field &e, const Field &o);
};
#endif
