/*!
        @file    commonParameters.h

        @brief   公共参数（单例）

        @author  Hideo Matsufuru (matsufuru)
 */

#ifndef COMMONPARAMETERS_INCLUDED
#define COMMONPARAMETERS_INCLUDED

#include <string>
using std::string;

#include <cmath>

// #include <valarray>
#include <vector>

#include "bridge_long.h"

#include "io/bridgeIO.h"

//! 公共参数类：以单例方式提供参数。

/*!
    目前阶段，为便于测试，实现文件中针对若干字符串
    直接给出了几组参数。
                                      [28 Dec 2011 H.Matsufuru]
    （编码历史可从 trac 中找回。）
    已实现 epsilon_criterion。 [14 Nov 2012 Y.Namekawa]
    Nc 可取一般值。
                                     [07 May 2014 H.Matsufuru]
 */

class CommonParameters {
  public:
    static const std::string class_name;

  private:
    //- 色、旋量与时空维数
    static int m_Nc;
    static const int m_Nd;
    static const int m_Ndim;

    static const double m_epsilon_criterion;

    //- 全局格点尺寸
    static int m_Lx, m_Ly, m_Lz, m_Lt;
    static long_t m_Lvol;

    //- 各方向上分配的进程数
    static int m_NPEx, m_NPEy, m_NPEz, m_NPEt, m_NPE;
    static char m_map_grid[16];

    //- 局部格点尺寸
    static int m_Nx, m_Ny, m_Nz, m_Nt, m_Nvol;

    static bool m_initialized;

    CommonParameters() {}
    CommonParameters(const CommonParameters &) {}
    CommonParameters &operator=(const CommonParameters &);

    // static void setup(const string&);
    static bool check_parameters();

    static Bridge::VerboseLevel m_vlevel;

  public:
    //! 初始化（假定 Nc=3）。
    static void init(const std::vector<int> &lattice_size, const std::vector<int> &grid_size);

    //! 用给定的 Nc 值初始化。
    static void init(const std::vector<int> &lattice_size, const std::vector<int> &grid_size,
                     const int Nc);

    //! 初始化默认日志级别。
    static void init_Vlevel(Bridge::VerboseLevel vlevel);

    static void print_parameters();

    static int Lx() { return m_Lx; }
    static int Ly() { return m_Ly; }
    static int Lz() { return m_Lz; }
    static int Lt() { return m_Lt; }
    static long_t Lvol() { return m_Lvol; }

    static int NPEx() { return m_NPEx; }
    static int NPEy() { return m_NPEy; }
    static int NPEz() { return m_NPEz; }
    static int NPEt() { return m_NPEt; }
    static int NPE() { return m_NPE; }

    static char *Grid_map() { return m_map_grid; }

    static int Nx() { return m_Nx; }
    static int Ny() { return m_Ny; }
    static int Nz() { return m_Nz; }
    static int Nt() { return m_Nt; }
    static int Nvol() { return m_Nvol; }

    static int Lsize(const int dir);
    static int Nsize(const int dir);
    static int NPEsize(const int dir);

    static int Nc() { return m_Nc; }
    static int Nd() { return m_Nd; }
    static int Ndim() { return m_Ndim; }

    static double epsilon_criterion() { return m_epsilon_criterion; }
    static double epsilon_criterion2() { return pow(m_epsilon_criterion, 2); }

    static Bridge::VerboseLevel Vlevel() { return m_vlevel; }
};
#endif
