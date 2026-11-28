/*!
        @file    randomNumbers_Mseries.h

        @brief   M 序列随机数生成器的声明。

        @author  Hideo Matsufuru (matufuru)

*/

#ifndef RANDOMNUMBERS_MSERIES_INCLUDED
#define RANDOMNUMBERS_MSERIES_INCLUDED

#include <assert.h>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

#include "runtime/randomNumbers.h"
#include "runtime/communicator.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 基于 M 序列的随机数生成器。

/*!
    本类生成 M 序列随机数。
    最初的 Fortran 版本由
             J.Makino 和 O.Miyamura 编写（Ver.3.0 21 July 1991）。
    公开发行版遵循 GNU GPL：
     Shinji Hioki, QCDMPI http://insam.sci.hiroshima-u.ac.jp/QCDMPI/
    其中实现了
     Jun Makino, "Lagged-Fibonacci random number generators on parallel
     computers", Parallel Computing, 20 (1994) 1357-1367.

    实例由给定的整数创建，该整数用于设置初始随机数。
                                          [23 Jul 2012 H.Matsufuru]
 */

class RandomNumbers_Mseries : public RandomNumbers {
    //  static const double Fnorm = 4.656612870908988e-10;
    static const double Fnorm; //!< 在 .cpp 文件中初始化。

  public:
    static const std::string class_name;

  private:
    // static const int Np = 521, Nq = 32;
    static constexpr int Np = 521;
    static constexpr int Nq = 32;
    int w[Np];
    int jr, kr;

    double sq2r;
    double pi, pi2;

  public:
    RandomNumbers_Mseries(const int ndelay) { initset(ndelay); }

    RandomNumbers_Mseries(const std::string &filename) { read_file(filename); }

    double get() {
        w[jr] = w[jr] ^ w[kr];
        double rw = w[jr] * Fnorm;
        jr = jr + 1;
        if (jr >= Np)
            jr = jr - Np;
        kr = kr + 1;
        if (kr >= Np)
            kr = kr - Np;
        return rw;
    }

    void write_file(const std::string &);
    void read_file(const std::string &);

    void reset(unsigned long seed);

  private:
    void initset(const int ndelay);

    void delay3(const int ndelay);

#ifdef USE_FACTORY
  private:
    static RandomNumbers *create_object_with_int(const int &iseed) {
        return new RandomNumbers_Mseries(iseed);
    }

    static RandomNumbers *create_object_with_file(const std::string &filename) {
        return new RandomNumbers_Mseries(filename);
    }

  public:
    static bool register_factory() {
        bool init1 = RandomNumbers::Factory_int::Register("Mseries", create_object_with_int);
        bool init2 = RandomNumbers::Factory_file::Register("Mseries", create_object_with_file);

        return init1 && init2;
    }
#endif
};
#endif
