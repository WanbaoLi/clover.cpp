/*!
        @file    randomNumbers.h

        @brief   随机数生成器的抽象接口定义。

        @author  Hideo Matsufuru (matsufuru)

*/

#ifndef RANDOMNUMBERS_INCLUDED
#define RANDOMNUMBERS_INCLUDED

#include "field/field.h"

#include "io/bridgeIO.h"
using Bridge::vout;

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! 随机数生成器的基类。

/*!
   本类定义随机数生成器的接口，并实现通用方法。
   生成随机数的具体方法在子类中定义。
   本类还实现高斯随机数，以及设置高斯随机数全局场
   并将其切分到本节点局部场的方法
   （gauss_lex_global()），这在 HMC 等中很有用。
                                 [25 Dec 2011 H.Matsufuru]
   增加 U1、Z2                    [11 Jan 2017 Y.Namekawa]
   引入工厂                        [ 2 Feb 2017 Y.Namekawa]
 */

class RandomNumbers {
  public:
    static const std::string class_name;

  protected:
    Bridge::VerboseLevel m_vl;

  public:
    RandomNumbers() : m_vl(CommonParameters::Vlevel()) {}

    virtual ~RandomNumbers() {}

  private:
    // 不可拷贝
    RandomNumbers(const RandomNumbers &);
    RandomNumbers &operator=(const RandomNumbers &);

  public:
    void set_parameter_verboselevel(const Bridge::VerboseLevel vl) { m_vl = vl; }

    virtual double get() = 0;

    void gauss(double &rand1, double &rand2);

    virtual void lex_global(const std::string &, Field &);

    //! 定义在全局格点上的高斯随机数。
    virtual void gauss_lex_global(Field &);

    //! 定义在全局格点上的均匀随机数。
    virtual void uniform_lex_global(Field &);

    //! 定义在全局格点上的 U(1) 随机数。
    virtual void U1_lex_global(Field &);

    //! 定义在全局格点上的 Z(2) 随机数。
    virtual void Z2_lex_global(Field &);

    //! 用于奇偶（even-odd）预条件场的高斯噪声 (S.UEDA)
    virtual void gauss_eo_global(Field &);

    //! 保存和加载随机数状态。
    virtual void read_file(const std::string &) = 0;
    virtual void write_file(const std::string &) = 0;

    //! 用新种子重置状态。
    virtual void reset(unsigned long seed) = 0;

  protected:
    class rand_gauss_even {
      public:
        rand_gauss_even(Field &f, RandomNumbers *rand_gauss)
            : m_rand_gauss(rand_gauss), m_ptr(f.ptr(0)), m_block(f.nin()) {}
        void operator()(const bool do_fill);
        size_t block_size() const;

      private:
        RandomNumbers *m_rand_gauss;
        double *m_ptr;
        size_t m_block;
    };

    class rand_gauss_odd {
      public:
        rand_gauss_odd(Field &f, RandomNumbers *rand_gauss)
            : m_rand_gauss(rand_gauss), m_ptr(f.ptr(0)), m_block(f.nin()) {}
        void operator()(const bool do_fill);
        size_t block_size() const;

      private:
        RandomNumbers *m_rand_gauss;
        double *m_ptr;
        size_t m_block;
    };

    class rand_uniform {
      public:
        rand_uniform(Field &f, RandomNumbers *rand_gauss)
            : m_rand_gauss(rand_gauss), m_ptr(f.ptr(0)), m_block(f.nin()) {}
        void operator()(const bool do_fill);
        size_t block_size() const;

      private:
        RandomNumbers *m_rand_gauss;
        double *m_ptr;
        size_t m_block;
    };

  private:
    template <typename InnerGenerator> void generate_global(Field &f);

#ifdef USE_FACTORY
  public:
    typedef RandomNumbers *(*ProductCreator_int)(const int &iseed);
    typedef RandomNumbers *(*ProductCreator_file)(const std::string &filename);

    typedef FactoryTemplate<RandomNumbers, ProductCreator_int> Factory_int;
    typedef FactoryTemplate<RandomNumbers, ProductCreator_file> Factory_file;

    static RandomNumbers *New(const IdentifierType &subtype, const int &iseed) {
        ProductCreator_int p = Factory_int::Find(subtype);

        return p ? (*p)(iseed) : 0;
    }

    static RandomNumbers *New(const IdentifierType &subtype, const std::string &filename) {
        ProductCreator_file p = Factory_file::Find(subtype);

        return p ? (*p)(filename) : 0;
    }

#ifdef USE_FACTORY_AUTOREGISTER
#else
    static bool init_factory();
#endif
#endif
};
#endif
