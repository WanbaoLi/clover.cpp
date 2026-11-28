/*!
        @file    staple_lex.h

        @brief   staple 构造的声明。

        @author  Hideo Matsufuru (matsufuru)


*/

#ifndef STAPLE_LEX_INCLUDED
#define STAPLE_LEX_INCLUDED

#include "gauge/staple.h"

#include "field/shiftField_lex.h"

#include "io/bridgeIO.h"

//! staple 构造。

/*!
    该类构造 staple。
    原始版本由 J.Noaki 编写；当前版本除接口外由 H.Matsufuru 完全改写。
    [28 Dec 2011 H.Matsufuru]
    已线程并行化。
                                    新增 upper、lower 的 void 版本，比返回 Field_G 对象的版本更快。
    [28 Sep 2013 H.Matsufuru]
    新增输出参数。
    [27 Jun 2016 Y.Namekawa]
                                    引入工厂。
    [24 Jan 2017 Y.Namekawa]
    */

class Staple_lex : public Staple {
  public:
    static const std::string class_name;

  private:
    Bridge::VerboseLevel m_vl;

    std::string m_filename_output;

    ShiftField_lex *m_shift;

    Field_G m_Umu, m_Unu; //!< 工作向量
    Field_G m_w1, m_w2;   //!< 工作向量
    Field_G m_v1, m_v2;   //!< 工作向量

    int m_Nc, m_Nvol, m_Ndim;

  public:
    Staple_lex() { init(); }

    // 可选
    Staple_lex(const Parameters &params) { init(params); }

    ~Staple_lex() { tidyup(); }

    //! 设置参数。
    void set_parameters(const Parameters &params);

    //! 获取参数。
    void get_parameters(Parameters &params) const;

    //! 构造 mu-nu 平面中的上 staple。
    void upper(Field_G &, const Field_G &, const int mu, const int nu);

    //! 构造 mu-nu 平面中的下 staple。
    void lower(Field_G &, const Field_G &, const int mu, const int nu);

    //! 构造 mu 方向的 staple（对 nu 方向求和）。
    void staple(Field_G &, const Field_G &, const int mu);

    //! 计算 plaquette 值。
    double plaquette(const Field_G &);

    //! 计算空间 plaquette 值。
    double plaq_s(const Field_G &);

    //! 计算时间方向 plaquette 值。
    double plaq_t(const Field_G &);

  private:
    void init(const Parameters &params);

    void init();

    void setup();

    void tidyup();

    double plaq_s_omp(const Field_G &);

    double plaq_t_omp(const Field_G &);

    double plaq_s_impl(const Field_G &);

    double plaq_t_impl(const Field_G &);

#ifdef USE_FACTORY
  private:
    static Staple *create_object() { return new Staple_lex(); }

  public:
    static bool register_factory() { return Staple::Factory::Register("Lexical", create_object); }
#endif
};
#endif
