/*!
        @file    force_G_Rectangle.h

        @brief   矩形规范作用量的 HMC 力类。

        @author  Hideo Matsufuru (matsufuru)


*/

#ifndef FORCE_G_RECTANGLE_INCLUDED
#define FORCE_G_RECTANGLE_INCLUDED

#include "force/force_G.h"

#include "gauge/staple_lex.h"
#include "field/shiftField_lex.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 矩形规范作用量的 HMC 力类。

/*!
    由 plaquette 与矩形 Wilson 环构成的作用量。
    Iwasaki、Luscher-Weisz、DBW2 都属于这类作用量。
    [28 Dec 2011 H.Matsufuru]
                                   （编码历史将从 trac 恢复。）
    实现 YAML。
    [14 Nov 2012 Y.Namekawa]
 */

class Force_G_Rectangle : public Force_G {
  public:
    static const std::string class_name;

  private:
    Bridge::VerboseLevel m_vl;

    //- 注意：m_U 已在 force_G.h 中定义
    // Field_G *m_U;

    double m_beta;
    double m_c_plaq;
    double m_c_rect;

    Staple_lex m_staple;
    ShiftField_lex m_shift;

  public:
    Force_G_Rectangle() : m_vl(CommonParameters::Vlevel()) {}

    Force_G_Rectangle(const Parameters &params) : m_vl(CommonParameters::Vlevel()) {
        set_parameters(params);
    }

    ~Force_G_Rectangle() {}

    void set_parameters(const Parameters &params);
    void set_parameters(const double beta, const double c_plaq, const double c_rect);

    void get_parameters(Parameters &params) const;

    //- 注意：set_config 已在 force_G.h 中定义
    // void set_config(Field *U);

    void force_core(Field &);

#ifdef USE_FACTORY
  private:
    static Force_G *create_object() { return new Force_G_Rectangle(); }

    static Force_G *create_object_with_params(const Parameters &params) {
        return new Force_G_Rectangle(params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= Force_G::Factory::Register("Force_G_Rectangle", create_object);
        init &= Force_G::Factory_params::Register("Force_G_Rectangle", create_object_with_params);
        return init;
    }
#endif
};
#endif
