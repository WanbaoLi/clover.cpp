/*!
        @file    source.h

        @brief   线性求解器源项类（基类、局部源、壁源）的声明。

        @author  Tatsumi Aoyama  (aoym)


*/

#ifndef SOURCE_INCLUDED
#define SOURCE_INCLUDED

#include "runtime/parameters.h"
#include "field/field.h"

#include "io/bridgeIO.h"

#ifdef USE_FACTORY
#include "runtime/factory.h"
#endif

//! 线性求解器源项的基类。

/*!
    （编码历史将从 trac 恢复。）
    为 source_selector 实现 Parameters_Source_All。
                                      [ 2 Feb 2013 Y.Namekawa]
    缺陷修复：增加详细输出级别的初始化。
                                      [23 May 2016 H.Matsufuru]
    新增 set_all_color_spin 等。
 [ 4 Apr 2017 Y.Namekawa]
 */

class Source {
  public:
    Source() {}
    virtual ~Source() {}

  private:
    // 不可复制
    Source(const Source &);
    Source &operator=(const Source &);

  public:
    virtual void set_parameters(const Parameters &) = 0;

    virtual void get_parameters(Parameters &) const = 0;

    virtual void set(Field &, const int) = 0;
    virtual void set(Field &, const int, const int) = 0;
    virtual void set_all_color(Field &, const int) = 0;
    virtual void set_all_color_spin(Field &) = 0;

#ifdef USE_FACTORY
  public:
    typedef Source *(*ProductCreator)();
    typedef Source *(*ProductCreator_params)(const Parameters &);

    typedef FactoryTemplate<Source, ProductCreator> Factory;
    typedef FactoryTemplate<Source, ProductCreator_params> Factory_params;

    static Source *New(const IdentifierType &subtype) {
        ProductCreator p = Factory::Find(subtype);
        return p ? (*p)() : 0;
    }

    static Source *New(const IdentifierType &subtype, const Parameters &params) {
        ProductCreator_params p = Factory_params::Find(subtype);
        return p ? (*p)(params) : 0;
    }

#ifdef USE_FACTORY_AUTOREGISTER
#else
    static bool init_factory();
#endif
#endif
};
/*!
        @file    source_Local.h

        @brief   局部源向量的声明。

        @author  Hideo Matsufuru (matsufuru)


*/

#include "field/index_lex.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 4-旋量费米子的局部源。

/*!
    该类为 4-旋量（Wilson 型）费米子设置局部源向量。
    [19 Feb 2012 H.Matsufuru]
                                     （编码历史将从 trac 恢复。）
    实现 YAML。
    [14 Nov 2012 Y.Namekawa]
    新增 set_all_color_spin 等。
 [ 4 Apr 2017 Y.Namekawa]
 */

class Source_Local : public Source {
  public:
    static const std::string class_name;

  private:
    Bridge::VerboseLevel m_vl;

    Index_lex m_index; // 仅用于词典序。
    std::vector<int> m_source_position;
    bool m_in_node;

  public:
    Source_Local() : m_vl(CommonParameters::Vlevel()) {}

    Source_Local(const Parameters &params) : m_vl(CommonParameters::Vlevel()) {
        set_parameters(params);
    }

    void set_parameters(const Parameters &params);
    void set_parameters(const std::vector<int> &source_position);

    void get_parameters(Parameters &params) const;

    void set(Field &v, const int idx);
    void set(Field &v, const int i_color, const int i_spin);
    void set_all_color(Field &v, const int i_spin);
    void set_all_color_spin(Field &v);

#ifdef USE_FACTORY
  private:
    static Source *create_object() { return new Source_Local(); }

    static Source *create_object_with_params(const Parameters &params) {
        return new Source_Local(params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= Source::Factory::Register("Local", create_object);
        init &= Source::Factory_params::Register("Local", create_object_with_params);
        return init;
    }
#endif
};

/*!
        @file    source_Wall.h

        @brief   壁源向量的声明。

        @author  Yusuke Namekawa (namekawa)


*/

#include "field/index_lex.h"

#include "io/bridgeIO.h"
using Bridge::vout;

//! 4-旋量费米子的壁源。

/*!
    该类为 4-旋量（Wilson 型）费米子设置壁源向量。
    [02 Feb 2013 Y.Namekawa]
                                新增 set_all_color_spin 等。
    [ 4 Apr 2017 Y.Namekawa]
 */

class Source_Wall : public Source {
  public:
    static const std::string class_name;

  private:
    Bridge::VerboseLevel m_vl;

    Index_lex m_index;
    std::vector<int> m_source_position;
    bool m_in_node;

  public:
    Source_Wall() : m_vl(CommonParameters::Vlevel()) {}

    Source_Wall(const Parameters &params) : m_vl(CommonParameters::Vlevel()) {
        set_parameters(params);
    }

    void set_parameters(const Parameters &params);
    void set_parameters(const std::vector<int> &source_position);

    void get_parameters(Parameters &params) const;

    void set(Field &v, const int idx);
    void set(Field &v, const int i_color, const int i_spin);
    void set_all_color(Field &v, const int i_spin);
    void set_all_color_spin(Field &v);

#ifdef USE_FACTORY
  private:
    static Source *create_object() { return new Source_Wall(); }

    static Source *create_object_with_params(const Parameters &params) {
        return new Source_Wall(params);
    }

  public:
    static bool register_factory() {
        bool init = true;
        init &= Source::Factory::Register("Wall", create_object);
        init &= Source::Factory_params::Register("Wall", create_object_with_params);
        return init;
    }
#endif
};

#endif // SOURCE_INCLUDED
