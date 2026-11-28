/*!
        @file    afopr.h

        @brief  费米子算符基类模板 AFopr 的通用接口声明。

        @author  Hideo Matsufuru (matufuru)
*/

#ifndef AFOPR_INCLUDED
#define AFOPR_INCLUDED

#include <cstdio>
#include <cstdlib>
#include <string>

#include "runtime/commonParameters.h"
#include "runtime/parameters.h"
#include "field/field.h"
#include "field/field_G.h"
#include "io/bridgeIO.h"
using Bridge::vout;

#ifdef USE_FACTORY
#include "runtime/factory.h"
#include "runtime/director.h"
#endif

class Field;

/*!
    费米子算符的基类模板。
    AFopr<FIELD> 是作用于 FIELD 向量的费米子算符。
    这个模板类最初为了纳入其他费米子类而引入，
    后来并入 Bridge++ 核心库，成为所有费米子算符的基础。
    实现基本沿用核心库中原来的 Fopr 类。
                                   [17 Sep 2018 H.Matsufuru]
*/

template <typename AFIELD> class AFopr {
  protected:
    static const std::string class_name;

  public:
    AFopr() {}
    virtual ~AFopr() {}

  private:
    //! 禁止拷贝
    AFopr(const AFopr &);
    AFopr &operator=(const AFopr &);

  public:
    //! 通过 Parameter 对象设置参数：由子类实现。
    virtual void set_parameters(const Parameters &params) {
        vout.crucial("AFopr: set_parameters not implemented.\n");
    }

    //! 通过 Parameter 对象获取参数：由子类实现。
    virtual void get_parameters(Parameters &params) const {
        vout.crucial("AFopr: get_parameters not implemented.\n");
    }

    //! 设置规范场配置。
    virtual void set_config(Field *) = 0;

    //! \brief 必要时设置乘法模式。
    //!  这里的默认实现仅用于避免无关调用。
    virtual void set_mode(std::string mode) {
        vout.crucial("Fopr: set_mode not implemented.\n");
        exit(EXIT_FAILURE);
    }

    //! 返回当前的 mult 模式。
    virtual std::string get_mode() const {
        vout.general("Fopr: get_mode not implemented.\n");
        return std::string();
    }

    //! 将费米子算符作用于给定的场。
    virtual void mult(AFIELD &, const AFIELD &) {
        vout.crucial("AFopr: mult not implemented.\n");
        exit(EXIT_FAILURE);
    }

    //! mult 的厄米共轭。
    virtual void mult_dag(AFIELD &, const AFIELD &) {
        vout.crucial("AFopr: mult_dag not implemented.\n");
        exit(EXIT_FAILURE);
    }

    //! 以指定模式执行 mult（不改变内部模式）。
    virtual void mult(AFIELD &, const AFIELD &, const std::string mode) {
        vout.crucial("AFopr: mult with mode not implemented.\n");
        exit(EXIT_FAILURE);
    }

    //! 以指定模式执行 mult_dag（不改变内部模式）。
    virtual void mult_dag(AFIELD &, const AFIELD &, const std::string mode) {
        vout.crucial("AFopr: mult_dag with mode not implemented.\n");
        exit(EXIT_FAILURE);
    }

    //! 乘以 gamma_5 矩阵。
    virtual void mult_gm5(AFIELD &, const AFIELD &) {
        vout.crucial("AFopr: mult_gm5 not implemented.\n");
        exit(EXIT_FAILURE);
    }

    //! 上行最近邻跃迁项。
    virtual void mult_up(int mu, AFIELD &, const AFIELD &) {
        vout.crucial("AFopr: mult_up not implemented.\n");
        exit(EXIT_FAILURE);
    }

    //! 下行最近邻跃迁项。
    virtual void mult_dn(int mu, AFIELD &, const AFIELD &) {
        vout.crucial("AFopr: mult_dn not implemented.\n");
        exit(EXIT_FAILURE);
    }

    //! 必要时对传播子做归一化（默认：不做处理）
    virtual void normalize_fprop(AFIELD &) {}

    //! 必要时对传播子做归一化（默认：不做处理）
    virtual void normalize_fopr(AFIELD &) {}

    //! 返回费米子场的格点内自由度。
    virtual int field_nin() = 0;

    //! 返回费米子场的体积。
    virtual int field_nvol() = 0;

    //! 返回费米子场的外部自由度。
    virtual int field_nex() = 0;

    //! 返回浮点运算次数。
    virtual double flop_count() {
        vout.crucial("AFopr: mult_dn not implemented.\n");
        return 0.0;
    }

    //! 返回指定模式下每个格点的浮点运算数。
    virtual double flop_count(const std::string mode) {
        vout.crucial("AFopr: mult_dn not implemented.\n");
        return 0.0;
    }

    //! 若需要额外的场转换则返回 true。
    virtual bool needs_convert() { return false; }

    //! 必要时把 Field 对象转换成其他格式。
    virtual void convert(AFIELD &, const Field &) {
        vout.crucial("AFopr: convert is not implemented.\n");
        exit(EXIT_FAILURE);
    }

    //! 把另一格式的场转换回 Field 对象。
    virtual void reverse(Field &, const AFIELD &) {
        vout.crucial("AFopr: reverse is not implemented.\n");
        exit(EXIT_FAILURE);
    }

#ifdef USE_FACTORY
  public:
    typedef AFopr *(*ProductCreator_noarg)();
    typedef AFopr *(*ProductCreator_fopr)(AFopr *fopr);

    typedef AFopr *(*ProductCreator_fopr_director_params)(AFopr *fopr, Director *director,
                                                          const Parameters &params);
    typedef AFopr *(*ProductCreator_fopr_director)(AFopr *fopr, Director *director);
    typedef AFopr *(*ProductCreator_string)(const std::string &arg);
    typedef AFopr *(*ProductCreator_params)(const Parameters &params);
    typedef AFopr *(*ProductCreator_fopr_params)(AFopr *fopr, const Parameters &params);

    typedef FactoryTemplate<AFopr, ProductCreator_noarg> Factory_noarg;
    typedef FactoryTemplate<AFopr, ProductCreator_fopr> Factory_fopr;
    typedef FactoryTemplate<AFopr, ProductCreator_fopr_director> Factory_fopr_director;
    typedef FactoryTemplate<AFopr, ProductCreator_fopr_director_params>
        Factory_fopr_director_params;
    typedef FactoryTemplate<AFopr, ProductCreator_string> Factory_string;
    typedef FactoryTemplate<AFopr, ProductCreator_params> Factory_params;
    typedef FactoryTemplate<AFopr, ProductCreator_fopr_params> Factory_fopr_params;

    static AFopr *New(const IdentifierType &subtype) {
        ProductCreator_noarg p = Factory_noarg::Find(subtype);
        return p ? (*p)() : 0;
    }

    static AFopr *New(const IdentifierType &subtype, AFopr *fopr) {
        ProductCreator_fopr p = Factory_fopr::Find(subtype);
        return p ? (*p)(fopr) : 0;
    }

    static AFopr *New(const IdentifierType &subtype, AFopr *fopr, Director *director) {
        ProductCreator_fopr_director p = Factory_fopr_director::Find(subtype);
        return p ? (*p)(fopr, director) : 0;
    }

    static AFopr *New(const IdentifierType &subtype, AFopr *fopr, Director *director,
                      const Parameters &params) {
        ProductCreator_fopr_director_params p = Factory_fopr_director_params::Find(subtype);
        return p ? (*p)(fopr, director, params) : 0;
    }

    static AFopr *New(const IdentifierType &subtype, const std::string &arg) {
        ProductCreator_string p = Factory_string::Find(subtype);
        return p ? (*p)(arg) : 0;
    }

    static AFopr *New(const IdentifierType &subtype, const Parameters &params) {
        ProductCreator_params p = Factory_params::Find(subtype);
        return p ? (*p)(params) : 0;
    }

    static AFopr *New(const IdentifierType &subtype, AFopr *fopr, const Parameters &params) {
        ProductCreator_fopr_params p = Factory_fopr_params::Find(subtype);
        return p ? (*p)(fopr, params) : 0;
    }

#ifdef USE_FACTORY_AUTOREGISTER
#else
    static bool init_factory();
#endif
#endif // USE_FACTORY
};

#endif // AFOPR_H
