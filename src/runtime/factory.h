/*!
        @file    factory.h

        @brief   工厂模板类

        @author  Tatsumi Aoyama  (aoym)
 */

#ifndef FACTORY_INCLUDED
#define FACTORY_INCLUDED

//! 工厂模板类

/**
   FactoryTemplate 类为这样一类工厂提供框架：它把子类的标识符
   （类名字符串）与实例创建回调（函数）关联起来。

   本模板有两个模板参数：AbstractProduct 表示产品类族的抽象基类
   类型名，ProductCreator 指定函数类型（包括参数类型）。
 */

#include <string>
#include <map>

// #ifdef DEBUG
#include <algorithm>
#include "io/bridgeIO.h"
using Bridge::vout;
// #endif

typedef std::string IdentifierType;

template <class AbstractProduct, typename ProductCreator> class FactoryTemplate {
  private:
    typedef std::map<IdentifierType, ProductCreator> Map;

  public:
    static ProductCreator Find(const IdentifierType &subtype) { return Instance().find(subtype); }

    static bool Register(const IdentifierType &subtype, ProductCreator creator) {
        return Instance().append(subtype, creator);
    }

    ProductCreator find(const IdentifierType &subtype) {
        typename Map::const_iterator i = m_map.find(subtype);
        if (i != m_map.end()) {
            return i->second;
        } else {
            fprintf(stderr, "Factory::find: unknown type \"%s\"\n", subtype.c_str());

            exit(EXIT_FAILURE);

            return 0;
        }
    }

    bool append(const IdentifierType &subtype, ProductCreator creator) {
        if ((m_map.find(subtype) == m_map.end()) &&
            m_map.insert(typename Map::value_type(subtype, creator)).second) {
            return true;
        } else {
            fprintf(stderr, "Factory::append: duplicate key \"%s\"\n", subtype.c_str());
            return false;
        }
    }

    static FactoryTemplate &Instance() {
        if (!s_instance) {
            // 加锁
            if (!s_instance) {
                create_instance();
            }
            // 解锁
        }
        return *s_instance;
    }

  private:
    Map m_map;

    // 单例
    FactoryTemplate() {}
    FactoryTemplate(const FactoryTemplate &) {}
    FactoryTemplate &operator=(const FactoryTemplate &);

    virtual ~FactoryTemplate() {}

    static inline void create_instance() {
        static FactoryTemplate instance;

        s_instance = &instance;
    }

    static FactoryTemplate *s_instance;

    // 调试用 -> 一般场合也很方便
    // #ifdef DEBUG
  private:
    void show_entries(const char *tag) {
        if (tag) {
            vout.general("%s:\n", tag);
        }
        for (typename Map::const_iterator p = m_map.begin(); p != m_map.end(); ++p) {
            vout.general("\t%s\n", p->first.c_str());
        }
    }

  public:
    static void print(const char *tag = NULL) { return Instance().show_entries(tag); }

    // #endif
};

template <class AbstractProduct, typename ProductCreator>
FactoryTemplate<AbstractProduct, ProductCreator>
    *FactoryTemplate<AbstractProduct, ProductCreator>::s_instance = 0;
#endif
