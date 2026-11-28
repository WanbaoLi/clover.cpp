/*!
    @file    director_Smear.h
    @brief   涂抹配置管理器的声明。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef DIRECTOR_SMEAR_INCLUDED
#define DIRECTOR_SMEAR_INCLUDED

#include <cassert>

#include "gauge/smear.h"
#include "runtime/director.h"
#include "field/field_G.h"
#include "io/bridgeIO.h"
using Bridge::vout;

//! 涂抹后规范场组态的管理器。

/*!
       该 director 类管理涂抹后的规范场组态。
                                [28 Dec 2011 H.Matsufuru]
       实现 YAML。
       [14 Nov 2012 Y.Namekawa]
                                引入 unique_ptr 以避免内存泄漏。
       [21 Mar 2015 Y.Namekawa]
    应用多线程。
    [01 Feb 2026 H.Matsufuru]
*/

class Director_Smear : public Director {
public:
    static const std::string class_name;

private:
    Bridge::VerboseLevel m_vl;

    int m_Nsmear;                  //!< 涂抹次数
    Smear *m_smear;                //!< 涂抹算符
    Field_G *m_U;                  //!< 原始细链接变量
    std::vector<Field_G> m_Usmear; //!< 涂抹后的组态
    int m_status_linkv;            //!< 链接变量更新时置零

public:
    //! 构造函数需要 Smear 对象指针
    Director_Smear(Smear *smear) : m_smear(smear) { init(); }

    Director_Smear(Smear *smear, const Parameters &params) : m_smear(smear) { init(params); }

    //! 设置参数，必须在 set_config 之前调用
    void set_parameters(const Parameters &params);
    void set_parameters(const int Nsmear);

    //! 获取参数
    void get_parameters(Parameters &params) const;

    //! 获取已应用的涂抹次数
    int get_Nsmear() { return m_Nsmear; }

    //! 获取第 i 个涂抹组态的指针（第 0 个为原始细链接）
    Field *getptr_smearedConfig(const int i_smear);

    Field_G *get_config();                  // 涂抹后的组态
    Field_G *get_config(const int i_smear); // 中间组态

    //! 设置指向原始细链接变量的指针
    void set_config(Field *U);

    //! 组态更新时调用
    void notify_linkv() { m_status_linkv = 0; }

private:
    void init(const Parameters &params);

    void init();

    //! 通过调用 Smear 对象的函数执行涂抹
    void smear();
};
#endif
