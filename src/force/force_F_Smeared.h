/*!
    @file    force_F_Smeared.h
    @brief   涂抹费米子算符力的计算。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef FORCE_F_SMEARED_INCLUDED
#define FORCE_F_SMEARED_INCLUDED

#include "force/force_F.h"
#include "gauge/forceSmear.h"
#include "operator/fopr.h"
#include "gauge/director_Smear.h"
#include "io/bridgeIO.h"
using Bridge::vout;

//! 涂抹费米子算符的力计算。

/*!
    该类使用涂抹 director（MultiSmear 实例）和基础费米子力实例，
    确定涂抹费米子算符的力。
    [28 Dec 2011 H.Matsufuru]
                                      修改：新增 set_mode()，以支持非厄米 H。
    [21 Jan 2012 H.Matsufuru]
                                      引入 unique_ptr 以避免内存泄漏。
    [21 Mar 2015 Y.Namekawa]
                                      应用多线程。
    [11 Jan 2026 H.Matsufuru]
*/

class Force_F_Smeared : public Force {
public:
    static const std::string class_name;

private:
    Bridge::VerboseLevel m_vl;

    Force *m_force;
    ForceSmear *m_force_smear;
    Director_Smear *m_director_smear;

    Field_G *m_force2;
    Field_G *m_force1;

public:
    Force_F_Smeared(Force *force, ForceSmear *force_smear, Director_Smear *director_smear)
        : m_force(force), m_force_smear(force_smear), m_director_smear(director_smear) {
        init();
    }

    Force_F_Smeared(Force *force, ForceSmear *force_smear, Director_Smear *director_smear,
                    const Parameters &params)
        : m_force(force), m_force_smear(force_smear), m_director_smear(director_smear) {
        init(params);
    }

    ~Force_F_Smeared() { tidyup(); }

    void set_parameters(const Parameters &);

    void get_parameters(Parameters &) const;

    void set_config(Field *U);

    void set_mode(const std::string &mode) { m_force->set_mode(mode); }

    void force_udiv(Field &force, const Field &eta);

    void force_udiv1(Field &force, const Field &zeta, const Field &eta);

    // Apply the smearing Jacobian and thin-link generator to an accumulated fat-link force.
    void project_fat_force(Field_G &force);

private:
    void init(const Parameters &params);

    void init();

    void tidyup();

    void mult_jacobian(Field_G &force);
};
#endif
