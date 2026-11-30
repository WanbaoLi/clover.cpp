/*!
    @file    aprecond.h
    @brief   多重网格预条件器的抽象基类
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef APRECOND_H
#define APRECOND_H

#include <cstdio>
#include <cstdlib>

#include <string>
using std::string;

#include <vector>
using std::vector;

#include "runtime/commonParameters.h"
#include "io/bridgeIO.h"
using Bridge::vout;

class Field;

template <typename AFIELD> class APrecond {
protected:
    Bridge::VerboseLevel m_vl;

public:
    APrecond() : m_vl(CommonParameters::Vlevel()) {}

    virtual ~APrecond() {}

    virtual void mult(AFIELD &, const AFIELD &) {
        vout.crucial(m_vl, "this is mult of base class APrecond!\n");
    }

    virtual void mult_batch(AFIELD *const *v, const AFIELD *const *w, int nrhs) {
        for (int r = 0; r < nrhs; ++r)
            mult(*v[r], *w[r]);
    }

    virtual void reset_flop_count() {}

    virtual double flop_count() { return 0; }
};

#endif // AFOPR_H
