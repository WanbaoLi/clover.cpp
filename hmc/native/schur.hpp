#pragma once
#include "runtime/bridge_setup.h"
#include "field/index_eo.h"
#include "operator/fopr_Clover.h"
#include "math/gammaMatrixSet_Dirac.h"
#include "operator/fopr_CloverTerm_eo.h"
#include "operator/fopr_Wilson_eo.h"
#include "local_block.hpp"
#include "force/force_F_Smeared.h"
#include "gauge/forceSmear_APE.h"
#include "gauge/projection_Stout_SU3.h"
#include "gauge/smear_APE.h"
#include "field.hpp"
#include "runtime/threadManager.h"

#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <memory>

struct OddSchur {
    Fopr_Wilson_eo hop;
    Fopr_CloverTerm_eo block;
    GammaMatrix gamma5;
    std::unique_ptr<Force_F_Clover_Nf2> kernel_force;
    std::unique_ptr<Force_F_Smeared> chain;
    Index_eo idx;
    OddSchur(double mass, Field_G &thin, Director_Smear &dr, ForceSmear_APE *ds)
        : hop("Dirac"), block("Dirac"),
          gamma5(GammaMatrixSet_Dirac().get_GM(GammaMatrixSet::GAMMA5)), scratch_a(half_volume, 1),
          scratch_b(half_volume, 1) {
        const std::vector<int> bc = {1, 1, 1, -1};
        const double k = .5 / (4. + mass);
        hop.set_parameters(k, bc);
        block.set_parameters(k, coeff, bc);
        dr.set_config(&thin);
        auto fat = dr.get_config();
        hop.set_config(fat);
        block.set_config(fat);
        // 热浴反演只作用 Schur 算符。力计算工作区
        // 包含自己完整的 Clover 算符与涂抹链接导数。
        if (ds) {
            kernel_force.reset(new FixedGaugeCloverForce(fat, k, coeff, bc));
            chain.reset(new Force_F_Smeared(kernel_force.get(), ds, &dr));
            chain->set_config(&thin);
        }
    }
    void apply(Field_F &out, const Field_F &in, bool dagger) {
#pragma omp parallel if (ThreadManager::get_num_threads_available() > 1)
        {
            apply_team(out, in, dagger);
        }
    }
    // 把两次 Schur 作用放在同一个 OpenMP 线程组内，并保留中间镜像，
    // 供还需要 ||M*in|| 或 RHMC 力的调用方使用。
    void apply_normal(Field_F &out, Field_F &image, const Field_F &in) {
#pragma omp parallel if (ThreadManager::get_num_threads_available() > 1)
        {
            apply_team(image, in, false);
#pragma omp barrier
            apply_team(out, image, true);
        }
    }
    // Accumulate bilinear forces on the fat links before applying the smearing Jacobian.
    void bilinear(Field_G &out, const Field_F &left, int cl, const Field_F &right, int cr,
                  double weight) {
        Field_F l(volume, 1), r(volume, 1), gl(volume, 1);
        Field_G tmp(volume, 4);
        // 所有成员以相同的场进入协作式 Clover 与 Stout 力内核。
        // 下一次力写入 tmp 之前必须读完它。
#pragma omp parallel if (ThreadManager::get_num_threads_available() > 1)
        {
            l.set(0.);
            r.set(0.);
            idx.reverseField(l, left, cl);
            idx.reverseField(r, right, cr);
            mult_GM(gl, gamma5, l);
            kernel_force->force_udiv1(tmp, gl, r);
            axpy(out, -weight, tmp);
#pragma omp barrier
            kernel_force->force_udiv1(tmp, r, gl);
            axpy(out, -weight, tmp);
        }
    }
    void derivative(Field_G &out, const Field_F &left, const Field_F &right, double w) {
        Field_F t(half_volume, 1), u(half_volume, 1), v(half_volume, 1), lo(half_volume, 1),
            le(half_volume, 1);
#pragma omp parallel if (ThreadManager::get_num_threads_available() > 1)
        {
            hop.Meo(t, right, 0);
            block.mult_csw_inv(u, t, 0);
            hop.Meo(t, u, 1);
            block.mult_csw_inv(v, t, 1);
            block.mult_csw_inv(lo, left, 1);
            hop.Mdageo(t, lo, 0);
            block.mult_csw_inv(le, t, 0);
        }
        bilinear(out, lo, 1, v, 1, w);
        bilinear(out, lo, 1, u, 0, -w);
        bilinear(out, le, 0, u, 0, w);
        bilinear(out, le, 0, right, 1, -w);
    }

    void project_force(Field_G &force) {
#pragma omp parallel if (ThreadManager::get_num_threads_available() > 1)
        {
            chain->project_fat_force(force);
        }
    }

private:
    void apply_team(Field_F &out, const Field_F &in, bool dagger) {
        auto &a = scratch_a;
        auto &b = scratch_b;
        if (!dagger) {
            hop.Meo(a, in, 0);
            block.mult_csw_inv(b, a, 0);
            hop.Meo(a, b, 1);
            block.mult_csw_inv(out, a, 1);
        } else {
            block.mult_csw_inv(a, in, 1);
            hop.Mdageo(b, a, 0);
            block.mult_csw_inv(a, b, 0);
            hop.Mdageo(out, a, 1);
        }
        aypx(-1., out, in);
    }
    Field_F scratch_a, scratch_b;
};
