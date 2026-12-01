#pragma once
#include "runtime/bridge_setup.h"
#include "field/index_eo.h"
#include "operator/fopr_Clover.h"
#include "math/gammaMatrixSet_Dirac.h"
#include "operator/fopr_CloverTerm_eo.h"
#include "operator/fopr_Wilson_eo.h"
#include "force/force_F_Smeared.h"
#include "force/force_F_Clover_Nf2.h"
#include "gauge/forceSmear_APE.h"
#include "gauge/projection_Stout_SU3.h"
#include "gauge/smear_APE.h"
#include "field.hpp"
#include "runtime/threadManager.h"

#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <memory>

// 一次 HMC 力请求提供固定不变的涂抹规范场。Bridge++ 的
// 涂抹封装会在每个双线性前重新调用 set_config；对同一个场与同一个质量，
// Clover 项及其 staple 只需准备一次。
class FixedGaugeCloverForce final : public Force_F_Clover_Nf2 {
    Field *const links_;

public:
    FixedGaugeCloverForce(Field_G *links, double kappa, double csw,
                          const std::vector<int> &boundary)
        : Force_F_Clover_Nf2("Dirac"), links_(links) {
        set_parameters(kappa, csw, boundary);
        Force_F_Clover_Nf2::set_config(links);
    }
    void set_config(Field *links) override {
        if (links != links_)
            throw std::logic_error("HMC force used with a different gauge field");
    }
};

// 奇子格 Schur 补 S = A_o - D_oe A_e⁻¹ D_eo，M = A_o⁻¹ S。
// apply_normal 用两次乘法计算 M†M x，同时保留 M x 给力项求导。
struct OddSchur {
private:
    struct ForceWorkspace {
        Field_F t{half_volume, 1}, u{half_volume, 1}, v{half_volume, 1};
        Field_F lo{half_volume, 1}, le{half_volume, 1};
        Field_F l{volume, 1}, r{volume, 1}, gl{volume, 1};
        Field_G term{volume, 4}, tensor{volume, 6};

        ForceWorkspace() { tensor.set(0.); }
    };
    std::unique_ptr<ForceWorkspace> force_work;

public:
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
            force_work.reset(new ForceWorkspace);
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
            apply_normal_team(out, image, in);
        }
    }
    void apply_normal_team(Field_F &out, Field_F &image, const Field_F &in) {
        apply_team(image, in, false);
#pragma omp barrier
        apply_team(out, image, true);
    }
    void derivative(Field_G &out, const Field_F &left, const Field_F &right, double w) {
        auto &s = *force_work;
#pragma omp parallel if (ThreadManager::get_num_threads_available() > 1)
        {
            hop.Meo(s.t, right, 0);
            block.mult_csw_inv(s.u, s.t, 0);
            hop.Meo(s.t, s.u, 1);
            block.mult_csw_inv(s.v, s.t, 1);
            block.mult_csw_inv(s.lo, left, 1);
            hop.Mdageo(s.t, s.lo, 0);
            block.mult_csw_inv(s.le, s.t, 0);
            bilinear_team(out, s.lo, 1, s.v, 1, w);
            bilinear_team(out, s.lo, 1, s.u, 0, -w);
            bilinear_team(out, s.le, 0, s.u, 0, w);
            bilinear_team(out, s.le, 0, right, 1, -w);
        }
    }

    void add_clover_force(Field_G &force) {
        kernel_force->clover_term().add_tensor_force(force, force_work->tensor);
        force_work->tensor.set(0.);
    }

    void project_force(Field_G &force) {
#pragma omp parallel if (ThreadManager::get_num_threads_available() > 1)
        {
            chain->project_fat_force(force);
        }
    }

private:
    // Accumulate the force on the fat links, reusing the team and work fields.
    void bilinear_team(Field_G &out, const Field_F &left, int cl, const Field_F &right, int cr,
                       double weight) {
        auto &s = *force_work;
        s.l.set(0.);
        s.r.set(0.);
        idx.reverseField(s.l, left, cl);
        idx.reverseField(s.r, right, cr);
        mult_GM(s.gl, gamma5, s.l);
        if (cl == cr) {
            auto &clover = kernel_force->clover_term();
            clover.accumulate_tensor(s.tensor, s.gl, s.r, -weight);
            clover.accumulate_tensor(s.tensor, s.r, s.gl, -weight);
        } else {
            kernel_force->force_udiv1_hopping(s.term, s.gl, s.r);
            axpy(out, -weight, s.term);
#pragma omp barrier
            kernel_force->force_udiv1_hopping(s.term, s.r, s.gl);
            axpy(out, -weight, s.term);
#pragma omp barrier
        }
    }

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
