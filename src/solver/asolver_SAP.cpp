/*!
    @file    asolver_SAP.cpp
    @brief   SAP 求解器（QXS 版本）
    @author  KANAMORI Issaku (kanamori)
*/
#include "solver/asolver_SAP.h"

#include "runtime/threadManager.h"

#include "field/afield.h"
#include "field/afield-inc.h"

// #define DEBUG

/*!
    @file    asolver_SAP.cpp
    @brief   SAP 求解器（QXS 版本）
    @author  KANAMORI Issaku (kanamori)
*/

namespace {
#ifndef AFILED_HAS_SUB
template <typename AFIELD> inline void sub(AFIELD &v, const AFIELD &w) {
    typedef typename AFIELD::real_t real_t;
    axpy(v, real_t(-1.0), w);
}
#endif

#ifndef AFILED_HAS_ADD
template <typename AFIELD> inline void add(AFIELD &v, const AFIELD &w) {
    typedef typename AFIELD::real_t real_t;
    axpy(v, real_t(1.0), w);
}
#endif
} // 命名空间

template <typename AFIELD> const std::string ASolver_SAP<AFIELD>::class_name = "ASolver_SAP";

template <typename AFIELD> void ASolver_SAP<AFIELD>::init(void) {
    ThreadManager::assert_single_thread(class_name);

    int nin = m_fopr->field_nin();
    int nvol = m_fopr->field_nvol();
    int nex = m_fopr->field_nex();

    m_r.reset(nin, nvol, nex);
    m_p.reset(nin, nvol, nex);

    m_sap_minres.reset(new ASolver_SAP_MINRES<AFIELD>(m_fopr, m_block_index));

    m_sap_minres->set_parameters(m_min_res_iter, 0.0);

    m_nconv = -1;
}

template <typename AFIELD> void ASolver_SAP<AFIELD>::tidyup(void) {
    // ThreadManager::assert_single_thread(class_name);
    // delete m_sap_minres;
}

template <typename AFIELD> void ASolver_SAP<AFIELD>::set_parameters(const Parameters &params) {
    const string str_vlevel = params.get_string("verbose_level");

    m_vl = vout.set_verbose_level(str_vlevel);

    //- 读取并检查输入参数
    int Niter, Nrestart;
    double Stop_cond;

    int err = 0;
    err += params.fetch_int("maximum_number_of_iteration", Niter);
    err += params.fetch_int("maximum_number_of_restart", Nrestart);
    err += params.fetch_double("convergence_criterion_squared", Stop_cond);

    if (err) {
        vout.crucial(m_vl, "Error at %s: input parameter not found.\n", class_name.c_str());
        exit(EXIT_FAILURE);
    }

    int Niter2 = Niter * Nrestart;
    set_parameters(Niter2, Stop_cond);
}

template <typename AFIELD>
void ASolver_SAP<AFIELD>::set_parameters(const int Niter, const real_t Stop_cond) {
    ThreadManager::assert_single_thread(class_name);

    m_Niter = Niter;
    m_Stop_cond = Stop_cond;
    std::string prec = "double";
    if (sizeof(real_t) == 4)
        prec = "float";

    // 注：Stop_cond 在此无关
    vout.general(m_vl, "%s:\n", class_name.c_str());
    vout.general(m_vl, "  Precision: %s\n", prec.c_str());
    vout.general(m_vl, "  Niter     = %d\n", m_Niter);
    //  vout.general(m_vl, "  Stop_cond = %16.8e\n", m_Stop_cond);
}

template <typename AFIELD>
void ASolver_SAP<AFIELD>::solve(AFIELD &x, const AFIELD &b, int &Nconv, real_t &diff) {
    // vout.paranoiac(m_vl, "asolver_SAP: solve, started in %s\n", __func__);
    vout.detailed(m_vl, "asolver_SAP: solve, started in %s\n", __func__);
    using real_t = typename AFIELD::real_t;

#ifndef DEBUG
    if (m_fopr->solve_sap_rb(x, b, m_r, m_p, m_Niter, m_min_res_iter)) {
        Nconv = m_Niter;
        m_Nconv = Nconv;
        diff = real_t(0.0);
        return;
    }
#endif
    x.set(real_t(0.0));
    copy(m_r, b);
    m_r.scal(real_t(-1.0)); // -|r> = D|x> - |b>
    int nconv = -1;
    real_t diff0 = 0.0;

#ifdef DEBUG
    {
        real_t r2 = norm2(m_r);
        vout.general(m_vl, "initial, r2=%e\n", r2);
    }
#endif
    Nconv = m_Niter;
    for (int iter = 0; iter < m_Niter; ++iter) {
        int eo = 0;
        m_sap_minres->solve(m_p, m_r, nconv, diff0, eo);

#ifdef DEBUG
        {
            real_t p2 = norm2(m_p);
            vout.general(m_vl, "   after minres: |m_p|^2 = %e\n", p2);
        }
#endif
        sub(x, m_p);
        m_fopr->mult_eo_blocks(m_p, x, 1);
        sub(m_p, b); // |p> =  -|r> = D|x> - |b>

        eo = 1;
        m_sap_minres->solve(m_r, m_p, nconv, diff0, eo);
#ifdef DEBUG
        {
            double r2 = norm2(m_r);
            vout.general(m_vl, "   after minres: |m_r|^2 = %e\n", r2);
        }
#endif

        sub(x, m_r);
#ifndef DEBUG
        // 仅下一次扫描使用 D*x-b，调用者获得修正量 x。
        if (iter + 1 == m_Niter)
            break;
#endif
        m_fopr->mult_eo_blocks(m_r, x, 0);
        sub(m_r, b);

#ifdef DEBUG
        {
            double r2 = norm2(m_r);
            double x2 = norm2(x);
            vout.general(m_vl, "iter = %d, r2 = %e, x2 = %e\n", iter, r2, x2);
        }
#endif
    } // 迭代循环

#ifdef DEBUG
    real_t r2 = norm2(m_r);
    diff = sqrt(r2);
#else
    diff = -1.0;
#endif

    m_Nconv = Nconv;

#pragma omp barrier
}

template <typename AFIELD>
void ASolver_SAP<AFIELD>::solve_batch(AFIELD *const *xs, const AFIELD *const *bs, int nrhs,
                                      int *nconvs, real_t *diffs, int *iters_out) {
#ifndef DEBUG
    if (nrhs >= 2 && nrhs <= 4) {
#pragma omp master
        {
            const int nin = xs[0]->nin(), nvol = xs[0]->nvol(), nex = xs[0]->nex();
            for (int r = 0; r < 4; ++r) {
                if (m_b_r[r].ntot() != xs[0]->ntot()) {
                    m_b_r[r].reset(nin, nvol, nex);
                    m_b_p[r].reset(nin, nvol, nex);
                }
            }
        }
#pragma omp barrier
        if (m_fopr->solve_sap_rb_batch(xs, bs, m_b_r, m_b_p, nrhs, m_Niter, m_min_res_iter)) {
            for (int r = 0; r < nrhs; ++r) {
                nconvs[r] = m_Niter;
                diffs[r] = real_t(0.0);
                if (iters_out)
                    iters_out[r] = m_Niter;
            }
            m_Nconv = m_Niter;
            return;
        }
    }
#endif
    for (int r = 0; r < nrhs; ++r) {
        solve(*xs[r], *bs[r], nconvs[r], diffs[r]);
        if (iters_out)
            iters_out[r] = nconvs[r];
    }
}

template <typename AFIELD> double ASolver_SAP<AFIELD>::flop_count() {
    int Nin = m_fopr->field_nin();
    int Nvol = m_fopr->field_nvol();
    int Nex = m_fopr->field_nex();
    int NPE = CommonParameters::NPE();

    double flop_minres = m_sap_minres->flop_count();
    double flop_mult = m_fopr->flop_count();
    double flop_sub = 2.0 * Nin * Nvol * NPE;
    double flop = m_Nconv * (2 * flop_minres + 2 * flop_mult + 2 * flop_sub);
#ifndef DEBUG
    if (m_Nconv > 0)
        flop -= flop_mult + Nin * static_cast<double>(Nvol) * NPE;
#endif
    return flop;
}

// 显式实例化
template <>
const std::string ASolver_SAP<AField<double, QXS>>::class_name = "ASolver_SAP<AField<double,QXS> >";

template class ASolver_SAP<AField<double, QXS>>;

// 显式实例化
template <>
const std::string ASolver_SAP<AField<float, QXS>>::class_name = "ASolver_SAP<AField<float,QXS> >";

template class ASolver_SAP<AField<float, QXS>>;
