#include <cstddef>
#include <type_traits>

/*!

    @file    aprecond_MG.cpp

    @brief   基于 AField 的多重网格预条件器（QXS 版本）

    @author  KANAMORI Issaku (kanamori)
*/

#include "field/afield.h"
#include "field/afield-inc.h"
#include "field/aindex_lex.h"
#include "operator/afopr_Clover_coarse.h"

/*!
    @file    apreccond_MG-tmpl.h
    @brief   基于 AField 的多重网格预条件器（模板版本）
    @author  KANAMORI Issaku (kanamori)
*/

#include <cassert>
#include "solver/aprecond_MG.h"
#include "runtime/threadManager.h"

template <typename FineField, typename WorkingField>
const std::string APrecond_MG<FineField, WorkingField>::class_name = "APrecond_MG";

namespace {
#ifndef AFILED_HAS_SUB
template <typename FineField> inline void sub(FineField &v, const FineField &w) {
    typedef typename FineField::real_t real_t;
    axpy(v, (real_t)-1.0, w);
}
#endif

#ifndef AFILED_HAS_ADD
template <typename FineField> inline void add(FineField &v, const FineField &w) {
    typedef typename FineField::real_t real_t;
    axpy(v, (real_t)1.0, w);
}
#endif

static inline int get_flop_restrict_site(int ncol) // ncol=2*nvec；自旋投影 + 乘法
{
    return ncol * (2 * 6 + 8 * 12);
}

static inline int get_flop_prolong_site(int ncol) // ncol=2*nvec；自旋投影 + 乘法
{
    return ncol * (2 * 6 + 8 * 12);
}

template <typename INDEX, typename FineField>
void convert(const INDEX &, FineField &w, const INDEX &, const FineField &v) {
    copy(w, v);
}
} // 命名空间

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::init() {
    ThreadManager::assert_single_thread(class_name);

    reset_flop_count();
}

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::set_coarse_solver(ASolver<WorkingField> *solver) {
    ThreadManager::assert_single_thread(class_name);
    m_coarse_solver = solver;
    int nin = solver->get_fopr()->field_nin();
    int nvol = solver->get_fopr()->field_nvol();
    int nex = solver->get_fopr()->field_nex();
    m_coarse_v.reset(nin, nvol, nex);
    m_coarse_w.reset(nin, nvol, nex);
    m_coarse_ncol = nin / 2;
}

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::set_smoother(ASolver<WorkingField> *solver) {
    ThreadManager::assert_single_thread(class_name);
    m_smoother = solver;
    int nin = solver->get_fopr()->field_nin();
    int nvol = solver->get_fopr()->field_nvol();
    int nex = solver->get_fopr()->field_nex();
    m_fine_w.reset(nin, nvol, nex);
    m_fine_v.reset(nin, nvol, nex);
    m_fine_r.reset(nin, nvol, nex);
    m_fine_tmp.reset(nin, nvol, nex);
}

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::tidyup() {
    // ThreadManager::assert_single_thread(class_name);
}

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::mult(FineField &v, const FineField &w) {
    int nin = v.nin();
    int nvol = v.nvol();
    int nex = v.nex();
    assert(w.check_size(nin, nvol, nex));
    assert(m_fine_v.check_size(nin, nvol, nex));
    assert(m_fine_w.check_size(nin, nvol, nex));

    Timer timer;
    Timer timer_each;
    timer.start();
    // 求解 |v> = Dinv |w>

#pragma omp master
    {
        m_coarse_solver->set_init_mode(ASolver<WorkingField>::InitialGuess::ZERO);
    }

#pragma omp barrier
    timer_each.reset();
    timer_each.start();
    double time0 = 0.0;
    // 使用归一化后的源
    double norm2_in = norm2(w);
    double scale_in = sqrt(norm2_in);
    copy(v, w);
    v.scal(1.0 / scale_in);
    timer_each.stop();
    double time1 = timer_each.elapsed_sec();
    double time_double = time1 - time0;
    time0 = time1;

    // 在细格点上按词典序索引做 double -> float 转换
    timer_each.start();
    AIndex_lex<real_t0, IMPL> index_d;
    AIndex_lex<real_t, IMPL2> index_f;      // 假定为 float
    convert(index_f, m_fine_w, index_d, v); // 若 AFIELD==WorkingField，则调用本地版本
    timer_each.stop();
    time1 = timer_each.elapsed_sec();
    double time_d2f = time1 - time0;
    time0 = time1;

    // 单精度部分
    //  timer_each.start();
    mult_single(m_fine_v, m_fine_w);
    //  timer_each.stop();
    //  time1=timer_each.elapsed_sec();
    //  double time_mult_single=time1-time0; time0=time1;// measured in mult_sinle

    // double <- float 转换
    timer_each.start();
    convert(index_d, v, index_f, m_fine_v); // 若 AFIELD==WorkingField，则调用本地版本
    timer_each.stop();
    time1 = timer_each.elapsed_sec();
    double time_f2d = time1 - time0;
    time0 = time1;

    timer_each.start();
    v.scal(scale_in); // 恢复归一化因子
    timer_each.stop();
    time1 = timer_each.elapsed_sec();
    time_double += (time1 - time0);
    time0 = time1;

#pragma omp master
    { // 浮点运算计数
        const size_t Lvol = CommonParameters::Lvol();
        const double flop_other_double = 4 * 24 * static_cast<double>(Lvol);
        m_accum_flop_double += flop_other_double;
    }
#pragma omp barrier

    timer.stop();

#pragma omp master
    {
        double elapsed_time = timer.elapsed_sec();
        //  vout.general("  time for mult in %s = %e sec\n",
        //               class_name.c_str(), elapsed_time);
        ++m_num_mult_called;
        m_time_mult_total += elapsed_time;
        m_time_d2f += time_d2f;
        m_time_f2d += time_f2d;
        m_time_double += time_double;
    }
}

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::mult_single(WorkingField &v, const WorkingField &w) {
    // 求解 |v> = Dinv |w>
    //  float [预条件]
    // 初始猜测：|v> = |w>
    //            |r> = |w> - D|v>  = |v> -D|v>
    // 再来一次
    //
    //
    // float：粗格点
    //            |ww> = Dinv[coarse]|r>
    //            |v> := |v> + |ww>
    // float：计算残差
    //            |r> = |w> - D|v>
    // float：平滑器
    //            |ww> = Dinv[smoother]|rr>
    //            |v> := |v> + |ww>

    // 初始屏障 --- m_afoprF 已有屏障，无需再加
    // #pragma omp barrier

    Timer timer;
    double time0 = 0.0;

    //  |v> = |w>
    // -|r> = |w> - D|v>
    timer.start();
    m_afoprF->mult(m_fine_r, w);
    copy(v, w);
    sub(m_fine_r, w);
    timer.stop();
    double time1 = timer.elapsed_sec();
    double time_residual = time1 - time0;
    time0 = time1;

    // 限制：粗向量 <- 细向量
    timer.start();
    m_multigrid->make_coarse_vector(m_coarse_v, m_fine_r);
#pragma omp barrier
    timer.stop();
    time1 = timer.elapsed_sec();
    double time_restriction = time1 - time0;
    time0 = time1;

    // 粗格点求解：coarse_w = (Dinv) coarse_v
    timer.start();
    int coarse_nconv = -1;
    real_t coarse_diff = -1.0;

    if (m_coarse_eo && m_coarse_eo->has_fast_solver()) {
        m_coarse_eo->solve_fast(m_coarse_w, m_coarse_v, coarse_nconv, coarse_diff);
    } else if (m_coarse_eo) {
        m_coarse_eo->prepare_rhs(m_coarse_rhs_eo, m_coarse_v);
        m_coarse_solver->solve(m_coarse_sol_eo, m_coarse_rhs_eo, coarse_nconv, coarse_diff);
        m_coarse_eo->reconstruct(m_coarse_w, m_coarse_sol_eo, m_coarse_v);
    } else {
        m_coarse_solver->solve(m_coarse_w, m_coarse_v, coarse_nconv, coarse_diff);
    }
    vout.detailed("%s: coarse:    nconv = %d  diff = %e\n", class_name.c_str(), coarse_nconv,
                  coarse_diff);
    timer.stop();
    time1 = timer.elapsed_sec();
    double time_coarse_solver = time1 - time0;
    time0 = time1;
    //  vout.general("  time for coarse solver = %e sec\n",
    //               time_coarse_solver);

    // 将解延拓到细格点
    // coarse_w => fine_tmp
    timer.start();
    m_multigrid->make_fine_vector(m_fine_tmp, m_coarse_w);
    timer.stop();
    time1 = timer.elapsed_sec();
    double time_prolongation = time1 - time0;
    time0 = time1;

    // 更新解并计算残差向量
    // -|v> := |w> - D |v>
    timer.start();
    sub(v, m_fine_tmp);
    m_afoprF->mult(m_fine_r, v);
    sub(m_fine_r, w);
#ifdef DEBUG
    {
        double r2 = m_fine_r.norm2();
        vout.detailed("%s:  after the coarse solver, r2=%15.7e\n", class_name.c_str(), r2);
    }
#endif
    timer.stop();
    time1 = timer.elapsed_sec();
    time_residual += (time1 - time0);
    time0 = time1;

    // 调用平滑器
    // |tmp> = Dinv[fine] |v>    平滑器
    // |w> = |w> + |tmp>         更新解
    timer.start();
#pragma omp barrier

    int smoother_nconv = -1;
    real_t smoother_diff = -1.0;
    m_smoother->solve(m_fine_tmp, m_fine_r, smoother_nconv, smoother_diff);

    vout.detailed("%s: smoother:  nconv = %d  diff = %e\n", class_name.c_str(), smoother_nconv,
                  smoother_diff);
    timer.stop();
    time1 = timer.elapsed_sec();
    double time_smoother = time1 - time0;
    time0 = time1;

    // 更新解
    timer.start();
    sub(v, m_fine_tmp);
#ifdef DEBUG
    {
        m_afoprF->mult(m_fine_r, v);
        sub(m_fine_r, w);
        double r2 = m_fine_r.norm2();
        vout.detailed("%s:  after the smoother, r2=%15.7e\n", class_name.c_str(), r2);
    }
#endif
    timer.stop();
    time1 = timer.elapsed_sec();
    time_residual += (time1 - time0);
    time0 = time1;
    double time_single_total = time1;
    //  double elapsed_time = time1;
    //  vout.general("  time for mult_single (total) = %e sec\n",
    //               elapsed_time);

    update_flop_count();

#pragma omp master
    {
        m_time_restriction += time_restriction;
        m_time_coarse_solver += time_coarse_solver;
        m_time_prolongation += time_prolongation;
        m_time_smoother += time_smoother;
        m_time_residual += time_residual;
        m_time_mult_single_total += time_single_total;
        ++m_num_mult_single_called;
    }

#pragma omp barrier
}

// 直接 QXS 布局转换：double (VLEND=8: 4x2) <-> float (VLENS=4: 2x2)，融合 copy / sub
static inline void qxs_d2f_copy(float *__restrict__ f1, float *__restrict__ f2,
                                const double *__restrict__ d, int nvol, int nin,
                                int ith, int nth) {
    const int nsd = nvol / 8;
    const int s_s = (nsd * ith) / nth;
    const int s_e = (nsd * (ith + 1)) / nth;
    for (int sd = s_s; sd < s_e; ++sd) {
        const double *dp = d + static_cast<size_t>(sd) * nin * 8;
        float *p10 = f1 + static_cast<size_t>(2 * sd) * nin * 4;
        float *p11 = f1 + static_cast<size_t>(2 * sd + 1) * nin * 4;
        float *p20 = f2 + static_cast<size_t>(2 * sd) * nin * 4;
        float *p21 = f2 + static_cast<size_t>(2 * sd + 1) * nin * 4;
        for (int ic = 0; ic < nin; ++ic) {
            const double *dc = dp + ic * 8;
            const float a0 = static_cast<float>(dc[0]);
            const float a1 = static_cast<float>(dc[1]);
            const float a2 = static_cast<float>(dc[4]);
            const float a3 = static_cast<float>(dc[5]);
            const float b0 = static_cast<float>(dc[2]);
            const float b1 = static_cast<float>(dc[3]);
            const float b2 = static_cast<float>(dc[6]);
            const float b3 = static_cast<float>(dc[7]);
            float *q10 = p10 + ic * 4, *q11 = p11 + ic * 4;
            float *q20 = p20 + ic * 4, *q21 = p21 + ic * 4;
            q10[0] = a0; q10[1] = a1; q10[2] = a2; q10[3] = a3;
            q20[0] = a0; q20[1] = a1; q20[2] = a2; q20[3] = a3;
            q11[0] = b0; q11[1] = b1; q11[2] = b2; q11[3] = b3;
            q21[0] = b0; q21[1] = b1; q21[2] = b2; q21[3] = b3;
        }
    }
}

static inline void qxs_sub_f2d(double *__restrict__ d, const float *__restrict__ fv,
                               const float *__restrict__ ft, int nvol, int nin,
                               int ith, int nth) {
    const int nsd = nvol / 8;
    const int s_s = (nsd * ith) / nth;
    const int s_e = (nsd * (ith + 1)) / nth;
    for (int sd = s_s; sd < s_e; ++sd) {
        double *dp = d + static_cast<size_t>(sd) * nin * 8;
        const float *v0 = fv + static_cast<size_t>(2 * sd) * nin * 4;
        const float *v1 = fv + static_cast<size_t>(2 * sd + 1) * nin * 4;
        const float *t0 = ft + static_cast<size_t>(2 * sd) * nin * 4;
        const float *t1 = ft + static_cast<size_t>(2 * sd + 1) * nin * 4;
        for (int ic = 0; ic < nin; ++ic) {
            double *dc = dp + ic * 8;
            const float *vc0 = v0 + ic * 4, *vc1 = v1 + ic * 4;
            const float *tc0 = t0 + ic * 4, *tc1 = t1 + ic * 4;
            dc[0] = static_cast<double>(vc0[0] - tc0[0]);
            dc[1] = static_cast<double>(vc0[1] - tc0[1]);
            dc[2] = static_cast<double>(vc1[0] - tc1[0]);
            dc[3] = static_cast<double>(vc1[1] - tc1[1]);
            dc[4] = static_cast<double>(vc0[2] - tc0[2]);
            dc[5] = static_cast<double>(vc0[3] - tc0[3]);
            dc[6] = static_cast<double>(vc1[2] - tc1[2]);
            dc[7] = static_cast<double>(vc1[3] - tc1[3]);
        }
    }
}

static double g_mb_t[7] = {0};
static int g_mb_calls = 0;

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::mult_batch(FineField *const *v,
                                                      const FineField *const *w, int nrhs) {
    if (nrhs < 2 || nrhs > 4 || !m_coarse_eo || !m_coarse_eo->has_fast_solver()) {
        for (int r = 0; r < nrhs; ++r)
            mult(*v[r], *w[r]);
        return;
    }

#pragma omp master
    {
        if (!m_batch_ready) {
            const int fnin = m_fine_w.nin(), fnvol = m_fine_w.nvol(), fnex = m_fine_w.nex();
            const int cnin = m_coarse_v.nin(), cnvol = m_coarse_v.nvol(), cnex = m_coarse_v.nex();
            for (int r = 0; r < 4; ++r) {
                m_b_fine_w[r].reset(fnin, fnvol, fnex);
                m_b_fine_v[r].reset(fnin, fnvol, fnex);
                m_b_fine_tmp[r].reset(fnin, fnvol, fnex);
                m_b_fine_r[r].reset(fnin, fnvol, fnex);
                m_b_coarse_v[r].reset(cnin, cnvol, cnex);
                m_b_coarse_w[r].reset(cnin, cnvol, cnex);
            }
            m_batch_ready = true;
        }
    }
#pragma omp barrier

    const int ith = ThreadManager::get_thread_id();
    double t0 = (ith == 0) ? MPI_Wtime() : 0.0;
    // 1. 双精度 -> 单精度并计算初始残差 m_b_fine_r[r] = D w[r] - w[r], v[r] = w[r]
    WorkingField *cv_ptrs[4], *cw_ptrs[4], *ft_ptrs[4];
    const WorkingField *fr_ptrs[4], *cw_cptrs[4];
    const int nth = ThreadManager::get_num_threads();
    const int fnvol = m_fine_w.nvol(), fnin = m_fine_w.nin();
    const auto elements = static_cast<std::size_t>(m_fine_w.ntot());
    const auto begin = elements * ith / nth;
    const auto end = elements * (ith + 1) / nth;
    for (int r = 0; r < nrhs; ++r) {
        if (sizeof(real_t0) == 8 && sizeof(real_t) == 4 && VLEND == 8 && VLENS == 4) {
            qxs_d2f_copy(m_b_fine_w[r].ptr(0), m_b_fine_v[r].ptr(0),
                         reinterpret_cast<const double *>(w[r]->ptr(0)), fnvol, fnin, ith, nth);
#pragma omp barrier
        } else if constexpr (std::is_same<FineField, WorkingField>::value) {
            // The same packing lets both work fields share one source pass.
            const auto *source = w[r]->ptr(0);
            auto *rhs = m_b_fine_w[r].ptr(0);
            auto *guess = m_b_fine_v[r].ptr(0);
            for (auto i = begin; i < end; ++i)
                guess[i] = rhs[i] = source[i];
#pragma omp barrier
        } else {
            AIndex_lex<real_t0, IMPL> index_d;
            AIndex_lex<real_t, IMPL2> index_f;
            convert(index_f, m_b_fine_w[r], index_d, *w[r]);
            copy(m_b_fine_v[r], m_b_fine_w[r]);
        }
        m_afoprF->mult(m_b_fine_r[r], m_b_fine_w[r]);
        sub(m_b_fine_r[r], m_b_fine_w[r]);
        cv_ptrs[r] = &m_b_coarse_v[r];
        cw_ptrs[r] = &m_b_coarse_w[r];
        cw_cptrs[r] = &m_b_coarse_w[r];
        fr_ptrs[r] = &m_b_fine_r[r];
        ft_ptrs[r] = &m_b_fine_tmp[r];
    }
    double t1 = (ith == 0) ? MPI_Wtime() : 0.0;

    // 2. 4-RHS 融合限制（测试向量只读 1 次！）
    m_multigrid->make_coarse_vector_batch(cv_ptrs, fr_ptrs, nrhs);
    double t2 = (ith == 0) ? MPI_Wtime() : 0.0;

    // 3. 4-RHS 融合粗格点求解（FP16 Yhat 只读 1 次 + 融合 MPI！）
    const WorkingField *cv_cptrs[4] = {cv_ptrs[0], cv_ptrs[1], cv_ptrs[2], cv_ptrs[3]};
    m_coarse_eo->solve_fast_batch(cw_ptrs, cv_cptrs, nrhs);
    double t3 = (ith == 0) ? MPI_Wtime() : 0.0;

    // 4. 4-RHS 融合延拓（测试向量只读 1 次！）
    m_multigrid->make_fine_vector_batch(ft_ptrs, cw_cptrs, nrhs);
    double t4 = (ith == 0) ? MPI_Wtime() : 0.0;

    // 5. 残差更新 + 4-RHS L2 复用的红黑 AVX-512 平滑器 + 单精度 -> 双精度
    for (int r = 0; r < nrhs; ++r) {
        sub(m_b_fine_v[r], m_b_fine_tmp[r]);
        m_afoprF->mult(m_b_fine_r[r], m_b_fine_v[r]);
        sub(m_b_fine_r[r], m_b_fine_w[r]);
    }
    double t5 = (ith == 0) ? MPI_Wtime() : 0.0;
    int sm_nconvs[4] = {-1, -1, -1, -1};
    real_t sm_diffs[4] = {-1.0f, -1.0f, -1.0f, -1.0f};
    m_smoother->solve_batch(ft_ptrs, fr_ptrs, nrhs, sm_nconvs, sm_diffs);
    double t6 = (ith == 0) ? MPI_Wtime() : 0.0;
    for (int r = 0; r < nrhs; ++r) {
        if (sizeof(real_t0) == 8 && sizeof(real_t) == 4 && VLEND == 8 && VLENS == 4) {
            qxs_sub_f2d(reinterpret_cast<double *>(v[r]->ptr(0)), m_b_fine_v[r].ptr(0),
                        m_b_fine_tmp[r].ptr(0), fnvol, fnin, ith, nth);
        } else if constexpr (std::is_same<FineField, WorkingField>::value) {
            auto *result = v[r]->ptr(0);
            const auto *left = m_b_fine_v[r].ptr(0);
            const auto *right = m_b_fine_tmp[r].ptr(0);
            for (auto i = begin; i < end; ++i)
                result[i] = left[i] - right[i];
        } else {
            sub(m_b_fine_v[r], m_b_fine_tmp[r]);
            AIndex_lex<real_t0, IMPL> index_d;
            AIndex_lex<real_t, IMPL2> index_f;
            convert(index_d, *v[r], index_f, m_b_fine_v[r]);
        }
    }
#pragma omp barrier
    double t7 = (ith == 0) ? MPI_Wtime() : 0.0;
    if (ith == 0) {
        g_mb_t[0] += t1 - t0;
        g_mb_t[1] += t2 - t1;
        g_mb_t[2] += t3 - t2;
        g_mb_t[3] += t4 - t3;
        g_mb_t[4] += t5 - t4;
        g_mb_t[5] += t6 - t5;
        g_mb_t[6] += t7 - t6;
        g_mb_calls++;
        if (g_mb_calls % 15 == 0 && Communicator::nodeid() == 0) {
            printf("MULT_BATCH(%d calls): pre=%.3f R=%.3f coarse=%.3f P=%.3f mid=%.3f sap=%.3f f2d=%.3f sum=%.3f\n",
                   g_mb_calls, g_mb_t[0], g_mb_t[1], g_mb_t[2], g_mb_t[3], g_mb_t[4], g_mb_t[5], g_mb_t[6],
                   g_mb_t[0]+g_mb_t[1]+g_mb_t[2]+g_mb_t[3]+g_mb_t[4]+g_mb_t[5]+g_mb_t[6]);
            fflush(stdout);
        }
    }
}

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::mult_as_setup(WorkingField &v, const WorkingField &w) {
    //  m_coarse_solver->set_init_mode(ASolver<WorkingField>::InitialGuess::ZERO);
    mult_single(v, w);
#pragma omp barrier
}

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::update_flop_count() {
#pragma omp master
    {
        const size_t Lvol = CommonParameters::Lvol();

        const double flop_restrict_site = get_flop_restrict_site(m_coarse_ncol);
        const double flop_prolong_site = get_flop_prolong_site(m_coarse_ncol);
        const double flop_other_float =
            m_afoprF->flop_count() +
            (flop_restrict_site + flop_prolong_site + 4 * 24) * static_cast<double>(Lvol) +
            m_afoprF->flop_count();
        double tmp = 0.0;
        m_accum_flop_coarse += m_coarse_solver->flop_count();
        m_accum_flop_smoother += m_smoother->flop_count();
        m_accum_flop_other += flop_other_float;
        tmp += m_coarse_solver->flop_count();
        tmp += m_smoother->flop_count();
        tmp += flop_other_float;
        m_accum_flop_float += tmp;
        m_accum_flop_restrict += flop_restrict_site * static_cast<double>(Lvol);
        m_accum_flop_prolong += flop_prolong_site * static_cast<double>(Lvol);
        vout.detailed("update_flop_count: flop_other_float=%e, m_accum_flop_float=%e, tmp=%e\n",
                      flop_other_float, m_accum_flop_float, tmp);
    }
}

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::reset_flop_count() {
    m_accum_flop_coarse = 0.0;
    m_accum_flop_smoother = 0.0;
    m_accum_flop_other = 0.0;
    m_accum_flop_float = 0.0;
    m_accum_flop_double = 0.0;

    m_time_f2d = 0.0;
    m_time_d2f = 0.0;
    m_time_double = 0.0;
    m_time_residual = 0.0;
    m_time_restriction = 0.0;
    m_time_coarse_solver = 0.0;
    m_time_smoother = 0.0;
    m_time_prolongation = 0.0;
    m_time_mult_total = 0.0;
    m_time_mult_single_total = 0.0;

    m_num_mult_called = 0;
    m_num_mult_single_called = 0;
}

template <typename FineField, typename WorkingField>
void APrecond_MG<FineField, WorkingField>::report_timer() {
    vout.general("%s: time budget\n", class_name.c_str());
    vout.general("Elapsed time:  restriction        : total %14.6e\n", m_time_restriction);
    vout.general("Elapsed time:  coarse solver      : total %14.6e\n", m_time_coarse_solver);
    vout.general("Elapsed time:  prolongation       : total %14.6e\n", m_time_prolongation);
    vout.general("Elapsed time:  smoother           : total %14.6e\n", m_time_smoother);
    vout.general("Elapsed time:  resudial(+lin.alg) : total %14.6e\n", m_time_residual);
    vout.general("Elapsed time:  convert(f2d)       : total %14.6e\n", m_time_f2d);
    vout.general("Elapsed time:  convert(d2f)       : total %14.6e\n", m_time_d2f);
    vout.general("Elapsed time:  double             : total %14.6e\n", m_time_double);
    vout.general("Elapsed time:  mult_single(total) : total %14.6e\n", m_time_mult_single_total);
    vout.general("Elapsed time:  mult (total)       : total %14.6e\n", m_time_mult_total);
    vout.general("  number of mult call : %d\n", m_num_mult_called);

    double flop_restrict = get_flop_restrict_site(m_coarse_ncol) * m_num_mult_single_called *
                           static_cast<double>(CommonParameters::Lvol());
    double flop_prolong = get_flop_prolong_site(m_coarse_ncol) * m_num_mult_single_called *
                          static_cast<double>(CommonParameters::Lvol());

    vout.general("  Flops: smoother (float)       : %14.6e GFlop/s\n",
                  flop_count_smoother() / m_time_smoother * 1.0e-9);
    vout.general("  Flops: coarse solver (float)  : %14.6e GFlop/s\n",
                  flop_count_coarse() / m_time_coarse_solver * 1.0e-9);
    vout.general("  Flops: float total            : %14.6e GFlop/s\n",
                  m_accum_flop_float / m_time_mult_single_total * 1.0e-9);
    vout.general("  Flops: restrict (float)       : %14.6e GFlop/s\n",
                  flop_restrict / m_time_restriction * 1.0e-9);
    vout.general("  Flops: prolong (float)        : %14.6e GFlop/s\n",
                  flop_prolong / m_time_prolongation * 1.0e-9);
}

// 显式实例化

template <>
const std::string APrecond_MG<AField<double, QXS>, AField<float, QXS>>::class_name =
    "APrecond_MG<AField<double,QXS>, AField<float,QXS> >";
template class APrecond_MG<AField<double, QXS>, AField<float, QXS>>;

template <>
const std::string APrecond_MG<AField<float, QXS>, AField<float, QXS>>::class_name =
    "APrecond_MG<AField<float,QXS>, AField<float,QXS> >";
template class APrecond_MG<AField<float, QXS>, AField<float, QXS>>;
