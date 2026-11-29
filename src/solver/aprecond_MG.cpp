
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
