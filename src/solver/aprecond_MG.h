/*!
    @file    aprecond_MG.h
    @brief   多重网格预条件器（SIMD 版本）
    @author  KANAMORI Issaku (kanamori)
*/

#ifndef APRECOND_MG_H
#define APRECOND_MG_H

#include <cstdio>
#include <cstdlib>

#include <string>
using std::string;

#include <vector>
using std::vector;

#include "runtime/commonParameters.h"
#include "io/bridgeIO.h"
using Bridge::vout;
#include "runtime/timer.h"
#include "operator/afopr.h"

#include "solver/asolver_BiCGStab_Cmplx.h"
#include "operator/afopr_Clover_coarse.h"
#include "solver/MultiGrid.h"
#include "solver/aprecond.h"

/*!
    说明待补充。
*/

template <typename FineField, typename WorkingField>
class APrecond_MG : public APrecond<FineField> {
public:
    typedef typename FineField::real_t real_t0;   // 假定为 double
    typedef typename WorkingField::real_t real_t; // 假定为 float
    typedef MultiGrid<WorkingField, WorkingField> MultiGrid_t;
    typedef typename MultiGrid_t::Index_t block_index_t;

    static const Impl IMPL = FineField::IMPL;
    static const Impl IMPL2 = WorkingField::IMPL;

    static const std::string class_name;

private:
    ASolver<WorkingField> *m_coarse_solver;
    AFopr_Clover_coarse_eo<WorkingField> *m_coarse_eo = nullptr;
    ASolver<WorkingField> *m_smoother;
    const MultiGrid_t *m_multigrid;

    AFopr<FineField> *m_afoprD;    // 双精度
    AFopr<WorkingField> *m_afoprF; // 单精度

    WorkingField m_coarse_v, m_coarse_w, m_coarse_rhs_eo, m_coarse_sol_eo;
    WorkingField m_fine_w, m_fine_v, m_fine_tmp, m_fine_r;
    WorkingField m_b_fine_w[4], m_b_fine_v[4], m_b_fine_tmp[4], m_b_fine_r[4];
    WorkingField m_b_coarse_v[4], m_b_coarse_w[4];
    bool m_batch_ready = false;
    FineField m_fine_vecD, m_fine_debugD, m_fine_rD;
    //  const std::vector<WorkingField> *m_testvectors;

    double m_accum_flop_coarse;
    double m_accum_flop_smoother;
    double m_accum_flop_other;
    double m_accum_flop_float;
    double m_accum_flop_double;
    double m_accum_flop_restrict;
    double m_accum_flop_prolong;

    int m_coarse_ncol;

    // 各组成部分的耗时
    double m_time_f2d;
    double m_time_d2f;
    double m_time_residual;
    double m_time_restriction;
    double m_time_coarse_solver;
    double m_time_smoother;
    double m_time_prolongation;
    double m_time_mult_single_total;
    double m_time_mult_total;
    double m_time_double;
    int m_num_mult_called;        //!< 乘法调用次数
    int m_num_mult_single_called; //!< 乘法调用次数

    //  unique_ptr<Timer> m_timer_f2d;  // float to double
    //  unique_ptr<Timer> m_timer_d2f;  // double to flaot
    //  unique_ptr<Timer> m_timer_residual;
    //  unique_ptr<Timer> m_timer_restrcition;
    //  unique_ptr<Timer> m_timer_coarse_solver;
    //  unique_ptr<Timer> m_timer_smoother;
    //  unique_ptr<Timer> m_timer_prolongation;
    //  unique_ptr<Timer> m_timer_mult_single_total;

public:
    APrecond_MG() { init(); }

    void mult(FineField &, const FineField &);
    void mult_batch(FineField *const *v, const FineField *const *w, int nrhs) override;
    void mult_as_setup(WorkingField &, const WorkingField &);
    void reset_flop_count();
    void set_coarse_solver(ASolver<WorkingField> *solver);
    void set_coarse_eo(AFopr_Clover_coarse_eo<WorkingField> *coarse_eo) {
        m_coarse_eo = coarse_eo;
        if (m_coarse_eo) {
            const int nin = m_coarse_eo->field_nin();
            const int nvol = m_coarse_eo->field_nvol();
            const int nex = m_coarse_eo->field_nex();
            m_coarse_rhs_eo.reset(nin, nvol, nex);
            m_coarse_sol_eo.reset(nin, nvol, nex);
        }
    }
    void set_smoother(ASolver<WorkingField> *solver);

    void set_multigrid(const MultiGrid_t *multigrid) { m_multigrid = multigrid; }

    void set_fopr(AFopr<FineField> *foprD, AFopr<WorkingField> *foprF) {
        m_afoprD = foprD;
        m_afoprF = foprF;
    }
    void report_timer();

    double flop_count() { return m_accum_flop_float + m_accum_flop_double; }
    double flop_count_coarse() const { return m_accum_flop_coarse; }
    double flop_count_smoother() const { return m_accum_flop_smoother; }
    double flop_count_other() const { return m_accum_flop_other; }
    double flop_count_double() const { return m_accum_flop_double; }

private:
    void init();
    void tidyup();
    void update_flop_count();
    void mult_single(WorkingField &, const WorkingField &);
};

#endif // 头文件保护
