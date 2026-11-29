#pragma once

#include "field/field_G.h"
#include "operator/fopr_Clover_eo.h"
#include "runtime/commonParameters.h"
#include "runtime/parameters.h"
#include "solver/solver_BiCGStab_Cmplx.h"

// 偶奇预条件 BiCGStab。半格点 Schur 系统由 Fopr_Clover_eo 提供。
class EvenOddBiCGStab {
    Fopr_Clover_eo op;
    Solver_BiCGStab_Cmplx solver;
    Field even_source, odd_source, even_solution;

public:
    EvenOddBiCGStab(const Parameters &parameters, Field_G &gauge, double tolerance,
                    int iterations_per_cycle, int maximum_cycles)
        : op(parameters), solver(&op) {
        op.set_config(&gauge);
        const int nin = 2 * CommonParameters::Nc() * CommonParameters::Nd(),
                  half = gauge.nvol() / 2;
        even_source.reset(nin, half, 1);
        odd_source.reset(nin, half, 1);
        even_solution.reset(nin, half, 1);
        op.set_mode("D");
        Parameters settings;
        settings.set_int("maximum_number_of_iteration", iterations_per_cycle);
        settings.set_int("maximum_number_of_restart", maximum_cycles);
        settings.set_double("convergence_criterion_squared", tolerance * tolerance);
        settings.set_bool("use_initial_guess", true);
        settings.set_double("Omega_tolerance", 0.0);
        settings.set_string("verbose_level", "Detailed");
        solver.set_parameters(settings);
    }

    // 从全尺寸解中取出偶分量，并由源构造奇分量。
    void load_even(const Field &solution, const Field &source) {
#pragma omp parallel
        {
            op.extract_even(even_solution, solution);
            op.preProp(even_source, odd_source, source);
        }
    }

    // 用源和当前偶分量重建完整的解。
    void restore(Field &solution, const Field &source) {
#pragma omp parallel
        {
            op.extract_even(even_solution, solution);
            op.preProp(even_source, odd_source, source);
            op.postProp(solution, even_solution, odd_source);
        }
    }

    bool solve(Field &solution, const Field &source, int &multiplications, double &relative,
               bool restored) {
        bool converged = false;
        int schur_multiplications = 0;
#pragma omp parallel
        {
            if (!restored) {
                even_solution.set(0.0);
                op.preProp(even_source, odd_source, source);
            }
#pragma omp barrier
            const bool ok =
                solver.try_solve(even_solution, even_source, schur_multiplications, relative);
#pragma omp master
            {
                converged = ok;
            }
#pragma omp barrier
            op.postProp(solution, even_solution, odd_source);
        }
        multiplications = 2 * schur_multiplications;
        return converged;
    }
};
