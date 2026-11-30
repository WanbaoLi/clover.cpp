#include "multigrid_solver.hpp"
#include "clover_sap_geometry.hpp"
#include "solver_cli.hpp"
#include "field/afield.h"
#include "field/afield-inc.h"
#include "operator/afopr_Clover.h"
#include "operator/afopr_Clover_dd.h"
#include "runtime/communicator.h"
#include "runtime/timer.h"
#include "solver/asolver_MG.h"
#include "define_vlen.h"

#include <cmath>
#include <cstdint>
#include <limits>

namespace {

using DoubleField = AField<double, QXS>;
using FloatField = AField<float, QXS>;

// 用同一个确定性源分别作用打包算符和标量算符，返回相对差。
// 这是 MG 结果可信的前提：打包路径的打包/还原不能改变算符本身。
template <class FineField>
double check_operator(AFopr_Clover<FineField> &fine_operator, Fopr &scalar, Field_F &source,
                      Field_F &solution, Field_F &ref, FineField &packed_source,
                      FineField &packed_solution, const std::vector<int> &L) {
    const int nx = CommonParameters::Nx(), ny = CommonParameters::Ny(), nz = CommonParameters::Nz(),
              nt = CommonParameters::Nt();
    const int x0 = Communicator::ipe(0) * nx, y0 = Communicator::ipe(1) * ny,
              z0 = Communicator::ipe(2) * nz, t0 = Communicator::ipe(3) * nt;
    const int volume = CommonParameters::Nvol();
#pragma omp parallel for schedule(static)
    for (int site = 0; site < volume; ++site) {
        const int xx = x0 + site % nx, y = y0 + (site / nx) % ny, z = z0 + (site / (nx * ny)) % nz,
                  t = t0 + site / (nx * ny * nz);
        const std::uint32_t index = 24U * (((std::uint32_t(t) * L[2] + z) * L[1] + y) * L[0] + xx);
        double *values = source.ptr(24 * site);
        for (int c = 0; c < 24; ++c) {
            std::uint32_t h = (index + c + 1U) * 2654435761U;
            h ^= h >> 16;
            values[c] = std::ldexp(static_cast<double>(h), -32) - 0.5;
        }
    }
    scalar.mult(ref, source);
#pragma omp parallel
    {
        fine_operator.convert(packed_source, source);
        fine_operator.mult(packed_solution, packed_source);
        fine_operator.reverse(solution, packed_solution);
    }
    axpy(solution, -1.0, ref);
    return std::sqrt(solution.norm2() / ref.norm2());
}

// 把选定的精度打包成 QXS 场，并持有 MG 层级。
// 对外的 solve() 只接收普通 Field_F，打包和还原都在这里完成。
template <class FineField> class PackedMultigridSolver : public MultigridSolver {
    AFopr_Clover<FineField> fine_operator;
    FineField packed_source, packed_solution;
    std::unique_ptr<AFopr_Clover_dd<FloatField>> block_operator;
    ASolver_MG<FineField> hierarchy;

    Parameters outer_settings(const SolveOptions &options) const {
        Parameters settings;
        settings.set_int("maximum_number_of_iteration",
                         options.mg_max_iters ? options.mg_max_iters : 500);
        settings.set_int("maximum_number_of_restart", options.mg_max_iters ? 1 : 10);
        // FP32 的内层残差会在刷新前受舍入限制，给真实残差留出余量。
        const double inner_tolerance =
            options.precision == "single" ? 0.25 * options.tolerance : options.tolerance;
        settings.set_double("convergence_criterion_squared", inner_tolerance * inner_tolerance);
        settings.set_int("gcr_restart", options.gcr_restart);
        // 刷新后的 FP32 真实残差同样受算符舍入限制。
        const double verified_tolerance =
            options.precision == "single" ? 0.8 * options.tolerance : options.tolerance;
        settings.set_double("gcr_verified_criterion_squared",
                            verified_tolerance * verified_tolerance);
        settings.set_string("verbose_level", "General");
        return settings;
    }

    Parameters coarse_settings(const SolveOptions &options) const {
        Parameters settings;
        settings.set_int_vector("sap_block", block);
        settings.set_int("setup_number_of_vectors", options.vectors);
        settings.set_int("setup_number_of_step", options.setup_steps);
        settings.set_int("maximum_number_of_iteration", 200);
        settings.set_int("maximum_number_of_restart", 1);
        settings.set_double("convergence_criterion_squared", 2.5e-3);
        settings.set_int("smoother_number_of_iteration", options.smooth_steps);
        settings.set_double("smoother_convergence_criterion_squared", 1e-3);
        settings.set_string("verbose_level", "Crucial");
        return settings;
    }

public:
    PackedMultigridSolver(const SolveOptions &options, const Parameters &op, Field_G &gauge,
                          Fopr &scalar, Field_F &source, Field_F &solution, Field_F &scratch)
        : fine_operator(op), packed_source(source.nin(), source.nvol(), 1),
          packed_solution(source.nin(), source.nvol(), 1) {
        fine_operator.set_config(&gauge);
        fine_operator.set_mode("D");
        operator_error = check_operator(fine_operator, scalar, source, solution, scratch,
                                        packed_source, packed_solution, options.lattice);
        const double operator_tolerance =
            sizeof(typename FineField::real_t) == sizeof(float) ? 1e-6 : 1e-12;
        if (!std::isfinite(operator_error) || operator_error >= operator_tolerance)
            throw std::runtime_error("independent scalar/QXS operator check failed");

        std::vector<int> local(4);
        for (int axis = 0; axis < 4; ++axis)
            local[axis] = options.lattice[axis] / options.grid[axis];
        block = options.sap_block.empty() ? clover_qxs::sap_blocks(local, VLENXS, VLENYS)
                                          : options.sap_block;

        Parameters settings = outer_settings(options);
        settings.set_Parameters("MultiGrid_Level1", coarse_settings(options));
        Parameters block_settings = op;
        block_settings.set_int_vector("sap_block", block);
        block_settings.set_int_vector("block_size", block);
        block_operator.reset(new AFopr_Clover_dd<FloatField>(block_settings));
        block_operator->set_config(&gauge);

        hierarchy.set_parameters(settings);
        hierarchy.set_foprD(&fine_operator);
        hierarchy.set_foprF(block_operator.get());
        hierarchy.init_solver();
        Timer setup("mg_setup");
        setup.start();
        hierarchy.run_setup();
        setup.stop();
        setup_seconds = setup.elapsed_sec();
    }

    MultigridResult solve(Field_F &solution, const Field_F &source, bool profile,
                          int rhs) override {
        MultigridResult result;
        typename FineField::real_t packed_residual = 0;
#pragma omp parallel
        {
            fine_operator.convert(packed_source, source);
            packed_solution.set(0.0);
        }
        if (profile)
            hierarchy.reset_flop_count();
        Timer timer("source_column");
        timer.start();
#pragma omp parallel
        {
            hierarchy.solve(packed_solution, packed_source, result.applications, packed_residual);
        }
        result.relative_residual = packed_residual;
        result.iterations = hierarchy.outer_iterations();
        timer.stop();
        if (profile) {
            vout.general("MG solve profile for RHS %d\n", rhs);
            hierarchy.flop_count();
        }
#pragma omp parallel
        {
            fine_operator.reverse(solution, packed_solution);
        }
        result.seconds = timer.elapsed_sec();
        return result;
    }

    std::vector<MultigridResult> solve_batch(std::vector<Field_F *> &solutions,
                                             const std::vector<const Field_F *> &sources) override {
        const int nrhs = static_cast<int>(solutions.size());
        std::vector<MultigridResult> results(nrhs);
        if (nrhs < 2 || nrhs > 4) {
            for (int r = 0; r < nrhs; ++r)
                results[r] = solve(*solutions[r], *sources[r], false, r);
            return results;
        }
        FineField b_src[4], b_sol[4];
        FineField *sol_ptrs[4];
        const FineField *src_ptrs[4];
        for (int r = 0; r < nrhs; ++r) {
            b_src[r].reset(packed_source.nin(), packed_source.nvol(), 1);
            b_sol[r].reset(packed_solution.nin(), packed_solution.nvol(), 1);
            sol_ptrs[r] = &b_sol[r];
            src_ptrs[r] = &b_src[r];
        }
#pragma omp parallel
        {
            for (int r = 0; r < nrhs; ++r) {
                fine_operator.convert(b_src[r], *sources[r]);
                b_sol[r].set(0.0);
            }
        }
        int nconvs[4] = {0, 0, 0, 0}, iters[4] = {0, 0, 0, 0};
        typename FineField::real_t diffs[4] = {0, 0, 0, 0};
        Timer timer("source_batch");
        timer.start();
#pragma omp parallel
        {
            hierarchy.solve_batch(sol_ptrs, src_ptrs, nrhs, nconvs, diffs, iters);
        }
        timer.stop();
        const double per_col = timer.elapsed_sec() / nrhs;
#pragma omp parallel
        {
            for (int r = 0; r < nrhs; ++r)
                fine_operator.reverse(*solutions[r], b_sol[r]);
        }
        for (int r = 0; r < nrhs; ++r) {
            results[r].applications = nconvs[r];
            results[r].iterations = iters[r];
            results[r].relative_residual = diffs[r];
            results[r].seconds = per_col;
        }
        return results;
    }
};
} // namespace

std::vector<int> multigrid_packing(const SolveOptions &options) {
    // 粗格点每维都要装下完整的 SIMD 向量：x/y 取两倍向量长度，z/t 取 4。
    std::vector<int> mg_packing{2 * VLENXS, 2 * VLENYS, 4, 4};
    if (!options.sap_block.empty()) {
        const int lanes[] = {VLENXS, VLENYS, 1, 1};
        for (int axis = 0; axis < 4; ++axis) {
            const int n = options.sap_block[axis];
            if (n % lanes[axis] || n > std::numeric_limits<int>::max() / lanes[axis])
                throw std::runtime_error("--sap-block is incompatible with QXS vector packing");
            mg_packing[axis] = n * lanes[axis];
        }
    }
    return mg_packing;
}

std::unique_ptr<MultigridSolver> make_multigrid_solver(const SolveOptions &options,
                                                       const Parameters &parameters, Field_G &gauge,
                                                       Fopr &reference, Field_F &source,
                                                       Field_F &solution, Field_F &scratch) {
    // 外层 GCR 和精细算符用同一种精度；粗层固定为 single。
    if (options.precision == "single") {
        return std::unique_ptr<MultigridSolver>(new PackedMultigridSolver<FloatField>(
            options, parameters, gauge, reference, source, solution, scratch));
    }
    return std::unique_ptr<MultigridSolver>(new PackedMultigridSolver<DoubleField>(
        options, parameters, gauge, reference, source, solution, scratch));
}