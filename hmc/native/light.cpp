#include "schur.hpp"
#include <deque>
#include <map>
#include <utility>

// 复场实内积下的最小残差时间顺序预测器。
// 用当前规范场重新计算每个镜像。不同质量对各自保留历史。
using SolutionHistory = std::deque<Field_F>;
static std::map<std::pair<double, double>, SolutionHistory> past_solutions;

inline int chronological_guess(OddSchur &M, const SolutionHistory &stored, const Field_F &rhs,
                               Field_F &x, Field_F &residual) {
    std::vector<Field_F> directions, images;
    Field_F y(half_volume, 1);
    const double rhs_norm = rhs.norm();
    for (auto prev = stored.rbegin(); prev != stored.rend(); ++prev) {
        Field_F v(*prev), a(half_volume, 1);
        M.apply(y, v, false);
        M.apply(a, y, true);
        const double before = a.norm();
        if (!(before > 0.))
            continue;
        // 相邻 MD 解接近共线，故做两遍改进 Gram-Schmidt。
        for (int pass = 0; pass < 2; ++pass)
            for (size_t j = 0; j < images.size(); ++j) {
                const double coefficient = dot(images[j], a);
                axpy(a, -coefficient, images[j]);
                axpy(v, -coefficient, directions[j]);
            }
        const double length = a.norm();
        if (length < 1.e-10 * before)
            continue;
        scal(a, 1. / length);
        scal(v, 1. / length);
        const double coefficient = dot(a, rhs);
        axpy(x, coefficient, v);
        images.push_back(a);
        directions.push_back(v);
    }
    // 进入 CG 前显式计算 b-MdagM*x；预测太弱或退化时取零。
    M.apply(y, x, false);
    M.apply(residual, y, true);
    aypx(-1., residual, rhs);
    const double predicted = residual.norm();
    if (!std::isfinite(predicted) || predicted > rhs_norm) {
        x.set(0.);
        copy(residual, rhs);
        return 0;
    }
    return static_cast<int>(images.size());
}

#include "../../solver/clover_sap_geometry.hpp"
#include <cstdlib>
#include <cstring>
#if defined(USE_ALT_CODE) && defined(USE_ALT_QXS)
#include "field/afield.h"
#include "field/afield-inc.h"
#include "operator/afopr_Clover.h"
#include "operator/afopr_Clover_dd.h"
#include "define_vlen.h"
#include "solver/asolver_MG.h"
#endif

namespace hmc_light {
struct Timings {
    double read = 0., prepare = 0., setup = 0., update = 0., mg = 0., cg = 0., force = 0.;
    const char *hierarchy = "none";
    int gcr_iterations = 0;
};

inline std::string solver_mode() {
    const char *value = std::getenv("CLOVER_HMC_LIGHT_SOLVER");
    return value ? value : "cg";
}

inline std::vector<int> sap_blocks(const std::vector<int> &dims) {
#if defined(USE_ALT_CODE) && defined(USE_ALT_QXS)
    return clover_qxs::sap_blocks(dims, VLENXS, VLENYS);
#else
    throw std::runtime_error("light MG requires a Bridge++ QXS build");
#endif
}

#if defined(USE_ALT_CODE) && defined(USE_ALT_QXS)
using DoubleField = AField<double, QXS>;
using FloatField = AField<float, QXS>;

class LightHierarchy {
    const double mass, tolerance, basis_mass;
    const int restart;
    Field_G gauge;

public:
    LightHierarchy(Field &fat, double mass, double tolerance, int restart,
                   const LightHierarchy *previous)
        : mass(mass), tolerance(tolerance), basis_mass(previous ? previous->basis_mass : mass),
          restart(restart), gauge(fat) {
        const auto block = sap_blocks(dimensions);
        Parameters fermion, level, settings;
        fermion.set_string("fermion_type", "Clover");
        fermion.set_string("gamma_matrix_type", "Dirac");
        fermion.set_double("hopping_parameter", .5 / (4. + mass));
        fermion.set_double("clover_coefficient", coeff);
        fermion.set_int_vector("boundary_condition", {1, 1, 1, -1});
        fermion.set_string("verbose_level", "Crucial");
        fermion.set_int_vector("sap_block", block);
        fermion.set_int_vector("block_size", block);
        level.set_int_vector("sap_block", block);
        level.set_int("setup_number_of_vectors", 24);
        level.set_int("setup_number_of_step", 1);
        level.set_int("maximum_number_of_iteration", 200);
        level.set_int("maximum_number_of_restart", 1);
        level.set_double("convergence_criterion_squared", 2e-2);
        level.set_int("smoother_number_of_iteration", 4);
        level.set_double("smoother_convergence_criterion_squared", 1e-3);
        level.set_string("verbose_level", "Crucial");
        settings.set_Parameters("MultiGrid_Level1", level);
        settings.set_int("maximum_number_of_iteration", 500);
        settings.set_int("maximum_number_of_restart", 10);
        settings.set_int("gcr_restart", restart);
        settings.set_double("convergence_criterion_squared", .01 * tolerance * tolerance);
        settings.set_string("verbose_level", "Crucial");

        dirac.reset(new AFopr_Clover<DoubleField>(fermion));
        packed.reset(new AFopr_Clover_dd<FloatField>(fermion));
        dirac->set_config(&gauge);
        dirac->set_mode("D");
        packed->set_config(&gauge);
        solver.set_parameters(settings);
        solver.set_foprD(dirac.get());
        solver.set_foprF(packed.get());
        solver.init_solver();
        if (previous) {
            const char *opt = std::getenv("CLOVER_HMC_AFFINE_COARSE");
            affine_retarget = opt && std::strcmp(opt, "1") == 0 &&
                              previous->deferred_projections == 0 && previous->same_gauge(gauge);
            const double ratio = affine_retarget ? (4.0 + previous->mass) / (4.0 + mass) : 0.0;
            solver.reuse_basis_from(previous->solver, ratio);
        } else {
            solver.run_setup();
        }
    }

    bool matches(double requested_mass, double requested_tolerance, int requested_restart) const {
        return mass == requested_mass && tolerance == requested_tolerance && restart == requested_restart;
    }

    bool can_seed(double requested_mass) const { return requested_mass >= basis_mass; }

    bool same_gauge(const Field &fat) const {
        const auto bytes = static_cast<size_t>(fat.ntot()) * sizeof(double);
        int changed = std::memcmp(gauge.ptr(0), fat.ptr(0), bytes) != 0;
        int changed_any = 0;
        Communicator::reduce_max(1, &changed_any, &changed, 0);
        return !changed_any;
    }

    const char *update(Field &fat, int projection_interval, bool force_projection) {
        const bool changed = !same_gauge(fat);
        if (changed) {
            copy(gauge, fat);
            dirac->set_config(&gauge);
            packed->set_config(&gauge);
            ++deferred_projections;
        }
        if (deferred_projections == 0)
            return "reuse";
        // Only the preconditioner may lag. Both fine operators use the current gauge.
        if (!force_projection && deferred_projections < projection_interval)
            return "lagged";
        solver.refresh_coarse_operator();
        deferred_projections = 0;
        return "update";
    }

    bool affine_retarget = false;
    int deferred_projections = 0;
    std::unique_ptr<AFopr_Clover<DoubleField>> dirac;
    std::unique_ptr<AFopr_Clover_dd<FloatField>> packed;
    ASolver_MG<DoubleField> solver;
};
#endif

struct Multigrid {
    const std::string mode = solver_mode();
    const int basis_interval = [] {
        const char *value = std::getenv("CLOVER_HMC_BASIS_UPDATE_INTERVAL");
        return value ? std::stoi(value) : 0;
    }();
    const int terminal_projection_interval = [] {
        const char *value = std::getenv("CLOVER_HMC_TERMINAL_PROJECTION_INTERVAL");
        return value ? std::max(1, std::stoi(value)) : 1;
    }();
    const int terminal_gcr_restart = [] {
        const char *value = std::getenv("CLOVER_HMC_MG_TERMINAL_GCR_RESTART");
        return value ? std::stoi(value) : 16;
    }();
    const bool terminal_history = [] {
        const char *value = std::getenv("CLOVER_HMC_TERMINAL_DIRAC_HISTORY");
        return value && std::strcmp(value, "1") == 0;
    }();
    int gauge_changes = 0;
#if defined(USE_ALT_CODE) && defined(USE_ALT_QXS)
    std::unique_ptr<LightHierarchy> cached;
    std::unique_ptr<DoubleField> history[2];
#endif

    bool enabled() const { return mode == "mg" || mode == "mg-reuse" || mode == "mg-shared"; }

    void reset() {
        gauge_changes = 0;
#if defined(USE_ALT_CODE) && defined(USE_ALT_QXS)
        cached.reset();
        for (auto &previous : history)
            previous.reset();
#endif
    }
};

// M=A_o^{-1} S，其中 S 为奇子空间的 Schur 补。完整 D 之逆的
// 奇块即 S^{-1}。在 fat 链接上 D^dag=gamma5 D gamma5。
inline int correct_normal(Field_F &x, const Field_F &residual, OddSchur &op, Field &fat,
                          double mass, double tolerance, Multigrid &mg, Timings &timing,
                          bool terminal = false) {
#if defined(USE_ALT_CODE) && defined(USE_ALT_QXS)
    const double start = MPI_Wtime();
    std::unique_ptr<LightHierarchy> temporary;
    auto &hierarchy = mg.mode == "mg" ? temporary : mg.cached;
    const bool refresh_basis = mg.mode == "mg-shared" && mg.basis_interval > 0 &&
                               hierarchy && !hierarchy->same_gauge(fat) &&
                               ++mg.gauge_changes % mg.basis_interval == 0;
    const int restart = terminal ? mg.terminal_gcr_restart : 16;
    bool reused = false;
    if (hierarchy && hierarchy->matches(mass, tolerance, restart)) {
        reused = true;
        const int projection_interval = terminal && mg.mode == "mg-shared"
                                            ? mg.terminal_projection_interval
                                            : 1;
        timing.hierarchy = hierarchy->update(fat, projection_interval, refresh_basis);
        timing.update += MPI_Wtime() - start;
    } else if (mg.mode == "mg-shared" && hierarchy && hierarchy->can_seed(mass)) {
        reused = true;
        hierarchy.reset(new LightHierarchy(fat, mass, tolerance, restart, hierarchy.get()));
        timing.hierarchy = hierarchy->affine_retarget ? "affine" : "share";
        timing.update += MPI_Wtime() - start;
    } else {
        hierarchy.reset();
        hierarchy.reset(new LightHierarchy(fat, mass, tolerance, restart, nullptr));
        timing.hierarchy = "build";
        timing.setup += MPI_Wtime() - start;
    }
    if (refresh_basis && reused) {
        const double refresh_start = MPI_Wtime();
        hierarchy->solver.improve_setup_basis();
        timing.update += MPI_Wtime() - refresh_start;
        timing.hierarchy = "adaptive";
    }
    const double solve_start = MPI_Wtime();
    auto &dirac = *hierarchy->dirac;
    auto &solver = hierarchy->solver;
    Field_F source(volume, 1), full(volume, 1), odd(half_volume, 1), weighted(half_volume, 1);
    DoubleField b(source.nin(), volume, 1), solution(source.nin(), volume, 1);
    int calls = 0;
    auto invert = [&](const Field_F &in, Field_F &out, int slot) {
        auto &previous = mg.history[slot];
        const bool keep_history = terminal && mg.terminal_history;
        const bool warm = keep_history && previous;
        if (keep_history && !previous)
            previous.reset(new DoubleField(source.nin(), volume, 1));
        int count = 0;
        double diff = 0;
#pragma omp parallel
        {
            dirac.convert(b, in);
            solution.set(0.0);
            if (warm) {
                copy(solution, *previous);
                solver.solve_with_guess(solution, b, count, diff);
            } else {
                solver.solve(solution, b, count, diff);
            }
            if (keep_history)
                copy(*previous, solution);
            dirac.reverse(out, solution);
        }
        calls += count;
        timing.gcr_iterations += solver.outer_iterations();
    };
    source.set(0.0);
    op.idx.reverseField(source, residual, 1);
    mult_GM(full, op.gamma5, source);
    invert(full, source, 0);
    mult_GM(full, op.gamma5, source);
    op.idx.convertField(odd, full, 1);
    op.block.D(weighted, odd, 1); // (M^dag)^{-1}r = A_o S^{-dag} r
    op.block.D(odd, weighted, 1); // M^{-1} 的右端项：A_o (M^dag)^{-1}r
    source.set(0.0);
    op.idx.reverseField(source, odd, 1);
    invert(source, full, 1);
    op.idx.convertField(odd, full, 1);
    axpy(x, 1.0, odd);
    timing.mg += MPI_Wtime() - solve_start;
    return calls;
#else
    throw std::runtime_error("light MG requires a Bridge++ QXS build");
#endif
}
} // 命名空间 hmc_light

namespace {
Parameters stout_parameters() {
    Parameters parameters;
    parameters.set_double("rho_uniform", rho);
    return parameters;
}

// Adjacent Hasenbusch factors share a mass. Keep its prepared Schur operator
// while the native worker is still evaluating the same gauge field.
struct LightGauge {
    Field_G u{volume, 4};
    Parameters parameters = stout_parameters();
    Projection_Stout_SU3 projection;
    Smear_APE smear{&projection, parameters};
    Director_Smear dr{&smear};
    std::unique_ptr<ForceSmear_APE> derivative_smear;
    std::vector<Matrix> gauge;
    std::unique_ptr<OddSchur> previous;
    double previous_mass = 0.;

    explicit LightGauge(bool force) {
        dr.set_parameters(1);
        if (force) {
            derivative_smear.reset(new ForceSmear_APE(&projection, parameters));
            gauge = gauge_store;
        }
        for (int i = 0; i < volume; ++i) {
            for (int mu = 0; mu < 4; ++mu) {
                const auto &m = gauge_store[4 * i + mu];
                for (int n = 0; n < 9; ++n)
                    u.set_ri(n, i, mu, m[n].real(), m[n].imag());
            }
        }
    }

    bool matches() const {
        int changed = gauge != gauge_store;
        int any_changed = 0;
        Communicator::reduce_max(1, &any_changed, &changed, 0);
        return !any_changed;
    }

    std::unique_ptr<OddSchur> acquire(double mass) {
        if (previous && mass == previous_mass)
            return std::move(previous);
        return std::unique_ptr<OddSchur>(new OddSchur(mass, u, dr, derivative_smear.get()));
    }
};
// CG 解正规方程 M†M x = b，输入残差 r = b - M†M x。
//
// 每步 α = (r†r)/||M p||²，x ← x + αp，r ← r - αM†M p。
// β = ||r_new||²/||r_old||²，p ← r_new + βp。调用者随后重算真残差。
int polish_normal(OddSchur &op, Field_F &x, Field_F &r, Field_F &p,
                  Field_F &image, Field_F &normal_image, double rr, double limit) {
    int iterations = 0;
    while (rr > limit && iterations < max_iterations) {
        op.apply_normal(normal_image, image, p);
        const double alpha = rr / image.norm2();
        axpy(x, alpha, p);
        axpy(r, -alpha, normal_image);
        const double next = r.norm2();
        aypx(next / rr, p, r);
        rr = next;
        ++iterations;
    }
    return iterations;
}
} // namespace

void evaluate(double num, double den, bool ratio, int refresh_mode, LightGauge &links,
              hmc_light::Multigrid &mg, hmc_light::Timings &timing, double prepare_start) {
    auto &u = links.u;
    auto &dr = links.dr;
    Field_F phi(half_volume, 1);
    load_spinor("phi.bin", phi);
    const auto mass_pair = std::make_pair(num, den);
    if (refresh_mode == 2) {
        past_solutions.erase(mass_pair);
        Field_F rhs(half_volume, 1);
        {
            OddSchur M(num, u, dr, nullptr);
            M.apply(rhs, phi, true);
        }
        if (!ratio) {
            timing.prepare = MPI_Wtime() - prepare_start;
            write_spinor("refreshed.bin", rhs);
            hmc_mpi::report("REFRESH 0 0\n");
            return;
        }
        // M^dag eta 是分母反演唯一的分子输入端。
        // 先释放分子可避免同时保存两套本地逆。
        Field_F out(half_volume, 1);
        int iterations = 0;
        double residual = 0.;
        {
            OddSchur denominator(den, u, dr, nullptr);
            Field_F z(half_volume, 1), p(half_volume, 1), r(half_volume, 1), y(half_volume, 1),
                q(half_volume, 1);
            copy(r, rhs);
            z.set(0.);
            const double initial = r.norm2();
            timing.prepare = MPI_Wtime() - prepare_start;
            if (mg.enabled() && initial > 0.) {
                const int calls =
                    hmc_light::correct_normal(z, r, denominator, *dr.get_config(), den, target, mg, timing);
                denominator.apply_normal(q, y, z);
                copy(r, rhs);
                axpy(r, -1., q);
                hmc_mpi::report("MG_NORMAL refresh %d %.17g %d\n", calls,
                                r.norm() / std::sqrt(initial), timing.gcr_iterations);
            }
            const double cg_start = MPI_Wtime();
            copy(p, r);
            iterations = polish_normal(denominator, z, r, p, y, q, r.norm2(),
                                       initial * target * target);
            denominator.apply_normal(q, out, z);
            axpy(q, -1., rhs);
            residual = q.norm() / std::sqrt(initial);
            timing.cg = MPI_Wtime() - cg_start;
        }
        write_spinor("refreshed.bin", out);
        hmc_mpi::report("REFRESH %.17g %d\n", residual, iterations);
        return;
    }
    if (links.previous_mass != num && (!ratio || links.previous_mass != den))
        links.previous.reset();
    auto numerator = links.acquire(num);
    auto &M = *numerator;
    auto P = ratio ? links.acquire(den) : nullptr;
    Field_F rhs(half_volume, 1), x(half_volume, 1), r(half_volume, 1), p(half_volume, 1),
        y(half_volume, 1), q(half_volume, 1);
    if (ratio)
        P->apply(rhs, phi, true);
    else
        copy(rhs, phi);
    copy(r, rhs);
    copy(p, r);
    x.set(0.);
    const double initial = r.norm2();
    const int depth = refresh_mode >= 11 && refresh_mode <= 17 ? refresh_mode - 10 : 0;
    int used = 0;
    if (depth) {
        auto &history = past_solutions[mass_pair];
        if (!history.empty())
            used = chronological_guess(M, history, rhs, x, r);
        copy(p, r);
    }
    double rr = r.norm2();
    const double starting_residual = std::sqrt(rr / initial);
    timing.prepare = MPI_Wtime() - prepare_start;
    if (mg.enabled() && rr > initial * target * target) {
        const int calls = hmc_light::correct_normal(x, r, M, *dr.get_config(), num, target, mg, timing, !ratio);
        M.apply_normal(q, y, x);
        copy(r, rhs);
        axpy(r, -1., q);
        rr = r.norm2();
        copy(p, r);
        hmc_mpi::report("MG_NORMAL action %d %.17g %d\n", calls, std::sqrt(rr / initial),
                        timing.gcr_iterations);
    }
    const double cg_start = MPI_Wtime();
    const int it = polish_normal(M, x, r, p, y, q, rr, initial * target * target);
    M.apply_normal(q, y, x);
    axpy(q, -1., rhs);
    const double residual = q.norm() / rhs.norm();
    timing.cg = MPI_Wtime() - cg_start;
    if (!std::isfinite(residual) || residual > 1.5 * target) {
        std::fprintf(stderr, "Schur true residual %.17g after %d iterations, target %.17g\n",
                     residual, it, target);
        throw std::runtime_error("Schur true residual");
    }
    if (depth) {
        auto &history = past_solutions[mass_pair];
        history.push_back(x);
        while (static_cast<int>(history.size()) > depth)
            history.pop_front();
        hmc_mpi::report("CHRONO %d %d %.17g %.17g %d\n", depth, used, starting_residual, residual,
                        it);
    }
    // 在归约前先构造逐分量差值，以扣除 ||phi||^2。
    Field_F px(half_volume, 1);
    if (ratio)
        P->apply(px, x, false);
    else
        copy(px, x);
    axpy(px, -1., phi);
    hmc_mpi::report("RATIO %.17g %.17g %.17g %.17g %d\n", 0., dot(rhs, x), dot(phi, px), residual,
                    it);
    {
        const double force_start = MPI_Wtime();
        Field_G f(volume, 4);
        f.set(0.);
        if (ratio) {
            P->derivative(f, phi, x, 1.);
            P->add_clover_force(f);
        }
        M.derivative(f, y, x, -1.);
        M.add_clover_force(f);
        M.project_force(f);
        hmc_mpi::report("DERIV %.17g\n", f.cmp_r(3, 0, 0) - f.cmp_r(1, 0, 0));
        timing.force = MPI_Wtime() - force_start;
        save_force(f, "force.bin");
    }
    links.previous_mass = num;
    links.previous = std::move(numerator);
}
int main(int argc, char **argv) {
    if (argc == 6 && std::string(argv[1]) == "--check-mg") {
        try {
            std::vector<int> dims;
            for (int i = 2; i < 6; ++i)
                dims.push_back(std::stoi(argv[i]));
            hmc_light::sap_blocks(dims);
            return 0;
        } catch (const std::exception &ex) {
            std::fprintf(stderr, "%s\n", ex.what());
            return 2;
        }
    }
    initialize(argc, argv, "CLOVER_HMC_FERMION_THREADS");
    {
        hmc_light::Multigrid mg;
        std::unique_ptr<LightGauge> links;
        const bool profile = std::getenv("CLOVER_HMC_LIGHT_TIMING") != nullptr;
        int mode;
        double num, den;
        while (hmc_mpi::request(mode, num, den, target, max_iterations)) {
            hmc_light::Timings timing;
            const double start = MPI_Wtime();
            read_binary_field(gauge_store, "u.bin");
            timing.read = MPI_Wtime() - start;
            const double prepare_start = MPI_Wtime();
            if (mode == 2) {
                // Refresh starts a new solve sequence and needs no force workspace.
                mg.reset();
                links.reset();
                LightGauge heatbath(false);
                evaluate(num, den, den != 9., mode, heatbath, mg, timing, prepare_start);
            } else {
                if (links && !links->matches())
                    links.reset();
                if (!links)
                    links.reset(new LightGauge(true));
                evaluate(num, den, den != 9., mode, *links, mg, timing, prepare_start);
            }
            if (profile) {
                hmc_mpi::report("HMC_LIGHT_TIMING %s read=%.6f prepare=%.6f setup=%.6f update=%.6f "
                                "mg=%.6f cg=%.6f force=%.6f total=%.6f\n",
                                timing.hierarchy, timing.read, timing.prepare, timing.setup,
                                timing.update, timing.mg, timing.cg, timing.force, MPI_Wtime() - start);
            }
            done();
        }
    }
    bridge_finalize();
}
