#include "schur.hpp"
#include <vector>
// 有理逼近 R(Q) = c I + Σ_j r_j (Q + p_j I)⁻¹，Q = M†M。
// 共享 Krylov 空间同时推进各个移位，最终逐极点校验真残差。
struct Rational {
    double c;
    std::vector<double> res, pole;
};
const double strange_mass = -0.2400;
const Rational action_pfe = {
    0.163770623718441,
    {0.000456950593274148, 0.000933070019211125, 0.00173260367764942, 0.00325334197095044,
     0.00618223198007706, 0.0118237931424094, 0.0226893233800592, 0.0436470377125287,
     0.0842552605967904, 0.163834105667813, 0.324048670587981, 0.667674513073305, 1.52011890693849,
     4.46787289574894, 28.5894502783284},
    {5.55835590775444e-05, 0.000416755864364307, 0.00139575880817907, 0.00378307619387897,
     0.00950643266149974, 0.023189559723109, 0.0558993621083468, 0.134164184434855,
     0.321874947989621, 0.774669290837093, 1.8820254251941, 4.68164410178872, 12.3608907310646,
     38.3422607790049, 204.873221861185}};
const Rational action_ipfe = {
    6.10610118771501,
    {-5.90262826538435e-06, -2.63363387226834e-05, -8.62160355606352e-05, -0.000263984258286453,
     -0.000792810319715722, -0.00236581977385576, -0.00704746125114149, -0.0210131715847004,
     -0.0629242233443976, -0.190538104129215, -0.592816342814611, -1.96992441194278,
     -7.70705574740274, -46.55440910469, -1281.70053339288},
    {0.000109335909283339, 0.000584211769074023, 0.00181216713967916, 0.00478464392272826,
     0.0119020708754186, 0.0289155646996088, 0.0695922442548162, 0.166959610676697,
     0.400720136243831, 0.965951931276981, 2.35629923417205, 5.92110728201649, 16.0486180482883,
     53.7484938194392, 402.99686403222}};
const Rational force_pfe = {
    0.0303920178459613,
    {0.00943108618345698, 0.0122499930158508, 0.0187308029056777, 0.0308130330025528,
     0.0521206555919226, 0.0890870585774984, 0.153090120000215, 0.26493803350899, 0.466760251501358,
     0.866223656646014, 1.8819154073627, 6.96033769739192},
    {5.23045292201785e-05, 0.000569214182255549, 0.00226724207135389, 0.00732861083302471,
     0.0222608882919378, 0.0662886891030569, 0.196319420401789, 0.582378159903323, 1.74664271771668,
     5.42569216297222, 18.850085313508, 99.6213166072174}};

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <utility>

static int refresh_mode = 0;
namespace {
struct ShiftState {
    explicit ShiftState(const Field_F &rhs) : x(half_volume, 1), direction(half_volume, 1) {
        x.set(0.0);
        copy(direction, rhs);
    }
    Field_F x, direction;
    int updates = 0;
};
using States = std::vector<std::unique_ptr<ShiftState>>;

void normal(OddSchur &M, Field_F &result, Field_F &tmp, const Field_F &x, double shift) {
    M.apply_normal(result, tmp, x);
    axpy(result, shift, x);
}

// 两个范数进入同一个 CG 曲率。一次性归约这两个实标量，
// 并保持 Field::norm2() 的本地格点顺序。
double shifted_curvature(const Field_F &image, const Field_F &direction, double shift) {
    const double *y = image.ptr(0);
    const double *p = direction.ptr(0);
    double local[2] = {0., 0.}, global[2];
    for (int k = 0; k < image.size(); ++k) {
        local[0] += y[k] * y[k];
        local[1] += p[k] * p[k];
    }
    Communicator::reduce_sum(2, global, local);
    return global[0] + shift * global[1];
}

int independent_cg(OddSchur &M, ShiftState &state, const Field_F &initial_residual, double shift,
                   double target_sq, int limit) {
    Field_F r(half_volume, 1), tmp(half_volume, 1), product(half_volume, 1);
    copy(r, initial_residual);
    copy(state.direction, r);
    double rr = r.norm2();
    int steps = 0;
    while (rr > target_sq && steps < limit) {
        normal(M, product, tmp, state.direction, shift);
        const double denominator = shifted_curvature(tmp, state.direction, shift);
        if (!(denominator > 0.0) || !std::isfinite(denominator))
            throw std::runtime_error("invalid shifted-CG curvature");
        const double step = rr / denominator;
        axpy(state.x, step, state.direction);
        axpy(r, -step, product);
        const double next = r.norm2();
        aypx(next / rr, state.direction, r);
        rr = next;
        ++steps;
    }
    return steps;
}

// 各移位的残差始终与最小正移位的残差共线。
// 一次 M^dag M 作用即可为每个活动极点提供一个迭代步。
int shared_cg(OddSchur &M, States &states, const std::vector<double> &poles, const Field_F &rhs,
              double target_sq, int limit) {
    if (!std::is_sorted(poles.begin(), poles.end()) || !(poles.front() > 0.0))
        throw std::runtime_error("multi-shift CG requires sorted positive poles");
    Field_F r(half_volume, 1), image(half_volume, 1), product(half_volume, 1);
    copy(r, rhs);
    ShiftState &base = *states.front();
    const double initial_norm = r.norm2();
    const char *error = nullptr;
    struct Recurrence {
        double z = 1.0, previous_z = 1.0;
        int updates = 0;
        bool active = true;
    };

#pragma omp parallel if (ThreadManager::get_num_threads_available() > 1)
    {
        const int ith = ThreadManager::get_thread_id(), nth = ThreadManager::get_num_threads();
        const auto begin = static_cast<size_t>(r.size()) * ith / nth;
        const auto end = static_cast<size_t>(r.size()) * (ith + 1) / nth;
        double *residual = r.ptr(0), *direction = base.direction.ptr(0), *x = base.x.ptr(0);
        const double *normal = product.ptr(0), *first = image.ptr(0);
        const double shift = poles.front();
        std::vector<Recurrence> rec(poles.size());
        double rr = initial_norm, previous_step = 1.0, previous_beta = 0.0;
        int steps = 0;
        const char *failure = nullptr;

        while (rr > target_sq && steps < limit) {
            M.apply_normal_team(product, image, base.direction);
#pragma omp barrier
            double norms[2] = {0., 0.};
            for (auto j = begin; j < end; ++j) {
                norms[0] += first[j] * first[j];
                norms[1] += direction[j] * direction[j];
            }
            ThreadManager::reduce_sum_global(norms, 2, ith, nth);
            const double curvature = norms[0] + shift * norms[1];
            if (!(curvature > 0.) || !std::isfinite(curvature)) {
                failure = "invalid multi-shift CG curvature";
                break;
            }
            const double step = rr / curvature;
            double next = 0.;
            for (auto j = begin; j < end; ++j) {
                x[j] += step * direction[j];
                residual[j] -= step * (normal[j] + shift * direction[j]);
                next += residual[j] * residual[j];
            }
            ThreadManager::reduce_sum_global(next, ith, nth);
            const double beta = next / rr;
            for (auto j = begin; j < end; ++j)
                direction[j] = residual[j] + beta * direction[j];
            ++steps;

            const double coupling = previous_beta * step / previous_step;
            for (size_t i = 1; i < poles.size(); ++i) {
                auto &s = rec[i];
                if (!s.active)
                    continue;
                const double reciprocal =
                    (1.0 + coupling + (poles[i] - shift) * step) / s.z - coupling / s.previous_z;
                if (!(reciprocal > 0.) || !std::isfinite(reciprocal)) {
                    failure = "invalid shifted residual recurrence";
                    break;
                }
                const double z = 1.0 / reciprocal, ratio = z / s.z;
                const double alpha = step * ratio, shifted_beta = beta * ratio * ratio;
                s.active = z * z * next > target_sq;
                double *shift_x = states[i]->x.ptr(0), *shift_p = states[i]->direction.ptr(0);
                if (s.active) {
                    for (auto j = begin; j < end; ++j) {
                        shift_x[j] += alpha * shift_p[j];
                        shift_p[j] = shifted_beta * shift_p[j] + z * residual[j];
                    }
                } else {
                    for (auto j = begin; j < end; ++j)
                        shift_x[j] += alpha * shift_p[j];
                }
                ++s.updates;
                s.previous_z = s.z;
                s.z = z;
            }
            if (failure)
                break;
            previous_step = step;
            previous_beta = beta;
            rr = next;
#pragma omp barrier
        }
#pragma omp master
        {
            error = failure;
            base.updates = steps;
            for (size_t i = 1; i < states.size(); ++i)
                states[i]->updates = rec[i].updates;
        }
    }
    if (error)
        throw std::runtime_error(error);
    return base.updates;
}

std::string solver_mode() {
    const char *env = std::getenv("CLOVER_HMC_STRANGE_SOLVER");
    const std::string choice = env ? env : "shared";
    if (choice != "independent" && choice != "shared" && choice != "shared-joint")
        throw std::runtime_error("invalid CLOVER_HMC_STRANGE_SOLVER mode");
    return choice;
}

void solve_joint(OddSchur &M, States &action, States &md, const Field_F &rhs, double target_sq) {
    // Both rational functions use the same right-hand side and normal operator.
    struct Pole {
        double shift;
        size_t index;
        bool for_md;
    };
    std::vector<Pole> sorted;
    sorted.reserve(action_pfe.pole.size() + force_pfe.pole.size());
    for (size_t i = 0; i < action_pfe.pole.size(); ++i)
        sorted.push_back({action_pfe.pole[i], i, false});
    for (size_t i = 0; i < force_pfe.pole.size(); ++i)
        sorted.push_back({force_pfe.pole[i], i, true});
    std::sort(sorted.begin(), sorted.end(),
              [](const Pole &a, const Pole &b) { return a.shift < b.shift; });

    States states;
    std::vector<double> poles;
    for (const auto &entry : sorted) {
        poles.push_back(entry.shift);
        states.emplace_back(new ShiftState(rhs));
    }
    const double start = MPI_Wtime();
    const int steps = shared_cg(M, states, poles, rhs, target_sq, max_iterations);
    hmc_mpi::report("KRYLOV joint shared %zu %d 0 0\n", poles.size(), steps);
    if (std::getenv("CLOVER_HMC_STRANGE_TIMING"))
        hmc_mpi::report("RHMC_TIMING joint krylov=%.6f\n", MPI_Wtime() - start);

    action.resize(action_pfe.pole.size());
    md.resize(force_pfe.pole.size());
    for (size_t i = 0; i < sorted.size(); ++i) {
        const auto &entry = sorted[i];
        (entry.for_md ? md : action)[entry.index] = std::move(states[i]);
    }
}
} // 命名空间
void evaluate(double h, double tol) {
    Parameters sp;
    sp.set_double("rho_uniform", rho);
    Projection_Stout_SU3 proj;
    Smear_APE smear(&proj, sp);
    std::unique_ptr<ForceSmear_APE> ds;
    if (refresh_mode != 2)
        ds.reset(new ForceSmear_APE(&proj, sp));
    Director_Smear dr(&smear);
    dr.set_parameters(1);
    Field_G u(volume, 4);
    Field_F phi(half_volume, 1);
    for (int i = 0; i < volume; ++i) {
        for (int mu = 0; mu < 4; ++mu) {
            const auto m = link_matrix(i, mu);
            for (int n = 0; n < 9; ++n)
                u.set_ri(n, i, mu, m[n].real(), m[n].imag());
        }
    }
    load_spinor("phi.bin", phi);
    OddSchur M(strange_mass, u, dr, ds.get());
    std::unique_ptr<Field_G> f;
    if (refresh_mode != 2) {
        f.reset(new Field_G(volume, 4));
        f->set(0.);
    }
    const std::string strategy = solver_mode();
    const bool shared = strategy != "independent";
    const double norm_sq = phi.norm2(), target_sq = norm_sq * tol * tol;
    if (!std::isfinite(norm_sq) || !(tol > 0.) || max_iterations < 1)
        throw std::runtime_error("invalid rational solver input");
    auto rational = [&](Field_F &out, const char *tag, const Rational &rt, bool force,
                        States states = {}) {
        copy(out, phi);
        scal(out, rt.c);
        if (rt.pole.empty() || rt.pole.size() != rt.res.size())
            throw std::runtime_error("invalid rational coefficients");
        int steps = 0, polish = 0, checks = 0;
        const bool solve = states.empty();
        if (solve)
            for (size_t i = 0; i < rt.pole.size(); ++i)
                states.emplace_back(new ShiftState(phi));
        const double start = MPI_Wtime();
        if (shared && solve)
            steps = shared_cg(M, states, rt.pole, phi, target_sq, max_iterations);
        const double krylov_seconds = MPI_Wtime() - start;
        double force_seconds = 0.;
        Field_F y(half_volume, 1), q(half_volume, 1);
        for (size_t i = 0; i < rt.pole.size(); ++i) {
            ShiftState &s = *states[i];
            const double pole = rt.pole[i];
            if (!shared) {
                s.updates = independent_cg(M, s, phi, pole, target_sq, max_iterations);
                steps += s.updates;
            }
            normal(M, q, y, s.x, pole);
            ++checks;
            axpy(q, -1., phi);
            double relative = norm_sq ? q.norm() / std::sqrt(norm_sq) : 0.0;
            if (relative > tol && s.updates < max_iterations) {
                scal(q, -1.);
                const int extra =
                    independent_cg(M, s, q, pole, target_sq, max_iterations - s.updates);
                polish += extra;
                s.updates += extra;
                normal(M, q, y, s.x, pole);
                ++checks;
                axpy(q, -1., phi);
                relative = q.norm() / std::sqrt(norm_sq);
            }
            hmc_mpi::report("SHIFT %s %.17g %zu %.17g %.17g %d\n", tag, h, i, pole, relative,
                            s.updates);
            if (!std::isfinite(relative))
                throw std::runtime_error("nonfinite true shifted residual");
            axpy(out, rt.res[i], s.x);
            if (force) {
                const double force_start = MPI_Wtime();
                M.derivative(*f, y, s.x, -rt.res[i]);
                force_seconds += MPI_Wtime() - force_start;
            }
        }
        hmc_mpi::report("KRYLOV %s %s %zu %d %d %d\n", tag, shared ? "shared" : "independent",
                        rt.pole.size(), steps, polish, checks);
        if (std::getenv("CLOVER_HMC_STRANGE_TIMING"))
            hmc_mpi::report("RHMC_TIMING %s krylov=%.6f force=%.6f total=%.6f\n",
                            tag, krylov_seconds, force_seconds, MPI_Wtime() - start);
    };
    if (refresh_mode == 2) {
        Field_F heat(half_volume, 1);
        rational(heat, "heat", action_ipfe, false);
        write_spinor("refreshed.bin", heat);
        return;
    }
    // 力梯度中点只需 MD 有理函数。
    States action_states, md_states;
    if (strategy == "shared-joint" && refresh_mode != 3)
        solve_joint(M, action_states, md_states, phi, target_sq);
    std::unique_ptr<Field_F> action;
    if (refresh_mode != 3) {
        action.reset(new Field_F(half_volume, 1));
        rational(*action, "action", action_pfe, false, std::move(action_states));
    }
    Field_F md(half_volume, 1);
    rational(md, "md", force_pfe, h == 0., std::move(md_states));
    if (action) {
        const double norm = action->norm2();
        hmc_mpi::report("ACTION %.17g %.17g %.17g %.17g\n", h, norm - global_volume * 6, norm,
                        dot(phi, md));
    }
    if (h != 0.)
        return;
    const double clover_start = MPI_Wtime();
    M.add_clover_force(*f);
    if (std::getenv("CLOVER_HMC_STRANGE_TIMING"))
        hmc_mpi::report("RHMC_TIMING clover transport=%.6f\n", MPI_Wtime() - clover_start);
    M.project_force(*f);
    hmc_mpi::report("DERIV %.17g\n", f->cmp_r(3, 0, 0) - f->cmp_r(1, 0, 0));
    save_force(*f, "force.bin");
}
int main(int argc, char **argv) {
    initialize(argc, argv, "CLOVER_HMC_FERMION_THREADS");
    int mode;
    double num, den;
    while (hmc_mpi::request(mode, num, den, target, max_iterations)) {
        read_binary_field(gauge_store, "u.bin");
        refresh_mode = mode;
        evaluate(0., target);
        done();
    }
    bridge_finalize();
}
