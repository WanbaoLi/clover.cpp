#include "solver_cli.hpp"
#include "field_checkpoint.hpp"
#include "multigrid_solver.hpp"
#include "configure.h"
#include "runtime/bridge_setup.h"
#include "runtime/bridge_init_factory.h"
#include "runtime/communicator.h"
#include "field/field_F.h"
#include "field/field_G.h"
#include "operator/fopr_Clover.h"
#include "io/ildg_io.h"
#include "field/source.h"
#include "gauge/staple_lex.h"
#include "gauge/projection_Stout_SU3.h"
#include "gauge/smear_APE.h"
#include "runtime/timer.h"
#include "solver/solver_BiCGStab_Cmplx.h"
#include "operator/fopr_Clover_eo.h"
#include <mpi.h>
#include <sys/stat.h>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>

static void require_all(bool local, const std::string &message) {
    int bad = local ? 0 : 1, any = 0;
    MPI_Allreduce(&bad, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (any)
        throw clover_checkpoint::CollectiveError(message);
}
static void validate_geometry(const SolveOptions &options, int ranks,
                              const std::vector<int> &packing) {
    long long volume = 1, local = 1, grid_volume = 1;
    for (int i = 0; i < 4; ++i) {
        if (options.grid[i] < 1 || options.lattice[i] < 1 || options.lattice[i] % options.grid[i] ||
            options.position[i] < 0 || options.position[i] >= options.lattice[i])
            throw std::runtime_error("invalid MPI grid, lattice dimension or source position");
        const int n = options.lattice[i] / options.grid[i];
        if ((options.method == "eo-bicgstab") && (options.lattice[i] % 2 || (i == 0 && n % 2)))
            throw std::runtime_error(
                "even-odd preconditioning requires even global extents and an even local X extent");
        if (options.method == "mg") {
            if (options.sap_block.empty() && n % packing[i])
                throw std::runtime_error(
                    "local size is incompatible with SAP and QXS coarse packing");
        }
        volume *= options.lattice[i];
        local *= n;
        grid_volume *= options.grid[i];
        // Field::ntot() stores a signed int; an SU(3) gauge has 18 reals in four directions.
        if (volume > std::numeric_limits<int>::max() ||
            local > std::numeric_limits<int>::max() / 72)
            throw std::runtime_error("global or local lattice exceeds Bridge++ field indexing; use "
                                     "more MPI ranks for a large local gauge");
    }
    if (grid_volume != ranks)
        throw std::runtime_error("MPI process count differs from the product of --grid");
}
static std::ofstream open_output(const std::string &path) {
    std::ofstream f(path.c_str());
    f << std::setprecision(17);
    return f;
}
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

    void load_even(const Field &solution, const Field &source) {
#pragma omp parallel
        {
            op.extract_even(even_solution, solution);
            op.preProp(even_source, odd_source, source);
        }
    }

    void restore(Field &solution, const Field &source) {
#pragma omp parallel
        {
            op.extract_even(even_solution, solution);
            op.preProp(even_source, odd_source, source);
            // The odd component is fixed by the source and the current even field.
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

// Resolve auto before allocating any lattice fields.
static void select_solver_and_grid(SolveOptions &options, int ranks, int &iterations, int &cycles) {
    const std::vector<int> scalar_packing(4, 1);
    const auto mg_packing = multigrid_packing(options);
    if (options.method == "mg" || options.method == "auto") {
        const auto mg_grid = options.grid.empty()
                                 ? clover_layout::choose(options.lattice, ranks, mg_packing)
                                 : options.grid;
        if (!mg_grid.empty() && clover_layout::compatible(options.lattice, mg_grid, mg_packing)) {
            options.method = "mg";
            options.grid = mg_grid;
        } else if (options.method == "mg") {
            throw std::runtime_error("no compatible MG grid for this method, rank count and QXS "
                                     "packing; select --method auto or bicgstab");
        }
    }
    if (options.method == "auto")
        options.method = "bicgstab";
    if ((options.profile_mg || options.mg_max_iters || !options.sap_block.empty() ||
         options.gcr_restart_requested) &&
        options.method != "mg")
        throw std::runtime_error("MG-specific options require a multigrid solve");
    if (options.precision == "single" && options.method != "mg")
        throw std::runtime_error("--precision single requires a multigrid solve");
    if (options.checkpoint && options.method != "bicgstab" && options.method != "eo-bicgstab")
        throw std::runtime_error("--checkpoint and --resume-from require bicgstab or eo-bicgstab");
    if (options.method == "mg" && (options.bicg_iterations || options.bicg_cycles))
        throw std::runtime_error("--bicg-iters and --bicg-cycles require a BiCGStab method");
    iterations = options.bicg_iterations ? options.bicg_iterations
                                         : (options.method == "eo-bicgstab" ? 12000 : 1000);
    cycles = options.bicg_cycles ? options.bicg_cycles : (options.method == "eo-bicgstab" ? 2 : 10);
    // The EO diagnostic counts both half-lattice applications per Schur multiplication.
    const long long maximum_count =
        std::numeric_limits<int>::max() / (options.method == "eo-bicgstab" ? 2 : 1);
    if (2LL * iterations * cycles + 1 > maximum_count)
        throw std::runtime_error("BiCGStab iteration budget exceeds the solver counter range");
    if (options.grid.empty())
        options.grid = clover_layout::choose(
            options.lattice, ranks,
            (options.method == "eo-bicgstab") ? std::vector<int>{2, 1, 1, 1} : scalar_packing);
    if (options.grid.empty())
        throw std::runtime_error("no MPI grid divides this lattice for the requested rank count");
    validate_geometry(options, ranks, mg_packing);
}

struct GaugeDiagnostics {
    double raw = 0;
    double stout = 0;
    std::string gauge_hash;
    std::string coordinates;
};

static GaugeDiagnostics read_and_smear_gauge(const SolveOptions &options,
                                             std::uint64_t gauge_offset, Field_G &smeared) {
    const int volume = smeared.nvol(), nd = smeared.nex();
    Parameters pp, sp;
    pp.set_string("verbose_level", "Crucial");
    sp.set_string("verbose_level", "Crucial");
    sp.set_double("rho_uniform", options.rho);
    GaugeDiagnostics gauges;
    {
        Field_G U(volume, nd);
        if (options.gauge == "unit")
            U.set_unit();
        else
            read_ildg_gauge(U, options.gauge, gauge_offset);
        if (options.checkpoint) {
            gauges.gauge_hash =
                clover_checkpoint::sha256(U.ptr(0), std::size_t(U.size()) * sizeof(double));
            std::vector<int> site(4);
            for (int d = 0; d < 4; ++d)
                site[d] = Communicator::ipe(d);
            gauges.coordinates = solve_join(site);
        }
        Projection_Stout_SU3 proj(pp);
        Smear_APE smear(&proj, sp);
        smear.smear(smeared, U);
        Staple_lex staple;
        gauges.raw = staple.plaquette(U);
        gauges.stout = staple.plaquette(smeared);
    }
    return gauges;
}

static void write_run_metadata(std::ostream &meta, const SolveOptions &options,
                               const std::string &requested_method, const GaugeDiagnostics &gauges,
                               double kappa, const std::string &operator_check,
                               const std::string &sap_block, double setup_seconds, int iterations,
                               int cycles) {
    meta << "key\tvalue\n"
         << "gauge\t" << options.gauge << "\nlattice\t" << solve_join(options.lattice) << "\ngrid\t"
         << solve_join(options.grid) << "\nposition\t" << solve_join(options.position)
         << "\nsource\t" << options.source << "\nrhs\t" << solve_join(options.rhs) << "\nmass\t"
         << options.mass << "\nkappa\t" << kappa << "\ncsw\t" << options.csw << "\nrho\t"
         << options.rho << "\nrequested_relative_tolerance\t" << options.tolerance
         << "\nindependent_acceptance_strict\t" << options.acceptance
         << "\nscalar_qxs_relative_l2\t" << operator_check << "\nraw_plaquette\t" << gauges.raw
         << "\nstout_plaquette\t" << gauges.stout << "\nprecision\t" << options.precision
         << "\nrequested_method\t" << requested_method << "\nsolver\t" << options.method
         << "\nsap_block\t" << sap_block << "\nthreads_per_rank\t" << options.threads << "\nnvec\t"
         << options.vectors << "\nsetup_steps\t" << options.setup_steps << "\nsmoother_iters\t"
         << options.smooth_steps << "\nmg_max_iters\t"
         << (options.mg_max_iters ? options.mg_max_iters : 5000) << "\nmg_outer\t"
         << (options.method == "mg" ? "gcr" : "NA") << "\ngcr_restart\t"
         << (options.method == "mg" ? options.gcr_restart : 0) << "\nsetup_seconds\t"
         << setup_seconds << "\nfields\t" << options.fields
         << "\nbasis\tBridge Dirac\nnormalization\t2*kappa\n";
    if (options.compact_eo)
        meta << "compact_eo\t1\n";
    if (options.method != "mg")
        meta << "initial_guess\t"
             << (!options.resume_from.empty()      ? "checkpoint"
                 : options.method == "eo-bicgstab" ? "zero"
                                                   : "source")
             << "\nbicg_max_iterations_per_cycle\t" << iterations << "\nbicg_max_cycles\t" << cycles
             << '\n';
    if (options.checkpoint)
        meta << "checkpoint_format\tclover-bicgstab-checkpoint-v1\n";
    if (!options.resume_from.empty())
        meta << "resume_from\t" << options.resume_from << '\n';
    if (options.method == "eo-bicgstab")
        meta << "schur_max_iterations_per_cycle\t" << iterations << "\nschur_max_cycles\t" << cycles
             << "\nschur_omega_tolerance\t0\n";
}

static int solve_propagator(SolveOptions options, int rank, int ranks) {
    const std::string requested_method = options.method;
    int iterations = 0, cycles = 0;
    select_solver_and_grid(options, ranks, iterations, cycles);
    std::vector<int> local(4);
    for (int d = 0; d < 4; ++d)
        local[d] = options.lattice[d] / options.grid[d];
    if (!rank)
        std::cout << "LAYOUT grid=" << solve_join(options.grid) << " local=" << solve_join(local)
                  << " ranks=" << ranks << " threads_per_rank=" << options.threads
                  << " method=" << options.method << std::endl;
    if (options.plan_layout)
        return 0;
    if (!options.resume_from.empty()) {
        bool available = true;
        if (!rank)
            for (int rhs : options.rhs)
                available =
                    available &&
                    std::ifstream(clover_checkpoint::prefix(options.resume_from, rhs) + ".ready")
                        .good();
        require_all(available, "a requested source has no committed checkpoint");
    }
    std::uint64_t gauge_offset = 0;
    if (options.gauge != "unit") {
        std::ifstream input(options.gauge.c_str(), std::ios::binary);
        require_all(bool(input), "cannot open ILDG gauge file on every rank");
        if (!rank)
            gauge_offset = ildg_payload_offset(options.gauge, options.lattice);
    }
    require_all(rank || ::mkdir(options.output.c_str(), 0770) == 0,
                "output must be a new directory with an existing writable parent");
    Parameters main;
    main.set_int_vector("lattice_size", options.lattice);
    main.set_int_vector("grid_size", options.grid);
    main.set_int("number_of_thread", options.threads);
    main.set_int("number_of_color", 3);
    main.set_string("log_filename", "stdout");
    main.set_string("ildg_log_filename", "stdout");
    main.set_string("verbose_level", "General");
    bridge_setup(main);
    const int volume = CommonParameters::Nvol(), nd = CommonParameters::Ndim(),
              nt = CommonParameters::Nt(), lt = options.lattice[3];
    Field_G smeared(volume, nd);
    const auto gauges = read_and_smear_gauge(options, gauge_offset, smeared);
    const double kappa = 1.0 / (2.0 * (4.0 + options.mass));
    Parameters op;
    op.set_string("fermion_type", "Clover");
    op.set_string("gamma_matrix_type", "Dirac");
    op.set_double("hopping_parameter", kappa);
    op.set_double("clover_coefficient", options.csw);
    op.set_int_vector("boundary_condition", {1, 1, 1, -1});
    op.set_string("verbose_level", "Crucial");
    std::unique_ptr<Fopr> reference_operator;
    auto make_full_operator = [&]() {
        reference_operator.reset(new Fopr_Clover(op));
        reference_operator->set_config(&smeared);
        reference_operator->set_mode("D");
    };
    if (!options.compact_eo)
        make_full_operator();
    const int initial_volume = options.compact_eo ? 0 : volume;
    Field_F source(initial_volume, 1), solution(initial_volume, 1), residual(initial_volume, 1);
    double setup_seconds = 0;
    std::string operator_check = "NA";
    std::string sap_block = "NA";
    std::unique_ptr<Solver_BiCGStab_Cmplx> bicg;
    std::unique_ptr<EvenOddBiCGStab> eo;
    Parameters eo_parameters = op;
    if (options.compact_eo)
        eo_parameters.set_bool("compact_eo_inverse", true);
    auto make_eo_operator = [&]() {
        Timer setup("even_odd_setup");
        setup.start();
        eo.reset(
            new EvenOddBiCGStab(eo_parameters, smeared, options.tolerance, iterations, cycles));
        setup.stop();
        return setup.elapsed_sec();
    };
    std::unique_ptr<MultigridSolver> multigrid;
    if (options.method == "mg") {
        multigrid = make_multigrid_solver(options, op, smeared, *reference_operator, source,
                                          solution, residual);
        setup_seconds = multigrid->setup_seconds;
        sap_block = solve_join(multigrid->block);
        std::ostringstream value;
        value << std::setprecision(17) << multigrid->operator_error;
        operator_check = value.str();
    } else if (options.method == "eo-bicgstab") {
        if (!options.compact_eo)
            setup_seconds = make_eo_operator();
    } else {
        bicg.reset(new Solver_BiCGStab_Cmplx(reference_operator.get()));
        bicg->set_parameters(iterations, cycles, options.tolerance * options.tolerance,
                             !options.resume_from.empty(), 0.7);
    }
    Parameters source_params;
    source_params.set_int_vector("source_position", options.position);
    source_params.set_string("verbose_level", "Crucial");
    std::unique_ptr<Source> source_builder;
    if (options.source == "point")
        source_builder.reset(new Source_Local(source_params));
    else
        source_builder.reset(new Source_Wall(source_params));
    const std::string dir = options.output + "/";
    std::ofstream meta, columns, times, field;
    if (!rank) {
        meta = open_output(dir + "run.tsv");
        columns = open_output(dir + "columns.tsv");
        times = open_output(dir + "timeslices.tsv");
        write_run_metadata(meta, options, requested_method, gauges, kappa, operator_check,
                           sap_block, setup_seconds, iterations, cycles);
        columns << "rhs\tspin\tcolor\tsource_norm2\tnconv\touter_loops\tsolver_"
                   "relative\tindependent_relative\tsolve_seconds\taccepted\n";
        times << "rhs\tt\tdensity\n";
        meta.flush();
        columns.flush();
        times.flush();
    }
    require_all(rank || (meta && columns && times), "cannot create result tables");
    if (options.fields == "full") {
        std::ostringstream name;
        name << dir << "field";
        for (int mu = 0; mu < 4; ++mu)
            name << '_' << Communicator::ipe(mu);
        name << ".f64";
        field.open(name.str().c_str(), std::ios::binary);
        require_all(bool(field),
                    "cannot create all rank-local field shards on the output filesystem");
    }
    std::vector<double> summed(lt, 0.0);
    bool all_columns_accepted = true;
    auto set_source = [&](int rhs) {
        source_builder->set(source, rhs);
        if (options.source == "wall")
            scal(source, double(options.lattice[0]) * options.lattice[1] * options.lattice[2]);
    };
    // Reuse the smeared links and MG hierarchy for each spin-color source.
    for (int rhs : options.rhs) {
        double compact_setup = 0.0;
        if (options.compact_eo) {
            if (options.resume_from.empty())
                compact_setup += make_eo_operator();
            else {
                make_full_operator();
                residual.reset(volume, 1);
            }
            source.reset(volume, 1);
            solution.reset(volume, 1);
        }
        set_source(rhs);
        const double source_norm = source.norm2();
        if (!options.resume_from.empty()) {
            const double saved =
                clover_checkpoint::read(options, rhs, rank, ranks, gauges.coordinates,
                                        gauges.gauge_hash, solution.ptr(0), solution.size());
            reference_operator->mult(residual, solution);
            axpy(residual, -1.0, source);
            const double initial = std::sqrt(residual.norm2() / source_norm);
            // Grouping floating-point reductions differently may change the recomputed norm.
            const double allowance = 128 * std::numeric_limits<double>::epsilon() *
                                     (1 + std::sqrt(solution.norm2() / source_norm) + saved);
            require_all(std::isfinite(initial) && std::isfinite(allowance) &&
                            std::abs(initial - saved) <= allowance,
                        "checkpoint residual differs from independently reapplying this full Dirac "
                        "operator");
            if (!rank) {
                meta << "resume_initial_relative_rhs_" << rhs << '\t' << initial << '\n';
                meta.flush();
                std::cout << "RESUME_COLUMN " << rhs
                          << " independent_relative=" << std::setprecision(17) << initial
                          << std::endl;
            }
            if (options.compact_eo) {
                reference_operator.reset();
                residual.reset(0, 0);
                source.reset(0, 0);
                compact_setup += make_eo_operator();
                source.reset(volume, 1);
                set_source(rhs);
            }
            if (eo) {
                eo->restore(solution, source);
                if (options.compact_eo) {
                    eo.reset();
                    make_full_operator();
                    residual.reset(volume, 1);
                }
                reference_operator->mult(residual, solution);
                axpy(residual, -1.0, source);
                const double projected = std::sqrt(residual.norm2() / source_norm);
                require_all(std::isfinite(projected),
                            "non-finite full residual after reconstructing the EO initial guess");
                if (!rank) {
                    meta << "resume_eo_projected_relative_rhs_" << rhs << '\t' << projected << '\n';
                    meta.flush();
                }
                if (options.compact_eo) {
                    // Rebuild the Schur system after the full operator verified the projected
                    // field.
                    reference_operator.reset();
                    residual.reset(0, 0);
                    source.reset(0, 0);
                    compact_setup += make_eo_operator();
                    source.reset(volume, 1);
                    set_source(rhs);
                    eo->load_even(solution, source);
                }
            }
        }
        if (options.compact_eo && !rank) {
            meta << "compact_eo_setup_seconds_rhs_" << rhs << '\t' << compact_setup << '\n';
            meta.flush();
        }
        int operator_applications = 0;
        double solver_error = 0, seconds = 0;
        bool solver_converged = true;
        int outer_loops = 0;
        if (multigrid) {
            const auto result = multigrid->solve(solution, source, options.profile_mg, rhs);
            operator_applications = result.applications;
            outer_loops = result.iterations;
            solver_error = result.relative_residual;
            seconds = result.seconds;
        } else {
            Timer solve("source_column");
            solve.start();
            if (eo)
                solver_converged = eo->solve(solution, source, operator_applications, solver_error,
                                             !options.resume_from.empty());
            else {
#pragma omp parallel
                {
                    const bool ok =
                        bicg->try_solve(solution, source, operator_applications, solver_error);
#pragma omp master
                    {
                        solver_converged = ok;
                    }
                }
            }
            solve.stop();
            seconds = solve.elapsed_sec();
            outer_loops = eo ? (operator_applications / 2 - 1) / 2 : operator_applications / 2;
        }
        if (options.compact_eo) {
            eo.reset();
            make_full_operator();
            residual.reset(volume, 1);
        }
        reference_operator->mult(residual, solution);
        axpy(residual, -1.0, source);
        const double true_error = std::sqrt(residual.norm2() / source_norm);
        const bool accept =
            solver_converged && std::isfinite(true_error) && true_error < options.acceptance;
        all_columns_accepted = all_columns_accepted && accept;
        if (options.checkpoint && !accept && std::isfinite(true_error))
            clover_checkpoint::write(options, rhs, rank, ranks, gauges.coordinates,
                                     gauges.gauge_hash, solution.ptr(0), solution.size(),
                                     true_error);
        // Checkpoints store the solver normalization. Published fields use 2*kappa.
        scal(solution, 2.0 * kappa);
        if (options.fields == "full") {
            field.write(reinterpret_cast<const char *>(solution.ptr(0)),
                        std::streamsize(solution.size()) * sizeof(double));
            field.flush();
            require_all(bool(field), "error writing full field shards");
        }
        std::vector<double> local(lt, 0.0), global(lt, 0.0);
        const int slice_doubles = (volume / nt) * solution.nin(), t0 = Communicator::ipe(3) * nt;
#pragma omp parallel for schedule(static)
        for (int t = 0; t < nt; ++t) {
            const double *values = solution.ptr(t * slice_doubles);
            double density = 0;
            for (int i = 0; i < slice_doubles; ++i)
                density += values[i] * values[i];
            local[t0 + t] = density;
        }
        Communicator::reduce_sum(lt, global.data(), local.data());
        if (!rank) {
            columns << rhs << '\t' << rhs / 3 << '\t' << rhs % 3 << '\t' << source_norm << '\t'
                    << operator_applications << '\t' << outer_loops << '\t' << solver_error << '\t'
                    << true_error << '\t' << seconds << '\t' << accept << '\n';
            columns.flush();
            for (int t = 0; t < lt; ++t) {
                times << rhs << '\t' << t << '\t' << global[t] << '\n';
                summed[t] += global[t];
            }
            times.flush();
            std::cout << "COLUMN " << rhs << " independent_relative=" << std::setprecision(17)
                      << true_error << " accepted=" << accept << std::endl;
        }
        if (options.compact_eo) {
            reference_operator.reset();
            source.reset(0, 0);
            solution.reset(0, 0);
            residual.reset(0, 0);
        }
    }
    if (options.fields == "full")
        field.close();
    if (!rank) {
        for (int t = 0; t < lt; ++t)
            times << "sum\t" << t << '\t' << summed[t] << '\n';
        meta.close();
        columns.close();
        times.close();
    }
    require_all((options.fields != "full" || bool(field)) && (rank || (meta && columns && times)),
                "error finalizing result files");
    if (!rank) {
        std::ofstream status = open_output(dir + (all_columns_accepted ? "COMPLETE" : "FAILED"));
        status << options.rhs.size() << " source columns\n";
        status.close();
        if (!status)
            throw std::runtime_error("cannot write result status");
    }
    return all_columns_accepted ? 0 : 1;
}
int main(int argc, char **argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << solve_usage();
        return 0;
    }
    SolveOptions options;
    try {
        options = solve_options(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n' << solve_usage();
        return 2;
    }
    bridge_initialize(&argc, &argv);
    int rank = 0, ranks = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    int rc = 0;
    try {
        rc = solve_propagator(options, rank, ranks);
    } catch (const clover_checkpoint::CollectiveError &e) {
        if (rank == 0)
            std::cerr << "clover-solve: " << e.what() << std::endl;
        rc = 2;
    } catch (const std::exception &e) {
        std::cerr << "clover-solve rank " << rank << ": " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 2);
        return 2;
    }
    bridge_finalize();
    return rc;
}
