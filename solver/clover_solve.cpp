// clover-solve：Wilson–Clover 传播子求解器。
//
// 建议按下面的顺序阅读本文件：
//   main()                     命令行入口，只负责 Bridge 初始化和异常边界
//   solve_propagator()         求解前的一次性准备：布局、输出目录、Bridge 环境
//   PropagatorRun::run()       主流程：读规范场 → 建算符 → 逐列求解 → 收尾
//
// 每一列（spin, color）都走同样的三步：
//   prepare_column()  准备源，必要时从检查点恢复初始解
//   solve_column()    调用 MG / EO-BiCGStab / BiCGStab
//   publish_column()  独立残差校验、写场、写表格
//
// 三种求解方式的字段生命周期不同：
//   - mg：一直使用全尺寸场，MG 层级自带粗格点存储；
//   - bicgstab：一直使用全尺寸场；
//   - eo-bicgstab：使用半格点 Schur 系统，compact 模式下按列临时创建以省内存。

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
#include <limits>
#include <memory>
#include <utility>

namespace {

// 所有 rank 共同判断成败：任一 rank 失败就抛出，保证 MPI 程序一致退出。
void require_all(bool local, const std::string &message) {
    int bad = local ? 0 : 1, any = 0;
    MPI_Allreduce(&bad, &any, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if (any)
        throw clover_checkpoint::CollectiveError(message);
}

// 在分配任何格点场之前检查几何、MPI 网格与索引上限。
void validate_geometry(const SolveOptions &options, int ranks, const std::vector<int> &packing) {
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
        // Field::ntot() 用有符号 int；每条 SU(3) 规范链存 4 个方向 × 18 个实数。
        if (volume > std::numeric_limits<int>::max() ||
            local > std::numeric_limits<int>::max() / 72)
            throw std::runtime_error("global or local lattice exceeds Bridge++ field indexing; use "
                                     "more MPI ranks for a large local gauge");
    }
    if (grid_volume != ranks)
        throw std::runtime_error("MPI process count differs from the product of --grid");
}

std::ofstream open_output(const std::string &path) {
    std::ofstream f(path.c_str());
    f << std::setprecision(17);
    return f;
}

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

// 在分配格点场之前先定下算法和 MPI 布局：auto 会挑一个与 QXS 打包兼容的网格。
void select_solver_and_grid(SolveOptions &options, int ranks, int &iterations, int &cycles) {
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
    // 下面这些选项只对特定求解器有意义，混用时直接报错而不是默默忽略。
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
    // EO 诊断把每次 Schur 乘法记作两次半格点应用，计数器范围要按这个换算。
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

// 规范场的诊断量：用于 run.tsv 和检查点校验。
struct GaugeData {
    double raw = 0;
    double stout = 0;
    std::string hash;
    std::string coordinates;
};

// 一列求解的统计量。
struct ColumnResult {
    int applications = 0;
    int outer_loops = 0;
    double solver_error = 0;
    double seconds = 0;
    bool converged = true;
};

// 一次求解任务的全部状态。方法按执行顺序排列，run() 是唯一的顶层入口。
// 这样每个方法只做一件事，规范场、算符和输出表格也不必在函数之间传来传去。
class PropagatorRun {
public:
    PropagatorRun(SolveOptions options, std::string requested_method, int iterations, int cycles,
                  int rank, int ranks, std::uint64_t gauge_offset)
        : options_(std::move(options)), requested_method_(std::move(requested_method)),
          iterations_(iterations), cycles_(cycles), rank_(rank), ranks_(ranks),
          gauge_offset_(gauge_offset), smeared_(CommonParameters::Nvol(), CommonParameters::Ndim()),
          source_(first_volume(), 1), solution_(first_volume(), 1), residual_(first_volume(), 1),
          kappa_(1.0 / (2.0 * (4.0 + options_.mass))), dir_(options_.output + "/") {
        summed_.assign(options_.lattice[3], 0.0);
    }

    int run() {
        read_and_smear_gauge();
        build_operators();
        open_result_files();
        for (int rhs : options_.rhs) {
            const double source_norm = prepare_column(rhs);
            const ColumnResult result = solve_column(rhs);
            publish_column(rhs, source_norm, result);
        }
        close_result_files();
        return all_accepted_ ? 0 : 1;
    }

private:
    // compact 模式下第一次分配场用 0 卷，逐列再按需扩展。
    int first_volume() const { return options_.compact_eo ? 0 : CommonParameters::Nvol(); }
    int volume() const { return CommonParameters::Nvol(); }
    int nt() const { return CommonParameters::Nt(); }
    int lt() const { return options_.lattice[3]; }

    // 读规范场并做一步 stout 涂抹。检查点哈希对应涂抹前的原始规范场。
    void read_and_smear_gauge() {
        const int nd = smeared_.nex();
        Parameters projection_params, smear_params;
        projection_params.set_string("verbose_level", "Crucial");
        smear_params.set_string("verbose_level", "Crucial");
        smear_params.set_double("rho_uniform", options_.rho);

        Field_G gauge(volume(), nd);
        if (options_.gauge == "unit")
            gauge.set_unit();
        else
            read_ildg_gauge(gauge, options_.gauge, gauge_offset_);
        if (options_.checkpoint) {
            gauge_.hash =
                clover_checkpoint::sha256(gauge.ptr(0), std::size_t(gauge.size()) * sizeof(double));
            std::vector<int> site(4);
            for (int d = 0; d < 4; ++d)
                site[d] = Communicator::ipe(d);
            gauge_.coordinates = solve_join(site);
        }

        Projection_Stout_SU3 projection(projection_params);
        Smear_APE smearing(&projection, smear_params);
        smearing.smear(smeared_, gauge);

        Staple_lex staple;
        gauge_.raw = staple.plaquette(gauge);
        gauge_.stout = staple.plaquette(smeared_);
    }

    // 建立 Wilson–Clover 算符与选定的求解器。三种方法的公共部分只在这里出现一次。
    void build_operators() {
        op_.set_string("fermion_type", "Clover");
        op_.set_string("gamma_matrix_type", "Dirac");
        op_.set_double("hopping_parameter", kappa_);
        op_.set_double("clover_coefficient", options_.csw);
        op_.set_int_vector("boundary_condition", {1, 1, 1, -1});
        op_.set_string("verbose_level", "Crucial");

        if (!options_.compact_eo)
            make_full_operator();
        eo_parameters_ = op_;
        if (options_.compact_eo)
            eo_parameters_.set_bool("compact_eo_inverse", true);

        if (options_.method == "mg") {
            multigrid_ = make_multigrid_solver(options_, op_, smeared_, *full_operator_, source_,
                                               solution_, residual_);
            setup_seconds_ = multigrid_->setup_seconds;
            sap_block_ = solve_join(multigrid_->block);
            std::ostringstream value;
            value << std::setprecision(17) << multigrid_->operator_error;
            operator_check_ = value.str();
        } else if (options_.method == "eo-bicgstab") {
            // compact 模式把 EO 算符的建立推迟到每一列，这里不做。
            if (!options_.compact_eo)
                setup_seconds_ = make_eo_operator();
        } else {
            bicg_.reset(new Solver_BiCGStab_Cmplx(full_operator_.get()));
            bicg_->set_parameters(iterations_, cycles_, options_.tolerance * options_.tolerance,
                                  !options_.resume_from.empty(), 0.7);
        }

        Parameters source_params;
        source_params.set_int_vector("source_position", options_.position);
        source_params.set_string("verbose_level", "Crucial");
        if (options_.source == "point")
            source_builder_.reset(new Source_Local(source_params));
        else
            source_builder_.reset(new Source_Wall(source_params));
    }

    void make_full_operator() {
        full_operator_.reset(new Fopr_Clover(op_));
        full_operator_->set_config(&smeared_);
        full_operator_->set_mode("D");
    }

    // 计时只用于 run.tsv 里的 even_odd_setup 一项。
    double make_eo_operator() {
        Timer setup("even_odd_setup");
        setup.start();
        eo_.reset(new EvenOddBiCGStab(eo_parameters_, smeared_, options_.tolerance, iterations_,
                                      cycles_));
        setup.stop();
        return setup.elapsed_sec();
    }

    void open_result_files() {
        // 结果表格只由 rank 0 写，其他 rank 不能碰同一个文件。
        if (!rank_) {
            meta_ = open_output(dir_ + "run.tsv");
            columns_ = open_output(dir_ + "columns.tsv");
            times_ = open_output(dir_ + "timeslices.tsv");
            write_metadata();
            columns_ << "rhs\tspin\tcolor\tsource_norm2\tnconv\touter_loops\tsolver_"
                        "relative\tindependent_relative\tsolve_seconds\taccepted\n";
            times_ << "rhs\tt\tdensity\n";
            meta_.flush();
            columns_.flush();
            times_.flush();
        }
        require_all(rank_ || (meta_ && columns_ && times_), "cannot create result tables");
        if (options_.fields == "full") {
            std::ostringstream name;
            name << dir_ << "field";
            for (int mu = 0; mu < 4; ++mu)
                name << '_' << Communicator::ipe(mu);
            name << ".f64";
            field_.open(name.str().c_str(), std::ios::binary);
            require_all(bool(field_),
                        "cannot create all rank-local field shards on the output filesystem");
        }
    }

    // run.tsv 是本次运行的完整参数快照，便于之后复现。
    void write_metadata() {
        meta_ << "key\tvalue\n"
              << "gauge\t" << options_.gauge << "\nlattice\t" << solve_join(options_.lattice)
              << "\ngrid\t" << solve_join(options_.grid) << "\nposition\t"
              << solve_join(options_.position) << "\nsource\t" << options_.source << "\nrhs\t"
              << solve_join(options_.rhs) << "\nmass\t" << options_.mass << "\nkappa\t" << kappa_
              << "\ncsw\t" << options_.csw << "\nrho\t" << options_.rho
              << "\nrequested_relative_tolerance\t" << options_.tolerance
              << "\nindependent_acceptance_strict\t" << options_.acceptance
              << "\nscalar_qxs_relative_l2\t" << operator_check_ << "\nraw_plaquette\t"
              << gauge_.raw << "\nstout_plaquette\t" << gauge_.stout << "\nprecision\t"
              << options_.precision << "\nrequested_method\t" << requested_method_ << "\nsolver\t"
              << options_.method << "\nsap_block\t" << sap_block_ << "\nthreads_per_rank\t"
              << options_.threads << "\nnvec\t" << options_.vectors << "\nsetup_steps\t"
              << options_.setup_steps << "\nsmoother_iters\t" << options_.smooth_steps
              << "\nmg_max_iters\t" << (options_.mg_max_iters ? options_.mg_max_iters : 5000)
              << "\nmg_outer\t" << (options_.method == "mg" ? "gcr" : "NA") << "\ngcr_restart\t"
              << (options_.method == "mg" ? options_.gcr_restart : 0) << "\nsetup_seconds\t"
              << setup_seconds_ << "\nfields\t" << options_.fields
              << "\nbasis\tBridge Dirac\nnormalization\t2*kappa\n";
        if (options_.compact_eo)
            meta_ << "compact_eo\t1\n";
        if (options_.method != "mg")
            meta_ << "initial_guess\t"
                  << (!options_.resume_from.empty()      ? "checkpoint"
                      : options_.method == "eo-bicgstab" ? "zero"
                                                         : "source")
                  << "\nbicg_max_iterations_per_cycle\t" << iterations_ << "\nbicg_max_cycles\t"
                  << cycles_ << '\n';
        if (options_.checkpoint)
            meta_ << "checkpoint_format\tclover-bicgstab-checkpoint-v1\n";
        if (!options_.resume_from.empty())
            meta_ << "resume_from\t" << options_.resume_from << '\n';
        if (options_.method == "eo-bicgstab")
            meta_ << "schur_max_iterations_per_cycle\t" << iterations_ << "\nschur_max_cycles\t"
                  << cycles_ << "\nschur_omega_tolerance\t0\n";
    }

    void set_source(int rhs) {
        source_builder_->set(source_, rhs);
        // 墙源按空间体积归一化，保证 source_norm2 与点源可比。
        if (options_.source == "wall")
            scal(source_, double(options_.lattice[0]) * options_.lattice[1] * options_.lattice[2]);
    }

    // 为第 rhs 列准备初始解。返回源的范数，供残差归一化使用。
    double prepare_column(int rhs) {
        compact_setup_ = 0.0;
        if (options_.compact_eo) {
            if (options_.resume_from.empty()) {
                compact_setup_ += make_eo_operator();
            } else {
                // 恢复检查点需要全尺寸算符，先临时分配。
                make_full_operator();
                residual_.reset(volume(), 1);
            }
            source_.reset(volume(), 1);
            solution_.reset(volume(), 1);
        }
        set_source(rhs);
        const double source_norm = source_.norm2();
        if (!options_.resume_from.empty())
            resume_column(rhs, source_norm);
        if (options_.compact_eo && !rank_) {
            meta_ << "compact_eo_setup_seconds_rhs_" << rhs << '\t' << compact_setup_ << '\n';
            meta_.flush();
        }
        return source_norm;
    }

    // 从检查点恢复一列：先独立复算残差，再转换到求解器使用的表示。
    // compact 模式下这一步会在全尺寸算符与半格点算符之间来回切换，因此单独成函数。
    void resume_column(int rhs, double source_norm) {
        const double saved =
            clover_checkpoint::read(options_, rhs, rank_, ranks_, gauge_.coordinates, gauge_.hash,
                                    solution_.ptr(0), solution_.size());
        full_operator_->mult(residual_, solution_);
        axpy(residual_, -1.0, source_);
        const double initial = std::sqrt(residual_.norm2() / source_norm);
        // 归约顺序不同会改变重算出的范数，这里给出 128*eps 的舍入余量。
        const double allowance = 128 * std::numeric_limits<double>::epsilon() *
                                 (1 + std::sqrt(solution_.norm2() / source_norm) + saved);
        require_all(std::isfinite(initial) && std::isfinite(allowance) &&
                        std::abs(initial - saved) <= allowance,
                    "checkpoint residual differs from independently reapplying this full Dirac "
                    "operator");
        if (!rank_) {
            meta_ << "resume_initial_relative_rhs_" << rhs << '\t' << initial << '\n';
            meta_.flush();
            std::cout << "RESUME_COLUMN " << rhs
                      << " independent_relative=" << std::setprecision(17) << initial << std::endl;
        }

        if (options_.compact_eo) {
            // 校验完立刻释放全尺寸存储，换成省内存的 EO 算符。
            full_operator_.reset();
            residual_.reset(0, 0);
            source_.reset(0, 0);
            compact_setup_ += make_eo_operator();
            source_.reset(volume(), 1);
            set_source(rhs);
        }

        if (eo_) {
            // 把检查点里的解投影成 EO 初值，然后用全尺寸算符独立校验投影误差。
            eo_->restore(solution_, source_);
            if (options_.compact_eo) {
                eo_.reset();
                make_full_operator();
                residual_.reset(volume(), 1);
            }
            full_operator_->mult(residual_, solution_);
            axpy(residual_, -1.0, source_);
            const double projected = std::sqrt(residual_.norm2() / source_norm);
            require_all(std::isfinite(projected),
                        "non-finite full residual after reconstructing the EO initial guess");
            if (!rank_) {
                meta_ << "resume_eo_projected_relative_rhs_" << rhs << '\t' << projected << '\n';
                meta_.flush();
            }
            if (options_.compact_eo) {
                // 校验通过后再次切回 EO，并以恢复出的偶分量为初值。
                full_operator_.reset();
                residual_.reset(0, 0);
                source_.reset(0, 0);
                compact_setup_ += make_eo_operator();
                source_.reset(volume(), 1);
                set_source(rhs);
                eo_->load_even(solution_, source_);
            }
        }
    }

    ColumnResult solve_column(int rhs) {
        ColumnResult result;
        if (multigrid_) {
            const auto mg = multigrid_->solve(solution_, source_, options_.profile_mg, rhs);
            result.applications = mg.applications;
            result.outer_loops = mg.iterations;
            result.solver_error = mg.relative_residual;
            result.seconds = mg.seconds;
            return result;
        }

        Timer solve("source_column");
        solve.start();
        if (eo_) {
            result.converged = eo_->solve(solution_, source_, result.applications,
                                          result.solver_error, !options_.resume_from.empty());
        } else {
#pragma omp parallel
            {
                const bool ok =
                    bicg_->try_solve(solution_, source_, result.applications, result.solver_error);
#pragma omp master
                {
                    result.converged = ok;
                }
            }
        }
        solve.stop();
        result.seconds = solve.elapsed_sec();
        result.outer_loops = eo_ ? (result.applications / 2 - 1) / 2 : result.applications / 2;
        return result;
    }

    // 求解结束后统一做独立残差校验、检查点、归一化和输出。
    void publish_column(int rhs, double source_norm, const ColumnResult &result) {
        if (options_.compact_eo) {
            // 独立校验必须用全尺寸算符，这里临时把 EO 状态换掉。
            eo_.reset();
            make_full_operator();
            residual_.reset(volume(), 1);
        }
        full_operator_->mult(residual_, solution_);
        axpy(residual_, -1.0, source_);
        const double true_error = std::sqrt(residual_.norm2() / source_norm);
        const bool accept =
            result.converged && std::isfinite(true_error) && true_error < options_.acceptance;
        all_accepted_ = all_accepted_ && accept;

        // 只保存没达到验收标准的列，恢复时才能继续迭代。
        if (options_.checkpoint && !accept && std::isfinite(true_error))
            clover_checkpoint::write(options_, rhs, rank_, ranks_, gauge_.coordinates, gauge_.hash,
                                     solution_.ptr(0), solution_.size(), true_error);

        // 检查点保存求解器归一化；对外发布的场乘 2*kappa。
        scal(solution_, 2.0 * kappa_);
        if (options_.fields == "full") {
            field_.write(reinterpret_cast<const char *>(solution_.ptr(0)),
                         std::streamsize(solution_.size()) * sizeof(double));
            field_.flush();
            require_all(bool(field_), "error writing full field shards");
        }

        // 时间切片密度：先本 rank 求和，再跨 rank 归约。
        // 注意 local/global 的下标是全局时间 t0+t，长度取全局时间轴 lt。
        std::vector<double> local(lt(), 0.0), global(lt(), 0.0);
        const int slice_doubles = (volume() / nt()) * solution_.nin(),
                  t0 = Communicator::ipe(3) * nt();
#pragma omp parallel for schedule(static)
        for (int t = 0; t < nt(); ++t) {
            const double *values = solution_.ptr(t * slice_doubles);
            double density = 0;
            for (int i = 0; i < slice_doubles; ++i)
                density += values[i] * values[i];
            local[t0 + t] = density;
        }
        Communicator::reduce_sum(lt(), global.data(), local.data());

        if (!rank_) {
            columns_ << rhs << '\t' << rhs / 3 << '\t' << rhs % 3 << '\t' << source_norm << '\t'
                     << result.applications << '\t' << result.outer_loops << '\t'
                     << result.solver_error << '\t' << true_error << '\t' << result.seconds << '\t'
                     << accept << '\n';
            columns_.flush();
            for (int t = 0; t < lt(); ++t) {
                times_ << rhs << '\t' << t << '\t' << global[t] << '\n';
                summed_[t] += global[t];
            }
            times_.flush();
            std::cout << "COLUMN " << rhs << " independent_relative=" << std::setprecision(17)
                      << true_error << " accepted=" << accept << std::endl;
        }

        if (options_.compact_eo) {
            // 为下一列腾出内存；下一列的 prepare_column() 会重新建立 EO 算符。
            full_operator_.reset();
            source_.reset(0, 0);
            solution_.reset(0, 0);
            residual_.reset(0, 0);
        }
    }

    void close_result_files() {
        if (options_.fields == "full")
            field_.close();
        if (!rank_) {
            for (int t = 0; t < nt(); ++t)
                times_ << "sum\t" << t << '\t' << summed_[t] << '\n';
            meta_.close();
            columns_.close();
            times_.close();
        }
        require_all((options_.fields != "full" || bool(field_)) &&
                        (rank_ || (meta_ && columns_ && times_)),
                    "error finalizing result files");
        if (!rank_) {
            std::ofstream status = open_output(dir_ + (all_accepted_ ? "COMPLETE" : "FAILED"));
            status << options_.rhs.size() << " source columns\n";
            status.close();
            if (!status)
                throw std::runtime_error("cannot write result status");
        }
    }

    SolveOptions options_;
    const std::string requested_method_;
    const int iterations_;
    const int cycles_;
    const int rank_;
    const int ranks_;
    const std::uint64_t gauge_offset_;

    GaugeData gauge_;
    Field_G smeared_;
    Parameters op_;
    std::unique_ptr<Fopr> full_operator_;
    Parameters eo_parameters_;
    std::unique_ptr<EvenOddBiCGStab> eo_;
    std::unique_ptr<Solver_BiCGStab_Cmplx> bicg_;
    std::unique_ptr<MultigridSolver> multigrid_;
    std::unique_ptr<Source> source_builder_;

    Field_F source_, solution_, residual_;
    const double kappa_;
    const std::string dir_;

    double compact_setup_ = 0;
    std::string operator_check_ = "NA";
    std::string sap_block_ = "NA";
    double setup_seconds_ = 0;

    std::ofstream meta_, columns_, times_, field_;
    std::vector<double> summed_;
    bool all_accepted_ = true;
};

// 检查检查点是否齐全（只有 rank 0 读文件系统，再集体判定）。
void check_resume_inputs(const SolveOptions &options, int rank) {
    if (options.resume_from.empty())
        return;
    bool available = true;
    if (!rank)
        for (int rhs : options.rhs)
            available =
                available &&
                std::ifstream(clover_checkpoint::prefix(options.resume_from, rhs) + ".ready")
                    .good();
    require_all(available, "a requested source has no committed checkpoint");
}

// 每个 rank 都要能打开规范场文件；ILDG 负载偏移由 rank 0 解析后广播。
std::uint64_t locate_gauge_payload(const SolveOptions &options, int rank) {
    if (options.gauge == "unit")
        return 0;
    std::ifstream input(options.gauge.c_str(), std::ios::binary);
    require_all(bool(input), "cannot open ILDG gauge file on every rank");
    if (rank)
        return 0;
    return ildg_payload_offset(options.gauge, options.lattice);
}

void create_output_directory(const SolveOptions &options, int rank) {
    require_all(rank || ::mkdir(options.output.c_str(), 0770) == 0,
                "output must be a new directory with an existing writable parent");
}

void initialize_bridge(const SolveOptions &options) {
    Parameters main;
    main.set_int_vector("lattice_size", options.lattice);
    main.set_int_vector("grid_size", options.grid);
    main.set_int("number_of_thread", options.threads);
    main.set_int("number_of_color", 3);
    main.set_string("log_filename", "stdout");
    main.set_string("ildg_log_filename", "stdout");
    main.set_string("verbose_level", "General");
    bridge_setup(main);
}

int solve_propagator(SolveOptions options, int rank, int ranks) {
    const std::string requested_method = options.method;
    int iterations = 0, cycles = 0;
    select_solver_and_grid(options, ranks, iterations, cycles);

    if (!rank) {
        std::vector<int> local(4);
        for (int d = 0; d < 4; ++d)
            local[d] = options.lattice[d] / options.grid[d];
        std::cout << "LAYOUT grid=" << solve_join(options.grid) << " local=" << solve_join(local)
                  << " ranks=" << ranks << " threads_per_rank=" << options.threads
                  << " method=" << options.method << std::endl;
    }
    if (options.plan_layout)
        return 0;

    check_resume_inputs(options, rank);
    const std::uint64_t gauge_offset = locate_gauge_payload(options, rank);
    create_output_directory(options, rank);
    initialize_bridge(options);

    PropagatorRun run(std::move(options), requested_method, iterations, cycles, rank, ranks,
                      gauge_offset);
    return run.run();
}

} // namespace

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