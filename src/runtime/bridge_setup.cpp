/*!
        @file    bridge_setup.cpp

        @brief   Bridge++ 库初始化与收尾的实现

        @author  Tatsumi Aoyama  (aoym)
 */

/*
  仅主进程打开日志文件 [22 April 2025 kanamori]
 */

#include "runtime/bridge_setup.h"
#include "runtime/commonParameters.h"
#include "runtime/threadManager.h"
#include "runtime/timer.h"
#include "runtime/bridge_init_factory.h"

#ifdef USE_GROUP_SU3
#define Nc 3
#else
#ifdef USE_GROUP_SU2
#define Nc 2
#else
#ifdef USE_GROUP_SU_N
#define Nc 3
#endif
#endif
#endif

int bridge_initialize(int *pargc, char ***pargv) {
    // 初始化通信子
    Communicator::init(pargc, pargv);

    // 初始化线程管理器
    //-

    // 设置工厂
#if defined(USE_FACTORY) && !defined(USE_FACTORY_AUTOREGISTER)
    bridge_init_factory();
#endif

#if defined(DEBUG) && defined(USE_FACTORY)
    // bridge_report_factory();
#endif

    // 显示版本信息
    vout.general("Bridge++ %s\n\n", BRIDGE_VERSION);

    Timer::timestamp();

    return EXIT_SUCCESS;
}

int bridge_initialize(int *pargc, char ***pargv, const Parameters &params) {
    bridge_initialize(pargc, pargv);

    bridge_setup(params);

    return EXIT_SUCCESS;
}

int bridge_initialize(int *pargc, char ***pargv, const std::vector<int> &lattice_size,
                      const std::vector<int> &grid_size, const int number_of_threads,
                      const int number_of_colors, const std::string &logfile,
                      const std::string &ildg_logfile, const std::string &verbose_level) {
    bridge_initialize(pargc, pargv);

    bridge_setup(lattice_size, grid_size, number_of_threads, number_of_colors, logfile,
                 verbose_level);

    return EXIT_SUCCESS;
}

int bridge_finalize() {
    Timer::timestamp();

    ThreadManager::finalize();

    Communicator::finalize();

    return EXIT_SUCCESS;
}

void bridge_setup(const Parameters &params) {
    std::vector<int> lattice_size;
    std::vector<int> grid_size = std::vector<int>(); // 将自动确定形状。
    int number_of_threads = 0;                       // 将自动调整。
    int number_of_colors = Nc;
    std::string logfile = "stdout";
    std::string ildg_logfile = "stdout";
    std::string verbose_level = "General";

    int ret = 0;

    ret += params.fetch_int_vector("lattice_size", lattice_size);
    ret += params.fetch_int_vector("grid_size", grid_size);
    ret += params.fetch_int("number_of_thread", number_of_threads);
    ret += params.fetch_int("number_of_color", number_of_colors);
    ret += params.fetch_string("log_filename", logfile);
    ret += params.fetch_string("verbose_level", verbose_level);

    bridge_setup(lattice_size, grid_size, number_of_threads, number_of_colors, logfile,
                 verbose_level);
}

void bridge_setup(const std::vector<int> &lattice_size, const std::vector<int> &grid_size,
                  const int number_of_threads, const int number_of_colors,
                  const std::string &logfile, const std::string &ildg_logfile,
                  const std::string &verbose_level) {
    bridge_setup(lattice_size, grid_size, number_of_threads, number_of_colors, logfile,
                 verbose_level);
}

void bridge_setup(const std::vector<int> &lattice_size, const std::vector<int> &grid_size_hint,
                  const int number_of_threads, const int number_of_colors,
                  const std::string &logfile, const std::string &verbose_level) {
    // 输出信息
    vout.general("Main: input parameters\n");
    vout.general("  lattice_size     = %s\n", Parameters::to_string(lattice_size).c_str());
    vout.general("  grid_size        = %s\n", Parameters::to_string(grid_size_hint).c_str());
    vout.general("  number of thread = %d\n", number_of_threads);
    vout.general("  number of color  = %d\n", number_of_colors);
    vout.general("  logfile          = %s\n", logfile.c_str());
    vout.general("  vlevel           = %s\n", verbose_level.c_str());

    // 设置通信子
    // 进程网格可能被自动确定。

    std::vector<int> grid_size(grid_size_hint);

    Communicator::setup(lattice_size, grid_size);

    // 存入全局参数
    CommonParameters::init(lattice_size, grid_size, number_of_colors);

    // 设置线程管理器
    ThreadManager::init(number_of_threads);

    // 设置日志参数
    Bridge::VerboseLevel vl = Bridge::BridgeIO::set_verbose_level(verbose_level);
    CommonParameters::init_Vlevel(vl);

    if ((logfile.size() > 0) && (logfile != "stdout")) {
        vout.init(logfile, 0);
    } else {
        vout.init("stdout"); // 所有进程 [为向后兼容]
    }
}

#ifdef Nc
#undef Nc
#endif
