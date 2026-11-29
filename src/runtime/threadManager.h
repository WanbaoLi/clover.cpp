/*!
    @file    threadManager.h

    @brief   声明基于 OpenMP 的线程管理器。

    @author  Hideo Matsufuru (matufuru)
*/

#ifndef THREADMANAGER_INCLUDED
#define THREADMANAGER_INCLUDED

#include <string>

#include "runtime/commonParameters.h"
#include "io/bridgeIO.h"

//! 基于 OpenMP 的线程管理器。

/*!
    本类封装 OpenMP API 函数。
    可用线程数由 init() 函数的参数指定，该函数应在 main 开头、
    Communicator 和 CommonParameter 初始化之后立即调用。
    若指定的线程数（nthread）与 OMP_NUM_THREADS 环境变量的值不同，
    则把线程数设置为指定值。
    若指定 Nthread = 0，则线程数设为 OMP_NUM_THREADS 或平台的最大值。
                                       [2013 年 8 月 29 日 H.Matsufuru]

    为数组增加 reduce_sum_global  [2019 年 9 月 30 日 I.Kanamori]
    增加复数参数                   [2020 年 8 月 8 日 Y.Namekawa]
    重命名：ThreadManager_OpenMP -> ThreadManager
                                       [2022 年 8 月 27 日 H.Matsufuru]
*/

class ThreadManager {
private:
    static int m_Nthread;             //!< 线程数。
    static Bridge::VerboseLevel m_vl; //!< 详细级别。
    static std::vector<std::complex<double>> m_darray_reductionDC;
    static std::vector<double> m_darray_reduction;
    static std::vector<float> m_darray_reductionF;

    // 全局归约的缓冲区大小
#ifdef REDUCTION_EACH_BUF_SIZE_DC
    static const int each_buf_size =
        REDUCTION_EACH_BUF_SIZE_DC; //!<  每个线程的归约缓冲区大小（std::complex<double>）
#else
    static const int each_buf_sizeDC = 16; //!<  每个线程的归约缓冲区大小（std::complex<double>）
#endif

#ifdef REDUCTION_EACH_BUF_SIZE
    static const int each_buf_size =
        REDUCTION_EACH_BUF_SIZE; //!<  每个线程的归约缓冲区大小（double）
#else
    static const int each_buf_size = 8; //!<  每个线程的归约缓冲区大小（double）
#endif

#ifdef REDUCTION_EACH_BUF_SIZE_F
    static const int each_buf_sizeF =
        REDUCTION_EACH_BUF_SIZE_F; //!<  每个线程的归约缓冲区大小（float）
#else
    static const int each_buf_sizeF = 2 * each_buf_size; //!<  每个线程的归约缓冲区大小（float）
#endif

private:
    // 不可拷贝
    ThreadManager(const ThreadManager &);
    ThreadManager &operator=(const ThreadManager &);

public:
    static const std::string class_name;

    //! 设置：仅在 main 中调用一次。
    static void init(int Nthread);

    //! 结束处理。
    static void finalize();

    //! 返回线程数（在并行区外也可用）。
    static int get_num_threads_available() { return m_Nthread; }

    //! 返回可用线程数。
    static int get_num_threads();

    //! 返回线程 id。
    static int get_thread_id();

    //! 节点内线程间的同步。
    static void wait();

    //! 节点内线程间的同步。
    static void barrier(const int Nthread);

    //! 所有线程和节点间的同步。
    static void sync_barrier_all();

    //! 求和全局归约：std::complex<double> 值假定为线程局域。
    static void reduce_sum_global(std::complex<double> &value, const int i_thread, const int Nthread);

    //! 对数组求和全局归约：std::complex<double> 值假定为线程局域。
    static void reduce_sum_global(std::complex<double> *value, const int num, const int i_thread,
                                  const int Nthread);

    //! 求和全局归约：double 值假定为线程局域。
    static void reduce_sum_global(double &value, const int i_thread, const int Nthread);

    //! 对数组求和全局归约：double 值假定为线程局域。
    static void reduce_sum_global(double *value, const int num, const int i_thread,
                                  const int Nthread);

    //! 求和全局归约：float 值假定为线程局域。
    static void reduce_sum_global(float &value, const int i_thread, const int Nthread);

    //! 对数组求和全局归约：float 值假定为线程局域。
    static void reduce_sum_global(float *value, const int num, const int i_thread,
                                  const int Nthread);

    //! 对数组求最大值全局归约：double 值假定为线程局域。
    static void reduce_max_global(double *value, const int num, const int i_thread,
                                  const int Nthread);

    //! 求最大值全局归约：double 值假定为线程局域。
    static void reduce_max_global(double &value, const int i_thread, const int Nthread);

    //! 断言当前运行在单线程上。
    static void assert_single_thread(const std::string &class_name);
};

// typedef ThreadManager_OpenMP ThreadManager;
typedef ThreadManager ThreadManager_OpenMP;

#endif // THREADMANAGER_INCLUDED
