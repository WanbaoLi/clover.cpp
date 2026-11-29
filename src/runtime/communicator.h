/*!
    @file    communicator.h

    @brief   声明封装 MPI 的通信库。

    @author  Hideo Matsufuru (matsufuru)
*/

#ifndef COMMUNICATOR_INCLUDED
#define COMMUNICATOR_INCLUDED

#include "configure.h"
#include <complex>
#include "bridge_defs.h"

#include <cstdio>
#include <cstdlib>
#include <cstddef>
#include <vector>
#include <string>
using std::string;

class Channel;

//! 封装 MPI 的通信库。

/**
    本类提供封装 MPI（Message Passing Interface）的通信库，
    前提是绑定了实现文件 communicator_mpi.cpp。
    在没有 MPI 库的单处理器环境中，应改为绑定
    communicator_single.cpp。
    [2011 年 12 月 28 日 H.Matsufuru]

    本类定义节点间通信例程的接口。
    所有方法都是静态的，即类方法（类似全局函数）。
    具体定义隐藏在各实现类中。

    增加复数参数                [2020 年 8 月 8 日 Y.Namekawa]
*/

// 前向声明
// class Channel;

class Communicator {
public:
    //! 初始化通信子

    /**
        初始化通信子。
        @param pargc 指向 main 函数传入的 argc。
        @param pargv 指向 main 函数传入的 argv。

        它们会进一步传给通信库，作为机器相关配置的提示。
    */
    static int init(int *pargc, char ***pargv);

    //! 结束通信子

    /**
        结束通信子。
        终止通信环境。
    */
    static int finalize();

    //! 中止通信子

    /**
        在某些错误情形下立即中止通信子。
    */
    static void abort();

    //! 设置通信子

    /**
        设置通信子环境，例如逻辑布局。
        在取得参数之后调用。
        @param ninstance 指定平凡并行的重数。
        （目前期望为 1）。
    */
    static int setup(int ninstance = 1);

    /**
        在给定格点尺寸和（提示的）网格尺寸的情况下设置通信子环境。
        @param grid_size 可能不完整，此时会由进程总数和格点尺寸
        确定并覆盖。
    */

    static int setup(const std::vector<int> &lattice_size, std::vector<int> &grid_size,
                     int ninstance = 1);

    // rank 进程信息
    static bool is_primary();        //!< 检查当前节点在小通信子中是否为主节点。
    static bool is_primary_master(); //!< 检查当前节点在全局通信子中是否为主节点。

    static int self(); //!< 小世界内的 rank 进程。

    static int nodeid() { return self(); } //!< self() 的别名。
    static int size();                     //!< 小世界的大小。

#ifdef ENABLE_MULTI_INSTANCE
    static int self_global(); //!< 全局通信子内的 rank 进程。
    static int world_id();    //!< 当前小世界的 id。
#endif

    // 布局
    static int ipe(const int dir); //!< 当前进程的逻辑坐标。
    static int npe(const int dir); //!< 逻辑网格尺寸

    static int grid_rank(int *rank,
                         const int *grid_coord); //!< 由网格坐标求 rank 编号。
    static int grid_coord(int *grid_coord,
                          const int rank); //!< 由 rank 编号求网格坐标。
    static int grid_dims(int *grid_dims);  //!< 求网格尺寸。

    // 同步
    static int sync(); //!< 在小世界内同步。

    // 同步（不忙等）
    static int sync_usleep(); //!< 在小世界内同步。（较慢但不忙等）

#ifdef ENABLE_MULTI_INSTANCE
    static int sync_global(); //!< 同步所有进程。
#endif

    // 数据传输
    static int broadcast(int count, std::complex<double> *data,
                         int sender); //!< 从 sender 广播 std::complex<double> 数组。
    static int broadcast(int count, double *data,
                         int sender); //!< 从 sender 广播 double 数组。
    static int broadcast(int count, float *data,
                         int sender); //!< 从 sender 广播 float 数组。
    static int broadcast(int count, int *data,
                         int sender); //!< 从 sender 广播整数数组。
    static int broadcast(int count, string &data,
                         int sender); //!< 从 sender 广播字符串。count 无意义。

    static int exchange(int count, std::complex<double> *recv_buf, std::complex<double> *send_buf, int idir, int ipm,
                        int tag); //!< 从由 idir 和
                                  //!< ipm 指定的上游接收 std::complex<double> 数组，并向下游发送数组。
    static int exchange(int count, double *recv_buf, double *send_buf, int idir, int ipm,
                        int tag); //!< 从由 idir 和
                                  //!< ipm 指定的上游接收 double 数组，并向下游发送数组。
    static int exchange(int count, float *recv_buf, float *send_buf, int idir, int ipm,
                        int tag); //!< 从由 idir 和
                                  //!< ipm 指定的上游接收 float 数组，并向下游发送数组。
    static int exchange(int count, int *recv_buf, int *send_buf, int idir, int ipm,
                        int tag); //!< 从由 idir 和 ipm 指定的上游接收 int 数组，
                                  //!< 并向下游发送数组。

    static int send_1to1(int count, std::complex<double> *recv_buf, std::complex<double> *send_buf, int p_to, int p_from,
                         int tag); //!< 把 std::complex<double> 数组从 rank p_from 发送到 p_to。
                                   //!< 通信由 tag 标签区分。
    static int send_1to1(int count, double *recv_buf, double *send_buf, int p_to, int p_from,
                         int tag); //!< 把 double 数组从 rank p_from 发送到 p_to。
                                   //!< 通信由 tag 标签区分。
    static int send_1to1(int count, float *recv_buf, float *send_buf, int p_to, int p_from,
                         int tag); //!< 把 float 数组从 rank p_from 发送到 p_to。
                                   //!< 通信由 tag 标签区分。
    static int send_1to1(int count, int *recv_buf, int *send_buf, int p_to, int p_from,
                         int tag); //!< 把 int 数组从 rank p_from 发送到 p_to。
                                   //!< 通信由 tag 标签区分。

    static int reduce_sum(int count, std::complex<double> *recv_buf, std::complex<double> *send_buf,
                          int pattern = 0); //!< 在通信子上对 std::complex<double> 数组做全局求和。
                                            //!< pattern 指定要归约的维度。
    static int reduce_sum(int count, double *recv_buf, double *send_buf,
                          int pattern = 0); //!< 在通信子上对 double 数组做全局求和。
                                            //!< pattern 指定要归约的维度。
    static int reduce_sum(int count, float *recv_buf, float *send_buf,
                          int pattern = 0); //!< 在通信子上对 float 数组做全局求和。
                                            //!< pattern 指定要归约的维度。
    static int reduce_sum(int count, int *recv_buf, int *send_buf,
                          int pattern = 0); //!< 在通信子上对 int 数组做全局求和。
                                            //!< pattern 指定要归约的维度。

    static int reduce_max(int count, double *recv_buf, double *send_buf,
                          int pattern = 0); //!< 在通信子上对 double 数组求全局最大值。
                                            //!< pattern 指定要归约的维度。
    static int reduce_max(int count, float *recv_buf, float *send_buf,
                          int pattern = 0); //!< 在通信子上对 float 数组求全局最大值。
                                            //!< pattern 指定要归约的维度。
    static int reduce_max(int count, int *recv_buf, int *send_buf,
                          int pattern = 0); //!< 在通信子上对 int 数组求全局最大值。
                                            //!< pattern 指定要归约的维度。

    static int reduce_min(int count, double *recv_buf, double *send_buf,
                          int pattern = 0); //!< 在通信子上对 double 数组求全局最小值。
                                            //!< pattern 指定要归约的维度。
    static int reduce_min(int count, float *recv_buf, float *send_buf,
                          int pattern = 0); //!< 在通信子上对 float 数组求全局最小值。
                                            //!< pattern 指定要归约的维度。
    static int reduce_min(int count, int *recv_buf, int *send_buf,
                          int pattern = 0); //!< 在通信子上对 int 数组求全局最小值。
                                            //!< pattern 指定要归约的维度。

    static std::complex<double> reduce_sum(std::complex<double>); //!< reduce_sum() 的替代接口。返回
                                          //!< 整个通信子上 std::complex<double> 的全局和。
    //- 注意：std::complex<double> 没有 reduce_{max,min}
    // static std::complex<double> reduce_max(std::complex<double>);
    // static std::complex<double> reduce_min(std::complex<double>);

    static double reduce_sum(double); //!< reduce_sum() 的替代接口。返回
                                      //!< 整个通信子上 double 的全局和。
    static double reduce_max(double); //!< reduce_max() 的替代接口。返回
                                      //!< 整个通信子上 double 的全局最大值。
    static double reduce_min(double); //!< reduce_min() 的替代接口。返回
                                      //!< 整个通信子上 double 的全局最小值。

    static float reduce_sum(float); //!< reduce_sum() 的替代接口。返回
                                    //!< 整个通信子上 float 的全局和。
    static float reduce_max(float); //!< reduce_max() 的替代接口。返回
                                    //!< 整个通信子上 float 的全局最大值。
    static float reduce_min(float); //!< reduce_min() 的替代接口。返回
                                    //!< 整个通信子上 float 的全局最小值。

    static double get_time(); //!< 获取墙钟时间。

    // 异步通信
    static Channel *send_init(int count, int idir, int ipm);
    static Channel *recv_init(int count, int idir, int ipm);

    // 使用给定缓冲区的异步通信 [2017.09.02 H.Matsufuru]
    static Channel *send_init(int count, int idir, int ipm, void *buf);
    static Channel *recv_init(int count, int idir, int ipm, void *buf);

    // 调试
    static int status();

    //! 基类

    /**
        本类定义数据交换的基类，数据交换由大小为 size 的普通字节流指定。
    */
    class Base {
    public:
        static int broadcast(size_t size, void *data, int sender);
        static int exchange(size_t size, void *recv_buf, void *send_buf, int idir, int ipm,
                            int tag);

        static int send_1to1(size_t size, void *recv_buf, void *send_buf, int send_to,
                             int recv_from, int tag);
    };

private:
    //! 完全不允许实例化

    /**
        通信子类不打算被实例化。
        构造函数、拷贝构造函数、赋值运算符和析构函数均定义为私有。
    */
    Communicator() {}
    Communicator(const Communicator &) {}
    Communicator &operator=(const Communicator &);

    ~Communicator() {}
};
#endif /* COMMUNICATOR_INCLUDED */
