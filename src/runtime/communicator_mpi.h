/*!
        @file    communicator_mpi.h

        @brief   声明基于 MPI 的通信子实现类。

        @author  Hideo Matsufuru (matsufuru)
*/

#ifndef COMMUNICATOR_MPI_INCLUDED
#define COMMUNICATOR_MPI_INCLUDED

#include <cstdarg>
#include <cstring>
#include <exception>
#include <mpi.h>

#include "runtime/communicator.h"
#include "runtime/channel.h"

//! 通信子类实现的 MPI 版本

/**
   Communicator_impl 类提供使用 MPI 的并行进程间通信的实现。
   接口与抽象通信子类基本相同。
 */

class Communicator_impl {
  public:
    static int init(int *pargc, char ***pargv);
    static int finalize();
    static void abort();

    static int setup(int Ninstance = 1);

    static int setup(const std::vector<int> &lattice_size, std::vector<int> &grid_size,
                     int Ninstance = 1);

    // rank 进程信息
    static bool is_primary();

#ifdef ENABLE_MULTI_INSTANCE
    static bool is_primary_master();
#endif

    static int self(); //< 小世界内的 rank 进程。
    static int size(); //< 小世界的大小。

#ifdef ENABLE_MULTI_INSTANCE
    static int self_global();
    static int world_id();
#endif

    // 世界
    static MPI_Comm &world() { return m_comm; } //!< 获取当前通信子。

    // 同步
    static int sync(); //< 在小世界内同步。

    // 同步（使用 usleep 避免忙等）
    static int sync_usleep(); //< 在小世界内同步。（不忙等）

#ifdef ENABLE_MULTI_INSTANCE
    static int sync_global(); //< 同步所有进程。
#endif

    // 信息
    static double get_time();

    // 调试
    static int status();

    // 基类
    class Base {
      public:
        static int reduce(int count, void *recv_buf, void *send_buf, MPI_Datatype type, MPI_Op op,
                          int pattern);
        static int broadcast(size_t size, void *data, int sender);
        static int exchange(size_t size, void *recv_buf, void *send_buf, int idir, int ipm,
                            int tag);

        static int send_1to1(size_t size, void *recv_buf, void *send_buf, int send_to,
                             int recv_from, int tag);
    };

    // 用于特定数据类型
    static int broadcast_string(int count, string &data, int sender);

    // 逻辑与物理布局
    class Layout;

  private:
    Communicator_impl() {}
    Communicator_impl(const Communicator_impl &) {}
    Communicator_impl &operator=(const Communicator_impl &);

    ~Communicator_impl() {}

#ifdef ENABLE_MULTI_INSTANCE
    static int m_Ninstance;   // 实例数
    static int m_instance_id; // 当前实例的 id

    static int m_global_rank;
    static int m_global_size;
#endif

    static int m_grid_rank;
    static int m_grid_size;

    static MPI_Comm m_comm;

    static char default_grid_map[16];
};
#endif /* COMMUNICATOR_MPI_INCLUDED */
