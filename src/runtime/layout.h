/*!
    @file    layout.h

    @brief   声明并行节点逻辑组织的布局类。

    @author  Hideo Matsufuru  (matsufuru)
*/

#ifndef LAYOUT_INCLUDED
#define LAYOUT_INCLUDED

#include "runtime/communicator_mpi.h"
#include "runtime/commonParameters.h"

//! 用于并行节点逻辑组织的布局类

/**
    MPI 通信子类内部的布局类，描述并行节点的逻辑组织。
    不供公开使用。
*/

class Communicator_impl::Layout {
public:
    static int grid_rank(int *rank, const int *gcoord); //!< 由网格坐标求 rank 进程。
    static int grid_coord(int *gcoord,
                          const int rank); //!< 求 rank 进程对应的网格坐标。
    static int grid_dims(int *gdims);      //!< 求网格尺寸。

    static int ipe(const int idir); //!< idir 方向上的网格坐标。
    static int npe(const int idir); //!< idir 方向上的网格尺寸。

    static int tag(int rank, int idir, int ipm); //!< 生成通信用标签。

    static int layout_setup(); //!< 初始化布局。
    static int layout_setup(const std::vector<int> &lattice_size,
                            std::vector<int> &grid_size); //!< 初始化布局。
    static int layout_delete();                           //!< 销毁布局并清理。

    static int m_ndim;  //!< 维度数。
    static int *m_dims; //!< 格点范围（Lx, Ly, Lz, Lt）

    // 逻辑布局
    static int *m_grid_dims;  //!< 各方向上的网格尺寸。
    static int *m_grid_coord; //!< 网格坐标。

    static int *m_ipe_up; //!< 各方向上侧邻居的 rank 进程。
    static int *m_ipe_dn; //!< 各方向下侧邻居的 rank 进程。

    // 物理映射
    static char m_map_grid[16];
    static int *m_physical_to_logical; //!< 物理网格与逻辑网格之间的映射

    static int physical_map_setup();
    static int physical_map_delete();

    // 子维度切片
    static MPI_Comm *m_sub_comm; //!< 子网格

    static int subgrid_setup();
    static int subgrid_delete();

private:
    Layout() {}                        //!< 构造函数私有隐藏；不可实例化。
    Layout(const Layout &) {}          //!< 拷贝构造函数私有隐藏；不可实例化。
    Layout &operator=(const Layout &); //!< 赋值运算符私有隐藏。
};

/*
    struct LogicalLayout {
      int ndim;
      int *dims; // 全局格点尺寸

      int *grid_dims;  // 沿各轴的划分数量
      int *grid_coord;  // 逻辑网格坐标

      int *ipe_up;  // 沿第 i 轴上侧邻居的 rank 进程
      int *ipe_dn;  // 沿第 i 轴下侧邻居的 rank 进程

      MPI_Comm *sub_comm;  // 降维后的通信子
    };

    static LogicalLayout m_layout;

    static int layout_setup ();
    static int layout_delete ();

    static int subgrid_setup ();
    static int subgrid_delete ();

    static int physical_map_setup ();
    static int physical_map_delete ();
*/
#endif /* m__COMMUNICATOR_MPI_LAYOUT_H */
