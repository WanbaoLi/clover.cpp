/*!
        @file    physical_map.cpp

        @brief   实现逻辑网格与物理 rank 进程之间的映射。

        @author  Hideo Matsufuru  (matsufuru)
*/

#include "runtime/layout.h"

static int find_coord_map(const char map_expr[], int ndim, int *map);

//* 物理 rank 进程按列主序分配到物理网格坐标。
//*   phys_coord[0] x phys_coord[1] x ...（最快到最慢）
//* 也可以选择其他分配方式。

//* 逻辑网格坐标到物理 rank 编号
int Communicator_impl::Layout::grid_rank(int *rank, const int *gcoord) {
    int r = 0;

    for (int i = m_ndim - 1; i >= 0; --i) {
        int k = m_physical_to_logical[i];
        r = r * m_grid_dims[k] + gcoord[k];
    }

    *rank = r;

    return EXIT_SUCCESS;
}

//* 物理 rank 到逻辑网格坐标
int Communicator_impl::Layout::grid_coord(int *gcoord, const int rank) {
    int r = rank;

    for (int i = 0; i < m_ndim; ++i) {
        int k = m_physical_to_logical[i];

        gcoord[k] = r % m_grid_dims[k];
        r /= m_grid_dims[k];
    }

    return EXIT_SUCCESS;
}

int Communicator_impl::Layout::physical_map_setup() {
    // strncpy(m_map_grid, CommonParameters::Grid_map(), sizeof(m_map_grid) / sizeof(char));
    strncpy(m_map_grid, Communicator_impl::default_grid_map, sizeof(m_map_grid) / sizeof(char));

#ifdef DEBUG
    printf("DEBUG: %s: m_map_grid = \"%s\"\n", __func__, m_map_grid);
#endif

    // 物理到逻辑的映射
    m_physical_to_logical = new int[m_ndim];

    find_coord_map(m_map_grid, m_ndim, m_physical_to_logical);

    return EXIT_SUCCESS;
}

int Communicator_impl::Layout::physical_map_delete() {
    delete[] m_physical_to_logical;

    return EXIT_SUCCESS;
}

//* 把 {x, y, z, t, (w)} 转换为 {0, 1, 2, 3, (4)}
static int find_coord_map(const char map_expr[], int ndim, int *map) {
    int len = strlen(map_expr);

    if (len != ndim) {
        fprintf(stderr, "ERROR: find_map: length mismatch: %d, expected %d.\n", len, ndim);
        return EXIT_FAILURE;
    }

    for (int i = 0; i < len; ++i) {
        char c = map_expr[i];
        int idx = -1;

        switch (c) {
        case 'x':
            idx = 0;
            break;

        case 'y':
            idx = 1;
            break;

        case 'z':
            idx = 2;
            break;

        case 't':
            idx = 3;
            break;

        case 'w':
            idx = 4;
            break; // 额外的第 5 维

        default:
            fprintf(stderr, "ERROR: find_map: unknown symbol %c.\n", c);
            return EXIT_FAILURE;
        }

        map[i] = idx;
    }

    return EXIT_SUCCESS;
}
