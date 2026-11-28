/*!
    @file    mult_common_th-inc.h
    @brief   QXS 内核的线程任务划分辅助函数
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef QXS_MULT_COMMON_TH_INCLUDED
#define QXS_MULT_COMMON_TH_INCLUDED

#ifdef USE_BENCHMARK
#include <omp.h>
#else
#include "runtime/threadManager.h"
#endif

namespace {
// 情形 (a)：任务平均分配给所有线程

inline void set_threadtask(int &ith, int &nth, int &is, int &ns, const int size) {
    nth = ThreadManager::get_num_threads();
    ith = ThreadManager::get_thread_id();

    is = size * ith / nth;
    ns = size * (ith + 1) / nth;
}

// 情形 (b)：任务几乎全部分配给从线程。

/*
    inline void set_threadtask(int& ith, int& nth, int& is, int& ns,
                               const int size)
    {
      nth = ThreadManager::get_num_threads();
      ith = ThreadManager::get_thread_id();

      if(nth > 1){
        int offset = size % (nth-1);
        int ntask = size/(nth-1);
        is = offset + ntask * (ith-1);
        if(ith == 0) is = 0;
        ns = offset + ntask * ith;
      }else{
        is = 0;
        ns = size;
      }

    }
*/
// 情形 (c)：任务只分配给从线程。

/*
    inline void set_threadtask(int& ith, int& nth, int& is, int& ns,
                               const int size)
    {
    #ifdef USE_BENCHMARK
      nth = omp_get_num_threads();
      ith = omp_get_thread_num();
    #else
      nth = ThreadManager::get_num_threads();
      ith = ThreadManager::get_thread_id();
    #endif

      if(nth == 1){
        is = 0;
        ns = size;
      }else{
        is = size * (ith - 1) / (nth-1);
        if(ith == 0) is = 0;
        ns = size * ith / (nth-1);
      }

    }
*/
inline void set_threadtask_without_master(int &ith, int &nth, int &is, int &ns, const int size) {
#ifdef USE_BENCHMARK
    nth = omp_get_num_threads();
    ith = omp_get_thread_num();
#else
    nth = ThreadManager::get_num_threads();
    ith = ThreadManager::get_thread_id();
#endif

    if (nth == 1) {
        is = 0;
        ns = size;
    } else {
        if (ith == 0) {
            is = 0;
            ns = 0;
        } else {
            int ith_tmp = ith - 1;
            int nth_tmp = nth - 1;
            if (nth_tmp == 1) {
                is = 0;
                ns = size;
            } else {
                is = size * (ith_tmp - 1) / (nth_tmp - 1);
                if (ith_tmp == 1)
                    is = 0;
                ns = size * ith_tmp / (nth_tmp - 1);
            }
        }
    }
}

} // 命名空间

#endif
