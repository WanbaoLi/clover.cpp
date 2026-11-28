/*!
    @file    mult_common_th-inc.h
    @brief  多线程 mult 共用的内联定义。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef MULT_COMMON_TH_INCLUDED
#define MULT_COMMON_TH_INCLUDED

#ifdef USE_BENCHMARK
#include <omp.h>
#endif

namespace {
// 情况 (a)：任务均分给所有线程

/*
    inline void set_threadtask_mult(int& ith, int& nth, int& is, int& ns,
                               const int size)
    {
      nth = ThreadManager::get_num_threads();
      ith = ThreadManager::get_thread_id();

      is = size * ith / nth;
      ns = size * (ith + 1) / nth;

    }
*/
// 情况 (b)：任务主要分配给从线程。

/*
    inline void set_threadtask_mult(int& ith, int& nth, int& is, int& ns,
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
// 情况 (c)：任务只分配给从线程。

inline void set_threadtask_mult(int &ith, int &nth, int &is, int &ns, const int size) {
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
        is = size * (ith - 1) / (nth - 1);
        if (ith == 0)
            is = 0;
        ns = size * ith / (nth - 1);
    }
}

} // 匿名 namespace 结束

#endif
