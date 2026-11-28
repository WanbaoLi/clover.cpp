/*!
        @file    field_thread-inc.h
        @brief   场运算中的线程任务划分辅助函数。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef FIELD_THREAD_INC_INCLUDED
#define FIELD_THREAD_INC_INCLUDED

#include "runtime/threadManager.h"

namespace {
// 各线程任务均等
inline void set_threadtask(int &ith, int &nth, int &is, int &ns, const int size) {
    nth = ThreadManager::get_num_threads();
    ith = ThreadManager::get_thread_id();

    size_t is2 = size_t(size) * size_t(ith) / nth;
    size_t ns2 = size_t(size) * size_t(ith + 1) / nth;
    is = int(is2);
    ns = int(ns2);
}
} // namespace

#endif
