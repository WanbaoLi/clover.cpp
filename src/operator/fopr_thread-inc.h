/*!
        @file    fopr_thread-inc.h
        @brief  费米子算符多线程循环共用的宏与内联定义。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef FOPR_THREAD_INC_INCLUDED
#define FOPR_THREAD_INC_INCLUDED

#include "runtime/threadManager.h"

namespace {
// 为所有线程均分任务
inline void set_threadtask(int &ith, int &nth, int &is, int &ns, const int size) {
    nth = ThreadManager::get_num_threads();
    ith = ThreadManager::get_thread_id();

    size_t is2 = size_t(size) * size_t(ith) / nth;
    size_t ns2 = size_t(size) * size_t(ith + 1) / nth;
    is = int(is2);
    ns = int(ns2);
}
} // 匿名 namespace 结束

#endif
