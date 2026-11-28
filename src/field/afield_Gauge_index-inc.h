/*!
        @file    afield_Gauge_index-inc.h
        @brief   规范场 AField 的复数索引辅助函数。
        @author  Hideo Matsufuru (matufuru)
*/

#ifndef QXS_AFIELD_GAUGE_INDEX_INC_INCLUDED
#define QXS_AFIELD_GAUGE_INDEX_INC_INCLUDED

namespace {
inline int idxGr(int ic1, int ic2) { return 2 * (ic1 + NC * ic2); }
inline int idxGi(int ic1, int ic2) { return 1 + 2 * (ic1 + NC * ic2); }
} // namespace

#endif
