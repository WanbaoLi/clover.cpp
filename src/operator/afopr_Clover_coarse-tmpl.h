/*!
    @file    afopr_Clover_coarse-tmpl.h
    @brief  粗格点 Clover 费米子算符模板类的实现。
    @author  Hideo Matsufuru (matufuru)
*/

#include "field/aindex_block_lex.h"
#include "field/aindex_coarse_lex.h"
#include "field/afield_dd-inc.h"

#define AFOPR_CLOVER_COARSE_TIMER

#ifdef AFOPR_CLOVER_COARSE_TIMER
#include "runtime/timer.h"
#define TIMER_mult_start timer_mult->start();
#define TIMER_mult_stop timer_mult->stop();
#define TIMER_pack_start timer_pack->start();
#define TIMER_pack_stop timer_pack->stop();
#define TIMER_bulk_start timer_bulk->start();
#define TIMER_bulk_stop timer_bulk->stop();
#define TIMER_boundary_start timer_boundary->start();
#define TIMER_boundary_stop timer_boundary->stop();
#define TIMER_comm_start timer_comm->start();
#define TIMER_comm_stop timer_comm->stop();
#define TIMER_comm_recv_wait_start timer_comm_recv_wait->start();
#define TIMER_comm_recv_wait_stop timer_comm_recv_wait->stop();
#define TIMER_comm_send_wait_start timer_comm_send_wait->start();
#define TIMER_comm_send_wait_stop timer_comm_send_wait->stop();
#define TIMER_comm_recv_start_start timer_comm_recv_start->start();
#define TIMER_comm_recv_start_stop timer_comm_recv_start->stop();
#define TIMER_comm_send_start_start timer_comm_send_start->start();
#define TIMER_comm_send_start_stop timer_comm_send_start->stop();
#define TIMER_comm_test_all_start timer_comm_test_all->start();
#define TIMER_comm_test_all_stop timer_comm_test_all->stop();
#define TIMER_clear_start timer_clear->start();
#define TIMER_clear_stop timer_clear->stop();
#else
#define TIMER_mult_start
#define TIMER_mult_stop
#define TIMER_pack_start
#define TIMER_pack_stop
#define TIMER_bulk_start
#define TIMER_bulk_stop
#define TIMER_boundary_start
#define TIMER_boundary_stop
#define TIMER_comm_start
#define TIMER_comm_stop
#define TIMER_comm_recv_wait_start
#define TIMER_comm_recv_wait_stop
#define TIMER_comm_send_wait_start
#define TIMER_comm_send_wait_stop
#define TIMER_comm_recv_start_start
#define TIMER_comm_recv_start_stop
#define TIMER_comm_send_start_start
#define TIMER_comm_send_start_stop
#define TIMER_comm_test_all_start
#define TIMER_comm_test_all_stop
#define TIMER_clear_start
#define TIMER_clear_stop
#endif

namespace {
#ifndef QXS_DATA_ALIGNMENT
constexpr int alignment = 256;
#else
constexpr int alignment = QXS_DATA_ALIGNMENT;
#endif

static inline void accum_mult_u_i(Vsimd_t *out, real_t *in, real_t *u0, int i, const int ncol) {
    const int nh = ncol / 2;

    enum velem { e1r, e1i, e2r, e2i };

    real_t *u = u0 + VLEN * 4 * i * ncol;
    for (int j = 0; j < nh; j++) {
        Vsimd_t vu[4], vin[4];
        load_vec(vu, &u[VLEN * 4 * j], 4);
        load_vec(vin, &in[VLEN * 4 * j], 4);

        //  out1 += (u[2*j  ]) * in[2*j];   // ch:--
        add_dot_vec(&out[e1r], &vu[e1r], &vin[e1r], 1);
        sub_dot_vec(&out[e1r], &vu[e1i], &vin[e1i], 1);
        add_dot_vec(&out[e1i], &vu[e1r], &vin[e1i], 1);
        add_dot_vec(&out[e1i], &vu[e1i], &vin[e1r], 1);

        // out1 += u[2*j+1) * in[2*j+1];   // ch:-+
        add_dot_vec(&out[e1r], &vu[e2r], &vin[e2r], 1);
        sub_dot_vec(&out[e1r], &vu[e2i], &vin[e2i], 1);
        add_dot_vec(&out[e1i], &vu[e2r], &vin[e2i], 1);
        add_dot_vec(&out[e1i], &vu[e2i], &vin[e2r], 1);

        load_vec(vu, &u[VLEN * 4 * (j + nh)], 4);
        //  out2 += (u[2*j  ]) * in[2*j];   // ch:--
        add_dot_vec(&out[e2r], &vu[e1r], &vin[e1r], 1);
        sub_dot_vec(&out[e2r], &vu[e1i], &vin[e1i], 1);
        add_dot_vec(&out[e2i], &vu[e1r], &vin[e1i], 1);
        add_dot_vec(&out[e2i], &vu[e1i], &vin[e1r], 1);

        // out2 += u[2*j+1) * in[2*j+1];   // ch:-+
        add_dot_vec(&out[e2r], &vu[e2r], &vin[e2r], 1);
        sub_dot_vec(&out[e2r], &vu[e2i], &vin[e2i], 1);
        add_dot_vec(&out[e2i], &vu[e2r], &vin[e2i], 1);
        add_dot_vec(&out[e2i], &vu[e2i], &vin[e2r], 1);
    } // j
}

static inline void accum_mult_u_yp_i(Vsimd_t *out, real_t *in1, real_t *in2, real_t *u0, int i,
                                     const int ncol) {
    const int nh = ncol / 2;

    enum velem { e1r, e1i, e2r, e2i };

    real_t *u = u0 + VLEN * 4 * ncol * i;
    for (int j = 0; j < nh; j++) {
        Vsimd_t vu[4], vin[4];
        load_vec(vu, &u[VLEN * 4 * j], 4);
        // 移位后的输入向量
        real_t in[VLEN * 4];
        shift_vec2_ybw(in, &in1[VLEN * 4 * j], &in2[VLEN * 4 * j], 4);

        //  out1 += (u[2*j  ]) * in[2*j];   // ch:--
        add_dot_vec(&out[e1r], &vu[e1r], &vin[e1r], 1);
        sub_dot_vec(&out[e1r], &vu[e1i], &vin[e1i], 1);
        add_dot_vec(&out[e1i], &vu[e1r], &vin[e1i], 1);
        add_dot_vec(&out[e1i], &vu[e1i], &vin[e1r], 1);

        // out1 += u[2*j+1) * in[2*j+1];   // ch:-+
        add_dot_vec(&out[e1r], &vu[e2r], &vin[e2r], 1);
        sub_dot_vec(&out[e1r], &vu[e2i], &vin[e2i], 1);
        add_dot_vec(&out[e1i], &vu[e2r], &vin[e2i], 1);
        add_dot_vec(&out[e1i], &vu[e2i], &vin[e2r], 1);

        load_vec(vu, &u[VLEN * 4 * (j + nh)], 4);
        //  out2 += (u[2*j  ]) * in[2*j];   // ch:--
        add_dot_vec(&out[e2r], &vu[e1r], &vin[e1r], 1);
        sub_dot_vec(&out[e2r], &vu[e1i], &vin[e1i], 1);
        add_dot_vec(&out[e2i], &vu[e1r], &vin[e1i], 1);
        add_dot_vec(&out[e2i], &vu[e1i], &vin[e1r], 1);

        // out2 += u[2*j+1) * in[2*j+1];   // ch:-+
        add_dot_vec(&out[e2r], &vu[e2r], &vin[e2r], 1);
        sub_dot_vec(&out[e2r], &vu[e2i], &vin[e2i], 1);
        add_dot_vec(&out[e2i], &vu[e2r], &vin[e2i], 1);
        add_dot_vec(&out[e2i], &vu[e2i], &vin[e2r], 1);
    } // j
}

static inline void accum_mult_u(real_t *out, real_t *in, real_t *u0,
                                const int ncol) { // 简单实现
    /*
        for(int i=0; i<ncol; i++){
          for(int j=0; j<ncol; j++){
            out[i]+=u0[i*ncol+j]*in[j];
          }
        }
    */
    const int nh = ncol / 2;

    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        load_vec(tmp, &out[VLEN * 4 * i], 4);
        accum_mult_u_i(tmp, in, u0, i, ncol);
        save_vec(&out[VLEN * 4 * i], tmp, 4);
    }
}

static inline void accum_mult_udag_i(Vsimd_t *out, real_t *in, real_t *u0, int i, const int ncol) {
    const int dof2 = ncol * ncol;
    const int nh = ncol / 2;

    enum velem { e1r, e1i, e2r, e2i };
    for (int j = 0; j < nh; j++) {
        //        const complex_t *u = u0 + 2 * j * ncol;
        real_t *u = u0 + VLEN * 4 * j * ncol;

        Vsimd_t vu[4], vin[4];
        load_vec(vu, &u[VLEN * 4 * i], 4);
        load_vec(vin, &in[VLEN * 4 * j], 4);

        //  out1 += conj(u[2*i  ]) * in[2*j];   // ch:--
        add_dot_vec(&out[e1r], &vu[e1r], &vin[e1r], 1);
        add_dot_vec(&out[e1r], &vu[e1i], &vin[e1i], 1);
        add_dot_vec(&out[e1i], &vu[e1r], &vin[e1i], 1);
        sub_dot_vec(&out[e1i], &vu[e1i], &vin[e1r], 1);

        // out2 -= conj(u[2*i+1]) * in[2*j];   // ch:-+
        sub_dot_vec(&out[e2r], &vu[e2r], &vin[e1r], 1);
        sub_dot_vec(&out[e2r], &vu[e2i], &vin[e1i], 1);
        sub_dot_vec(&out[e2i], &vu[e2r], &vin[e1i], 1);
        add_dot_vec(&out[e2i], &vu[e2i], &vin[e1r], 1);

        load_vec(vu, &u[VLEN * (2 * ncol + 4 * i)], 4);
        // out1 -= conj(u[ncol+2*i  ]) * in[2*j+1];  // ch:+-
        sub_dot_vec(&out[e1r], &vu[e1r], &vin[e2r], 1);
        sub_dot_vec(&out[e1r], &vu[e1i], &vin[e2i], 1);
        sub_dot_vec(&out[e1i], &vu[e1r], &vin[e2i], 1);
        add_dot_vec(&out[e1i], &vu[e1i], &vin[e2r], 1);

        // out2 += conj(u[ncol+2*i+1]) * in[2*j+1];  // ch:++
        add_dot_vec(&out[e2r], &vu[e2r], &vin[e2r], 1);
        add_dot_vec(&out[e2r], &vu[e2i], &vin[e2i], 1);
        add_dot_vec(&out[e2i], &vu[e2r], &vin[e2i], 1);
        sub_dot_vec(&out[e2i], &vu[e2i], &vin[e2r], 1);
    }
}

static inline void accum_mult_udag_xm_i(Vsimd_t *out, real_t *in, real_t *u1, real_t *u2, int i,
                                        const int ncol) {
    const int nh = ncol / 2;

    enum velem { e1r, e1i, e2r, e2i };
    for (int j = 0; j < nh; j++) {
        //        const complex_t *u = u0 + 2 * j * ncol;
        real_t *uu1 = u1 + VLEN * 4 * j * ncol;
        real_t *uu2 = u2 + VLEN * 4 * j * ncol;

        // 用于场移位的工作区
        real_t u[VLEN * 4];

        // 向量变量：处理移位后的变量
        Vsimd_t vu[4], vin[4];

        // 移位后的输入向量
        load_vec(vin, &in[VLEN * 4 * j], 4);

        // 移位后的规范场：用于 ch -*
        shift_vec2_xfw(u, &uu1[VLEN * 4 * i], &uu2[VLEN * 4 * i], 4);
        load_vec(vu, u, 4);

        //  out1 += conj(u[2*i  ]) * in[2*j];   // ch:--
        add_dot_vec(&out[e1r], &vu[e1r], &vin[e1r], 1);
        add_dot_vec(&out[e1r], &vu[e1i], &vin[e1i], 1);
        add_dot_vec(&out[e1i], &vu[e1r], &vin[e1i], 1);
        sub_dot_vec(&out[e1i], &vu[e1i], &vin[e1r], 1);

        // out2 -= conj(u[2*i+1]) * in[2*j];   // ch:-+
        sub_dot_vec(&out[e2r], &vu[e2r], &vin[e1r], 1);
        sub_dot_vec(&out[e2r], &vu[e2i], &vin[e1i], 1);
        sub_dot_vec(&out[e2i], &vu[e2r], &vin[e1i], 1);
        add_dot_vec(&out[e2i], &vu[e2i], &vin[e1r], 1);

        // 移位后的规范场：用于 ch +*
        shift_vec2_xfw(u, &uu1[VLEN * (2 * ncol + 4 * i)], &uu2[VLEN * (2 * ncol + 4 * i)], 4);
        load_vec(vu, u, 4);

        // out1 -= conj(u[ncol+2*i  ]) * in[2*j+1];  // ch:+-
        sub_dot_vec(&out[e1r], &vu[e1r], &vin[e2r], 1);
        sub_dot_vec(&out[e1r], &vu[e1i], &vin[e2i], 1);
        sub_dot_vec(&out[e1i], &vu[e1r], &vin[e2i], 1);
        add_dot_vec(&out[e1i], &vu[e1i], &vin[e2r], 1);

        // out2 += conj(u[ncol+2*i+1]) * in[2*j+1];  // ch:++
        add_dot_vec(&out[e2r], &vu[e2r], &vin[e2r], 1);
        add_dot_vec(&out[e2r], &vu[e2i], &vin[e2i], 1);
        add_dot_vec(&out[e2i], &vu[e2r], &vin[e2i], 1);
        sub_dot_vec(&out[e2i], &vu[e2i], &vin[e2r], 1);
    }
}

static inline void accum_mult_udag_ym_i(Vsimd_t *out, real_t *in1, real_t *in2, real_t *u1,
                                        real_t *u2, int i, const int ncol) {
    const int nh = ncol / 2;

    enum velem { e1r, e1i, e2r, e2i };
    for (int j = 0; j < nh; j++) {
        //        const complex_t *u = u0 + 2 * j * ncol;
        real_t *uu1 = u1 + VLEN * 4 * j * ncol;
        real_t *uu2 = u2 + VLEN * 4 * j * ncol;

        // 用于场移位的工作区
        real_t u[VLEN * 4];
        real_t in[VLEN * 4];

        // 向量变量：处理移位后的变量
        Vsimd_t vu[4], vin[4];

        // 移位后的输入向量
        shift_vec2_yfw(in, &in1[VLEN * 4 * j], &in2[VLEN * 4 * j], 4);
        load_vec(vin, in, 4);

        // 移位后的规范场：用于 ch -*
        shift_vec2_yfw(u, &uu1[VLEN * 4 * i], &uu2[VLEN * 4 * i], 4);
        load_vec(vu, u, 4);

        //  out1 += conj(u[2*i  ]) * in[2*j];   // ch:--
        add_dot_vec(&out[e1r], &vu[e1r], &vin[e1r], 1);
        add_dot_vec(&out[e1r], &vu[e1i], &vin[e1i], 1);
        add_dot_vec(&out[e1i], &vu[e1r], &vin[e1i], 1);
        sub_dot_vec(&out[e1i], &vu[e1i], &vin[e1r], 1);

        // out2 -= conj(u[2*i+1]) * in[2*j];   // ch:-+
        sub_dot_vec(&out[e2r], &vu[e2r], &vin[e1r], 1);
        sub_dot_vec(&out[e2r], &vu[e2i], &vin[e1i], 1);
        sub_dot_vec(&out[e2i], &vu[e2r], &vin[e1i], 1);
        add_dot_vec(&out[e2i], &vu[e2i], &vin[e1r], 1);

        // 移位后的规范场：用于 ch +*
        shift_vec2_yfw(u, &uu1[VLEN * (2 * ncol + 4 * i)], &uu2[VLEN * (2 * ncol + 4 * i)], 4);
        load_vec(vu, u, 4);

        // out1 -= conj(u[ncol+2*i  ]) * in[2*j+1];  // ch:+-
        sub_dot_vec(&out[e1r], &vu[e1r], &vin[e2r], 1);
        sub_dot_vec(&out[e1r], &vu[e1i], &vin[e2i], 1);
        sub_dot_vec(&out[e1i], &vu[e1r], &vin[e2i], 1);
        add_dot_vec(&out[e1i], &vu[e1i], &vin[e2r], 1);

        // out2 += conj(u[ncol+2*i+1]) * in[2*j+1];  // ch:++
        add_dot_vec(&out[e2r], &vu[e2r], &vin[e2r], 1);
        add_dot_vec(&out[e2r], &vu[e2i], &vin[e2i], 1);
        add_dot_vec(&out[e2i], &vu[e2r], &vin[e2i], 1);
        sub_dot_vec(&out[e2i], &vu[e2i], &vin[e2r], 1);
    }
}

static inline void accum_mult_udag_ym_i(Vsimd_t *out, real_t *in, real_t *u1, real_t *u2, int i,
                                        const int ncol) {
    const int nh = ncol / 2;

    enum velem { e1r, e1i, e2r, e2i };
    for (int j = 0; j < nh; j++) {
        //        const complex_t *u = u0 + 2 * j * ncol;
        real_t *uu1 = u1 + VLEN * 4 * j * ncol;
        real_t *uu2 = u2 + VLEN * 4 * j * ncol;

        // 用于场移位的工作区
        real_t u[VLEN * 4];

        // 向量变量：处理移位后的变量
        Vsimd_t vu[4], vin[4];

        // 移位后的输入向量
        load_vec(vin, &in[VLEN * 4 * j], 4);

        // 移位后的规范场：用于 ch -*
        shift_vec2_yfw(u, &uu1[VLEN * 4 * i], &uu2[VLEN * 4 * i], 4);
        load_vec(vu, u, 4);

        //  out1 += conj(u[2*i  ]) * in[2*j];   // ch:--
        add_dot_vec(&out[e1r], &vu[e1r], &vin[e1r], 1);
        add_dot_vec(&out[e1r], &vu[e1i], &vin[e1i], 1);
        add_dot_vec(&out[e1i], &vu[e1r], &vin[e1i], 1);
        sub_dot_vec(&out[e1i], &vu[e1i], &vin[e1r], 1);

        // out2 -= conj(u[2*i+1]) * in[2*j];   // ch:-+
        sub_dot_vec(&out[e2r], &vu[e2r], &vin[e1r], 1);
        sub_dot_vec(&out[e2r], &vu[e2i], &vin[e1i], 1);
        sub_dot_vec(&out[e2i], &vu[e2r], &vin[e1i], 1);
        add_dot_vec(&out[e2i], &vu[e2i], &vin[e1r], 1);

        // 移位后的规范场：用于 ch +*
        shift_vec2_yfw(u, &uu1[VLEN * (2 * ncol + 4 * i)], &uu2[VLEN * (2 * ncol + 4 * i)], 4);
        load_vec(vu, u, 4);

        // out1 -= conj(u[ncol+2*i  ]) * in[2*j+1];  // ch:+-
        sub_dot_vec(&out[e1r], &vu[e1r], &vin[e2r], 1);
        sub_dot_vec(&out[e1r], &vu[e1i], &vin[e2i], 1);
        sub_dot_vec(&out[e1i], &vu[e1r], &vin[e2i], 1);
        add_dot_vec(&out[e1i], &vu[e1i], &vin[e2r], 1);

        // out2 += conj(u[ncol+2*i+1]) * in[2*j+1];  // ch:++
        add_dot_vec(&out[e2r], &vu[e2r], &vin[e2r], 1);
        add_dot_vec(&out[e2r], &vu[e2i], &vin[e2i], 1);
        add_dot_vec(&out[e2i], &vu[e2r], &vin[e2i], 1);
        sub_dot_vec(&out[e2i], &vu[e2i], &vin[e2r], 1);
    }
}

static inline void accum_mult_udag(real_t *out, real_t *in, real_t *u0, const int ncol) {
    const int nh = ncol / 2;

    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        load_vec(tmp, &out[VLEN * 4 * i], 4);
        accum_mult_udag_i(tmp, in, u0, i, ncol);
        save_vec(&out[VLEN * 4 * i], tmp, 4);
    }
}

static inline void set_mult_u(real_t *out, real_t *in, real_t *u0, const int ncol) {
    const int nh = ncol / 2;

    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        clear_vec(tmp, 4);
        accum_mult_u_i(tmp, in, u0, i, ncol);
        save_vec(&out[VLEN * 4 * i], tmp, 4);
    }
}

static inline void set_mult_udag(real_t *out, real_t *in, real_t *u, const int ncol) {
    const int nh = ncol / 2;

    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        clear_vec(tmp, 4);
        accum_mult_udag_i(tmp, in, u, i, ncol);
        save_vec(&out[VLEN * (4 * i)], tmp, 4);
    }
}

static inline void accum_buf(real_t *out, real_t *in, const int ncol) {
    Vsimd_t vin;
    Vsimd_t vout;
    for (int i = 0; i < 2 * ncol; i++) { // 2 表示复数
        load_vec(&vin, &in[VLEN * i], 1);
        load_vec(&vout, &out[VLEN * i], 1);
        add_vec(&vout, &vin, 1);
        save_vec(&out[VLEN * i], &vout, 1);
    }
}

static inline void copy_buf(real_t *out, real_t *in, const int ncol) {
    for (int i = 0; i < VLEN * 2 * ncol; i++) { // 2 表示复数
        out[i] = in[i];
    }
    //    Vsimd_t vin;
    //    for(int i=0; i< 2*ncol; i++){ // 2 for complex
    //      load_vec(&vin, &in[VLEN*i], 1);
    //      save_vec(&out[VLEN*i], &vin, 1);
    //    }
}

////////////////////////////////////////////////////////////////////////
// 用于 mult_xp
////////////////////////////////////////////////////////////////////////
static inline void mult_coarse_xp1(real_t *buf, real_t *in, const int ncol) {
    const int nh = ncol / 2;
    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        load_vec(tmp, &in[VLEN * 4 * i], 4);
        save_vec1_x(&buf[VLENY * 4 * i], tmp, 0, 4);
    }
}

static inline void mult_coarse_xp2(real_t *out, real_t *u0, real_t *in0, real_t *buf0,
                                   const int ncol, real_t *work) {
    const int nh = ncol / 2;
    real_t *in = work;
    shift_vec0_xbw(in, in0, 2 * ncol); // 2 表示复数

    for (int i = 0; i < nh; i++) {
        Vsimd_t vin[4], buf[4];
        // 合并缓冲区
        shift_vec1_xbw(buf, &buf0[VLENY * 4 * i], 4);
        load_vec(vin, &in[VLEN * 4 * i], 4);
        add_vec(vin, buf, 4);
        save_vec(&in[VLEN * 4 * i], vin, 4);
    }
    accum_mult_u(out, in, u0, ncol);
}

static inline void mult_coarse_xpb(real_t *out, real_t *u, real_t *in1, real_t *in2, const int ncol,
                                   real_t *work) {
    real_t *in = work;
    shift_vec2_xbw(in, in1, in2, 2 * ncol); // 2 表示复数
    accum_mult_u(out, in, u, ncol);
}

////////////////////////////////////////////////////////////////////////
// 用于 mult_xm
////////////////////////////////////////////////////////////////////////
static inline void mult_coarse_xm1(real_t *buf, real_t *u, real_t *in, const int ncol) {
    const int nh = ncol / 2;
    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        clear_vec(tmp, 4);
        accum_mult_udag_i(tmp, in, u, i, ncol);
        save_vec1_x(&buf[VLENY * 4 * i], tmp, VLENX - 1, 4);
    }
}

static inline void mult_coarse_xm2(real_t *out, real_t *u0, real_t *in0, real_t *buf0,
                                   const int ncol) {
    const int nh = ncol / 2;
    for (int i = 0; i < nh; i++) {
        Vsimd_t vtmp[4], buf[4];

        // 乘以 udag
        clear_vec(vtmp, 4);
        accum_mult_udag_i(vtmp, in0, u0, i, ncol);

        // 移位结果
        real_t tmp1[4 * VLEN], tmp2[4 * VLEN];
        save_vec(tmp1, vtmp, 4);
        shift_vec0_xfw(tmp2, tmp1, 4);
        load_vec(vtmp, tmp2, 4);

        // 合并缓冲区
        shift_vec1_xfw(buf, &buf0[VLENY * 4 * i], 4);
        add_vec(vtmp, buf, 4);

        // 累加到输出
        Vsimd_t tmpout[4];
        load_vec(tmpout, &out[VLEN * 4 * i], 4);
        add_vec(tmpout, vtmp, 4);
        save_vec(&out[VLEN * 4 * i], tmpout, 4);
    }
}

static inline void mult_coarse_xmb(real_t *out, real_t *u1, real_t *u2, real_t *in1, real_t *in2,
                                   const int ncol, real_t *work) {
    real_t *in = work;
    shift_vec2_xfw(in, in1, in2, 2 * ncol); // 2 表示复数

    const int nh = ncol / 2;
    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        load_vec(tmp, &out[VLEN * 4 * i], 4);
        accum_mult_udag_xm_i(tmp, in, u1, u2, i, ncol);
        save_vec(&out[VLEN * 4 * i], tmp, 4);
    }
}

////////////////////////////////////////////////////////////////////////
// 用于 mult_yp
////////////////////////////////////////////////////////////////////////
static inline void mult_coarse_yp1(real_t *buf, real_t *in, const int ncol) {
    const int nh = ncol / 2;
    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        load_vec(tmp, &in[VLEN * 4 * i], 4);
        save_vec1_y(&buf[VLENX * 4 * i], tmp, 0, 4);
    }
}

static inline void mult_coarse_yp2(real_t *out, real_t *u0, real_t *in0, real_t *buf0,
                                   const int ncol, real_t *work) {
    const int nh = ncol / 2;
    real_t *in = work;
    shift_vec0_ybw(in, in0, 2 * ncol); // 2 表示复数

    for (int i = 0; i < nh; i++) {
        Vsimd_t vin[4], buf[4];
        // 合并缓冲区
        shift_vec1_ybw(buf, &buf0[VLENX * 4 * i], 4);
        load_vec(vin, &in[VLEN * 4 * i], 4);
        add_vec(vin, buf, 4);
        save_vec(&in[VLEN * 4 * i], vin, 4);
    }
    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        load_vec(tmp, &out[VLEN * 4 * i], 4);
        accum_mult_u_i(tmp, in, u0, i, ncol);
        save_vec(&out[VLEN * 4 * i], tmp, 4);
    }
}

static inline void mult_coarse_ypb(real_t *out, real_t *u, real_t *in1, real_t *in2, const int ncol,
                                   real_t *work) {
    real_t *in = work;
    shift_vec2_ybw(in, in1, in2, 2 * ncol); // 2 表示复数
    const int nh = ncol / 2;
    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        load_vec(tmp, &out[VLEN * 4 * i], 4);
        accum_mult_u_i(tmp, in, u, i, ncol);
        save_vec(&out[VLEN * 4 * i], tmp, 4);
    }
}

////////////////////////////////////////////////////////////////////////
// 用于 mult_ym
////////////////////////////////////////////////////////////////////////
static inline void mult_coarse_ym1(real_t *buf, real_t *u, real_t *in, const int ncol) {
    const int nh = ncol / 2;
    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        clear_vec(tmp, 4);
        accum_mult_udag_i(tmp, in, u, i, ncol);
        save_vec1_y(&buf[VLENX * 4 * i], tmp, VLENY - 1, 4);
    }
}

static inline void mult_coarse_ym2(real_t *out, real_t *u0, real_t *in0, real_t *buf0,
                                   const int ncol) {
    const int nh = ncol / 2;
    for (int i = 0; i < nh; i++) {
        Vsimd_t vtmp[4], buf[4];

        // 乘以 udag
        clear_vec(vtmp, 4);
        accum_mult_udag_i(vtmp, in0, u0, i, ncol);

        // 移位结果
        real_t tmp1[4 * VLEN], tmp2[4 * VLEN];
        save_vec(tmp1, vtmp, 4);
        shift_vec0_yfw(tmp2, tmp1, 4);
        load_vec(vtmp, tmp2, 4);

        // 合并缓冲区
        shift_vec1_yfw(buf, &buf0[VLENX * 4 * i], 4);
        add_vec(vtmp, buf, 4);

        // 累加到输出
        Vsimd_t tmpout[4];
        load_vec(tmpout, &out[VLEN * 4 * i], 4);
        add_vec(tmpout, vtmp, 4);
        save_vec(&out[VLEN * 4 * i], tmpout, 4);
    }
}

static inline void mult_coarse_ymb(real_t *out, real_t *u1, real_t *u2, real_t *in1, real_t *in2,
                                   const int ncol, real_t *work) {
    real_t *in = work;
    shift_vec2_yfw(in, in1, in2, 2 * ncol); // 2 表示复数

    const int nh = ncol / 2;
    for (int i = 0; i < nh; i++) {
        Vsimd_t tmp[4];
        load_vec(tmp, &out[VLEN * 4 * i], 4);
        accum_mult_udag_ym_i(tmp, in, u1, u2, i, ncol);
        save_vec(&out[VLEN * 4 * i], tmp, 4);
    }
}

////////////////////////////////////////////////////////////////////////
// 用于 mult_zp
////////////////////////////////////////////////////////////////////////
static inline void mult_coarse_zp1(real_t *out, real_t *in, const int ncol) {
    copy_buf(out, in, ncol);
}

static inline void mult_coarse_zp2(real_t *out, real_t *u, real_t *buf, const int ncol) {
    accum_mult_u(out, buf, u, ncol);
}

static inline void mult_coarse_zpb(real_t *out, real_t *u, real_t *in, const int ncol) {
    accum_mult_u(out, in, u, ncol);
}

////////////////////////////////////////////////////////////////////////
// 用于 mult_zm
////////////////////////////////////////////////////////////////////////
static inline void mult_coarse_zm1(real_t *out, real_t *u, real_t *buf, const int ncol) {
    set_mult_udag(out, buf, u, ncol);
}

static inline void mult_coarse_zm2(real_t *out, real_t *buf, const int ncol) {
    accum_buf(out, buf, ncol);
}

static inline void mult_coarse_zmb(real_t *out, real_t *u, real_t *in, const int ncol) {
    accum_mult_udag(out, in, u, ncol);
}

////////////////////////////////////////////////////////////////////////
// 用于 mult_tp
////////////////////////////////////////////////////////////////////////
static inline void mult_coarse_tp1(real_t *out, real_t *in, const int ncol) {
    copy_buf(out, in, ncol);
}

static inline void mult_coarse_tp2(real_t *out, real_t *u, real_t *buf, const int ncol) {
    accum_mult_u(out, buf, u, ncol);
}

static inline void mult_coarse_tpb(real_t *out, real_t *u, real_t *in, const int ncol) {
    accum_mult_u(out, in, u, ncol);
}

////////////////////////////////////////////////////////////////////////
// 用于 mult_tm
////////////////////////////////////////////////////////////////////////
static inline void mult_coarse_tm1(real_t *out, real_t *u, real_t *buf, const int ncol) {
    set_mult_udag(out, buf, u, ncol);
}

static inline void mult_coarse_tm2(real_t *out, real_t *buf, const int ncol) {
    accum_buf(out, buf, ncol);
}

static inline void mult_coarse_tmb(real_t *out, real_t *u, real_t *in, const int ncol) {
    accum_mult_udag(out, in, u, ncol);
}
} // 匿名命名空间

template <typename AFIELD>
const std::string AFopr_Clover_coarse<AFIELD>::class_name = "AFopr_Clover_coarse";

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::init() {
    ThreadManager::assert_single_thread(class_name);

    m_repr = "Dirac"; // 目前仅支持 Dirac 表示。

    // int req_comm = 1; // 若任何时候都强制通信，则设为 1
    int req_comm = 0; // 仅在跨进程方向启用通信

    int Ndim = CommonParameters::Ndim();

    do_comm_any = 0;
    for (int mu = 0; mu < Ndim; ++mu) {
        do_comm[mu] = 1;
        if ((req_comm == 0) && (Communicator::npe(mu) == 1))
            do_comm[mu] = 0;
        do_comm_any += do_comm[mu];
        vout.general("  do_comm[%d] = %d\n", mu, do_comm[mu]);
    }

    m_bdsize.resize(Ndim);

    int fine_nvol = CommonParameters::Nvol();
    int Nc = CommonParameters::Nc();
    int Nd = CommonParameters::Nd();
    int NinF = 2 * Nc * Nd;
    workvec1.reset(NinF, fine_nvol, 1);
    workvec2.reset(NinF, fine_nvol, 1);
    workvec3.reset(NinF, fine_nvol, 1);
    workvec4.reset(NinF, fine_nvol, 1);

    // 重置计时器
#ifdef AFOPR_CLOVER_COARSE_TIMER
    timer_mult.reset(new Timer("afopr_Clover_coarse: mult           "));
    timer_pack.reset(new Timer("afopr_Clover_coarse: pack           "));
    timer_bulk.reset(new Timer("afopr_Clover_coarse: bulk           "));
    timer_boundary.reset(new Timer("afopr_Clover_coarse: boundary       "));
    timer_comm.reset(new Timer("afopr_Clover_coarse: comm           "));
    timer_comm_recv_wait.reset(new Timer("afopr_Clover_coarse: comm_recv_wait "));
    timer_comm_send_wait.reset(new Timer("afopr_Clover_coarse: comm_send_wait "));
    timer_comm_recv_start.reset(new Timer("afopr_Clover_coarse: comm_recv_start"));
    timer_comm_send_start.reset(new Timer("afopr_Clover_coarse: comm_send_start"));
    timer_comm_test_all.reset(new Timer("afopr_Clover_coarse: comm_test_all  "));
    timer_clear.reset(new Timer("afopr_Clover_coarse: clear          "));
#endif
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::setup_channels() {
    int Ndim = CommonParameters::Ndim();

    chsend_up.resize(Ndim);
    chrecv_up.resize(Ndim);
    chsend_dn.resize(Ndim);
    chrecv_dn.resize(Ndim);

    for (int mu = 0; mu < Ndim; ++mu) {
        size_t Nvsize = m_bdsize[mu] * sizeof(real_t);

        chsend_dn[mu].send_init(Nvsize, mu, -1);
        chsend_up[mu].send_init(Nvsize, mu, 1);
#ifdef USE_MPI
        chrecv_up[mu].recv_init(Nvsize, mu, 1);
        chrecv_dn[mu].recv_init(Nvsize, mu, -1);
#else
        void *buf_up = (void *)chsend_dn[mu].ptr();
        chrecv_up[mu].recv_init(Nvsize, mu, 1, buf_up);
        void *buf_dn = (void *)chsend_up[mu].ptr();
        chrecv_dn[mu].recv_init(Nvsize, mu, -1, buf_dn);
#endif

        if (do_comm[mu] == 1) {
            chset_send.append(chsend_up[mu]);
            chset_send.append(chsend_dn[mu]);
            chset_recv.append(chrecv_up[mu]);
            chset_recv.append(chrecv_dn[mu]);
        }
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::tidyup() {
    vout.general("%s: tidyup\n", class_name.c_str());
    ThreadManager::assert_single_thread(class_name);
    int nthreads = ThreadManager::get_num_threads_available();
    for (int i = 0; i < work_shifted.size(); i++) {
        free(work_shifted[i]);
        work_shifted[i] = nullptr;
    }

#ifdef AFOPR_CLOVER_COARSE_TIMER
    timer_mult->report();
    timer_clear->report();
    timer_pack->report();
    timer_bulk->report();
    timer_boundary->report();
    timer_comm->report();
    timer_comm_recv_wait->report();
    timer_comm_send_wait->report();
    timer_comm_recv_start->report();
    timer_comm_send_start->report();
    timer_comm_test_all->report();
#endif
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::set_parameters(const Parameters &params) {
    const string str_vlevel = params.get_string("verbose_level");
    m_vl = vout.set_verbose_level(str_vlevel);

    //- 读取并检查输入参数
    int num_testvectors;
    std::vector<int> coarse_lattice;

    int err = 0;
    err += params.fetch_int("number_of_testvectors", num_testvectors);
    err += params.fetch_int_vector("coarse_lattice_size", coarse_lattice);
    if (err) {
        vout.crucial(m_vl, "Error at %s: input parameter not found.\n", class_name.c_str());
        exit(EXIT_FAILURE);
    }

    set_parameters(num_testvectors, coarse_lattice);
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::set_parameters(const int num_testvectors,
                                                 const std::vector<int> &coarse_lattice) {
    ThreadManager::assert_single_thread(class_name);

    int Ndim = CommonParameters::Ndim();
    assert(coarse_lattice.size() == Ndim);

    m_num_testvectors = num_testvectors;
    m_ncol = 2 * num_testvectors; // 已乘上手征度数。
    m_Nc = m_ncol;
    m_Nc2 = m_ncol * m_ncol;
    m_Nvc = 2 * m_Nc;        // 2 表示复数
    m_Ndf = 2 * m_Nc * m_Nc; // 2 表示复数
    int Nc2 = m_ncol * m_ncol;

    m_Nx = coarse_lattice[0];
    m_Ny = coarse_lattice[1];
    m_Nz = coarse_lattice[2];
    m_Nt = coarse_lattice[3];
    m_Nst = m_Nx * m_Ny * m_Nz * m_Nt;
    m_Nstv = m_Nst / VLEN;
    m_Nxv = m_Nx / VLENX;
    m_Nyv = m_Ny / VLENY;

    // 合理性检查
    if (m_Nxv * VLENX != m_Nx) {
        vout.crucial(
            "%s: bad coarse lattice size in x-direction: must be a multiple of %d (given: %d)\n",
            class_name.c_str(), VLENX, m_Nx);
        exit(EXIT_FAILURE);
    }
    if (m_Nyv * VLENY != m_Ny) {
        vout.crucial(
            "%s: bad coarse lattice size in y-direction: must be a multiple of %d (given: %d)\n",
            class_name.c_str(), VLENY, m_Ny);
        exit(EXIT_FAILURE);
    }

    m_bdsize[0] = m_Nvc * m_Ny * m_Nz * m_Nt;
    m_bdsize[1] = m_Nvc * m_Nx * m_Nz * m_Nt;
    m_bdsize[2] = m_Nvc * m_Nx * m_Ny * m_Nt;
    m_bdsize[3] = m_Nvc * m_Nx * m_Ny * m_Nz;

    setup_channels();

    size_t coarse_nvol = m_Nst;
    m_coarse_lvol = coarse_nvol * CommonParameters::NPE();

    m_U.reset(m_Ndf, m_Nst, Ndim); // 跳跃项
    m_Clov.reset(m_Ndf, m_Nst, 1); // 在位项
    m_Clov_inv.reset(m_Ndf, m_Nst, 1); // 在位项逆矩阵（供粗格点奇偶预处理）

    tmp_buffer1.resize(coarse_nvol);
    tmp_buffer2.resize(coarse_nvol);

    int nthreads = ThreadManager::get_num_threads_available();
    int pool_size = ((sizeof(real_t) * VLEN * m_Nvc - 1) / alignment + 1) * alignment;

    for (int i = 0; i < work_shifted.size(); i++) {
        free(work_shifted[i]);
        work_shifted[i] = nullptr;
    }
    work_shifted.resize(nthreads);
    for (int i = 0; i < nthreads; i++) {
        posix_memalign((void **)&work_shifted[i], alignment, pool_size);
    }
    vout.detailed(m_vl, "shifted buffer: size=%d, alignment=%d\n", pool_size, alignment);

    set_list();
    vout.detailed(m_vl, "setting list vector, done\n");
    for (int th = 0; th < m_list_boundary.size(); th++) {
        vout.detailed(m_vl, "  thread=%d,  number of boundary sites = %d\n", th,
                      m_list_boundary[th].size());
    }
    vout.general(m_vl, "Parameters of %s:\n", class_name.c_str());
    for (int mu = 0; mu < Ndim; ++mu) {
        vout.general(m_vl, "  coarse_lattice_size[%d] = %2d\n", mu, coarse_lattice[mu]);
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::set_list() {
    int work_xp = m_ncol;
    int work_xm = m_ncol;
    int work_yp = m_ncol;
    int work_ym = m_ncol;
    int work_zp = m_ncol;
    int work_zm = 1;
    int work_tp = m_ncol;
    int work_tm = 1;
    std::vector<int> workload(m_Nstv);
    for (int site = 0; site < m_Nstv; ++site) {
        workload[site] = 0;
    }
    for (int site = 0; site < m_Nstv; ++site) {
        int ix = site % m_Nxv;
        int iyzt = site / m_Nxv;
        int iy = iyzt % m_Nyv;
        int izt = site / (m_Nxv * m_Nyv);
        int iz = izt % m_Nz;
        int it = izt / m_Nz;
        if (do_comm[0] == 1) {
            if (ix == m_Nxv - 1) {
                workload[site] += work_xp;
            }
            if (ix == 0) {
                workload[site] += work_xm;
            }
        } // do_comm[0] == 1
        if (do_comm[1] == 1) {
            if (iy == m_Nyv - 1) {
                workload[site] += work_yp;
            }
            if (iy == 0) {
                workload[site] += work_ym;
            }
        } // do_comm[1] == 1
        if (do_comm[2] == 1) {
            if (iz == m_Nz - 1) {
                workload[site] += work_zp;
            }
            if (iz == 0) {
                workload[site] += work_zm;
            }
        } // do_comm[2] == 1
        if (do_comm[3] == 1) {
            if (it == m_Nt - 1) {
                workload[site] += work_tp;
            }
            if (it == 0) {
                workload[site] += work_tm;
            }
        } // do_comm[3] == 1
    } // site

    int nth0 = ThreadManager::get_num_threads_available();
    int nth = nth0;
    if (nth > 2) {
        nth--;
    } // 不使用主线程

    std::vector<std::vector<int>> tmp_list;
    std::vector<int> work(nth);
    std::vector<int> tmp_list_next(nth);
    tmp_list.resize(nth);
    for (int i = 0; i < nth; i++) {
        tmp_list[i].resize(m_Nstv);
    }
    for (int i = 0; i < nth; i++) {
        work[i] = 0;
    }
    for (int i = 0; i < nth; i++) {
        tmp_list_next[i] = 0;
    }
    int th_min_work = 0;
    while (1) {
        // 查找工作量最大的下一个格点
        int max_work = 0;
        int max_work_site = -1;
        for (int site = 0; site < m_Nstv; site++) {
            if (workload[site] > max_work) {
                max_work = workload[site];
                max_work_site = site;
            }
        }
        if (max_work == 0) { // 没有剩余工作
            break;
        }
        // 把该工作分配给当前工作量最小的线程
        tmp_list[th_min_work][tmp_list_next[th_min_work]] = max_work_site;
        tmp_list_next[th_min_work]++;
        work[th_min_work] += max_work;
        workload[max_work_site] = 0;

        // 查找下一个要工作的线程
        int min_work = work[th_min_work];
        for (int th = 0; th < nth; th++) {
            if (work[th] < min_work) {
                min_work = work[th];
                th_min_work = th;
            }
        }
    }

    // 调整大小并设置列表向量
    m_list_boundary.resize(nth0);
    m_list_boundary[0].resize(0);
    for (int th = 0; th < nth; th++) {
        int th0 = th;
        if (nth0 > nth) {
            th0++;
        }
        int size = tmp_list_next[th];
        m_list_boundary[th0].resize(size);
        for (int i = 0; i < size; i++) {
            m_list_boundary[th0][i] = tmp_list[th][i];
        }
    }
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::generate_coarse_op(AFopr_dd<AFIELD> *fine_afopr_,
                                                     const std::vector<AFIELD> &atestvec) {
#pragma omp single
    m_basis_gram.reset();

    int ith, nth, coarse_is, coarse_ns;
    const int coarse_nvol = m_U.nvol();
    set_threadtask(ith, nth, coarse_is, coarse_ns, coarse_nvol);

    real_t *out_clov = m_Clov.ptr(0);
    real_t *out_gauge = m_U.ptr(0);
    const int num_vectors = m_num_testvectors;
    const int coarse_Nc2 = m_ncol * m_ncol;
    assert(m_Nc2 == coarse_Nc2);

    // 必须是 AFopr_Clover_dd
    AFopr_Clover_dd<AFIELD> *fine_afopr = dynamic_cast<AFopr_Clover_dd<AFIELD> *>(fine_afopr_);
    if (fine_afopr == nullptr) {
        vout.crucial("%s: in generate_coarse_op, a bad fine operator"
                     " is given (mustbbe AFopr_Clover_dd<AFIELD>).\n",
                     class_name.c_str());
        exit(EXIT_FAILURE);
    }

    m_Clov.set(0.0);
    m_U.set(0.0);

    std::vector<int> coarse_lattice(4);
    coarse_lattice[0] = m_Nx;
    coarse_lattice[1] = m_Ny;
    coarse_lattice[2] = m_Nz;
    coarse_lattice[3] = m_Nt;
    AIndex_block_lex<real_t, QXS> index_block(coarse_lattice);

    AIndex_coarse_lex<real_t, QXS> index_coarse(m_Nx, m_Ny, m_Nz, m_Nt, num_vectors, 2);

#pragma omp barrier

    // 粗粒度 clover：
    //  I = 2*i1 + chirality1
    //  J = 2*i2 + chirality2
    //  JI = (2*num_vectors)*J + I
    //  <J|D|I>

    for (int i1 = 0; i1 < num_vectors; ++i1) {
        for (int ch1 = -1; ch1 < 2; ch1 += 2) { // ch=-1,+1
            fine_afopr->project_chiral(workvec1, atestvec[i1], ch1);

            // 对角块：“clover”
            fine_afopr->mult_dd(workvec2, workvec1);
            real_t *out = out_clov;
            int I = 2 * i1 + (ch1 + 1) / 2;

            fine_afopr->project_chiral(workvec3, workvec2, -1);
            fine_afopr->project_chiral(workvec4, workvec2, 1);
#pragma omp barrier
            for (int i2 = 0; i2 < num_vectors; ++i2) {
                block_dotc(&tmp_buffer1[0], atestvec[i2], workvec3, index_block);
                block_dotc(&tmp_buffer2[0], atestvec[i2], workvec4, index_block);

                int J = 2 * i2;
                for (int s = coarse_is; s < coarse_ns; s++) {
                    int idx_r = index_coarse.idx_Gr(J, I, s, 0);
                    int idx_i = index_coarse.idx_Gi(J, I, s, 0);
                    out[idx_r] += real(tmp_buffer1[s]);
                    out[idx_i] += imag(tmp_buffer1[s]);
                }

                ++J;
                for (int s = coarse_is; s < coarse_ns; s++) {
                    int idx_r = index_coarse.idx_Gr(J, I, s, 0);
                    int idx_i = index_coarse.idx_Gi(J, I, s, 0);
                    out[idx_r] += real(tmp_buffer2[s]);
                    out[idx_i] += imag(tmp_buffer2[s]);
                }
#pragma omp barrier
            } // i2

            // 跳跃块：“gauge”
            for (int mu = 0; mu < 4; mu++) {
                workvec2.set(0.0);
                fine_afopr->mult_dup(workvec2, workvec1, mu);
                real_t *out = out_gauge + mu * 2 * coarse_Nc2 * coarse_nvol;
                // mu 放在最后

                int I = 2 * i1 + (ch1 + 1) / 2;
                fine_afopr->project_chiral(workvec3, workvec2, -1);
                fine_afopr->project_chiral(workvec4, workvec2, 1);
#pragma omp barrier
                for (int i2 = 0; i2 < num_vectors; ++i2) {
                    block_dotc(&tmp_buffer1[0], atestvec[i2], workvec3, index_block);
                    block_dotc(&tmp_buffer2[0], atestvec[i2], workvec4, index_block);

                    int J = 2 * i2;
                    for (int s = coarse_is; s < coarse_ns; ++s) {
                        int idx_r = index_coarse.idx_Gr(J, I, s, 0);
                        int idx_i = index_coarse.idx_Gi(J, I, s, 0);
                        out[idx_r] += real(tmp_buffer1[s]);
                        out[idx_i] += imag(tmp_buffer1[s]);
                    }

                    ++J;
                    for (int s = coarse_is; s < coarse_ns; ++s) {
                        int idx_r = index_coarse.idx_Gr(J, I, s, 0);
                        int idx_i = index_coarse.idx_Gi(J, I, s, 0);
                        out[idx_r] += real(tmp_buffer2[s]);
                        out[idx_i] += imag(tmp_buffer2[s]);
                    }
#pragma omp barrier
                } // i2
            } // mu
        }
    } // i1, ch1
    // 重新缩放算符，因为 project_chiral 不含 1/2 因子
    m_U.scal(0.25);
    m_Clov.scal(0.25);
#pragma omp barrier

    finish_coarse_op();
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::retarget_mass(const AFopr_Clover_coarse &source,
                                               AFopr_dd<AFIELD> *fine,
                                               const std::vector<AFIELD> &testvec, double ratio) {
    assert(ratio > 0.0 && m_U.check_size(source.m_U) && m_Clov.check_size(source.m_Clov));
    const bool build_gram = !source.m_basis_gram;
#pragma omp single
    {
        m_basis_gram = source.m_basis_gram;
        if (build_gram) {
            m_basis_gram.reset(new AFIELD(m_Clov.nin(), m_Clov.nvol(), m_Clov.nex()));
        }
    }

    if (build_gram) {
        // Keep P^dagger P explicitly to account for finite-precision orthogonalization.
        m_basis_gram->set(0.0);
        const std::vector<int> coarse_lattice = {m_Nx, m_Ny, m_Nz, m_Nt};
        AIndex_block_lex<real_t, QXS> block(coarse_lattice);
        AIndex_coarse_lex<real_t, QXS> index(m_Nx, m_Ny, m_Nz, m_Nt, m_num_testvectors, 2);
        auto *clover = static_cast<AFopr_Clover_dd<AFIELD> *>(fine);
        int ith, nth, begin, end;
        set_threadtask(ith, nth, begin, end, m_Clov.nvol());
#pragma omp barrier
        for (int i = 0; i < m_num_testvectors; ++i) {
            for (int ch = 0; ch < 2; ++ch) {
                clover->project_chiral(workvec1, testvec[i], 2 * ch - 1);
                for (int j = 0; j < m_num_testvectors; ++j) {
                    block_dotc(tmp_buffer1.data(), testvec[j], workvec1, block);
                    const int row = 2 * j + ch, col = 2 * i + ch;
                    for (int site = begin; site < end; ++site) {
                        const auto value = tmp_buffer1[site] * real_t(0.5);
                        m_basis_gram->set(index.idx_Gr(row, col, site, 0), real(value));
                        m_basis_gram->set(index.idx_Gi(row, col, site, 0), imag(value));
                    }
#pragma omp barrier
                }
            }
        }
    }

    // For D(kappa) = I - kappa K and unchanged P and gauge:
    // P^dag D(kappa') P = ratio * P^dag D(kappa) P + (1-ratio) * P^dag P.
    const auto *gram = m_basis_gram->ptr(0);
#pragma omp for
    for (int i = 0; i < m_Clov.ntot(); ++i) {
        m_Clov.ptr(0)[i] = real_t(ratio * source.m_Clov.ptr(0)[i] + (1.0 - ratio) * gram[i]);
    }
#pragma omp for
    for (int i = 0; i < m_U.ntot(); ++i) {
        m_U.ptr(0)[i] = real_t(ratio * source.m_U.ptr(0)[i]);
    }
    finish_coarse_op();
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::finish_coarse_op() {
    int ith, nth, coarse_is, coarse_ns;
    set_threadtask(ith, nth, coarse_is, coarse_ns, m_Clov.nvol());
    const int num_vectors = m_num_testvectors;
    AIndex_coarse_lex<real_t, QXS> index_coarse(m_Nx, m_Ny, m_Nz, m_Nt, num_vectors, 2);

    // 预计算每个粗格点上的 ncol x ncol 复数对角块逆矩阵 m_Clov_inv（借鉴 QUDA Xinv）
    {
        const int nc = m_ncol;
        std::vector<std::complex<double>> A(static_cast<size_t>(nc) * nc);
        std::vector<std::complex<double>> Inv(static_cast<size_t>(nc) * nc);
        for (int s = coarse_is; s < coarse_ns; ++s) {
            for (int row = 0; row < nc; ++row) {
                for (int col = 0; col < nc; ++col) {
                    const int ir = index_coarse.idx_Gr(row, col, s, 0);
                    const int ii = index_coarse.idx_Gi(row, col, s, 0);
                    A[row * nc + col] = std::complex<double>(m_Clov.cmp(ir), m_Clov.cmp(ii));
                    Inv[row * nc + col] = (row == col) ? std::complex<double>(1.0, 0.0)
                                                       : std::complex<double>(0.0, 0.0);
                }
            }
            for (int col = 0; col < nc; ++col) {
                int piv = col;
                double max_abs = std::norm(A[col * nc + col]);
                for (int row = col + 1; row < nc; ++row) {
                    const double v = std::norm(A[row * nc + col]);
                    if (v > max_abs) {
                        max_abs = v;
                        piv = row;
                    }
                }
                if (piv != col) {
                    for (int k = 0; k < nc; ++k) {
                        std::swap(A[col * nc + k], A[piv * nc + k]);
                        std::swap(Inv[col * nc + k], Inv[piv * nc + k]);
                    }
                }
                const std::complex<double> inv_d =
                    std::complex<double>(1.0, 0.0) / A[col * nc + col];
                for (int k = 0; k < nc; ++k) {
                    A[col * nc + k] *= inv_d;
                    Inv[col * nc + k] *= inv_d;
                }
                for (int row = 0; row < nc; ++row) {
                    if (row == col)
                        continue;
                    const std::complex<double> f = A[row * nc + col];
                    for (int k = 0; k < nc; ++k) {
                        A[row * nc + k] -= f * A[col * nc + k];
                        Inv[row * nc + k] -= f * Inv[col * nc + k];
                    }
                }
            }
            for (int row = 0; row < nc; ++row) {
                for (int col = 0; col < nc; ++col) {
                    const int ir = index_coarse.idx_Gr(row, col, s, 0);
                    const int ii = index_coarse.idx_Gi(row, col, s, 0);
                    m_Clov_inv.set(ir, static_cast<real_t>(Inv[row * nc + col].real()));
                    m_Clov_inv.set(ii, static_cast<real_t>(Inv[row * nc + col].imag()));
                }
            }
        }
    }
#pragma omp barrier

    build_fast_eo_yhat(m_U, m_Clov_inv);

    {
        double clv2 = m_Clov.norm2();
        double u2 = m_U.norm2();
        vout.detailed("%s: |m_Clov|^2 = %23.15e\n", class_name.c_str(), clv2);
        vout.detailed("%s: |m_U|^2    = %23.15e\n", class_name.c_str(), u2);

#ifdef DEBUG
        for (int i = 0; i < 2 * num_vectors; ++i) {
            for (int j = 0; j < 2 * num_vectors; ++j) {
                int s = 0;
                int mu = 3;
                int idx_r = index_coarse.idx_Gr(j, i, s, mu);
                int idx_i = index_coarse.idx_Gi(j, i, s, mu);
                vout.detailed("i = %d  j = %d  %f  %f\n", i, j, m_U.cmp(idx_r), m_U.cmp(idx_i));
                // m_Clov.cmp(idx_r), m_Clov.cmp(idx_i));
            }
        }
#endif
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::set_config(Field *u) {
    vout.crucial(m_vl, "%s: set_config is called\n", class_name.c_str());
    exit(EXIT_FAILURE);
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::convert(AFIELD &v, const Field &w) {
    // 无需处理
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::reverse(Field &v, const AFIELD &w) {
    // 无需处理
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::mult_up(int mu, AFIELD &v, const AFIELD &w) {
    real_t *vp = v.ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);

    if (mu == 0) {
        mult_xp(vp, wp);
    } else if (mu == 1) {
        mult_yp(vp, wp);
    } else if (mu == 2) {
        mult_zp(vp, wp);
    } else if (mu == 3) {
        mult_tp(vp, wp);
    } else {
        vout.crucial(m_vl, "%s: mult_up for %d direction is undefined.", class_name.c_str(), mu);
        exit(EXIT_FAILURE);
    }
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::mult_dn(int mu, AFIELD &v, const AFIELD &w) {
    real_t *vp = v.ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);

    if (mu == 0) {
        mult_xm(vp, wp);
    } else if (mu == 1) {
        mult_ym(vp, wp);
    } else if (mu == 2) {
        mult_zm(vp, wp);
    } else if (mu == 3) {
        mult_tm(vp, wp);
    } else {
        vout.crucial(m_vl, "%s: mult_dn for %d direction is undefined.", class_name.c_str(), mu);
        exit(EXIT_FAILURE);
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::set_mode(std::string mode) {
#pragma omp barrier

    int ith = ThreadManager::get_thread_id();
    if (ith == 0)
        m_mode = mode;

#pragma omp barrier
}

template <typename AFIELD> std::string AFopr_Clover_coarse<AFIELD>::get_mode() const {
    return m_mode;
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult(AFIELD &v, const AFIELD &w) {
    if (m_mode == "D") {
        return D(v, w);
    } else if (m_mode == "DdagD") {
        return DdagD(v, w);
    } else if (m_mode == "Ddag") {
        return Ddag(v, w);
    } else if (m_mode == "H") {
        return H(v, w);
    } else {
        vout.crucial(m_vl, "%s: mode undefined.\n", class_name.c_str());
        exit(EXIT_FAILURE);
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_dag(AFIELD &v, const AFIELD &w) {
    if (m_mode == "D") {
        return Ddag(v, w);
    } else if (m_mode == "DdagD") {
        return DdagD(v, w);
    } else if (m_mode == "Ddag") {
        return D(v, w);
    } else if (m_mode == "H") {
        return H(v, w);
    } else {
        vout.crucial(m_vl, "%s: mode undefined.\n", class_name.c_str());
        exit(EXIT_FAILURE);
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::D(AFIELD &v, const AFIELD &w) {
    mult_D(v, w);
    // mult_D_alt(v, w);
    //   mult_D_alt_keep(v, w);
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::DdagD(AFIELD &v, const AFIELD &w) {
    D(m_v2, w);
    mult_gm5(v, m_v2);
    D(m_v2, v);
    mult_gm5(v, m_v2);
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::Ddag(AFIELD &v, const AFIELD &w) {
    mult_gm5(v, w);
    D(m_v2, v);
    mult_gm5(v, m_v2);
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_gm5(AFIELD &v, const AFIELD &w) {
    real_t *vp = v.ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);

#pragma omp barrier

    mult_gm5(vp, wp);

#pragma omp barrier
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_csw(AFIELD &v, const AFIELD &w) {
    real_t *vp = v.ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);

#pragma omp barrier

    mult_csw(vp, wp);

#pragma omp barrier
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_gm5(real_t *v, real_t *w) {
    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, m_Nstv);
    for (int s = is; s < ns; ++s) {
        real_t *out = v + s * 2 * VLEN * m_ncol;
        const real_t *in = w + s * 2 * VLEN * m_ncol;
        for (int i = 0; i < m_ncol / 2; ++i) {
            Vsimd_t tmp[4]; // 2 表示手征，2 表示复数
            load_vec(tmp, &in[4 * i * VLEN], 4);
            scal_vec(tmp, real_t(-1), 2); // ( -re, -im, +re, +im)
            save_vec(&out[4 * i * VLEN], tmp, 4);
        }
    }
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::mult_csw(real_t *v2,
                                           real_t *v1) { // 假定采用 Dirac 表示。
    real_t *u = m_Clov.ptr(0);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, m_Nstv);

#pragma omp barrier
    int nv = VLEN * m_Nvc;
    int nv2 = VLEN * m_Ndf;

    for (int site = is; site < ns; ++site) {
        accum_mult_u(&v2[nv * site], &v1[nv * site], &u[nv2 * site], m_Nc);
    }

#pragma omp barrier
}

template <typename AFIELD> bool AFopr_Clover_coarse<AFIELD>::can_eo_precond() const {
    const int gx = m_Nx * Communicator::npe(0);
    const int gy = m_Ny * Communicator::npe(1);
    const int gz = m_Nz * Communicator::npe(2);
    const int gt = m_Nt * Communicator::npe(3);
    return (gx % 2 == 0) && (gy % 2 == 0) && (gz % 2 == 0) && (gt % 2 == 0);
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::mult_clov_inv(AFIELD &v, const AFIELD &w) {
    real_t *vp = v.ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);
    real_t *cinv = m_Clov_inv.ptr(0);
    const int Nsize[4] = {m_Nxv, m_Nyv, m_Nz, m_Nt};
#pragma omp barrier
    BridgeQXS::mult_coarse_diag(vp, cinv, wp, Nsize, m_ncol);
#pragma omp barrier
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::mask_parity(AFIELD &v, int parity) const {
    const int rank_par =
        (Communicator::ipe(0) * m_Nx + Communicator::ipe(1) * m_Ny +
         Communicator::ipe(2) * m_Nz + Communicator::ipe(3) * m_Nt) &
        1;
    const int Nstv = m_Nxv * m_Nyv * m_Nz * m_Nt;
    const int Nvc = 2 * m_ncol;
    real_t *vp = v.ptr(0);
    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nstv);
    for (int site = is; site < ns; ++site) {
        const int ixv = site % m_Nxv;
        const int iyzt = site / m_Nxv;
        const int iyv = iyzt % m_Nyv;
        const int izt = iyzt / m_Nyv;
        const int iz = izt % m_Nz;
        const int it = izt / m_Nz;
        const int base_par = (rank_par + ixv * VLENX + iyv * VLENY + iz + it) & 1;
        real_t *vs = &vp[VLEN * Nvc * site];
        for (int in = 0; in < Nvc; ++in) {
            real_t *vi = &vs[VLEN * in];
            for (int ky = 0; ky < VLENY; ++ky) {
                for (int kx = 0; kx < VLENX; ++kx) {
                    if (((base_par + kx + ky) & 1) != parity) {
                        vi[kx + VLENX * ky] = real_t(0.0);
                    }
                }
            }
        }
    }
#pragma omp barrier
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::mult_hop(AFIELD &v, const AFIELD &w) {
    real_t *vp = v.ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);
    real_t *up = m_U.ptr(0);
    const int ith = ThreadManager::get_thread_id();
    const int Nsize[4] = {m_Nxv, m_Nyv, m_Nz, m_Nt};
#pragma omp barrier
    if (do_comm_any > 0) {
        if (ith == 0)
            chset_recv.start();
        real_t *buf1_xp = (real_t *)chsend_dn[0].ptr();
        real_t *buf1_xm = (real_t *)chsend_up[0].ptr();
        real_t *buf1_yp = (real_t *)chsend_dn[1].ptr();
        real_t *buf1_ym = (real_t *)chsend_up[1].ptr();
        real_t *buf1_zp = (real_t *)chsend_dn[2].ptr();
        real_t *buf1_zm = (real_t *)chsend_up[2].ptr();
        real_t *buf1_tp = (real_t *)chsend_dn[3].ptr();
        real_t *buf1_tm = (real_t *)chsend_up[3].ptr();
        BridgeQXS::mult_coarse_1(buf1_xp, buf1_xm, buf1_yp, buf1_ym, buf1_zp, buf1_zm, buf1_tp,
                                 buf1_tm, up, wp, Nsize, m_ncol, do_comm);
#pragma omp barrier
        if (ith == 0)
            chset_send.start();
    }
    BridgeQXS::mult_coarse_b(vp, up, nullptr, wp, Nsize, m_ncol, do_comm, work_shifted[ith]);
    if (do_comm_any > 0) {
        if (ith == 0)
            chset_recv.wait();
#pragma omp barrier
        real_t *buf2_xp = (real_t *)chrecv_up[0].ptr();
        real_t *buf2_xm = (real_t *)chrecv_dn[0].ptr();
        real_t *buf2_yp = (real_t *)chrecv_up[1].ptr();
        real_t *buf2_ym = (real_t *)chrecv_dn[1].ptr();
        real_t *buf2_zp = (real_t *)chrecv_up[2].ptr();
        real_t *buf2_zm = (real_t *)chrecv_dn[2].ptr();
        real_t *buf2_tp = (real_t *)chrecv_up[3].ptr();
        real_t *buf2_tm = (real_t *)chrecv_dn[3].ptr();
        BridgeQXS::mult_coarse_2(vp, up, wp, buf2_xp, buf2_xm, buf2_yp, buf2_ym, buf2_zp, buf2_zm,
                                 buf2_tp, buf2_tm, Nsize, m_ncol, do_comm, work_shifted[ith],
                                 m_list_boundary[ith]);
        if (ith == 0)
            chset_send.wait();
    }
#pragma omp barrier
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_D(AFIELD &v, const AFIELD &w) {
#pragma omp barrier
#pragma omp master
    {
        TIMER_mult_start;
    }

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, m_Nstv);
    const bool time_keeper = (ith == nth - 1);
    real_t *vp = v.ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);
    real_t *up = m_U.ptr(0);
    real_t *cp = m_Clov.ptr(0);

    int Nsize[4] = {m_Nxv, m_Nyv, m_Nz, m_Nt};

    if (time_keeper) {
        TIMER_pack_start;
    }
    if (do_comm_any > 0) {
#pragma omp master
        {
            TIMER_comm_recv_start_start;
            chset_recv.start();
            TIMER_comm_recv_start_stop;
        }

        real_t *buf1_xp = (real_t *)chsend_dn[0].ptr();
        real_t *buf1_xm = (real_t *)chsend_up[0].ptr();
        real_t *buf1_yp = (real_t *)chsend_dn[1].ptr();
        real_t *buf1_ym = (real_t *)chsend_up[1].ptr();
        real_t *buf1_zp = (real_t *)chsend_dn[2].ptr();
        real_t *buf1_zm = (real_t *)chsend_up[2].ptr();
        real_t *buf1_tp = (real_t *)chsend_dn[3].ptr();
        real_t *buf1_tm = (real_t *)chsend_up[3].ptr();

        BridgeQXS::mult_coarse_1(buf1_xp, buf1_xm, buf1_yp, buf1_ym, buf1_zp, buf1_zm, buf1_tp,
                                 buf1_tm, up, wp, Nsize, m_ncol, do_comm);
    }
    if (time_keeper) {
        TIMER_pack_stop;
    }

    // clear(vp);  // redundant, to be deleted

#pragma omp barrier

#pragma omp master
    {
        TIMER_comm_start;
        TIMER_comm_send_start_start;
        chset_send.start();
        TIMER_comm_send_start_stop;
    }

    if (time_keeper) {
        TIMER_bulk_start;
    }
    BridgeQXS::mult_coarse_b(vp, up, cp, wp, Nsize, m_ncol, do_comm, work_shifted[ith]);
    if (time_keeper) {
        TIMER_bulk_stop;
    } // 由于负载不均衡，该计时器并不准确

#pragma omp master
    {
        TIMER_comm_recv_wait_start;
        chset_recv.wait();
        TIMER_comm_recv_wait_stop;
    }
#pragma omp barrier

#pragma omp master
    {
        TIMER_comm_stop;
    }
    if (time_keeper) {
        TIMER_boundary_start;
    }
    real_t *buf2_xp = (real_t *)chrecv_up[0].ptr();
    real_t *buf2_xm = (real_t *)chrecv_dn[0].ptr();
    real_t *buf2_yp = (real_t *)chrecv_up[1].ptr();
    real_t *buf2_ym = (real_t *)chrecv_dn[1].ptr();
    real_t *buf2_zp = (real_t *)chrecv_up[2].ptr();
    real_t *buf2_zm = (real_t *)chrecv_dn[2].ptr();
    real_t *buf2_tp = (real_t *)chrecv_up[3].ptr();
    real_t *buf2_tm = (real_t *)chrecv_dn[3].ptr();

    BridgeQXS::mult_coarse_2(vp, up, wp, buf2_xp, buf2_xm, buf2_yp, buf2_ym, buf2_zp, buf2_zm,
                             buf2_tp, buf2_tm, Nsize, m_ncol, do_comm, work_shifted[ith],
                             m_list_boundary[ith]);

#pragma omp master
    {
        TIMER_comm_send_wait_start;
        chset_send.wait();
        TIMER_comm_send_wait_stop;
    }
#pragma omp barrier
    if (time_keeper) {
        TIMER_boundary_stop;
    }

#pragma omp master
    {
        TIMER_mult_stop;
    }
}

template <typename AFIELD>
void AFopr_Clover_coarse<AFIELD>::mult_D_alt(AFIELD &v, const AFIELD &w) {
#pragma omp master
    {
        TIMER_mult_start;
    }

    real_t *vp = v.ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);

    clear(vp);
    mult_xp(vp, wp);
    mult_xm(vp, wp);
    mult_yp(vp, wp);
    mult_ym(vp, wp);
    mult_zp(vp, wp);
    mult_zm(vp, wp);
    mult_tp(vp, wp);
    mult_tm(vp, wp);
    mult_csw(vp, wp);

#pragma omp master
    {
        TIMER_mult_stop;
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::H(AFIELD &v, const AFIELD &w) {
    D(m_v2, w);
    mult_gm5(v, m_v2);
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::clear(real_t *v) {
    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    Vsimd_t vzero[2]; // 2 表示复数
    clear_vec(vzero, 2);
    for (int site = is; site < ns; ++site) {
        real_t *out = v + VLEN * m_Nvc * site;
        for (int ic = 0; ic < m_Nvc; ic += 2) {
            save_vec(&out[VLEN * ic], vzero, 2);
        }
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_xp(real_t *v2, real_t *v1) {
    int idir = 0;

    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    real_t *buf1 = (real_t *)chsend_dn[0].ptr();
    real_t *buf2 = (real_t *)chrecv_up[0].ptr();

    real_t *u = m_U.ptr(m_Ndf * m_Nst * idir);

    // 移位向量用的工作区
    real_t *work = work_shifted[ith];

#pragma omp barrier
    if (do_comm[0] > 0) {
#pragma omp master
        {
            TIMER_pack_start;
        }

        for (int site = is; site < ns; ++site) {
            int ix = site % m_Nxv;
            int iyzt = site / m_Nxv;
            if (ix == 0) {
                int ibf = VLENY * m_Nvc * iyzt;
                mult_coarse_xp1(&buf1[ibf], &v1[VLEN * m_Nvc * site], m_Nc);
            }
        }

#pragma omp barrier

#pragma omp master
        {
            TIMER_pack_stop;
            TIMER_comm_start;
            chrecv_up[0].start();
            chsend_dn[0].start();
            chrecv_up[0].wait();
            chsend_dn[0].wait();
        }
#pragma omp barrier
#pragma omp master
        {
            TIMER_comm_stop;
        }
    } // if(do_comm[0] == 1)

#pragma omp master
    {
        TIMER_bulk_start;
    }

    for (int site = is; site < ns; ++site) {
        int ix = site % m_Nxv;
        int iyzt = site / m_Nxv;

        if ((ix < m_Nxv - 1) || (do_comm[0] == 0)) {
            int nei = (ix + 1) + m_Nxv * iyzt;
            if (ix == m_Nxv - 1)
                nei = 0 + m_Nxv * iyzt;
            mult_coarse_xpb(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &v1[VLEN * m_Nvc * site], &v1[VLEN * m_Nvc * nei], m_Nc, work);
        } else {
            int ibf = VLENY * m_Nvc * iyzt;
            mult_coarse_xp2(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &v1[VLEN * m_Nvc * site], &buf2[ibf], m_Nc, work);
        }
    }

#pragma omp barrier
#pragma omp master
    {
        TIMER_bulk_stop;
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_xm(real_t *v2, real_t *v1) {
    int idir = 0;

    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    real_t *buf1 = (real_t *)chsend_up[0].ptr();
    real_t *buf2 = (real_t *)chrecv_dn[0].ptr();

    real_t *u = m_U.ptr(m_Ndf * m_Nst * idir);

    // 移位向量用的工作区
    real_t *work = work_shifted[ith];

#pragma omp barrier

    if (do_comm[0] > 0) {
#pragma omp master
        {
            TIMER_pack_start;
        }

        for (int site = is; site < ns; ++site) {
            int ix = site % m_Nxv;
            int iyzt = site / m_Nxv;
            if (ix == m_Nxv - 1) {
                int ibf = VLENY * m_Nvc * iyzt;
                mult_coarse_xm1(&buf1[ibf], &u[VLEN * m_Ndf * site], &v1[VLEN * m_Nvc * site],
                                m_Nc);
            }
        }

#pragma omp barrier
#pragma omp master
        {
            TIMER_pack_stop;
            TIMER_comm_start;
            chrecv_dn[0].start();
            chsend_up[0].start();
            chrecv_dn[0].wait();
            chsend_up[0].wait();
        }
#pragma omp barrier
#pragma omp master
        {
            TIMER_comm_stop;
        }
    } // end of if(do_comm[0] > 0)

#pragma omp master
    {
        TIMER_bulk_start;
    }

    for (int site = is; site < ns; ++site) {
        int ix = site % m_Nxv;
        int iyzt = site / m_Nxv;

        if ((ix > 0) || (do_comm[0] == 0)) {
            int ix2 = (ix - 1 + m_Nxv) % m_Nxv;
            int nei = ix2 + m_Nxv * iyzt;
            mult_coarse_xmb(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &u[VLEN * m_Ndf * nei], &v1[VLEN * m_Nvc * site],
                            &v1[VLEN * m_Nvc * nei], m_Nc, work);
        } else {
            int ibf = VLENY * m_Nvc * iyzt;
            mult_coarse_xm2(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &v1[VLEN * m_Nvc * site], &buf2[ibf], m_Nc);
        }
    }

#pragma omp barrier
#pragma omp master
    {
        TIMER_bulk_stop;
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_yp(real_t *v2, real_t *v1) {
    int idir = 1;
    int Nxyv = m_Nxv * m_Nyv;

    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    real_t *buf1 = (real_t *)chsend_dn[1].ptr();
    real_t *buf2 = (real_t *)chrecv_up[1].ptr();

    real_t *u = m_U.ptr(m_Ndf * m_Nst * idir);

#pragma omp barrier
    if (do_comm[1] > 0) {
#pragma omp master
        {
            TIMER_pack_start;
        }

        for (int site = is; site < ns; ++site) {
            int ix = site % m_Nxv;
            int iy = (site / m_Nxv) % m_Nyv;
            int izt = site / Nxyv;
            int ixzt = ix + m_Nxv * izt;
            if (iy == 0) {
                int ibf = VLENX * m_Nvc * ixzt;
                mult_coarse_yp1(&buf1[ibf], &v1[VLEN * m_Nvc * site], m_Nc);
            }
        }

#pragma omp barrier

#pragma omp master
        {
            TIMER_pack_stop;
            TIMER_comm_start;
            chrecv_up[1].start();
            chsend_dn[1].start();
            chrecv_up[1].wait();
            chsend_dn[1].wait();
        }

#pragma omp barrier
#pragma omp master
        {
            TIMER_comm_stop;
        }
    } // end of if(do_comm[1] > 0)
#pragma omp master
    {
        TIMER_bulk_start;
    }

    int thread = ThreadManager::get_thread_id();
    real_t *work = work_shifted[thread];
    for (int site = is; site < ns; ++site) {
        int ix = site % m_Nxv;
        int iy = (site / m_Nxv) % m_Nyv;
        int izt = site / Nxyv;
        int ixzt = ix + m_Nxv * izt;

        if ((iy < m_Nyv - 1) || (do_comm[1] == 0)) {
            int iy2 = (iy + 1) % m_Nyv;
            int nei = ix + m_Nxv * (iy2 + m_Nyv * izt);
            mult_coarse_ypb(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &v1[VLEN * m_Nvc * site], &v1[VLEN * m_Nvc * nei], m_Nc, work);
        } else {
            int ibf = VLENX * m_Nvc * ixzt;
            mult_coarse_yp2(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &v1[VLEN * m_Nvc * site], &buf2[ibf], m_Nc, work);
        }
    }

#pragma omp barrier
#pragma omp master
    {
        TIMER_bulk_stop;
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_ym(real_t *v2, real_t *v1) {
    int idir = 1;
    int Nxyv = m_Nxv * m_Nyv;

    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    real_t *buf1 = (real_t *)chsend_up[1].ptr();
    real_t *buf2 = (real_t *)chrecv_dn[1].ptr();

    real_t *u = m_U.ptr(m_Ndf * m_Nst * idir);

#pragma omp barrier
    if (do_comm[1] > 0) {
#pragma omp master
        {
            TIMER_pack_start;
        }

        for (int site = is; site < ns; ++site) {
            int ix = site % m_Nxv;
            int iy = (site / m_Nxv) % m_Nyv;
            int izt = site / Nxyv;
            if (iy == m_Nyv - 1) {
                int ibf = VLENX * m_Nvc * (ix + m_Nxv * izt);
                mult_coarse_ym1(&buf1[ibf], &u[VLEN * m_Ndf * site], &v1[VLEN * m_Nvc * site],
                                m_Nc);
            }
        }

#pragma omp barrier

#pragma omp master
        {
            TIMER_pack_stop;
            TIMER_comm_start;
            chrecv_dn[1].start();
            chsend_up[1].start();
            chrecv_dn[1].wait();
            chsend_up[1].wait();
        }

#pragma omp barrier
#pragma omp master
        {
            TIMER_comm_stop;
        }
    }

#pragma omp master
    {
        TIMER_bulk_start;
    }

    int thread = ThreadManager::get_thread_id();
    real_t *work = work_shifted[thread];

    for (int site = is; site < ns; ++site) {
        int ix = site % m_Nxv;
        int iy = (site / m_Nxv) % m_Nyv;
        int izt = site / Nxyv;

        if ((iy != 0) || (do_comm[idir] == 0)) {
            int iy2 = (iy - 1 + m_Nyv) % m_Nyv;
            int nei = ix + m_Nxv * (iy2 + m_Nyv * izt);
            mult_coarse_ymb(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &u[VLEN * m_Ndf * nei], &v1[VLEN * m_Nvc * site],
                            &v1[VLEN * m_Nvc * nei], m_Nc, work);
        } else {
            int ibf = VLENX * m_Nvc * (ix + m_Nxv * izt);
            mult_coarse_ym2(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &v1[VLEN * m_Nvc * site], &buf2[ibf], m_Nc);
        }
    }
#pragma omp barrier
#pragma omp master
    {
        TIMER_bulk_stop;
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_zp(real_t *v2, real_t *v1) {
    int idir = 2;
    int Nxyv = m_Nxv * m_Nyv;

    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    real_t *buf1 = (real_t *)chsend_dn[2].ptr();
    real_t *buf2 = (real_t *)chrecv_up[2].ptr();

    real_t *u = m_U.ptr(m_Ndf * m_Nst * idir);

#pragma omp barrier
    if (do_comm[2] > 0) {
#pragma omp master
        {
            TIMER_pack_start;
        }

        for (int site = is; site < ns; ++site) {
            int ixy = site % Nxyv;
            int iz = (site / Nxyv) % m_Nz;
            int it = site / (Nxyv * m_Nz);
            int ixyt = ixy + Nxyv * it;
            if (iz == 0) {
                mult_coarse_zp1(&buf1[VLEN * m_Nvc * ixyt], &v1[VLEN * m_Nvc * site], m_Nc);
            }
        }

#pragma omp barrier

#pragma omp master
        {
            TIMER_pack_stop;
            TIMER_comm_start;
            chrecv_up[2].start();
            chsend_dn[2].start();
            chrecv_up[2].wait();
            chsend_dn[2].wait();
        }

#pragma omp barrier
#pragma omp master
        {
            TIMER_comm_stop;
        }
    }

#pragma omp master
    {
        TIMER_bulk_start;
    }

    for (int site = is; site < ns; ++site) {
        int ixy = site % Nxyv;
        int iz = (site / Nxyv) % m_Nz;
        int it = site / (Nxyv * m_Nz);

        if ((iz != m_Nz - 1) || (do_comm[2] == 0)) {
            int iz2 = (iz + 1) % m_Nz;
            int nei = ixy + Nxyv * (iz2 + m_Nz * it);
            mult_coarse_zpb(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &v1[VLEN * m_Nvc * nei], m_Nc);
        } else {
            int ixyt = ixy + Nxyv * it;
            mult_coarse_zp2(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &buf2[VLEN * m_Nvc * ixyt], m_Nc);
        }
    }

#pragma omp barrier
#pragma omp master
    {
        TIMER_bulk_stop;
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_zm(real_t *v2, real_t *v1) {
    int idir = 2;
    int Nxyv = m_Nxv * m_Nyv;

    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    real_t *buf1 = (real_t *)chsend_up[2].ptr();
    real_t *buf2 = (real_t *)chrecv_dn[2].ptr();

    real_t *u = m_U.ptr(m_Ndf * m_Nst * idir);

#pragma omp barrier

    if (do_comm[2] > 0) {
#pragma omp master
        {
            TIMER_pack_start;
        }

        for (int site = is; site < ns; ++site) {
            int ixy = site % Nxyv;
            int iz = (site / Nxyv) % m_Nz;
            int it = site / (Nxyv * m_Nz);
            if (iz == m_Nz - 1) {
                int ixyt = ixy + Nxyv * it;
                mult_coarse_zm1(&buf1[VLEN * m_Nvc * ixyt], &u[VLEN * m_Ndf * site],
                                &v1[VLEN * m_Nvc * site], m_Nc);
            }
        }

#pragma omp barrier

#pragma omp master
        {
            TIMER_pack_stop;
            TIMER_comm_start;
            chrecv_dn[2].start();
            chsend_up[2].start();
            chrecv_dn[2].wait();
            chsend_up[2].wait();
        }

#pragma omp barrier
#pragma omp master
        {
            TIMER_comm_stop;
        }
    }

#pragma omp master
    {
        TIMER_bulk_start;
    }

    for (int site = is; site < ns; ++site) {
        int ixy = site % Nxyv;
        int iz = (site / Nxyv) % m_Nz;
        int it = site / (Nxyv * m_Nz);

        if ((iz > 0) || (do_comm[2] == 0)) {
            int iz2 = (iz - 1 + m_Nz) % m_Nz;
            int nei = ixy + Nxyv * (iz2 + m_Nz * it);
            mult_coarse_zmb(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * nei],
                            &v1[VLEN * m_Nvc * nei], m_Nc);
        } else {
            int ixyt = ixy + Nxyv * it;
            mult_coarse_zm2(&v2[VLEN * m_Nvc * site], &buf2[VLEN * m_Nvc * ixyt], m_Nc);
        }
    }
#pragma omp barrier
#pragma omp master
    {
        TIMER_bulk_stop;
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_tp(real_t *v2, real_t *v1) {
    int idir = 3;
    int Nxyzv = m_Nxv * m_Nyv * m_Nz;

    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    real_t *buf1 = (real_t *)chsend_dn[3].ptr();
    real_t *buf2 = (real_t *)chrecv_up[3].ptr();

    real_t *u = m_U.ptr(m_Ndf * m_Nst * idir);

#pragma omp barrier

    if (do_comm[3] > 0) {
#pragma omp master
        {
            TIMER_pack_start;
        }

        for (int site = is; site < ns; ++site) {
            int ixyz = site % Nxyzv;
            int it = site / Nxyzv;
            if (it == 0) {
                mult_coarse_tp1(&buf1[VLEN * m_Nvc * ixyz], &v1[VLEN * m_Nvc * site], m_Nc);
            }
        }

#pragma omp barrier

#pragma omp master
        {
            TIMER_pack_stop;
            TIMER_comm_start;
            chrecv_up[3].start();
            chsend_dn[3].start();
            chrecv_up[3].wait();
            chsend_dn[3].wait();
        }

#pragma omp barrier
#pragma omp master
        {
            TIMER_comm_stop;
        }
    }

#pragma omp master
    {
        TIMER_bulk_start;
    }

    for (int site = is; site < ns; ++site) {
        int ixyz = site % Nxyzv;
        int it = site / Nxyzv;

        if ((it < m_Nt - 1) || (do_comm[3] == 0)) {
            int it2 = (it + 1) % m_Nt;
            int nei = ixyz + Nxyzv * it2;
            mult_coarse_tpb(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &v1[VLEN * m_Nvc * nei], m_Nc);
        } else {
            mult_coarse_tp2(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * site],
                            &buf2[VLEN * m_Nvc * ixyz], m_Nc);
        }
    }

#pragma omp barrier
#pragma omp master
    {
        TIMER_bulk_stop;
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_tm1(real_t *v2, real_t *v1) {
    int idir = 3;
    int Nxyzv = m_Nxv * m_Nyv * m_Nz;

    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    real_t *buf1 = (real_t *)chsend_up[3].ptr();

    real_t *u = m_U.ptr(m_Ndf * m_Nst * idir);

    if (do_comm[3] > 0) {
        for (int site = is; site < ns; ++site) {
            int ixyz = site % Nxyzv;
            int it = site / Nxyzv;
            if (it == m_Nt - 1) {
                mult_coarse_tm1(&buf1[VLEN * m_Nvc * ixyz], &u[VLEN * m_Ndf * site],
                                &v1[VLEN * m_Nvc * site], m_Nc);
            }
        }
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_tmb2(real_t *v2, real_t *v1) {
    int idir = 3;
    int Nxyzv = m_Nxv * m_Nyv * m_Nz;

    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    real_t *buf2 = (real_t *)chrecv_dn[3].ptr();

    real_t *u = m_U.ptr(m_Ndf * m_Nst * idir);

    for (int site = is; site < ns; ++site) {
        int ixyz = site % Nxyzv;
        int it = site / Nxyzv;

        if ((it > 0) || (do_comm[3] == 0)) {
            int it2 = (it - 1 + m_Nt) % m_Nt;
            int nei = ixyz + Nxyzv * it2;
            mult_coarse_tmb(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * nei],
                            &v1[VLEN * m_Nvc * nei], m_Nc);
        } else {
            mult_coarse_tm2(&v2[VLEN * m_Nvc * site], &buf2[VLEN * m_Nvc * ixyz], m_Nc);
        }
    }
}

template <typename AFIELD> void AFopr_Clover_coarse<AFIELD>::mult_tm(real_t *v2, real_t *v1) {
    int idir = 3;
    int Nxyzv = m_Nxv * m_Nyv * m_Nz;

    int ith, nth, is, ns;
    set_threadtask_mult(ith, nth, is, ns, m_Nstv);

    real_t *buf1 = (real_t *)chsend_up[3].ptr();
    real_t *buf2 = (real_t *)chrecv_dn[3].ptr();

    real_t *u = m_U.ptr(m_Ndf * m_Nst * idir);

#pragma omp barrier

    if (do_comm[3] > 0) {
#pragma omp master
        {
            TIMER_pack_start;
        }

        for (int site = is; site < ns; ++site) {
            int ixyz = site % Nxyzv;
            int it = site / Nxyzv;
            if (it == m_Nt - 1) {
                mult_coarse_tm1(&buf1[VLEN * m_Nvc * ixyz], &u[VLEN * m_Ndf * site],
                                &v1[VLEN * m_Nvc * site], m_Nc);
            }
        }

#pragma omp barrier

#pragma omp master
        {
            TIMER_pack_stop;
            TIMER_comm_start;
            chrecv_dn[3].start();
            chsend_up[3].start();
            chrecv_dn[3].wait();
            chsend_up[3].wait();
        }
#pragma omp barrier
#pragma omp master
        {
            TIMER_comm_stop;
        }
    }

#pragma omp master
    {
        TIMER_bulk_start;
    }

    for (int site = is; site < ns; ++site) {
        int ixyz = site % Nxyzv;
        int it = site / Nxyzv;

        if ((it > 0) || (do_comm[3] == 0)) {
            int it2 = (it - 1 + m_Nt) % m_Nt;
            int nei = ixyz + Nxyzv * it2;
            mult_coarse_tmb(&v2[VLEN * m_Nvc * site], &u[VLEN * m_Ndf * nei],
                            &v1[VLEN * m_Nvc * nei], m_Nc);
        } else {
            mult_coarse_tm2(&v2[VLEN * m_Nvc * site], &buf2[VLEN * m_Nvc * ixyz], m_Nc);
        }
    }

#pragma omp barrier
#pragma omp master
    {
        TIMER_bulk_stop;
    }
}

template <typename AFIELD> double AFopr_Clover_coarse<AFIELD>::flop_count(const std::string mode) {
    // 以下计数显式依赖于具体实现。
    // 代码修改后需要重新计算。
    // 当前计数基于 rev.1107。[24 Aug 2014 H.Matsufuru]

    int Lvol = m_Nst * CommonParameters::NPE();
    double flop_site, flop;

    //  flop_site = static_cast<double>(m_Nc * m_Nc * (4 * m_Nc));
    // 每次矩阵乘法需要 8 N^2 次浮点运算
    //   可以利用厄米矩阵的性质来改进，
    //   但目前尚未实现。
    //   [28 Mar 2021 I.Kanamori]
    flop_site = static_cast<double>(5 * 8 * m_Nc * m_Nc);

    flop = flop_site * static_cast<double>(Lvol);
    if ((mode == "DdagD") || (mode == "DDdag"))
        flop *= 2.0;

    return flop;
}
