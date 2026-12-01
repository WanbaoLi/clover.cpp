/*!
    @file    mult_Clover_dd_qxs-inc.h
    @brief   区域分解 Clover 乘法与块内 L2 缓存融合 SAP MINRES 的 QXS 实现
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef MULT_CLOVER_DD_QXS_INCLUDED
#define MULT_CLOVER_DD_QXS_INCLUDED

#include "kernels/mult_common_th-inc.h"

namespace {

// 单个 SAP 块内的域分解 Wilson-Clover 算符作用（无跨块依赖，可按块完全并行）。
template <bool Chrot>
inline void mult_clover_dd_one_block(real_t *v2, real_t *up, real_t *ct, real_t *v1, real_t kappa,
                                     int Nxv, int Nyv, int Nz, int Nst, int Bxv, int Byv, int Bz,
                                     int Bt, int ibx, int iby, int ibz, int ibt,
                                     svbool_t pg1_xp, svbool_t pg2_xp, svbool_t pg1_xm,
                                     svbool_t pg2_xm, svbool_t pg1_yp, svbool_t pg2_yp,
                                     svbool_t pg1_ym, svbool_t pg2_ym) {
    real_t *ux = &up[NDF * Nst * 0];
    real_t *uy = &up[NDF * Nst * 1];
    real_t *uz = &up[NDF * Nst * 2];
    real_t *ut = &up[NDF * Nst * 3];

    const int ix0 = Bxv * ibx;
    const int iy0 = Byv * iby;
    const int iz0 = Bz * ibz;
    const int it0 = Bt * ibt;

    for (int kt = 0; kt < Bt; ++kt) {
        const int it = kt + it0;
        for (int kz = 0; kz < Bz; ++kz) {
            const int iz = kz + iz0;
            for (int ky = 0; ky < Byv; ++ky) {
                const int iy = ky + iy0;
                const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                for (int kx = 0; kx < Bxv; ++kx) {
                    const int site = site_base + kx;

                    Vsimd_t v2v[NVCD];
                    clear_vec(v2v, NVCD);

                    {
                        const int nei = (kx < Bxv - 1) ? (site + 1) : site;
                        mult_wilson_xpb(pg1_xp, pg2_xp, v2v, &ux[VLEN * NDF * site],
                                        &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
                    }
                    {
                        const int nei = (kx > 0) ? (site - 1) : (site + Bxv - 1);
                        mult_wilson_xmb(pg1_xm, pg2_xm, v2v, &ux[VLEN * NDF * site],
                                        &ux[VLEN * NDF * nei], &v1[VLEN * NVCD * site],
                                        &v1[VLEN * NVCD * nei]);
                    }
                    {
                        const int nei = (ky < Byv - 1) ? (site + Nxv) : site;
                        mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &uy[VLEN * NDF * site],
                                        &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
                    }
                    {
                        const int nei = (ky > 0) ? (site - Nxv) : (site + Nxv * (Byv - 1));
                        mult_wilson_ymb(pg1_ym, pg2_ym, v2v, &uy[VLEN * NDF * site],
                                        &uy[VLEN * NDF * nei], &v1[VLEN * NVCD * site],
                                        &v1[VLEN * NVCD * nei]);
                    }
                    if (kz < Bz - 1) {
                        const int nei = site + Nxv * Nyv;
                        mult_wilson_zpb(v2v, &uz[VLEN * NDF * site], &v1[VLEN * NVCD * nei]);
                    }
                    if (kz > 0) {
                        const int nei = site - Nxv * Nyv;
                        mult_wilson_zmb(v2v, &uz[VLEN * NDF * nei], &v1[VLEN * NVCD * nei]);
                    }
                    if (kt < Bt - 1) {
                        const int nei = site + Nxv * Nyv * Nz;
                        mult_wilson_tpb_dirac(v2v, &ut[VLEN * NDF * site], &v1[VLEN * NVCD * nei]);
                    }
                    if (kt > 0) {
                        const int nei = site - Nxv * Nyv * Nz;
                        mult_wilson_tmb_dirac(v2v, &ut[VLEN * NDF * nei], &v1[VLEN * NVCD * nei]);
                    }

                    if (Chrot) {
                        mult_clover_csw_aypx_chrot(&v2[VLEN * NVCD * site], -kappa, &v2v[0].v[0],
                                                   &ct[VLEN * NDF * 2 * ND * site],
                                                   &v1[VLEN * NVCD * site]);
                    } else {
                        mult_clover_csw_aypx(&v2[VLEN * NVCD * site], -kappa, v2v,
                                             &ct[VLEN * NDF * 2 * ND * site],
                                             &v1[VLEN * NVCD * site]);
                    }
                }
            }
        }
    }
}

template <bool Chrot>
inline void mult_clover_dd_impl(real_t *v2, real_t *up, real_t *ct, real_t *v1, real_t kappa,
                                int *Nsize, int *block_size, int ieo) {
    const int Nxv = Nsize[0];
    const int Nyv = Nsize[1];
    const int Nz = Nsize[2];
    const int Nt = Nsize[3];
    const int Nst = Nxv * Nyv * Nz * Nt * VLEN;

    const int Bxv = block_size[0];
    const int Byv = block_size[1];
    const int Bz = block_size[2];
    const int Bt = block_size[3];
    const int Bsize = Bxv * Byv * Bz * Bt;

    const int NBx = Nxv / Bxv;
    const int NBy = Nyv / Byv;
    const int NBz = Nz / Bz;
    const int NBt = Nt / Bt;
    const int Nblock = NBx * NBy * NBz * NBt;

    svbool_t pg1_xp, pg2_xp, pg1_xm, pg2_xm;
    svbool_t pg1_yp, pg2_yp, pg1_ym, pg2_ym;
    set_predicate_xp(pg1_xp, pg2_xp);
    set_predicate_xm(pg1_xm, pg2_xm);
    set_predicate_yp(pg1_yp, pg2_yp);
    set_predicate_ym(pg1_ym, pg2_ym);

    const int nth = ThreadManager::get_num_threads();
    const int nactive = (ieo > -1) ? (Nblock / 2) : Nblock;

    if (nactive >= nth) {
        // 按块切分线程：让所有物理核满载，避免在 Bsize 很小时出现核心空转与伪共享。
        int ith, nth_t, is, ns;
        set_threadtask(ith, nth_t, is, ns, Nblock);
        for (int block = is; block < ns; ++block) {
            const int ibx = block % NBx;
            const int iby = (block / NBx) % NBy;
            const int ibz = (block / (NBx * NBy)) % NBz;
            const int ibt = block / (NBx * NBy * NBz);
            if ((ieo > -1) && ((ieo + ibx + iby + ibz + ibt) % 2 == 1))
                continue;
            mult_clover_dd_one_block<Chrot>(v2, up, ct, v1, kappa, Nxv, Nyv, Nz, Nst, Bxv, Byv, Bz,
                                            Bt, ibx, iby, ibz, ibt, pg1_xp, pg2_xp, pg1_xm, pg2_xm,
                                            pg1_yp, pg2_yp, pg1_ym, pg2_ym);
        }
        return;
    }

    // 极小测试格点回退：按块内格点切分
    int ith, nth_t, is, ns;
    set_threadtask(ith, nth_t, is, ns, Bsize);
    real_t *ux = &up[NDF * Nst * 0];
    real_t *uy = &up[NDF * Nst * 1];
    real_t *uz = &up[NDF * Nst * 2];
    real_t *ut = &up[NDF * Nst * 3];

    for (int block = 0; block < Nblock; ++block) {
        const int ibx = block % NBx;
        const int iby = (block / NBx) % NBy;
        const int ibz = (block / (NBx * NBy)) % NBz;
        const int ibt = block / (NBx * NBy * NBz);
        if ((ieo > -1) && ((ieo + ibx + iby + ibz + ibt) % 2 == 1))
            continue;
        for (int bsite = is; bsite < ns; ++bsite) {
            const int kx = bsite % Bxv;
            const int ix = kx + Bxv * ibx;
            const int kyzt = bsite / Bxv;
            const int ky = kyzt % Byv;
            const int iy = ky + Byv * iby;
            const int kzt = kyzt / Byv;
            const int kz = kzt % Bz;
            const int iz = kz + Bz * ibz;
            const int kt = kzt / Bz;
            const int it = kt + Bt * ibt;
            const int site = ix + Nxv * (iy + Nyv * (iz + Nz * it));

            Vsimd_t v2v[NVCD];
            clear_vec(v2v, NVCD);

            mult_wilson_xpb(pg1_xp, pg2_xp, v2v, &ux[VLEN * NDF * site], &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * ((kx < Bxv - 1) ? (site + 1) : site)]);
            mult_wilson_xmb(pg1_xm, pg2_xm, v2v, &ux[VLEN * NDF * site],
                            &ux[VLEN * NDF * ((kx > 0) ? (site - 1) : (site + Bxv - 1))],
                            &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * ((kx > 0) ? (site - 1) : (site + Bxv - 1))]);
            mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &uy[VLEN * NDF * site], &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * ((ky < Byv - 1) ? (site + Nxv) : site)]);
            mult_wilson_ymb(pg1_ym, pg2_ym, v2v, &uy[VLEN * NDF * site],
                            &uy[VLEN * NDF * ((ky > 0) ? (site - Nxv) : (site + Nxv * (Byv - 1)))],
                            &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * ((ky > 0) ? (site - Nxv) : (site + Nxv * (Byv - 1)))]);
            if (kz < Bz - 1)
                mult_wilson_zpb(v2v, &uz[VLEN * NDF * site], &v1[VLEN * NVCD * (site + Nxv * Nyv)]);
            if (kz > 0)
                mult_wilson_zmb(v2v, &uz[VLEN * NDF * (site - Nxv * Nyv)],
                                &v1[VLEN * NVCD * (site - Nxv * Nyv)]);
            if (kt < Bt - 1)
                mult_wilson_tpb_dirac(v2v, &ut[VLEN * NDF * site],
                                      &v1[VLEN * NVCD * (site + Nxv * Nyv * Nz)]);
            if (kt > 0)
                mult_wilson_tmb_dirac(v2v, &ut[VLEN * NDF * (site - Nxv * Nyv * Nz)],
                                      &v1[VLEN * NVCD * (site - Nxv * Nyv * Nz)]);
            if (Chrot) {
                mult_clover_csw_aypx_chrot(&v2[VLEN * NVCD * site], -kappa, &v2v[0].v[0],
                                           &ct[VLEN * NDF * 2 * ND * site],
                                           &v1[VLEN * NVCD * site]);
            } else {
                mult_clover_csw_aypx(&v2[VLEN * NVCD * site], -kappa, v2v,
                                     &ct[VLEN * NDF * 2 * ND * site], &v1[VLEN * NVCD * site]);
            }
        }
    }
}

// 单块 L2 缓存常驻的全迭代融合 SAP MINRES：
// 外层按块切分全部线程，内层在同一块上连续完成全部 niter 轮 MINRES（零内部屏障），
// 使该块的规范场 Ublock、Clover 项 T 与自旋场 r/p/x 始终驻留在单核 L2 缓存中。
template <bool Chrot>
inline void sap_minres_dd_impl(real_t *x, real_t *r, real_t *p, const real_t *b, real_t *up,
                               real_t *ct, real_t kappa, int *Nsize, int *block_size, int ieo,
                               int niter) {
    const int Nxv = Nsize[0];
    const int Nyv = Nsize[1];
    const int Nz = Nsize[2];
    const int Nt = Nsize[3];
    const int Nst = Nxv * Nyv * Nz * Nt * VLEN;

    const int Bxv = block_size[0];
    const int Byv = block_size[1];
    const int Bz = block_size[2];
    const int Bt = block_size[3];

    const int NBx = Nxv / Bxv;
    const int NBy = Nyv / Byv;
    const int NBz = Nz / Bz;
    const int NBt = Nt / Bt;
    const int Nblock = NBx * NBy * NBz * NBt;

    svbool_t pg = set_predicate();
    svbool_t pg1_xp, pg2_xp, pg1_xm, pg2_xm;
    svbool_t pg1_yp, pg2_yp, pg1_ym, pg2_ym;
    set_predicate_xp(pg1_xp, pg2_xp);
    set_predicate_xm(pg1_xm, pg2_xm);
    set_predicate_yp(pg1_yp, pg2_yp);
    set_predicate_ym(pg1_ym, pg2_ym);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);

    for (int block = is; block < ns; ++block) {
        const int ibx = block % NBx;
        const int iby = (block / NBx) % NBy;
        const int ibz = (block / (NBx * NBy)) % NBz;
        const int ibt = block / (NBx * NBy * NBz);
        const int ix0 = Bxv * ibx;
        const int iy0 = Byv * iby;
        const int iz0 = Bz * ibz;
        const int it0 = Bt * ibt;

        if ((ieo > -1) && ((ieo + ibx + iby + ibz + ibt) % 2 == 1)) {
            // 非活动奇偶块：x 置零，保证上层全格点 sub(x_outer, m_p) 语义完全一致
            svreal_t z;
            set_vec(pg, z, 0.0);
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = kt + it0;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = kz + iz0;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = ky + iy0;
                        const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                        for (int kx = 0; kx < Bxv; ++kx) {
                            real_t *xs = &x[VLEN * NVCD * (site_base + kx)];
                            for (int in = 0; in < NVCD; ++in)
                                save_vec(pg, &xs[VLEN * in], z);
                        }
                    }
                }
            }
            continue;
        }

        // 活动块：初始化 r = b
        for (int kt = 0; kt < Bt; ++kt) {
            const int it = kt + it0;
            for (int kz = 0; kz < Bz; ++kz) {
                const int iz = kz + iz0;
                for (int ky = 0; ky < Byv; ++ky) {
                    const int iy = ky + iy0;
                    const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                    for (int kx = 0; kx < Bxv; ++kx) {
                        const int off = VLEN * NVCD * (site_base + kx);
                        const real_t *bs = &b[off];
                        real_t *rs = &r[off];
                        for (int in = 0; in < NVCD; ++in) {
                            svreal_t bv;
                            load_vec(pg, bv, &bs[VLEN * in]);
                            save_vec(pg, &rs[VLEN * in], bv);
                        }
                    }
                }
            }
        }

        // 在同一块上连续执行全部 niter 轮 MINRES
        for (int iter = 0; iter < niter; ++iter) {
            mult_clover_dd_one_block<Chrot>(p, up, ct, r, kappa, Nxv, Nyv, Nz, Nst, Bxv, Byv, Bz,
                                            Bt, ibx, iby, ibz, ibt, pg1_xp, pg2_xp, pg1_xm, pg2_xm,
                                            pg1_yp, pg2_yp, pg1_ym, pg2_ym);

            svreal_t p2v, dotr, doti;
            set_vec(pg, p2v, 0.0);
            set_vec(pg, dotr, 0.0);
            set_vec(pg, doti, 0.0);

            for (int kt = 0; kt < Bt; ++kt) {
                const int it = kt + it0;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = kz + iz0;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = ky + iy0;
                        const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                        for (int kx = 0; kx < Bxv; ++kx) {
                            const int off = VLEN * NVCD * (site_base + kx);
                            const real_t *ps = &p[off];
                            const real_t *rs = &r[off];
                            for (int in2 = 0; in2 < NVCD / 2; ++in2) {
                                const int o_r = VLEN * (2 * in2);
                                const int o_i = o_r + VLEN;
                                svreal_t ptr, pti, rtr, rti;
                                load_vec(pg, ptr, &ps[o_r]);
                                load_vec(pg, pti, &ps[o_i]);
                                load_vec(pg, rtr, &rs[o_r]);
                                load_vec(pg, rti, &rs[o_i]);
                                add_dot_vec(pg, p2v, ptr, ptr);
                                add_dot_vec(pg, p2v, pti, pti);
                                add_dot_vec(pg, dotr, ptr, rtr);
                                add_dot_vec(pg, dotr, pti, rti);
                                add_dot_vec(pg, doti, ptr, rti);
                                sub_dot_vec(pg, doti, pti, rtr);
                            }
                        }
                    }
                }
            }

            real_t p2 = 0.0, dr = 0.0, di = 0.0;
            reduce_vec(pg, p2, p2v);
            reduce_vec(pg, dr, dotr);
            reduce_vec(pg, di, doti);

            if (!(p2 > real_t(0.0))) {
                if (iter == 0) {
                    svreal_t z;
                    set_vec(pg, z, 0.0);
                    for (int kt = 0; kt < Bt; ++kt) {
                        const int it = kt + it0;
                        for (int kz = 0; kz < Bz; ++kz) {
                            const int iz = kz + iz0;
                            for (int ky = 0; ky < Byv; ++ky) {
                                const int iy = ky + iy0;
                                const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                                for (int kx = 0; kx < Bxv; ++kx) {
                                    real_t *xs = &x[VLEN * NVCD * (site_base + kx)];
                                    for (int in = 0; in < NVCD; ++in)
                                        save_vec(pg, &xs[VLEN * in], z);
                                }
                            }
                        }
                    }
                }
                break;
            }

            const real_t inv_p2 = real_t(1.0) / p2;
            const real_t atr = dr * inv_p2;
            const real_t ati = di * inv_p2;
            const bool first_iter = (iter == 0);
            const bool update_r = (iter + 1 < niter);

            for (int kt = 0; kt < Bt; ++kt) {
                const int it = kt + it0;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = kz + iz0;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = ky + iy0;
                        const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                        for (int kx = 0; kx < Bxv; ++kx) {
                            const int off = VLEN * NVCD * (site_base + kx);
                            real_t *xs = &x[off];
                            real_t *rs = &r[off];
                            const real_t *ps = &p[off];
                            for (int in2 = 0; in2 < NVCD / 2; ++in2) {
                                const int o_r = VLEN * (2 * in2);
                                const int o_i = o_r + VLEN;
                                svreal_t rtr, rti, xtr, xti;
                                load_vec(pg, rtr, &rs[o_r]);
                                load_vec(pg, rti, &rs[o_i]);
                                if (first_iter) {
                                    set_vec(pg, xtr, 0.0);
                                    set_vec(pg, xti, 0.0);
                                } else {
                                    load_vec(pg, xtr, &xs[o_r]);
                                    load_vec(pg, xti, &xs[o_i]);
                                }
                                axpy_vec(pg, xtr, atr, rtr);
                                axpy_vec(pg, xtr, -ati, rti);
                                axpy_vec(pg, xti, atr, rti);
                                axpy_vec(pg, xti, ati, rtr);
                                save_vec(pg, &xs[o_r], xtr);
                                save_vec(pg, &xs[o_i], xti);

                                if (update_r) {
                                    svreal_t ptr, pti;
                                    load_vec(pg, ptr, &ps[o_r]);
                                    load_vec(pg, pti, &ps[o_i]);
                                    axpy_vec(pg, rtr, -atr, ptr);
                                    axpy_vec(pg, rtr, ati, pti);
                                    axpy_vec(pg, rti, -atr, pti);
                                    axpy_vec(pg, rti, -ati, ptr);
                                    save_vec(pg, &rs[o_r], rtr);
                                    save_vec(pg, &rs[o_i], rti);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}


// 仅计算单个 SAP 块内的 Wilson 跳跃项 H * v1（严格偶<->奇二分图映射，无 Clover 项）。
inline void mult_wilson_dd_one_block(real_t *v2, real_t *up, real_t *v1, int Nxv, int Nyv, int Nz,
                                     int Nst, int Bxv, int Byv, int Bz, int Bt, int ibx, int iby,
                                     int ibz, int ibt, svbool_t pg1_xp, svbool_t pg2_xp,
                                     svbool_t pg1_xm, svbool_t pg2_xm, svbool_t pg1_yp,
                                     svbool_t pg2_yp, svbool_t pg1_ym, svbool_t pg2_ym) {
    real_t *ux = &up[NDF * Nst * 0];
    real_t *uy = &up[NDF * Nst * 1];
    real_t *uz = &up[NDF * Nst * 2];
    real_t *ut = &up[NDF * Nst * 3];
    const int ix0 = Bxv * ibx, iy0 = Byv * iby, iz0 = Bz * ibz, it0 = Bt * ibt;

    for (int kt = 0; kt < Bt; ++kt) {
        const int it = kt + it0;
        for (int kz = 0; kz < Bz; ++kz) {
            const int iz = kz + iz0;
            for (int ky = 0; ky < Byv; ++ky) {
                const int iy = ky + iy0;
                const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                for (int kx = 0; kx < Bxv; ++kx) {
                    const int site = site_base + kx;
                    Vsimd_t v2v[NVCD];
                    clear_vec(v2v, NVCD);

                    mult_wilson_xpb(pg1_xp, pg2_xp, v2v, &ux[VLEN * NDF * site],
                                    &v1[VLEN * NVCD * site],
                                    &v1[VLEN * NVCD * ((kx < Bxv - 1) ? (site + 1) : site)]);
                    mult_wilson_xmb(
                        pg1_xm, pg2_xm, v2v, &ux[VLEN * NDF * site],
                        &ux[VLEN * NDF * ((kx > 0) ? (site - 1) : (site + Bxv - 1))],
                        &v1[VLEN * NVCD * site],
                        &v1[VLEN * NVCD * ((kx > 0) ? (site - 1) : (site + Bxv - 1))]);
                    mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &uy[VLEN * NDF * site],
                                    &v1[VLEN * NVCD * site],
                                    &v1[VLEN * NVCD * ((ky < Byv - 1) ? (site + Nxv) : site)]);
                    mult_wilson_ymb(
                        pg1_ym, pg2_ym, v2v, &uy[VLEN * NDF * site],
                        &uy[VLEN * NDF * ((ky > 0) ? (site - Nxv) : (site + Nxv * (Byv - 1)))],
                        &v1[VLEN * NVCD * site],
                        &v1[VLEN * NVCD * ((ky > 0) ? (site - Nxv) : (site + Nxv * (Byv - 1)))]);
                    if (kz < Bz - 1)
                        mult_wilson_zpb(v2v, &uz[VLEN * NDF * site],
                                        &v1[VLEN * NVCD * (site + Nxv * Nyv)]);
                    if (kz > 0)
                        mult_wilson_zmb(v2v, &uz[VLEN * NDF * (site - Nxv * Nyv)],
                                        &v1[VLEN * NVCD * (site - Nxv * Nyv)]);
                    if (kt < Bt - 1)
                        mult_wilson_tpb_dirac(v2v, &ut[VLEN * NDF * site],
                                              &v1[VLEN * NVCD * (site + Nxv * Nyv * Nz)]);
                    if (kt > 0)
                        mult_wilson_tmb_dirac(v2v, &ut[VLEN * NDF * (site - Nxv * Nyv * Nz)],
                                              &v1[VLEN * NVCD * (site - Nxv * Nyv * Nz)]);

                    save_vec(&v2[VLEN * NVCD * site], v2v, NVCD);
                }
            }
        }
    }
}

// 构造单个 SIMD 向量内对应格点奇偶性 parity (0=偶, 1=奇) 的掩码（固定于 iz+it 奇偶性）
inline svbool_t make_site_parity_mask(int parity) {
    svbool_t pg = set_predicate_false();
    for (int ky = 0; ky < VLENY; ++ky) {
        for (int kx = 0; kx < VLENX; ++kx) {
            if (((kx + ky) & 1) == parity) {
                set1_at(kx + VLENX * ky, pg);
            }
        }
    }
    return pg;
}

// 单块 L2 缓存常驻的奇偶 Schur 补 SAP MINRES（借鉴 DDalphaAMG / openQCD / multigrid.cpp）：
//   1. 构造偶部 Schur 右端项：b_tilde_e = b_e + kappa * H_eo * (T_o^{-1} b_o)
//   2. 仅在偶部格点上对 Schur 补算符 S_e = T_e - kappa^2 * H_eo * T_o^{-1} * H_oe 执行 niter 步 MINRES
//   3. 奇部精确回代：x_o = T_o^{-1} (b_o + kappa * H_oe * x_e)
inline void sap_minres_dd_eo_chrot_impl(real_t *x, real_t *r, real_t *p, const real_t *b,
                                        real_t *up, real_t *ct, real_t *ct_inv, real_t kappa,
                                        int *Nsize, int *block_size, int ieo, int niter) {
    const int Nxv = Nsize[0], Nyv = Nsize[1], Nz = Nsize[2], Nt = Nsize[3];
    const int Nst = Nxv * Nyv * Nz * Nt * VLEN;
    const int Bxv = block_size[0], Byv = block_size[1], Bz = block_size[2], Bt = block_size[3];
    const int NBx = Nxv / Bxv, NBy = Nyv / Byv, NBz = Nz / Bz, NBt = Nt / Bt;
    const int Nblock = NBx * NBy * NBz * NBt;

    svbool_t pg = set_predicate();
    svbool_t pg_par0 = make_site_parity_mask(0); // (kx+ky)%2 == 0
    svbool_t pg_par1 = make_site_parity_mask(1); // (kx+ky)%2 == 1
    svbool_t pg1_xp, pg2_xp, pg1_xm, pg2_xm;
    svbool_t pg1_yp, pg2_yp, pg1_ym, pg2_ym;
    set_predicate_xp(pg1_xp, pg2_xp);
    set_predicate_xm(pg1_xm, pg2_xm);
    set_predicate_yp(pg1_yp, pg2_yp);
    set_predicate_ym(pg1_ym, pg2_ym);

    Vsimd_t zero_v[NVCD];
    clear_vec(zero_v, NVCD);
    const int Bsize = Bxv * Byv * Bz * Bt;
    static thread_local std::vector<real_t> pe_buf;
    const size_t pe_need = static_cast<size_t>(Bsize) * VLEN * NVCD;
    if (pe_buf.size() < pe_need)
        pe_buf.resize(pe_need);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);

    for (int block = is; block < ns; ++block) {
        const int ibx = block % NBx;
        const int iby = (block / NBx) % NBy;
        const int ibz = (block / (NBx * NBy)) % NBz;
        const int ibt = block / (NBx * NBy * NBz);
        const int ix0 = Bxv * ibx, iy0 = Byv * iby, iz0 = Bz * ibz, it0 = Bt * ibt;

        if ((ieo > -1) && ((ieo + ibx + iby + ibz + ibt) % 2 == 1)) {
            svreal_t z;
            set_vec(pg, z, 0.0);
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = kt + it0;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = kz + iz0;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = ky + iy0;
                        const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                        for (int kx = 0; kx < Bxv; ++kx) {
                            real_t *xs = &x[VLEN * NVCD * (site_base + kx)];
                            for (int in = 0; in < NVCD; ++in)
                                save_vec(pg, &xs[VLEN * in], z);
                        }
                    }
                }
            }
            continue;
        }

        // Step 1: p = T_o^{-1} * b_o (偶部为 0，奇部为 T_o^{-1} b_o)
        for (int kt = 0; kt < Bt; ++kt) {
            const int it = kt + it0;
            for (int kz = 0; kz < Bz; ++kz) {
                const int iz = kz + iz0;
                const svbool_t pg_o = (((iz + it) & 1) == 0) ? pg_par1 : pg_par0;
                for (int ky = 0; ky < Byv; ++ky) {
                    const int iy = ky + iy0;
                    const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                    for (int kx = 0; kx < Bxv; ++kx) {
                        const int site = site_base + kx;
                        real_t bo[VLEN * NVCD];
                        for (int in = 0; in < NVCD; ++in) {
                            svreal_t bv;
                            load_vec(pg_o, bv, &b[VLEN * (in + NVCD * site)]);
                            save_vec(pg, &bo[VLEN * in], bv);
                        }
                        clear_vec(zero_v, NVCD);
                        mult_clover_csw_aypx_chrot(&p[VLEN * NVCD * site], real_t(1.0),
                                                   &zero_v[0].v[0],
                                                   &ct_inv[VLEN * NDF * 2 * ND * site], bo);
                    }
                }
            }
        }

        // r = H_eo * p（自动在奇部为 0），然后 r_e = b_e + kappa * r
        mult_wilson_dd_one_block(r, up, p, Nxv, Nyv, Nz, Nst, Bxv, Byv, Bz, Bt, ibx, iby, ibz, ibt,
                                 pg1_xp, pg2_xp, pg1_xm, pg2_xm, pg1_yp, pg2_yp, pg1_ym, pg2_ym);
        for (int kt = 0; kt < Bt; ++kt) {
            const int it = kt + it0;
            for (int kz = 0; kz < Bz; ++kz) {
                const int iz = kz + iz0;
                const svbool_t pg_e = (((iz + it) & 1) == 0) ? pg_par0 : pg_par1;
                for (int ky = 0; ky < Byv; ++ky) {
                    const int iy = ky + iy0;
                    const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                    for (int kx = 0; kx < Bxv; ++kx) {
                        const int off = VLEN * NVCD * (site_base + kx);
                        real_t *rs = &r[off];
                        const real_t *bs = &b[off];
                        for (int in = 0; in < NVCD; ++in) {
                            svreal_t hv, bv;
                            load_vec(pg_e, hv, &rs[VLEN * in]);
                            load_vec(pg_e, bv, &bs[VLEN * in]);
                            axpy_vec(pg, bv, kappa, hv);
                            save_vec(pg, &rs[VLEN * in], bv);
                        }
                    }
                }
            }
        }

        // Step 2: 仅在偶部格点上执行 niter 轮 Schur 补 MINRES
        bool zero_x = true;
        for (int iter = 0; iter < niter; ++iter) {
            // 2a+2b 融合：逐格点计算 v2v = H_oe * r_e 并立即施加 T_o^{-1} 写入 p（省去一整遍块读写与 memcpy）
            real_t *ux = &up[NDF * Nst * 0];
            real_t *uy = &up[NDF * Nst * 1];
            real_t *uz = &up[NDF * Nst * 2];
            real_t *ut = &up[NDF * Nst * 3];
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = kt + it0;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = kz + iz0;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = ky + iy0;
                        const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                        for (int kx = 0; kx < Bxv; ++kx) {
                            const int site = site_base + kx;
                            Vsimd_t v2v[NVCD];
                            clear_vec(v2v, NVCD);
                            mult_wilson_xpb(
                                pg1_xp, pg2_xp, v2v, &ux[VLEN * NDF * site],
                                &r[VLEN * NVCD * site],
                                &r[VLEN * NVCD * ((kx < Bxv - 1) ? (site + 1) : site)]);
                            mult_wilson_xmb(
                                pg1_xm, pg2_xm, v2v, &ux[VLEN * NDF * site],
                                &ux[VLEN * NDF * ((kx > 0) ? (site - 1) : (site + Bxv - 1))],
                                &r[VLEN * NVCD * site],
                                &r[VLEN * NVCD * ((kx > 0) ? (site - 1) : (site + Bxv - 1))]);
                            mult_wilson_ypb(
                                pg1_yp, pg2_yp, v2v, &uy[VLEN * NDF * site],
                                &r[VLEN * NVCD * site],
                                &r[VLEN * NVCD * ((ky < Byv - 1) ? (site + Nxv) : site)]);
                            mult_wilson_ymb(
                                pg1_ym, pg2_ym, v2v, &uy[VLEN * NDF * site],
                                &uy[VLEN * NDF *
                                    ((ky > 0) ? (site - Nxv) : (site + Nxv * (Byv - 1)))],
                                &r[VLEN * NVCD * site],
                                &r[VLEN * NVCD *
                                   ((ky > 0) ? (site - Nxv) : (site + Nxv * (Byv - 1)))]);
                            if (kz < Bz - 1)
                                mult_wilson_zpb(v2v, &uz[VLEN * NDF * site],
                                                &r[VLEN * NVCD * (site + Nxv * Nyv)]);
                            if (kz > 0)
                                mult_wilson_zmb(v2v, &uz[VLEN * NDF * (site - Nxv * Nyv)],
                                                &r[VLEN * NVCD * (site - Nxv * Nyv)]);
                            if (kt < Bt - 1)
                                mult_wilson_tpb_dirac(v2v, &ut[VLEN * NDF * site],
                                                      &r[VLEN * NVCD * (site + Nxv * Nyv * Nz)]);
                            if (kt > 0)
                                mult_wilson_tmb_dirac(v2v, &ut[VLEN * NDF * (site - Nxv * Nyv * Nz)],
                                                      &r[VLEN * NVCD * (site - Nxv * Nyv * Nz)]);

                            clear_vec(zero_v, NVCD);
                            mult_clover_csw_aypx_chrot(&p[VLEN * NVCD * site], real_t(1.0),
                                                       &zero_v[0].v[0],
                                                       &ct_inv[VLEN * NDF * 2 * ND * site],
                                                       &v2v[0].v[0]);
                        }
                    }
                }
            }

            // 2c. 用 p（仅奇部非零）计算偶部 Schur 算符作用：p_e = T_e * r_e - kappa^2 * H_eo * p_o
            // 使用块内 L1 常驻缓冲 pe_buf 避免在遍历邻域时原地覆盖 p[]。

            svreal_t p2v, dotr, doti;
            set_vec(pg, p2v, 0.0);
            set_vec(pg, dotr, 0.0);
            set_vec(pg, doti, 0.0);

            int bsite_idx = 0;
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = kt + it0;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = kz + iz0;
                    const svbool_t pg_e = (((iz + it) & 1) == 0) ? pg_par0 : pg_par1;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = ky + iy0;
                        const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                        for (int kx = 0; kx < Bxv; ++kx, ++bsite_idx) {
                            const int site = site_base + kx;
                            Vsimd_t v2v[NVCD];
                            clear_vec(v2v, NVCD);

                            mult_wilson_xpb(
                                pg1_xp, pg2_xp, v2v, &ux[VLEN * NDF * site],
                                &p[VLEN * NVCD * site],
                                &p[VLEN * NVCD * ((kx < Bxv - 1) ? (site + 1) : site)]);
                            mult_wilson_xmb(
                                pg1_xm, pg2_xm, v2v, &ux[VLEN * NDF * site],
                                &ux[VLEN * NDF * ((kx > 0) ? (site - 1) : (site + Bxv - 1))],
                                &p[VLEN * NVCD * site],
                                &p[VLEN * NVCD * ((kx > 0) ? (site - 1) : (site + Bxv - 1))]);
                            mult_wilson_ypb(
                                pg1_yp, pg2_yp, v2v, &uy[VLEN * NDF * site],
                                &p[VLEN * NVCD * site],
                                &p[VLEN * NVCD * ((ky < Byv - 1) ? (site + Nxv) : site)]);
                            mult_wilson_ymb(
                                pg1_ym, pg2_ym, v2v, &uy[VLEN * NDF * site],
                                &uy[VLEN * NDF *
                                    ((ky > 0) ? (site - Nxv) : (site + Nxv * (Byv - 1)))],
                                &p[VLEN * NVCD * site],
                                &p[VLEN * NVCD *
                                   ((ky > 0) ? (site - Nxv) : (site + Nxv * (Byv - 1)))]);
                            if (kz < Bz - 1)
                                mult_wilson_zpb(v2v, &uz[VLEN * NDF * site],
                                                &p[VLEN * NVCD * (site + Nxv * Nyv)]);
                            if (kz > 0)
                                mult_wilson_zmb(v2v, &uz[VLEN * NDF * (site - Nxv * Nyv)],
                                                &p[VLEN * NVCD * (site - Nxv * Nyv)]);
                            if (kt < Bt - 1)
                                mult_wilson_tpb_dirac(v2v, &ut[VLEN * NDF * site],
                                                      &p[VLEN * NVCD * (site + Nxv * Nyv * Nz)]);
                            if (kt > 0)
                                mult_wilson_tmb_dirac(v2v, &ut[VLEN * NDF * (site - Nxv * Nyv * Nz)],
                                                      &p[VLEN * NVCD * (site - Nxv * Nyv * Nz)]);

                            // v2v = kappa * H_eo * p_o（偶部非零），进而：
                            // mult_clover_csw_aypx_chrot(..., -kappa, v2v, ct, r_e) = T_e r_e - kappa^2 H_eo p_o
                            scal_vec(v2v, kappa, NVCD);
                            real_t pe_site[VLEN * NVCD];
                            mult_clover_csw_aypx_chrot(pe_site, -kappa, &v2v[0].v[0],
                                                       &ct[VLEN * NDF * 2 * ND * site],
                                                       &r[VLEN * NVCD * site]);

                            // 仅保留偶部写入块缓冲 pe_buf（不覆盖 p[]）
                            real_t *ps = &pe_buf[static_cast<size_t>(bsite_idx) * VLEN * NVCD];
                            const real_t *rs = &r[VLEN * NVCD * site];
                            for (int in2 = 0; in2 < NVCD / 2; ++in2) {
                                const int o_r = VLEN * (2 * in2);
                                const int o_i = o_r + VLEN;
                                svreal_t ptr, pti, rtr, rti;
                                load_vec(pg_e, ptr, &pe_site[o_r]);
                                load_vec(pg_e, pti, &pe_site[o_i]);
                                save_vec(pg, &ps[o_r], ptr);
                                save_vec(pg, &ps[o_i], pti);
                                load_vec(pg_e, rtr, &rs[o_r]);
                                load_vec(pg_e, rti, &rs[o_i]);
                                add_dot_vec(pg, p2v, ptr, ptr);
                                add_dot_vec(pg, p2v, pti, pti);
                                add_dot_vec(pg, dotr, ptr, rtr);
                                add_dot_vec(pg, dotr, pti, rti);
                                add_dot_vec(pg, doti, ptr, rti);
                                sub_dot_vec(pg, doti, pti, rtr);
                            }
                        }
                    }
                }
            }

            real_t p2 = 0.0, dr = 0.0, di = 0.0;
            reduce_vec(pg, p2, p2v);
            reduce_vec(pg, dr, dotr);
            reduce_vec(pg, di, doti);

            if (!(p2 > real_t(0.0)))
                break;

            const real_t inv_p2 = real_t(1.0) / p2;
            const real_t atr = dr * inv_p2;
            const real_t ati = di * inv_p2;
            const bool first_iter = zero_x;
            zero_x = false;
            const bool update_r = (iter + 1 < niter);

            int bsite_u = 0;
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = kt + it0;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = kz + iz0;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = ky + iy0;
                        const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                        for (int kx = 0; kx < Bxv; ++kx, ++bsite_u) {
                            const int off = VLEN * NVCD * (site_base + kx);
                            real_t *xs = &x[off];
                            real_t *rs = &r[off];
                            const real_t *ps = &pe_buf[static_cast<size_t>(bsite_u) * VLEN * NVCD];
                            for (int in2 = 0; in2 < NVCD / 2; ++in2) {
                                const int o_r = VLEN * (2 * in2);
                                const int o_i = o_r + VLEN;
                                svreal_t rtr, rti, xtr, xti;
                                load_vec(pg, rtr, &rs[o_r]);
                                load_vec(pg, rti, &rs[o_i]);
                                if (first_iter) {
                                    set_vec(pg, xtr, 0.0);
                                    set_vec(pg, xti, 0.0);
                                } else {
                                    load_vec(pg, xtr, &xs[o_r]);
                                    load_vec(pg, xti, &xs[o_i]);
                                }
                                axpy_vec(pg, xtr, atr, rtr);
                                axpy_vec(pg, xtr, -ati, rti);
                                axpy_vec(pg, xti, atr, rti);
                                axpy_vec(pg, xti, ati, rtr);
                                save_vec(pg, &xs[o_r], xtr);
                                save_vec(pg, &xs[o_i], xti);

                                if (update_r) {
                                    svreal_t ptr, pti;
                                    load_vec(pg, ptr, &ps[o_r]);
                                    load_vec(pg, pti, &ps[o_i]);
                                    axpy_vec(pg, rtr, -atr, ptr);
                                    axpy_vec(pg, rtr, ati, pti);
                                    axpy_vec(pg, rti, -atr, pti);
                                    axpy_vec(pg, rti, -ati, ptr);
                                    save_vec(pg, &rs[o_r], rtr);
                                    save_vec(pg, &rs[o_i], rti);
                                }
                            }
                        }
                    }
                }
            }
        }

        if (zero_x) {
            svreal_t z;
            set_vec(pg, z, 0.0);
            for (int kt = 0; kt < Bt; ++kt) {
                const int it = kt + it0;
                for (int kz = 0; kz < Bz; ++kz) {
                    const int iz = kz + iz0;
                    for (int ky = 0; ky < Byv; ++ky) {
                        const int iy = ky + iy0;
                        const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                        for (int kx = 0; kx < Bxv; ++kx) {
                            real_t *xs = &x[VLEN * NVCD * (site_base + kx)];
                            for (int in = 0; in < NVCD; ++in)
                                save_vec(pg, &xs[VLEN * in], z);
                        }
                    }
                }
            }
        }

        // Step 3: 奇部精确回代 x_o = T_o^{-1} * (b_o + kappa * H_oe * x_e)
        mult_wilson_dd_one_block(p, up, x, Nxv, Nyv, Nz, Nst, Bxv, Byv, Bz, Bt, ibx, iby, ibz, ibt,
                                 pg1_xp, pg2_xp, pg1_xm, pg2_xm, pg1_yp, pg2_yp, pg1_ym, pg2_ym);
        for (int kt = 0; kt < Bt; ++kt) {
            const int it = kt + it0;
            for (int kz = 0; kz < Bz; ++kz) {
                const int iz = kz + iz0;
                const svbool_t pg_o = (((iz + it) & 1) == 0) ? pg_par1 : pg_par0;
                for (int ky = 0; ky < Byv; ++ky) {
                    const int iy = ky + iy0;
                    const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                    for (int kx = 0; kx < Bxv; ++kx) {
                        const int site = site_base + kx;
                        const int off = VLEN * NVCD * site;
                        real_t rhso[VLEN * NVCD];
                        real_t xo[VLEN * NVCD];
                        for (int in = 0; in < NVCD; ++in) {
                            svreal_t bv, hv;
                            load_vec(pg_o, bv, &b[off + VLEN * in]);
                            load_vec(pg_o, hv, &p[off + VLEN * in]);
                            axpy_vec(pg, bv, kappa, hv);
                            save_vec(pg, &rhso[VLEN * in], bv);
                        }
                        clear_vec(zero_v, NVCD);
                        mult_clover_csw_aypx_chrot(xo, real_t(1.0), &zero_v[0].v[0],
                                                   &ct_inv[VLEN * NDF * 2 * ND * site], rhso);
                        for (int in = 0; in < NVCD; ++in) {
                            svreal_t xv;
                            load_vec(pg_o, xv, &xo[VLEN * in]);
                            save_vec(pg_o, &x[off + VLEN * in], xv);
                        }
                    }
                }
            }
        }
    }
}

} // 匿名命名空间

void BridgeQXS::mult_clover_dd_dirac(real_t *v2, real_t *up, real_t *ct, real_t *v1, real_t kappa,
                                     int *bc, int *Nsize, int *block_size, int ieo) {
    (void)bc;
    mult_clover_dd_impl<false>(v2, up, ct, v1, kappa, Nsize, block_size, ieo);
}

void BridgeQXS::mult_clover_dd_dirac_chrot(real_t *v2, real_t *up, real_t *ct, real_t *v1,
                                           real_t kappa, int *bc, int *Nsize, int *block_size,
                                           int ieo) {
    (void)bc;
    mult_clover_dd_impl<true>(v2, up, ct, v1, kappa, Nsize, block_size, ieo);
}

void BridgeQXS::sap_minres_dd_dirac(real_t *x, real_t *r, real_t *p, const real_t *b, real_t *up,
                                    real_t *ct, real_t kappa, int *bc, int *Nsize, int *block_size,
                                    int ieo, int niter) {
    (void)bc;
    sap_minres_dd_impl<false>(x, r, p, b, up, ct, kappa, Nsize, block_size, ieo, niter);
}

void BridgeQXS::sap_minres_dd_dirac_chrot(real_t *x, real_t *r, real_t *p, const real_t *b,
                                          real_t *up, real_t *ct, real_t *ct_inv, real_t kappa,
                                          int *bc, int *Nsize, int *block_size, int ieo,
                                          int niter) {
    (void)bc;
    sap_minres_dd_eo_chrot_impl(x, r, p, b, up, ct, ct_inv, kappa, Nsize, block_size, ieo, niter);
}

#endif
