/*!
    @file    mult_Clover_qxs-inc.h
    @brief   Clover 乘法的 QXS 实现
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef MULT_CLOVER_QXS_INCLUDED
#define MULT_CLOVER_QXS_INCLUDED

#include "kernels/mult_common_th-inc.h"

void BridgeQXS::mult_clover_bulk_dirac(real_t *v2, real_t *up, real_t *ct, real_t *v1, real_t kappa,
                                       int *bc, int *Nsize, int *do_comm) {
    int Nxv = Nsize[0];
    int Nyv = Nsize[1];
    int Nz = Nsize[2];
    int Nt = Nsize[3];
    int Nstv = Nxv * Nyv * Nz * Nt;
    int Nst = Nstv * VLEN;

    svbool_t pg1_xp, pg2_xp, pg1_xm, pg2_xm;
    svbool_t pg1_yp, pg2_yp, pg1_ym, pg2_ym;
    set_predicate_xp(pg1_xp, pg2_xp);
    set_predicate_xm(pg1_xm, pg2_xm);
    set_predicate_yp(pg1_yp, pg2_yp);
    set_predicate_ym(pg1_ym, pg2_ym);

    int Nxy = Nxv * Nyv;
    int Nxyz = Nxv * Nyv * Nz;

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nstv);

    for (int site = is; site < ns; ++site) {
        int ix = site % Nxv;
        int iyzt = site / Nxv;
        int iy = iyzt % Nyv;
        int izt = site / Nxy;
        int iz = izt % Nz;
        int it = izt / Nz;
        int ixy = ix + Nxv * iy;
        int ixyz = ixy + Nxy * iz;

        Vsimd_t v2v[NVCD];
        clear_vec(v2v, NVCD);

        real_t zL[VLEN * NVCD];
        real_t uL[VLEN * NDF];

        if (ix < Nxv - 1) {
            real_t *u = &up[NDF * Nst * 0];
            int nei = ix + 1 + Nxv * iyzt;
            mult_wilson_xpb(pg1_xp, pg2_xp, v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * nei]);
        } else if (do_comm[0] == 0) { // ix = Nxv-1
            real_t *u = &up[NDF * Nst * 0];
            int nei = 0 + Nxv * iyzt;
            mult_wilson_xpb(pg1_xp, pg2_xp, v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * nei]);
        }

        if (ix > 0) {
            real_t *u = &up[NDF * Nst * 0];
            int nei = ix - 1 + Nxv * iyzt;
            mult_wilson_xmb(pg1_xm, pg2_xm, v2v, &u[VLEN * NDF * site], &u[VLEN * NDF * nei],
                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
        } else if (do_comm[0] == 0) { // ix = 0
            real_t *u = &up[NDF * Nst * 0];
            int nei = Nxv - 1 + Nxv * iyzt;
            mult_wilson_xmb(pg1_xm, pg2_xm, v2v, &u[VLEN * NDF * site], &u[VLEN * NDF * nei],
                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
        }

        if (iy < Nyv - 1) {
            int iy2 = (iy + 1) % Nyv;
            int nei = ix + Nxv * (iy2 + Nyv * izt);
            real_t *u = &up[NDF * Nst * 1];
            mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * nei]);
        } else if (do_comm[1] == 0) { // iy = Nyv-1
            int iy2 = (iy + 1) % Nyv;
            int nei = ix + Nxv * (iy2 + Nyv * izt);
            real_t *u = &up[NDF * Nst * 1];
            mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * nei]);
        }

        if (iy > 0) {
            int iy2 = (iy - 1 + Nyv) % Nyv;
            int nei = ix + Nxv * (iy2 + Nyv * izt);
            real_t *u = &up[NDF * Nst * 1];
            mult_wilson_ymb(pg1_ym, pg2_ym, v2v, &u[VLEN * NDF * site], &u[VLEN * NDF * nei],
                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
        } else if (do_comm[1] == 0) { // iy = 0
            int iy2 = (iy - 1 + Nyv) % Nyv;
            int nei = ix + Nxv * (iy2 + Nyv * izt);
            real_t *u = &up[NDF * Nst * 1];
            mult_wilson_ymb(pg1_ym, pg2_ym, v2v, &u[VLEN * NDF * site], &u[VLEN * NDF * nei],
                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
        }

        if ((iz < Nz - 1) || (do_comm[2] == 0)) {
            int iz2 = (iz + 1) % Nz;
            int nei = ixy + Nxy * (iz2 + Nz * it);
            real_t *u = &up[NDF * Nst * 2];
            mult_wilson_zpb(v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * nei]);
        }

        if ((iz > 0) || (do_comm[2] == 0)) {
            int iz2 = (iz - 1 + Nz) % Nz;
            int nei = ixy + Nxy * (iz2 + Nz * it);
            real_t *u = &up[NDF * Nst * 2];
            mult_wilson_zmb(v2v, &u[VLEN * NDF * nei], &v1[VLEN * NVCD * nei]);
        }

        if ((it < Nt - 1) || (do_comm[3] == 0)) {
            int it2 = (it + 1) % Nt;
            int nei = ixyz + Nxyz * it2;
            real_t *u = &up[NDF * Nst * 3];
            mult_wilson_tpb_dirac(v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * nei]);
        }

        if ((it > 0) || (do_comm[3] == 0)) {
            int it2 = (it - 1 + Nt) % Nt;
            int nei = ixyz + Nxyz * it2;
            real_t *u = &up[NDF * Nst * 3];
            mult_wilson_tmb_dirac(v2v, &u[VLEN * NDF * nei], &v1[VLEN * NVCD * nei]);
        }

        mult_clover_csw_aypx(&v2[VLEN * NVCD * site], -kappa, &v2v[0],
                             &ct[VLEN * NDF * 2 * ND * site], &v1[VLEN * NVCD * site]);
    }
}

void BridgeQXS::mult_clover_bulk_dirac_chrot(real_t *v2, real_t *up, real_t *ct, real_t *v1,
                                             real_t kappa, int *bc, int *Nsize, int *do_comm) {
    int Nxv = Nsize[0];
    int Nyv = Nsize[1];
    int Nz = Nsize[2];
    int Nt = Nsize[3];
    int Nstv = Nxv * Nyv * Nz * Nt;
    int Nst = Nstv * VLEN;

    svbool_t pg1_xp, pg2_xp, pg1_xm, pg2_xm;
    svbool_t pg1_yp, pg2_yp, pg1_ym, pg2_ym;
    set_predicate_xp(pg1_xp, pg2_xp);
    set_predicate_xm(pg1_xm, pg2_xm);
    set_predicate_yp(pg1_yp, pg2_yp);
    set_predicate_ym(pg1_ym, pg2_ym);

    int Nxy = Nxv * Nyv;
    int Nxyz = Nxv * Nyv * Nz;

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nstv);

    for (int site = is; site < ns; ++site) {
        int ix = site % Nxv;
        int iyzt = site / Nxv;
        int iy = iyzt % Nyv;
        int izt = site / Nxy;
        int iz = izt % Nz;
        int it = izt / Nz;
        int ixy = ix + Nxv * iy;
        int ixyz = ixy + Nxy * iz;

        Vsimd_t v2v[NVCD];
        clear_vec(v2v, NVCD);

        if (ix < Nxv - 1) {
            real_t *u = &up[NDF * Nst * 0];
            int nei = ix + 1 + Nxv * iyzt;
            mult_wilson_xpb(pg1_xp, pg2_xp, &v2v[0].v[0], &u[VLEN * NDF * site],
                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
        } else if (do_comm[0] == 0) { // ix = Nxv-1
            real_t *u = &up[NDF * Nst * 0];
            int nei = 0 + Nxv * iyzt;
            mult_wilson_xpb(pg1_xp, pg2_xp, v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * nei]);
        }

        if (ix > 0) {
            real_t *u = &up[NDF * Nst * 0];
            int nei = ix - 1 + Nxv * iyzt;
            mult_wilson_xmb(pg1_xm, pg2_xm, v2v, &u[VLEN * NDF * site], &u[VLEN * NDF * nei],
                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
        } else if (do_comm[0] == 0) { // ix = 0
            real_t *u = &up[NDF * Nst * 0];
            int nei = Nxv - 1 + Nxv * iyzt;
            mult_wilson_xmb(pg1_xm, pg2_xm, v2v, &u[VLEN * NDF * site], &u[VLEN * NDF * nei],
                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
        }

        if (iy < Nyv - 1) {
            int iy2 = (iy + 1) % Nyv;
            int nei = ix + Nxv * (iy2 + Nyv * izt);
            real_t *u = &up[NDF * Nst * 1];
            mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * nei]);
        } else if (do_comm[1] == 0) { // iy = Nyv-1
            int iy2 = (iy + 1) % Nyv;
            int nei = ix + Nxv * (iy2 + Nyv * izt);
            real_t *u = &up[NDF * Nst * 1];
            mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * site],
                            &v1[VLEN * NVCD * nei]);
        }

        if (iy > 0) {
            int iy2 = (iy - 1 + Nyv) % Nyv;
            int nei = ix + Nxv * (iy2 + Nyv * izt);
            real_t *u = &up[NDF * Nst * 1];
            mult_wilson_ymb(pg1_ym, pg2_ym, v2v, &u[VLEN * NDF * site], &u[VLEN * NDF * nei],
                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
        } else if (do_comm[1] == 0) { // iy = 0
            int iy2 = (iy - 1 + Nyv) % Nyv;
            int nei = ix + Nxv * (iy2 + Nyv * izt);
            real_t *u = &up[NDF * Nst * 1];
            mult_wilson_ymb(pg1_ym, pg2_ym, v2v, &u[VLEN * NDF * site], &u[VLEN * NDF * nei],
                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
        }

        if ((iz < Nz - 1) || (do_comm[2] == 0)) {
            int iz2 = (iz + 1) % Nz;
            int nei = ixy + Nxy * (iz2 + Nz * it);
            real_t *u = &up[NDF * Nst * 2];
            mult_wilson_zpb(v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * nei]);
        }

        if ((iz > 0) || (do_comm[2] == 0)) {
            int iz2 = (iz - 1 + Nz) % Nz;
            int nei = ixy + Nxy * (iz2 + Nz * it);
            real_t *u = &up[NDF * Nst * 2];
            mult_wilson_zmb(v2v, &u[VLEN * NDF * nei], &v1[VLEN * NVCD * nei]);
        }

        if ((it < Nt - 1) || (do_comm[3] == 0)) {
            int it2 = (it + 1) % Nt;
            int nei = ixyz + Nxyz * it2;
            real_t *u = &up[NDF * Nst * 3];
            mult_wilson_tpb_dirac(v2v, &u[VLEN * NDF * site], &v1[VLEN * NVCD * nei]);
        }

        if ((it > 0) || (do_comm[3] == 0)) {
            int it2 = (it - 1 + Nt) % Nt;
            int nei = ixyz + Nxyz * it2;
            real_t *u = &up[NDF * Nst * 3];
            mult_wilson_tmb_dirac(v2v, &u[VLEN * NDF * nei], &v1[VLEN * NVCD * nei]);
        }

        mult_clover_csw_aypx_chrot(&v2[VLEN * NVCD * site], -kappa, &v2v[0].v[0],
                                   &ct[VLEN * NDF * 2 * ND * site], &v1[VLEN * NVCD * site]);
    }
}


// 仅计算指定奇偶性 SAP 块（jeo_out）上的体部 Wilson-Clover 算符，供 SAP 平滑器半格点残差更新使用。
void BridgeQXS::mult_clover_bulk_eo_dirac(real_t *v2, real_t *up, real_t *ct, real_t *v1,
                                          real_t kappa, int *bc, int *Nsize, int *do_comm,
                                          int *block_size, int jeo_out) {
    const int Nxv = Nsize[0], Nyv = Nsize[1], Nz = Nsize[2], Nt = Nsize[3];
    const int Nstv = Nxv * Nyv * Nz * Nt;
    const int Nst = Nstv * VLEN;
    const int Bxv = block_size[0], Byv = block_size[1], Bz = block_size[2], Bt = block_size[3];
    const int NBx = Nxv / Bxv, NBy = Nyv / Byv, NBz = Nz / Bz, NBt = Nt / Bt;
    const int Nblock = NBx * NBy * NBz * NBt;

    svbool_t pg1_xp, pg2_xp, pg1_xm, pg2_xm;
    svbool_t pg1_yp, pg2_yp, pg1_ym, pg2_ym;
    set_predicate_xp(pg1_xp, pg2_xp);
    set_predicate_xm(pg1_xm, pg2_xm);
    set_predicate_yp(pg1_yp, pg2_yp);
    set_predicate_ym(pg1_ym, pg2_ym);

    const int Nxy = Nxv * Nyv;
    const int Nxyz = Nxv * Nyv * Nz;
    real_t *ux = &up[NDF * Nst * 0];
    real_t *uy = &up[NDF * Nst * 1];
    real_t *uz = &up[NDF * Nst * 2];
    real_t *ut = &up[NDF * Nst * 3];

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);
    for (int block = is; block < ns; ++block) {
        const int ibx = block % NBx;
        const int iby = (block / NBx) % NBy;
        const int ibz = (block / (NBx * NBy)) % NBz;
        const int ibt = block / (NBx * NBy * NBz);
        if ((jeo_out + ibx + iby + ibz + ibt) % 2 == 1)
            continue;

        for (int kt = 0; kt < Bt; ++kt) {
            const int it = kt + Bt * ibt;
            for (int kz = 0; kz < Bz; ++kz) {
                const int iz = kz + Bz * ibz;
                for (int ky = 0; ky < Byv; ++ky) {
                    const int iy = ky + Byv * iby;
                    for (int kx = 0; kx < Bxv; ++kx) {
                        const int ix = kx + Bxv * ibx;
                        const int iyzt = iy + Nyv * (iz + Nz * it);
                        const int site = ix + Nxv * iyzt;
                        const int ixy = ix + Nxv * iy;
                        const int ixyz = ixy + Nxy * iz;

                        Vsimd_t v2v[NVCD];
                        clear_vec(v2v, NVCD);

                        if (ix < Nxv - 1) {
                            mult_wilson_xpb(pg1_xp, pg2_xp, v2v, &ux[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * (site + 1)]);
                        } else if (do_comm[0] == 0) {
                            mult_wilson_xpb(pg1_xp, pg2_xp, v2v, &ux[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * (Nxv * iyzt)]);
                        }
                        if (ix > 0) {
                            mult_wilson_xmb(pg1_xm, pg2_xm, v2v, &ux[VLEN * NDF * site],
                                            &ux[VLEN * NDF * (site - 1)], &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * (site - 1)]);
                        } else if (do_comm[0] == 0) {
                            const int nei = Nxv - 1 + Nxv * iyzt;
                            mult_wilson_xmb(pg1_xm, pg2_xm, v2v, &ux[VLEN * NDF * site],
                                            &ux[VLEN * NDF * nei], &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * nei]);
                        }
                        if (iy < Nyv - 1) {
                            mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &uy[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * (site + Nxv)]);
                        } else if (do_comm[1] == 0) {
                            const int nei = ix + Nxy * (iz + Nz * it);
                            mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &uy[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
                        }
                        if (iy > 0) {
                            mult_wilson_ymb(pg1_ym, pg2_ym, v2v, &uy[VLEN * NDF * site],
                                            &uy[VLEN * NDF * (site - Nxv)], &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * (site - Nxv)]);
                        } else if (do_comm[1] == 0) {
                            const int nei = ix + Nxv * (Nyv - 1) + Nxy * (iz + Nz * it);
                            mult_wilson_ymb(pg1_ym, pg2_ym, v2v, &uy[VLEN * NDF * site],
                                            &uy[VLEN * NDF * nei], &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * nei]);
                        }
                        if (iz < Nz - 1) {
                            mult_wilson_zpb(v2v, &uz[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * (site + Nxy)]);
                        } else if (do_comm[2] == 0) {
                            mult_wilson_zpb(v2v, &uz[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * (ixy + Nxyz * it)]);
                        }
                        if (iz > 0) {
                            mult_wilson_zmb(v2v, &uz[VLEN * NDF * (site - Nxy)],
                                            &v1[VLEN * NVCD * (site - Nxy)]);
                        } else if (do_comm[2] == 0) {
                            const int nei = ixy + Nxy * (Nz - 1) + Nxyz * it;
                            mult_wilson_zmb(v2v, &uz[VLEN * NDF * nei], &v1[VLEN * NVCD * nei]);
                        }
                        if (it < Nt - 1) {
                            mult_wilson_tpb_dirac(v2v, &ut[VLEN * NDF * site],
                                                  &v1[VLEN * NVCD * (site + Nxyz)]);
                        } else if (do_comm[3] == 0) {
                            mult_wilson_tpb_dirac(v2v, &ut[VLEN * NDF * site],
                                                  &v1[VLEN * NVCD * ixyz]);
                        }
                        if (it > 0) {
                            mult_wilson_tmb_dirac(v2v, &ut[VLEN * NDF * (site - Nxyz)],
                                                  &v1[VLEN * NVCD * (site - Nxyz)]);
                        } else if (do_comm[3] == 0) {
                            const int nei = ixyz + Nxyz * (Nt - 1);
                            mult_wilson_tmb_dirac(v2v, &ut[VLEN * NDF * nei],
                                                  &v1[VLEN * NVCD * nei]);
                        }
                        mult_clover_csw_aypx(&v2[VLEN * NVCD * site], -kappa, v2v,
                                             &ct[VLEN * NDF * 2 * ND * site],
                                             &v1[VLEN * NVCD * site]);
                    }
                }
            }
        }
    }
}

void BridgeQXS::mult_clover_bulk_eo_dirac_chrot(real_t *v2, real_t *up, real_t *ct, real_t *v1,
                                                real_t kappa, int *bc, int *Nsize, int *do_comm,
                                                int *block_size, int jeo_out) {
    const int Nxv = Nsize[0], Nyv = Nsize[1], Nz = Nsize[2], Nt = Nsize[3];
    const int Nstv = Nxv * Nyv * Nz * Nt;
    const int Nst = Nstv * VLEN;
    const int Bxv = block_size[0], Byv = block_size[1], Bz = block_size[2], Bt = block_size[3];
    const int NBx = Nxv / Bxv, NBy = Nyv / Byv, NBz = Nz / Bz, NBt = Nt / Bt;
    const int Nblock = NBx * NBy * NBz * NBt;

    svbool_t pg1_xp, pg2_xp, pg1_xm, pg2_xm;
    svbool_t pg1_yp, pg2_yp, pg1_ym, pg2_ym;
    set_predicate_xp(pg1_xp, pg2_xp);
    set_predicate_xm(pg1_xm, pg2_xm);
    set_predicate_yp(pg1_yp, pg2_yp);
    set_predicate_ym(pg1_ym, pg2_ym);

    const int Nxy = Nxv * Nyv;
    const int Nxyz = Nxv * Nyv * Nz;
    real_t *ux = &up[NDF * Nst * 0];
    real_t *uy = &up[NDF * Nst * 1];
    real_t *uz = &up[NDF * Nst * 2];
    real_t *ut = &up[NDF * Nst * 3];

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);
    for (int block = is; block < ns; ++block) {
        const int ibx = block % NBx;
        const int iby = (block / NBx) % NBy;
        const int ibz = (block / (NBx * NBy)) % NBz;
        const int ibt = block / (NBx * NBy * NBz);
        if ((jeo_out + ibx + iby + ibz + ibt) % 2 == 1)
            continue;

        for (int kt = 0; kt < Bt; ++kt) {
            const int it = kt + Bt * ibt;
            for (int kz = 0; kz < Bz; ++kz) {
                const int iz = kz + Bz * ibz;
                for (int ky = 0; ky < Byv; ++ky) {
                    const int iy = ky + Byv * iby;
                    for (int kx = 0; kx < Bxv; ++kx) {
                        const int ix = kx + Bxv * ibx;
                        const int iyzt = iy + Nyv * (iz + Nz * it);
                        const int site = ix + Nxv * iyzt;
                        const int ixy = ix + Nxv * iy;
                        const int ixyz = ixy + Nxy * iz;

                        Vsimd_t v2v[NVCD];
                        clear_vec(v2v, NVCD);

                        if (ix < Nxv - 1) {
                            mult_wilson_xpb(pg1_xp, pg2_xp, &v2v[0].v[0], &ux[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * (site + 1)]);
                        } else if (do_comm[0] == 0) {
                            mult_wilson_xpb(pg1_xp, pg2_xp, v2v, &ux[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * (Nxv * iyzt)]);
                        }
                        if (ix > 0) {
                            mult_wilson_xmb(pg1_xm, pg2_xm, v2v, &ux[VLEN * NDF * site],
                                            &ux[VLEN * NDF * (site - 1)], &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * (site - 1)]);
                        } else if (do_comm[0] == 0) {
                            const int nei = Nxv - 1 + Nxv * iyzt;
                            mult_wilson_xmb(pg1_xm, pg2_xm, v2v, &ux[VLEN * NDF * site],
                                            &ux[VLEN * NDF * nei], &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * nei]);
                        }
                        if (iy < Nyv - 1) {
                            mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &uy[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * (site + Nxv)]);
                        } else if (do_comm[1] == 0) {
                            const int nei = ix + Nxy * (iz + Nz * it);
                            mult_wilson_ypb(pg1_yp, pg2_yp, v2v, &uy[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * site], &v1[VLEN * NVCD * nei]);
                        }
                        if (iy > 0) {
                            mult_wilson_ymb(pg1_ym, pg2_ym, v2v, &uy[VLEN * NDF * site],
                                            &uy[VLEN * NDF * (site - Nxv)], &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * (site - Nxv)]);
                        } else if (do_comm[1] == 0) {
                            const int nei = ix + Nxv * (Nyv - 1) + Nxy * (iz + Nz * it);
                            mult_wilson_ymb(pg1_ym, pg2_ym, v2v, &uy[VLEN * NDF * site],
                                            &uy[VLEN * NDF * nei], &v1[VLEN * NVCD * site],
                                            &v1[VLEN * NVCD * nei]);
                        }
                        if (iz < Nz - 1) {
                            mult_wilson_zpb(v2v, &uz[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * (site + Nxy)]);
                        } else if (do_comm[2] == 0) {
                            mult_wilson_zpb(v2v, &uz[VLEN * NDF * site],
                                            &v1[VLEN * NVCD * (ixy + Nxyz * it)]);
                        }
                        if (iz > 0) {
                            mult_wilson_zmb(v2v, &uz[VLEN * NDF * (site - Nxy)],
                                            &v1[VLEN * NVCD * (site - Nxy)]);
                        } else if (do_comm[2] == 0) {
                            const int nei = ixy + Nxy * (Nz - 1) + Nxyz * it;
                            mult_wilson_zmb(v2v, &uz[VLEN * NDF * nei], &v1[VLEN * NVCD * nei]);
                        }
                        if (it < Nt - 1) {
                            mult_wilson_tpb_dirac(v2v, &ut[VLEN * NDF * site],
                                                  &v1[VLEN * NVCD * (site + Nxyz)]);
                        } else if (do_comm[3] == 0) {
                            mult_wilson_tpb_dirac(v2v, &ut[VLEN * NDF * site],
                                                  &v1[VLEN * NVCD * ixyz]);
                        }
                        if (it > 0) {
                            mult_wilson_tmb_dirac(v2v, &ut[VLEN * NDF * (site - Nxyz)],
                                                  &v1[VLEN * NVCD * (site - Nxyz)]);
                        } else if (do_comm[3] == 0) {
                            const int nei = ixyz + Nxyz * (Nt - 1);
                            mult_wilson_tmb_dirac(v2v, &ut[VLEN * NDF * nei],
                                                  &v1[VLEN * NVCD * nei]);
                        }
                        mult_clover_csw_aypx_chrot(&v2[VLEN * NVCD * site], -kappa, &v2v[0].v[0],
                                                   &ct[VLEN * NDF * 2 * ND * site],
                                                   &v1[VLEN * NVCD * site]);
                    }
                }
            }
        }
    }
}

#endif
