/*!
    @file    afield_dd-inc.h
    @brief   按块的双精度运算（dotc 与 norm2）实现片段。
    @author  Hideo Matsufuru (matufuru)
*/

#ifndef QXS_AFIELD_DD_INC_INCLUDED
#define QXS_AFIELD_DD_INC_INCLUDED

#include <cstdlib>

#include <complex>
#include "runtime/threadManager.h"

#include "kernels/afield_th-inc.h"
#include "field/afield_dd_partial-inc.h"

template <typename INDEX, typename AFIELD>
void block_dotc(typename AFIELD::complex_t *out, const AFIELD &v, const AFIELD &w,
                const INDEX &block_index) {
    block_dotc_eo(out, v, w, -1, block_index);
}

template <typename INDEX, typename AFIELD>
void block_dotc_eo(typename AFIELD::complex_t *out, const AFIELD &v, const AFIELD &w, const int ieo,
                   const INDEX &block_index) {
    if (partial_xy_block(block_index)) {
        using Real = typename AFIELD::real_t;
        const Real *vp = const_cast<AFIELD &>(v).ptr(0);
        const Real *wp = const_cast<AFIELD &>(w).ptr(0);
        for_partial_blocks(block_index, [&](int block) {
            Real re = 0, im = 0;
            if (block_index.block_eo(block) != 1 - ieo)
                for_block_components(block_index, v, block, [&](int ir, int ii) {
                    re += vp[ir] * wp[ir] + vp[ii] * wp[ii];
                    im += vp[ir] * wp[ii] - vp[ii] * wp[ir];
                });
            out[block] = std::complex<real_t>(re, im);
        });
        return;
    }

    typedef typename AFIELD::real_t real_t;
    typedef typename AFIELD::complex_t complex_t;

    real_t *vp = const_cast<AFIELD *>(&v)->ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);

    int Nin = v.nin();
    int Nex = v.nex();
    int Nstv = v.nvol() / VLEN;

    int Nxv = block_index.fine_lattice_size(0) / VLENX;
    int Nyv = block_index.fine_lattice_size(1) / VLENY;
    int Nz = block_index.fine_lattice_size(2);

    int Nblock = block_index.coarse_nvol();
    int NBx = block_index.coarse_lattice_size(0);
    int NBy = block_index.coarse_lattice_size(1);
    int NBz = block_index.coarse_lattice_size(2);
    int NBt = block_index.coarse_lattice_size(3);

    int Bsize = block_index.block_nvol() / VLEN;
    int Bxv = block_index.block_size(0) / VLENX;
    int Byv = block_index.block_size(1) / VLENY;
    int Bz = block_index.block_size(2);
    int Bt = block_index.block_size(3);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);

    int ieo_skip = 1 - ieo;
    for (int block = is; block < ns; ++block) {
        if (block_index.block_eo(block) == ieo_skip) {
            out[block] = std::complex<real_t>(real_t(0.0), real_t(0.0));
            continue;
        }

        int ibx = block % NBx;
        int iby = (block / NBx) % NBy;
        int ibz = (block / (NBx * NBy)) % NBz;
        int ibt = block / (NBx * NBy * NBz);

        svbool_t pg = set_predicate();
        svreal_t ytr, yti;
        set_vec(pg, ytr, 0.0);
        set_vec(pg, yti, 0.0);

        for (int bsite = 0; bsite < Bsize; ++bsite) {
            int kx = bsite % Bxv;
            int ix = kx + Bxv * ibx;
            int kyzt = bsite / Bxv;
            int ky = kyzt % Byv;
            int iy = ky + Byv * iby;
            int kzt = kyzt / Byv;
            int kz = kzt % Bz;
            int iz = kz + Bz * ibz;
            int kt = kzt / Bz;
            int it = kt + Bt * ibt;
            int site = ix + Nxv * (iy + Nyv * (iz + Nz * it));

            svbool_t pg = set_predicate();
            svreal_t xtr, xti;
            set_vec(pg, xtr, 0.0);
            set_vec(pg, xti, 0.0);

            for (int ex = 0; ex < Nex; ++ex) {
                for (int in2 = 0; in2 < Nin / 2; ++in2) {
                    int inr = 2 * in2;
                    int ini = 2 * in2 + 1;

                    svreal_t vtr, vti, wtr, wti;
                    load_vec(pg, vtr, &vp[VLEN * (inr + Nin * (site + Nstv * ex))]);
                    load_vec(pg, vti, &vp[VLEN * (ini + Nin * (site + Nstv * ex))]);
                    load_vec(pg, wtr, &wp[VLEN * (inr + Nin * (site + Nstv * ex))]);
                    load_vec(pg, wti, &wp[VLEN * (ini + Nin * (site + Nstv * ex))]);
                    add_dot_vec(pg, xtr, vtr, wtr);
                    add_dot_vec(pg, xtr, vti, wti);
                    add_dot_vec(pg, xti, vtr, wti);
                    sub_dot_vec(pg, xti, vti, wtr);
                }
            }

            add_vec(pg, ytr, xtr);
            add_vec(pg, yti, xti);
        }

        real_t atr, ati;
        reduce_vec(pg, atr, ytr);
        reduce_vec(pg, ati, yti);
        out[block] = std::complex<real_t>(atr, ati);
    }
}

template <typename INDEX, typename AFIELD>
void block_norm2(typename AFIELD::real_t *out, const AFIELD &v, const INDEX &block_index) {
    block_norm2_eo(out, v, -1, block_index);
}

template <typename INDEX, typename AFIELD>
void block_norm2_eo(typename AFIELD::real_t *out, const AFIELD &v, const int ieo,
                    const INDEX &block_index) {
    if (partial_xy_block(block_index)) {
        using Real = typename AFIELD::real_t;
        const Real *vp = const_cast<AFIELD &>(v).ptr(0);
        for_partial_blocks(block_index, [&](int block) {
            if (block_index.block_eo(block) == 1 - ieo)
                return;
            Real n = 0;
            for_block_components(block_index, v, block,
                                 [&](int ir, int ii) { n += vp[ir] * vp[ir] + vp[ii] * vp[ii]; });
            out[block] = n;
        });
        return;
    }

    typedef typename AFIELD::real_t real_t;

    real_t *vp = const_cast<AFIELD *>(&v)->ptr(0);

    int Nin = v.nin();
    int Nex = v.nex();
    int Nstv = v.nvol() / VLEN;

    int Nxv = block_index.fine_lattice_size(0) / VLENX;
    int Nyv = block_index.fine_lattice_size(1) / VLENY;
    int Nz = block_index.fine_lattice_size(2);

    int Nblock = block_index.coarse_nvol();
    int NBx = block_index.coarse_lattice_size(0);
    int NBy = block_index.coarse_lattice_size(1);
    int NBz = block_index.coarse_lattice_size(2);
    int NBt = block_index.coarse_lattice_size(3);

    int Bsize = block_index.block_nvol() / VLEN;
    int Bxv = block_index.block_size(0) / VLENX;
    int Byv = block_index.block_size(1) / VLENY;
    int Bz = block_index.block_size(2);
    int Bt = block_index.block_size(3);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);
    int ieo_skip = 1 - ieo;

    for (int block = is; block < ns; ++block) {
        if (block_index.block_eo(block) == ieo_skip) {
            // out[block] = real_t(0.0);
            continue;
        }

        int ibx = block % NBx;
        int iby = (block / NBx) % NBy;
        int ibz = (block / (NBx * NBy)) % NBz;
        int ibt = block / (NBx * NBy * NBz);

        svbool_t pg = set_predicate();
        svreal_t yt;
        set_vec(pg, yt, 0.0);

        for (int bsite = 0; bsite < Bsize; ++bsite) {
            int kx = bsite % Bxv;
            int ix = kx + Bxv * ibx;
            int kyzt = bsite / Bxv;
            int ky = kyzt % Byv;
            int iy = ky + Byv * iby;
            int kzt = kyzt / Byv;
            int kz = kzt % Bz;
            int iz = kz + Bz * ibz;
            int kt = kzt / Bz;
            int it = kt + Bt * ibt;
            int site = ix + Nxv * (iy + Nyv * (iz + Nz * it));

            svreal_t xt, vt;
            set_vec(pg, xt, 0.0);

            for (int ex = 0; ex < Nex; ++ex) {
                for (int in = 0; in < Nin; ++in) {
                    load_vec(pg, vt, &vp[VLEN * (in + Nin * (site + Nstv * ex))]);
                    add_dot_vec(pg, xt, vt, vt);
                }
            }
            add_vec(pg, yt, xt);
        }
        real_t a;
        reduce_vec(pg, a, yt);
        out[block] = a;
    }
}

template <typename INDEX, typename AFIELD>
void block_scal(AFIELD &v, const typename AFIELD::real_t *a, const INDEX &block_index) {
    block_scal_eo(v, a, -1, block_index);
}

template <typename INDEX, typename AFIELD>
void block_scal_eo(AFIELD &v, const typename AFIELD::real_t *a, const int ieo,
                   const INDEX &block_index) {
    if (partial_xy_block(block_index)) {
        update_partial_blocks(v, a, v, ieo, 1, block_index, false);
        return;
    }

    typedef typename AFIELD::real_t real_t;

    real_t *vp = v.ptr(0);

    int Nin = v.nin();
    int Nex = v.nex();
    int Nstv = v.nvol() / VLEN;

    int Nxv = block_index.fine_lattice_size(0) / VLENX;
    int Nyv = block_index.fine_lattice_size(1) / VLENY;
    int Nz = block_index.fine_lattice_size(2);

    int Nblock = block_index.coarse_nvol();
    int NBx = block_index.coarse_lattice_size(0);
    int NBy = block_index.coarse_lattice_size(1);
    int NBz = block_index.coarse_lattice_size(2);
    int NBt = block_index.coarse_lattice_size(3);

    int Bsize = block_index.block_nvol() / VLEN;
    int Bxv = block_index.block_size(0) / VLENX;
    int Byv = block_index.block_size(1) / VLENY;
    int Bz = block_index.block_size(2);
    int Bt = block_index.block_size(3);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);
    int ieo_skip = 1 - ieo;

    svbool_t pg = set_predicate();

    for (int block = is; block < ns; ++block) {
        if (block_index.block_eo(block) == ieo_skip)
            continue;
        int ibx = block % NBx;
        int iby = (block / NBx) % NBy;
        int ibz = (block / (NBx * NBy)) % NBz;
        int ibt = block / (NBx * NBy * NBz);

        real_t at = a[block];
        for (int bsite = 0; bsite < Bsize; ++bsite) {
            int kx = bsite % Bxv;
            int ix = kx + Bxv * ibx;
            int kyzt = bsite / Bxv;
            int ky = kyzt % Byv;
            int iy = ky + Byv * iby;
            int kzt = kyzt / Byv;
            int kz = kzt % Bz;
            int iz = kz + Bz * ibz;
            int kt = kzt / Bz;
            int it = kt + Bt * ibt;
            int site = ix + Nxv * (iy + Nyv * (iz + Nz * it));

            for (int ex = 0; ex < Nex; ++ex) {
                for (int in = 0; in < Nin; ++in) {
                    svreal_t vt;
                    load_vec(pg, vt, &vp[VLEN * (in + Nin * (site + Nstv * ex))]);
                    scal_vec(pg, vt, at);
                    save_vec(pg, &vp[VLEN * (in + Nin * (site + Nstv * ex))], vt);
                }
            }
        }
    }
}

template <typename INDEX, typename AFIELD>
void block_scal(AFIELD &v, const typename AFIELD::complex_t *a, const INDEX &block_index) {
    block_scal_eo(v, a, -1, block_index);
}

template <typename INDEX, typename AFIELD>
void block_scal_eo(AFIELD &v, const typename AFIELD::complex_t *a, const int ieo,
                   const INDEX &block_index) {
    if (partial_xy_block(block_index)) {
        update_partial_blocks(v, a, v, ieo, 1, block_index, false);
        return;
    }

    typedef typename AFIELD::real_t real_t;
    typedef typename AFIELD::complex_t complex_t;

    real_t *vp = v.ptr(0);

    int Nin = v.nin();
    int Nex = v.nex();
    int Nstv = v.nvol() / VLEN;

    int Nxv = block_index.fine_lattice_size(0) / VLENX;
    int Nyv = block_index.fine_lattice_size(1) / VLENY;
    int Nz = block_index.fine_lattice_size(2);

    int Nblock = block_index.coarse_nvol();
    int NBx = block_index.coarse_lattice_size(0);
    int NBy = block_index.coarse_lattice_size(1);
    int NBz = block_index.coarse_lattice_size(2);
    int NBt = block_index.coarse_lattice_size(3);

    int Bsize = block_index.block_nvol() / VLEN;
    int Bxv = block_index.block_size(0) / VLENX;
    int Byv = block_index.block_size(1) / VLENY;
    int Bz = block_index.block_size(2);
    int Bt = block_index.block_size(3);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);
    int ieo_skip = 1 - ieo;

    svbool_t pg = set_predicate();

    for (int block = is; block < ns; ++block) {
        if (block_index.block_eo(block) == ieo_skip)
            continue;
        int ibx = block % NBx;
        int iby = (block / NBx) % NBy;
        int ibz = (block / (NBx * NBy)) % NBz;
        int ibt = block / (NBx * NBy * NBz);

        for (int bsite = 0; bsite < Bsize; ++bsite) {
            int kx = bsite % Bxv;
            int ix = kx + Bxv * ibx;
            int kyzt = bsite / Bxv;
            int ky = kyzt % Byv;
            int iy = ky + Byv * iby;
            int kzt = kyzt / Byv;
            int kz = kzt % Bz;
            int iz = kz + Bz * ibz;
            int kt = kzt / Bz;
            int it = kt + Bt * ibt;
            int site = ix + Nxv * (iy + Nyv * (iz + Nz * it));

            complex_t at = a[block];
            real_t atr = real(at);
            real_t ati = imag(at);

            for (int ex = 0; ex < Nex; ++ex) {
                for (int in2 = 0; in2 < Nin / 2; ++in2) {
                    int inr = 2 * in2;
                    int ini = 2 * in2 + 1;
                    svreal_t vtr, vti, wtr, wti;
                    load_vec(pg, wtr, &vp[VLEN * (inr + Nin * (site + Nstv * ex))]);
                    load_vec(pg, wti, &vp[VLEN * (ini + Nin * (site + Nstv * ex))]);
                    set_vec(pg, vtr, atr, wtr);
                    axpy_vec(pg, vtr, -ati, wti);
                    set_vec(pg, vti, atr, wti);
                    axpy_vec(pg, vti, ati, wtr);
                    save_vec(pg, &vp[VLEN * (inr + Nin * (site + Nstv * ex))], vtr);
                    save_vec(pg, &vp[VLEN * (ini + Nin * (site + Nstv * ex))], vti);
                }
            }
        }
    }
}

template <typename INDEX, typename AFIELD>
void block_axpy(AFIELD &v, const typename AFIELD::real_t *a, const AFIELD &w,
                const typename AFIELD::real_t fac, const INDEX &block_index) {
    block_axpy_eo(v, a, w, -1, fac, block_index);
}

template <typename INDEX, typename AFIELD>
void block_axpy_eo(AFIELD &v, const typename AFIELD::real_t *a, const AFIELD &w, const int ieo,
                   const typename AFIELD::real_t fac, const INDEX &block_index) {
    if (partial_xy_block(block_index)) {
        update_partial_blocks(v, a, w, ieo, fac, block_index, true);
        return;
    }

    typedef typename AFIELD::real_t real_t;

    real_t *vp = v.ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);

    int Nin = v.nin();
    int Nex = v.nex();
    int Nstv = v.nvol() / VLEN;

    int Nxv = block_index.fine_lattice_size(0) / VLENX;
    int Nyv = block_index.fine_lattice_size(1) / VLENY;
    int Nz = block_index.fine_lattice_size(2);

    int Nblock = block_index.coarse_nvol();
    int NBx = block_index.coarse_lattice_size(0);
    int NBy = block_index.coarse_lattice_size(1);
    int NBz = block_index.coarse_lattice_size(2);
    int NBt = block_index.coarse_lattice_size(3);

    int Bsize = block_index.block_nvol() / VLEN;
    int Bxv = block_index.block_size(0) / VLENX;
    int Byv = block_index.block_size(1) / VLENY;
    int Bz = block_index.block_size(2);
    int Bt = block_index.block_size(3);

    svbool_t pg = set_predicate();

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);
    int ieo_skip = 1 - ieo;

    for (int block = is; block < ns; ++block) {
        if (block_index.block_eo(block) == ieo_skip)
            continue;
        int ibx = block % NBx;
        int iby = (block / NBx) % NBy;
        int ibz = (block / (NBx * NBy)) % NBz;
        int ibt = block / (NBx * NBy * NBz);

        for (int bsite = 0; bsite < Bsize; ++bsite) {
            int kx = bsite % Bxv;
            int ix = kx + Bxv * ibx;
            int kyzt = bsite / Bxv;
            int ky = kyzt % Byv;
            int iy = ky + Byv * iby;
            int kzt = kyzt / Byv;
            int kz = kzt % Bz;
            int iz = kz + Bz * ibz;
            int kt = kzt / Bz;
            int it = kt + Bt * ibt;
            int site = ix + Nxv * (iy + Nyv * (iz + Nz * it));

            real_t at = fac * a[block];

            for (int ex = 0; ex < Nex; ++ex) {
                for (int in = 0; in < Nin; ++in) {
                    svreal_t wt, vt;
                    load_vec(pg, wt, &wp[VLEN * (in + Nin * (site + Nstv * ex))]);
                    load_vec(pg, vt, &vp[VLEN * (in + Nin * (site + Nstv * ex))]);
                    axpy_vec(pg, vt, at, wt);
                    save_vec(pg, &vp[VLEN * (in + Nin * (site + Nstv * ex))], vt);
                }
            }
        }
    }
}

template <typename INDEX, typename AFIELD>
void block_axpy(AFIELD &v, const typename AFIELD::complex_t *a, const AFIELD &w,
                const typename AFIELD::real_t fac, const INDEX &block_index) {
    block_axpy_eo(v, a, w, -1, fac, block_index);
}

template <typename INDEX, typename AFIELD>
void block_axpy_eo(AFIELD &v, const typename AFIELD::complex_t *a, const AFIELD &w, const int ieo,
                   const typename AFIELD::real_t fac, const INDEX &block_index) {
    if (partial_xy_block(block_index)) {
        update_partial_blocks(v, a, w, ieo, fac, block_index, true);
        return;
    }

    typedef typename AFIELD::real_t real_t;
    typedef typename AFIELD::complex_t complex_t;

    real_t *vp = v.ptr(0);
    real_t *wp = const_cast<AFIELD *>(&w)->ptr(0);

    int Nin = v.nin();
    int Nex = v.nex();
    int Nstv = v.nvol() / VLEN;

    int Nxv = block_index.fine_lattice_size(0) / VLENX;
    int Nyv = block_index.fine_lattice_size(1) / VLENY;
    int Nz = block_index.fine_lattice_size(2);

    int Nblock = block_index.coarse_nvol();
    int NBx = block_index.coarse_lattice_size(0);
    int NBy = block_index.coarse_lattice_size(1);
    int NBz = block_index.coarse_lattice_size(2);
    int NBt = block_index.coarse_lattice_size(3);

    int Bsize = block_index.block_nvol() / VLEN;
    int Bxv = block_index.block_size(0) / VLENX;
    int Byv = block_index.block_size(1) / VLENY;
    int Bz = block_index.block_size(2);
    int Bt = block_index.block_size(3);

    svbool_t pg = set_predicate();

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);
    int ieo_skip = 1 - ieo;

    for (int block = is; block < ns; ++block) {
        if (block_index.block_eo(block) == ieo_skip)
            continue;
        int ibx = block % NBx;
        int iby = (block / NBx) % NBy;
        int ibz = (block / (NBx * NBy)) % NBz;
        int ibt = block / (NBx * NBy * NBz);

        for (int bsite = 0; bsite < Bsize; ++bsite) {
            int kx = bsite % Bxv;
            int ix = kx + Bxv * ibx;
            int kyzt = bsite / Bxv;
            int ky = kyzt % Byv;
            int iy = ky + Byv * iby;
            int kzt = kyzt / Byv;
            int kz = kzt % Bz;
            int iz = kz + Bz * ibz;
            int kt = kzt / Bz;
            int it = kt + Bt * ibt;
            int site = ix + Nxv * (iy + Nyv * (iz + Nz * it));

            complex_t at = a[block];
            real_t atr = fac * real(at);
            real_t ati = fac * imag(at);

            for (int ex = 0; ex < Nex; ++ex) {
                for (int in2 = 0; in2 < Nin / 2; ++in2) {
                    int inr = 2 * in2;
                    int ini = 2 * in2 + 1;
                    svreal_t wtr, wti, vtr, vti;
                    load_vec(pg, wtr, &wp[VLEN * (inr + Nin * (site + Nstv * ex))]);
                    load_vec(pg, wti, &wp[VLEN * (ini + Nin * (site + Nstv * ex))]);
                    load_vec(pg, vtr, &vp[VLEN * (inr + Nin * (site + Nstv * ex))]);
                    load_vec(pg, vti, &vp[VLEN * (ini + Nin * (site + Nstv * ex))]);
                    axpy_vec(pg, vtr, atr, wtr);
                    axpy_vec(pg, vtr, -ati, wti);
                    axpy_vec(pg, vti, atr, wti);
                    axpy_vec(pg, vti, ati, wtr);
                    save_vec(pg, &vp[VLEN * (inr + Nin * (site + Nstv * ex))], vtr);
                    save_vec(pg, &vp[VLEN * (ini + Nin * (site + Nstv * ex))], vti);
                }
            }
        }
    }
}


// 融合 SAP MINRES 单步块更新：单次扫描计算 (||p||^2, <p, r>)，随即在缓存热态下同时更新 x += alpha * r 与 r -= alpha * p。
template <typename INDEX, typename AFIELD>
void block_minres_update_eo(AFIELD &x, AFIELD &r, const AFIELD &p, const int ieo,
                            const bool first_iter, const INDEX &block_index) {
    typedef typename AFIELD::real_t real_t;
    typedef typename AFIELD::complex_t complex_t;

    if (partial_xy_block(block_index)) {
        const int Nblock = block_index.coarse_nvol();
        std::vector<real_t> p2_block(Nblock, real_t(0.0));
        std::vector<complex_t> alpha_block(Nblock, complex_t(0.0, 0.0));
        block_norm2_eo(p2_block.data(), p, ieo, block_index);
        block_dotc_eo(alpha_block.data(), p, r, ieo, block_index);
        int ith, nth, is, ns;
        set_threadtask(ith, nth, is, ns, Nblock);
        for (int i = is; i < ns; ++i) {
            if (p2_block[i] > real_t(0.0))
                alpha_block[i] /= p2_block[i];
            else
                alpha_block[i] = complex_t(0.0, 0.0);
        }
        block_axpy_eo(x, alpha_block.data(), r, ieo, real_t(1.0), block_index);
        block_axpy_eo(r, alpha_block.data(), p, ieo, real_t(-1.0), block_index);
        return;
    }

    real_t *xp = x.ptr(0);
    real_t *rp = r.ptr(0);
    const real_t *pp = const_cast<AFIELD *>(&p)->ptr(0);

    const int Nin = r.nin();
    const int Nex = r.nex();
    const int Nstv = r.nvol() / VLEN;

    const int Nxv = block_index.fine_lattice_size(0) / VLENX;
    const int Nyv = block_index.fine_lattice_size(1) / VLENY;
    const int Nz = block_index.fine_lattice_size(2);

    const int Nblock = block_index.coarse_nvol();
    const int NBx = block_index.coarse_lattice_size(0);
    const int NBy = block_index.coarse_lattice_size(1);
    const int NBz = block_index.coarse_lattice_size(2);

    const int Bsize = block_index.block_nvol() / VLEN;
    const int Bxv = block_index.block_size(0) / VLENX;
    const int Byv = block_index.block_size(1) / VLENY;
    const int Bz = block_index.block_size(2);
    const int Bt = block_index.block_size(3);

    svbool_t pg = set_predicate();

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nblock);
    const int ieo_skip = 1 - ieo;

    for (int block = is; block < ns; ++block) {
        if (block_index.block_eo(block) == ieo_skip)
            continue;

        const int ibx = block % NBx;
        const int iby = (block / NBx) % NBy;
        const int ibz = (block / (NBx * NBy)) % NBz;
        const int ibt = block / (NBx * NBy * NBz);
        const int ix0 = Bxv * ibx;
        const int iy0 = Byv * iby;
        const int iz0 = Bz * ibz;
        const int it0 = Bt * ibt;

        // 第 1 遍：同时累加 p2 = ||p||^2 与 dot = <p, r>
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
                        const int site = site_base + kx;
                        for (int ex = 0; ex < Nex; ++ex) {
                            const int off0 = VLEN * (Nin * (site + Nstv * ex));
                            for (int in2 = 0; in2 < Nin / 2; ++in2) {
                                const int off_r = off0 + VLEN * (2 * in2);
                                const int off_i = off_r + VLEN;
                                svreal_t ptr, pti, rtr, rti;
                                load_vec(pg, ptr, &pp[off_r]);
                                load_vec(pg, pti, &pp[off_i]);
                                load_vec(pg, rtr, &rp[off_r]);
                                load_vec(pg, rti, &rp[off_i]);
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
        }

        real_t p2 = 0.0, dr = 0.0, di = 0.0;
        reduce_vec(pg, p2, p2v);
        reduce_vec(pg, dr, dotr);
        reduce_vec(pg, di, doti);
        if (!(p2 > real_t(0.0)))
            continue;

        const real_t inv_p2 = real_t(1.0) / p2;
        const real_t atr = dr * inv_p2;
        const real_t ati = di * inv_p2;

        // 第 2 遍（p 与 r 仍在缓存中）：同时更新 x += alpha * r 与 r -= alpha * p
        for (int kt = 0; kt < Bt; ++kt) {
            const int it = kt + it0;
            for (int kz = 0; kz < Bz; ++kz) {
                const int iz = kz + iz0;
                for (int ky = 0; ky < Byv; ++ky) {
                    const int iy = ky + iy0;
                    const int site_base = ix0 + Nxv * (iy + Nyv * (iz + Nz * it));
                    for (int kx = 0; kx < Bxv; ++kx) {
                        const int site = site_base + kx;
                        for (int ex = 0; ex < Nex; ++ex) {
                            const int off0 = VLEN * (Nin * (site + Nstv * ex));
                            for (int in2 = 0; in2 < Nin / 2; ++in2) {
                                const int off_r = off0 + VLEN * (2 * in2);
                                const int off_i = off_r + VLEN;
                                svreal_t ptr, pti, rtr, rti, xtr, xti;
                                load_vec(pg, rtr, &rp[off_r]);
                                load_vec(pg, rti, &rp[off_i]);
                                load_vec(pg, ptr, &pp[off_r]);
                                load_vec(pg, pti, &pp[off_i]);
                                if (first_iter) {
                                    set_vec(pg, xtr, 0.0);
                                    set_vec(pg, xti, 0.0);
                                } else {
                                    load_vec(pg, xtr, &xp[off_r]);
                                    load_vec(pg, xti, &xp[off_i]);
                                }
                                axpy_vec(pg, xtr, atr, rtr);
                                axpy_vec(pg, xtr, -ati, rti);
                                axpy_vec(pg, xti, atr, rti);
                                axpy_vec(pg, xti, ati, rtr);
                                save_vec(pg, &xp[off_r], xtr);
                                save_vec(pg, &xp[off_i], xti);

                                axpy_vec(pg, rtr, -atr, ptr);
                                axpy_vec(pg, rtr, ati, pti);
                                axpy_vec(pg, rti, -atr, pti);
                                axpy_vec(pg, rti, -ati, ptr);
                                save_vec(pg, &rp[off_r], rtr);
                                save_vec(pg, &rp[off_i], rti);
                            }
                        }
                    }
                }
            }
        }
    }
}

#endif
