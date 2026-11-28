/*!
        @file    field_F_imp.cpp

        @brief   Field_F 的成员函数实现。

        @author  Hideo Matsufuru (matsufuru)


*/

#include "field/field_F.h"
#include "field/field_thread-inc.h"

#include "field/field_F_imp_SU3-inc.h"

namespace {
// 规范场乘费米场：三个场同体积，外自由度索引在各自范围内。
void check_gauge_fermion(const Field_F &out, int ex, const Field_G &gauge, int ex1,
                         const Field_F &in, int ex2) {
    assert(ex < out.nex());
    assert(ex1 < gauge.nex());
    assert(ex2 < in.nex());
    assert(gauge.nvol() == out.nvol());
    assert(in.nvol() == out.nvol());
}

// 逐点费米场运算：体积和外自由度必须一致。
void check_same_shape(const Field_F &x, const Field_F &y) {
    assert(x.nex() == y.nex());
    assert(x.nvol() == y.nvol());
}
} // namespace

void Field_F::check() {
    check_Nc();
}

void mult_Field_Gn(Field_F &y, const int ex, const Field_G &U, const int ex1, const Field_F &x,
                   const int ex2) {
    check_gauge_fermion(y, ex, U, ex1, x, ex2);
    int Nvol = y.nvol();

    const int Nd = x.nd();
    const int Nc = x.nc();
    const int Nc2 = x.nc2();
    const int Ncd2 = Nc2 * Nd;
    const int Ndf = Nc2 * Nc;

    double *v = y.ptr(0, 0, ex);
    const double *g = U.ptr(0, 0, ex1);
    const double *w = x.ptr(0, 0, ex2);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nvol);

    for (int site = is; site < ns; ++site) {
        int ig = Ndf * site;
        int iv = Ncd2 * site;
        for (int s = 0; s < Nd; ++s) {
            for (int ic = 0; ic < Nc; ++ic) {
                int ig2 = ic * Nc2 + ig;
                int iv2 = s * Nc2 + iv;
                v[2 * ic + iv2] = mult_Gn_r(&g[ig2], &w[iv2], Nc);
                v[2 * ic + 1 + iv2] = mult_Gn_i(&g[ig2], &w[iv2], Nc);
            }
        }
    }
}

void mult_Field_Gd(Field_F &y, const int ex, const Field_G &U, const int ex1, const Field_F &x,
                   const int ex2) {
    check_gauge_fermion(y, ex, U, ex1, x, ex2);
    int Nvol = y.nvol();

    const int Nd = x.nd();
    const int Nc = x.nc();
    const int Nc2 = x.nc2();
    const int Ncd2 = Nc2 * Nd;
    const int Ndf = Nc2 * Nc;

    double *v = y.ptr(0, 0, ex);
    const double *g = U.ptr(0, 0, ex1);
    const double *w = x.ptr(0, 0, ex2);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nvol);

    for (int site = is; site < ns; ++site) {
        int ig = Ndf * site;
        int iv = Ncd2 * site;
        for (int s = 0; s < Nd; ++s) {
            for (int ic = 0; ic < Nc; ++ic) {
                int ig2 = ic * 2 + ig;
                int iv2 = s * Nc2 + iv;
                v[2 * ic + iv2] = mult_Gd_r(&g[ig2], &w[iv2], Nc);
                v[2 * ic + 1 + iv2] = mult_Gd_i(&g[ig2], &w[iv2], Nc);
            }
        }
    }
}

void multadd_Field_Gn(Field_F &y, const int ex, const Field_G &U, const int ex1, const Field_F &x,
                      const int ex2, const double a) {
    check_gauge_fermion(y, ex, U, ex1, x, ex2);
    int Nvol = y.nvol();

    const int Nd = x.nd();
    const int Nc = x.nc();
    const int Nc2 = x.nc2();
    const int Ncd2 = Nc2 * Nd;
    const int Ndf = Nc2 * Nc;

    double *v = y.ptr(0, 0, ex);
    const double *g = U.ptr(0, 0, ex1);
    const double *w = x.ptr(0, 0, ex2);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nvol);

    for (int site = is; site < ns; ++site) {
        int ig = Ndf * site;
        int iv = Ncd2 * site;
        for (int s = 0; s < Nd; ++s) {
            for (int ic = 0; ic < Nc; ++ic) {
                int ig2 = ic * Nc2 + ig;
                int iv2 = s * Nc2 + iv;
                v[2 * ic + iv2] += a * mult_Gn_r(&g[ig2], &w[iv2], Nc);
                v[2 * ic + 1 + iv2] += a * mult_Gn_i(&g[ig2], &w[iv2], Nc);
            }
        }
    }
}

void multadd_Field_Gd(Field_F &y, const int ex, const Field_G &U, const int ex1, const Field_F &x,
                      const int ex2, const double a) {
    check_gauge_fermion(y, ex, U, ex1, x, ex2);
    int Nvol = y.nvol();

    const int Nd = x.nd();
    const int Nc = x.nc();
    const int Nc2 = x.nc2();
    const int Ncd2 = Nc2 * Nd;
    const int Ndf = Nc2 * Nc;

    double *v = y.ptr(0, 0, ex);
    const double *g = U.ptr(0, 0, ex1);
    const double *w = x.ptr(0, 0, ex2);

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nvol);

    for (int site = is; site < ns; ++site) {
        int ig = Ndf * site;
        int iv = Ncd2 * site;
        for (int s = 0; s < Nd; ++s) {
            for (int ic = 0; ic < Nc; ++ic) {
                int ig2 = ic * 2 + ig;
                int iv2 = s * Nc2 + iv;
                v[2 * ic + iv2] += a * mult_Gd_r(&g[ig2], &w[iv2], Nc);
                v[2 * ic + 1 + iv2] += a * mult_Gd_i(&g[ig2], &w[iv2], Nc);
            }
        }
    }
}

void mult_GM(Field_F &y, const GammaMatrix &gm, const Field_F &x) {
    check_same_shape(x, y);
    int Nvol = y.nvol();

    const int Nd = x.nd();
    const int Nc = x.nc();
    const int Nc2 = x.nc2();
    const int Ncd2 = Nc2 * Nd;

    int id[Nd];
    int idc_r[Nd];
    int idc_i[Nd];
    double gv_r[Nd];
    double gv_i[Nd];

    for (int s = 0; s < Nd; ++s) {
        id[s] = gm.index(s);
        gv_r[s] = gm.value_r(s);
        gv_i[s] = gm.value_i(s);
        idc_r[s] = gm.index_c(s);
        idc_i[s] = 1 - idc_r[s];
    }

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nvol);

    const int Nex = y.nex();

    for (int ex = 0; ex < Nex; ++ex) {
        double *v = y.ptr(0, 0, ex);
        const double *w = x.ptr(0, 0, ex);

        for (int site = is; site < ns; ++site) {
            int iv = Ncd2 * site;

            for (int s = 0; s < Nd; ++s) {
                int iv2 = s * Nc2 + iv;
                int iw2 = id[s] * Nc2 + iv;

                for (int ic = 0; ic < Nc; ++ic) {
                    v[2 * ic + iv2] = gv_r[s] * w[2 * ic + idc_r[s] + iw2];
                    v[2 * ic + 1 + iv2] = gv_i[s] * w[2 * ic + idc_i[s] + iw2];
                }
            }
        }
    }
}

void mult_iGM(Field_F &y, const GammaMatrix &gm, const Field_F &x) {
    check_same_shape(x, y);
    int Nvol = y.nvol();

    assert(x.nd() == ND);
    const int Nc = x.nc();
    const int Nc2 = x.nc2();
    const int Ncd2 = Nc2 * ND;

    int id[ND];
    int idc_r[ND];
    int idc_i[ND];
    double gv_r[ND];
    double gv_i[ND];

    for (int s = 0; s < ND; ++s) {
        id[s] = gm.index(s);
        gv_r[s] = -gm.value_i(s);
        gv_i[s] = gm.value_r(s);
        idc_r[s] = 1 - gm.index_c(s);
        idc_i[s] = 1 - idc_r[s];
    }

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nvol);

    const int Nex = y.nex();

    for (int ex = 0; ex < Nex; ++ex) {
        double *v = y.ptr(0, 0, ex);
        const double *w = x.ptr(0, 0, ex);

        for (int site = is; site < ns; ++site) {
            int iv = Ncd2 * site;

            for (int s = 0; s < ND; ++s) {
                int iv2 = s * Nc2 + iv;
                int iw2 = id[s] * Nc2 + iv;
                for (int ic = 0; ic < Nc; ++ic) {
                    v[2 * ic + iv2] = gv_r[s] * w[2 * ic + idc_r[s] + iw2];
                    v[2 * ic + 1 + iv2] = gv_i[s] * w[2 * ic + idc_i[s] + iw2];
                }
            }
        }
    }
}

void mult_GMproj(Field_F &y, const int pm, const GammaMatrix &gm, const Field_F &w) {
    check_same_shape(w, y);

    mult_GM(y, gm, w);

    if (pm == 1) {
        axpy(y, 1.0, w); // y += w;
        scal(y, 0.5);    // y *= 0.5;
    } else if (pm == -1) {
        axpy(y, -1.0, w); // y -= w，即 y = (gamma - 1) * w
        scal(y, -0.5);    // y *= -0.5，即 y = (1 - gamma)/2 * w
    } else {
        vout.crucial("Error at %s: wrong pm.\n", __func__);
        exit(EXIT_FAILURE);
    }
}

void mult_GMproj2(Field_F &y, const int pm, const GammaMatrix &gm, const Field_F &w) {
    check_same_shape(w, y);

    mult_GM(y, gm, w);

    if (pm == 1) {
        axpy(y, 1.0, w); // y += w;
    } else if (pm == -1) {
        axpy(y, -1.0, w); // y -= w;
        scal(y, -1.0);    // y *= -1.0;
    } else {
        vout.crucial("Error at %s: wrong pm.\n", __func__);
        exit(EXIT_FAILURE);
    }
}

void mult_GMproj2(Field_F &y, const double nu_s, const int pm, const double r_s,
                  const GammaMatrix &gm, const Field_F &w) {
    check_same_shape(w, y);

    mult_GM(y, gm, w);
    scal(y, nu_s); // y *= nu_s;

    if (pm == 1) {
        axpy(y, r_s, w); // y += r_s * w;
    } else if (pm == -1) {
        axpy(y, -r_s, w); // y -= r_s * w，即 y = (nu_s * gamma - r_s) * w
        scal(y, -1.0);    // y *= -1.0，即 y = (r_s - nu_s * gamma) * w
    } else {
        vout.crucial("Error at %s: wrong pm = %d\n", __func__, pm);
        exit(EXIT_FAILURE);
    }
}
