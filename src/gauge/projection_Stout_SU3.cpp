/*!
    @file    projection_Stout_SU3.cpp
    @brief   Stout（指数型）投影的 SU(3) 实现。
    @author  Hideo Matsufuru (matufuru)
*/

#include "gauge/projection_Stout_SU3.h"
#include "field/field_thread-inc.h"
#include "runtime/timer.h"

// 以下实现仅对 Nc = 3 的情形有效。
#define NC 3

#ifdef USE_FACTORY_AUTOREGISTER
namespace {
bool init = Projection_Stout_SU3::register_factory();
}
#endif

namespace {
// 投影的输入场必须与输出场同体积、同外自由度。
void check_gauge_shape(const Field_G &field, int nvol, int nex) {
    assert(field.nvol() == nvol);
    assert(field.nex() == nex);
}
} // namespace

const std::string Projection_Stout_SU3::class_name = "Projection_Stout_SU3";

void Projection_Stout_SU3::init(const Parameters &params) {
    ThreadManager::assert_single_thread(class_name);

    std::string vlevel;
    if (!params.fetch_string("verbose_level", vlevel)) {
        m_vl = vout.set_verbose_level(vlevel);
    } else {
        m_vl = CommonParameters::Vlevel();
    }

    vout.general(m_vl, "%s: construction\n", class_name.c_str());
    vout.increase_indent();

    // 严格检查
    if (CommonParameters::Nc() != NC) {
        vout.crucial(m_vl, "Error at %s: Nc = 3 is needed, but Nc = %d\n", class_name.c_str(),
                     CommonParameters::Nc());
        exit(EXIT_FAILURE);
    }

    set_parameters(params);

    vout.decrease_indent();
    vout.general(m_vl, "%s: construction finished.\n", class_name.c_str());
}

void Projection_Stout_SU3::init() {
    ThreadManager::assert_single_thread(class_name);

    m_vl = CommonParameters::Vlevel();

    vout.general(m_vl, "%s: construction (obsolete)\n", class_name.c_str());
    vout.increase_indent();

    // 严格检查
    if (CommonParameters::Nc() != NC) {
        vout.crucial(m_vl, "Error at %s: Nc = 3 is needed, but Nc = %d\n", class_name.c_str(),
                     CommonParameters::Nc());
        exit(EXIT_FAILURE);
    }

    vout.decrease_indent();
    vout.general(m_vl, "%s: construction finished.\n", class_name.c_str());
}

void Projection_Stout_SU3::set_parameters(const Parameters &params) {
    std::string vlevel;
    if (!params.fetch_string("verbose_level", vlevel)) {
        m_vl = vout.set_verbose_level(vlevel);
    }
}

void Projection_Stout_SU3::get_parameters(Parameters &params) const {
    params.set_string("verbose_level", vout.get_verbose_level(m_vl));
}

void Projection_Stout_SU3::project(Field_G &U, const double alpha, const Field_G &Cst,
                                   const Field_G &Uorg) {
#pragma omp barrier

    vout.detailed(m_vl, "%s::project() start\n", class_name.c_str());

    // Timer timer;
    // timer.start();

    // 在 Stout 投影中，参数 alpha 是占位参数。

    const int Nex = Uorg.nex();
    const int Nvol = Uorg.nvol();
    const int NinG = Uorg.nin();

    check_gauge_shape(Cst, Nvol, Nex);
    check_gauge_shape(U, Nvol, Nex);

    Mat_SU_N iQ0(NC);
    iQ0.unit();

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nvol);

    for (int mu = 0; mu < Nex; ++mu) {
        for (int site = is; site < ns; ++site) {
            Mat_SU_N ut(NC);
            Uorg.mat(ut, site, mu);

            Mat_SU_N ct(NC);
            Cst.mat(ct, site, mu);

            Mat_SU_N iQ1(NC);
            iQ1.mult_nd(ct, ut);
            iQ1.at();

            Mat_SU_N iQ2(NC);
            iQ2.mult_nn(iQ1, iQ1);

            Mat_SU_N iQ3(NC);
            iQ3.mult_nn(iQ1, iQ2);

            Mat_SU_N e_iQ(NC);

            double norm = iQ1.norm2();
            if (norm > 1.0e-10) {
                double u, w;
                set_uw(u, w, iQ2, iQ3);

                std::complex<double> f0, f1, f2;
                set_fj(f0, f1, f2, u, w);

                for (int cc = 0; cc < NC * NC; ++cc) {
                    std::complex<double> qt = f0 * std::complex<double>(iQ0.r(cc), iQ0.i(cc)) +
                                  f1 * std::complex<double>(iQ1.i(cc), -iQ1.r(cc)) -
                                  f2 * std::complex<double>(iQ2.r(cc), iQ2.i(cc));
                    e_iQ.set_r(cc, real(qt));
                    e_iQ.set_i(cc, imag(qt));
                }
            } else {
                // vout.general(m_vl,"|iQ1|^2 too small: %lf. Set e_iQ=1.\n",norm);
                e_iQ.unit();
            }

            Mat_SU_N ut2(NC);
            ut2.mult_nn(e_iQ, ut);
            U.set_mat(site, mu, ut2);
        }
    }

    // timer.stop();
    // double elapsed_time = timer.elapsed_sec();
    // vout.detailed(m_vl, "  Elapsed time = %14.6f sec\n", elapsed_time);

#pragma omp barrier
}

void Projection_Stout_SU3::exp_iQ(Field_G &e_iQ, const Field_G &iQ) {
#pragma omp barrier

    const int Nvol = iQ.nvol();
    const int Nex = iQ.nex();

    Mat_SU_N iQ0(NC);

    iQ0.unit();

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nvol);

    for (int mu = 0; mu < Nex; ++mu) {
        for (int site = is; site < ns; ++site) {
            Mat_SU_N iQ1 = iQ.mat(site, mu);
            Mat_SU_N iQ2 = iQ1 * iQ1;
            Mat_SU_N iQ3 = iQ1 * iQ2;

            double norm = iQ1.norm2();
            if (norm > 1.0e-10) {
                double u, w;
                set_uw(u, w, iQ2, iQ3);

                std::complex<double> f0, f1, f2;
                set_fj(f0, f1, f2, u, w);

                for (int cc = 0; cc < NC * NC; ++cc) {
                    std::complex<double> qt = f0 * std::complex<double>(iQ0.r(cc), iQ0.i(cc)) +
                                  f1 * std::complex<double>(iQ1.i(cc), -iQ1.r(cc)) -
                                  f2 * std::complex<double>(iQ2.r(cc), iQ2.i(cc));
                    e_iQ.set_ri(cc, site, mu, real(qt), imag(qt));
                }
            } else {
                // vout.general(m_vl,"exp_iQ: |iQ1|^2 too small: %lf. Set e_iQ=1.\n",norm);
                e_iQ.set_mat(site, mu, iQ0);
            }
        }
    }

#pragma omp barrier
}

/*!
    <ul>
    <li>参见 H.Matsufuru 的实现笔记 "note_cloverHMC.pdf"（21 Mar 2012）。
    <li>计算式 (93) 中的 \f$\Sigma_\mu'(x)\exp(iQ_\mu(x))+C_\mu^\dagger i\Lambda_\mu(x)\f$ 和
    \f$i\Lambda_\mu(x)U_\mu(x)\f$。<li>参数 Sigmap 为式 (93) 中的 \f$=\Sigma_\mu'(x)\f$，对应第 (k) 次涂抹。
    <li>参数 Cst 为式 (43) 中的 \f$=C_\mu(x)\f$，对应第 (k-1) 次涂抹。
    <li>参数 Uorg 为 \f$=U_\mu(x)\f$，对应第 (k-1) 次涂抹。
    <li>参数 Xi 为结果 \f$\Sigma_\mu'(x)\exp(iQ_\mu(x))+C_\mu^\dagger i\Lambda_\mu(x)\f$。
    <li>参数 iTheta 为结果 \f$i\Lambda_\mu(x)U_\mu(x)\f$。
    <li>[Y.Taniguchi 2012.04.16] 的注释。
    </ul>
*/
void Projection_Stout_SU3::force_recursive(Field_G &Xi, Field_G &iTheta, const double alpha,
                                           const Field_G &Sigmap, const Field_G &Cst,
                                           const Field_G &Uorg) {
#pragma omp barrier
    // 在 Stout 投影中，参数 alpha 是占位参数。

    // Timer timer;
    // timer.start();

    const int Nvol = CommonParameters::Nvol();
    const int Nex = Xi.nex();

    check_gauge_shape(Xi, Nvol, Nex);
    check_gauge_shape(iTheta, Nvol, Nex);
    check_gauge_shape(Sigmap, Nvol, Nex);
    check_gauge_shape(Cst, Nvol, Nex);
    check_gauge_shape(Uorg, Nvol, Nex);

    Mat_SU_N iQ0(NC);
    iQ0.unit();

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nvol);

    for (int mu = 0; mu < Nex; ++mu) {
        for (int site = is; site < ns; ++site) {
            //! C_tmp \f$=C_\mu(x)\f$
            Mat_SU_N C_tmp(NC);
            Cst.mat(C_tmp, site, mu);

            //! U_tmp \f$=U_\mu(x)\f$
            Mat_SU_N U_tmp(NC);
            Uorg.mat(U_tmp, site, mu);

            // Sigmap_tmp \f$=\Sigma_\mu'(x)\f$
            Mat_SU_N Sigmap_tmp(NC);
            Sigmap.mat(Sigmap_tmp, site, mu);

            //! iQ1 \f$=iQ_\mu\f$
            Mat_SU_N iQ1(NC);
            iQ1.mult_nd(C_tmp, U_tmp);
            iQ1.at();

            Mat_SU_N iQ2(NC);
            iQ2.mult_nn(iQ1, iQ1);

            Mat_SU_N iQ3(NC);
            iQ3.mult_nn(iQ1, iQ2);

            // 为避免 1Q1=0
            Mat_SU_N e_iQ(NC), iGamma(NC);

            double norm = iQ1.norm2();
            if (norm > 1.0e-10) {
                double u, w;
                set_uw(u, w, iQ2, iQ3);

                std::complex<double> f0, f1, f2;
                set_fj(f0, f1, f2, u, w);

                for (int cc = 0; cc < NC * NC; ++cc) {
                    std::complex<double> qt = f0 * std::complex<double>(iQ0.r(cc), iQ0.i(cc)) +
                                  f1 * std::complex<double>(iQ1.i(cc), -iQ1.r(cc)) -
                                  f2 * std::complex<double>(iQ2.r(cc), iQ2.i(cc));
                    e_iQ.set(cc, real(qt), imag(qt));
                }

                double xi0 = func_xi0(w);
                double xi1 = func_xi1(w);
                double u2 = u * u;
                double w2 = w * w;
                double cos_w = cos(w);

                std::complex<double> emiu = std::complex<double>(cos(u), -sin(u));
                std::complex<double> e2iu = std::complex<double>(cos(2.0 * u), sin(2.0 * u));

                std::complex<double> r01 = std::complex<double>(2.0 * u, 2.0 * (u2 - w2)) * e2iu +
                               emiu * std::complex<double>(16.0 * u * cos_w + 2.0 * u * (3.0 * u2 + w2) * xi0,
                                            -8.0 * u2 * cos_w + 2.0 * (9.0 * u2 + w2) * xi0);

                std::complex<double> r11 =
                    std::complex<double>(2.0, 4.0 * u) * e2iu + emiu * std::complex<double>(-2.0 * cos_w + (3.0 * u2 - w2) * xi0,
                                                              2.0 * u * cos_w + 6.0 * u * xi0);

                std::complex<double> r21 =
                    std::complex<double>(0.0, 2.0) * e2iu + emiu * std::complex<double>(-3.0 * u * xi0, cos_w - 3.0 * xi0);

                std::complex<double> r02 =
                    std::complex<double>(-2.0, 0.0) * e2iu +
                    emiu * std::complex<double>(-8.0 * u2 * xi0, 2.0 * u * (cos_w + xi0 + 3.0 * u2 * xi1));

                std::complex<double> r12 = emiu * std::complex<double>(2.0 * u * xi0, -cos_w - xi0 + 3.0 * u2 * xi1);

                std::complex<double> r22 = emiu * std::complex<double>(xi0, -3.0 * u * xi1);

                double fden = 1.0 / (2 * (9.0 * u2 - w2) * (9.0 * u2 - w2));

                std::complex<double> b10 = std::complex<double>(2.0 * u, 0.0) * r01 + std::complex<double>(3.0 * u2 - w2, 0.0) * r02 -
                               std::complex<double>(30.0 * u2 + 2.0 * w2, 0.0) * f0;
                std::complex<double> b11 = std::complex<double>(2.0 * u, 0.0) * r11 + std::complex<double>(3.0 * u2 - w2, 0.0) * r12 -
                               std::complex<double>(30.0 * u2 + 2.0 * w2, 0.0) * f1;
                std::complex<double> b12 = std::complex<double>(2.0 * u, 0.0) * r21 + std::complex<double>(3.0 * u2 - w2, 0.0) * r22 -
                               std::complex<double>(30.0 * u2 + 2.0 * w2, 0.0) * f2;

                std::complex<double> b20 = r01 - std::complex<double>(3.0 * u, 0.0) * r02 - std::complex<double>(24.0 * u, 0.0) * f0;
                std::complex<double> b21 = r11 - std::complex<double>(3.0 * u, 0.0) * r12 - std::complex<double>(24.0 * u, 0.0) * f1;
                std::complex<double> b22 = r21 - std::complex<double>(3.0 * u, 0.0) * r22 - std::complex<double>(24.0 * u, 0.0) * f2;

                b10 *= std::complex<double>(fden, 0.0);
                b11 *= std::complex<double>(fden, 0.0);
                b12 *= std::complex<double>(fden, 0.0);
                b20 *= std::complex<double>(fden, 0.0);
                b21 *= std::complex<double>(fden, 0.0);
                b22 *= std::complex<double>(fden, 0.0);

                Mat_SU_N B1(NC), B2(NC);
                for (int cc = 0; cc < NC * NC; ++cc) {
                    std::complex<double> qt1 = b10 * std::complex<double>(iQ0.r(cc), iQ0.i(cc)) +
                                   b11 * std::complex<double>(iQ1.i(cc), -iQ1.r(cc)) -
                                   b12 * std::complex<double>(iQ2.r(cc), iQ2.i(cc));
                    B1.set(cc, real(qt1), imag(qt1));

                    std::complex<double> qt2 = b20 * std::complex<double>(iQ0.r(cc), iQ0.i(cc)) +
                                   b21 * std::complex<double>(iQ1.i(cc), -iQ1.r(cc)) -
                                   b22 * std::complex<double>(iQ2.r(cc), iQ2.i(cc));
                    B2.set(cc, real(qt2), imag(qt2));
                }

                Mat_SU_N USigmap(NC);
                USigmap.mult_nn(U_tmp, Sigmap_tmp);

                Mat_SU_N tmp1(NC);
                tmp1.mult_nn(USigmap, B1);

                Mat_SU_N tmp2(NC);
                tmp2.mult_nn(USigmap, B2);

                std::complex<double> tr1 =
                    std::complex<double>(tmp1.r(0) + tmp1.r(4) + tmp1.r(8), tmp1.i(0) + tmp1.i(4) + tmp1.i(8));
                std::complex<double> tr2 =
                    std::complex<double>(tmp2.r(0) + tmp2.r(4) + tmp2.r(8), tmp2.i(0) + tmp2.i(4) + tmp2.i(8));

                Mat_SU_N iQUS(NC);
                iQUS.mult_nn(iQ1, USigmap);

                Mat_SU_N iUSQ(NC);
                iUSQ.mult_nn(USigmap, iQ1);

                for (int cc = 0; cc < NC * NC; ++cc) {
                    std::complex<double> qt =
                        tr1 * std::complex<double>(iQ1.i(cc), -iQ1.r(cc)) - tr2 * std::complex<double>(iQ2.r(cc), iQ2.i(cc)) +
                        f1 * std::complex<double>(USigmap.r(cc), USigmap.i(cc)) +
                        f2 * std::complex<double>(iQUS.i(cc), -iQUS.r(cc)) + f2 * std::complex<double>(iUSQ.i(cc), -iUSQ.r(cc));
                    iGamma.set(cc, -imag(qt), real(qt));
                }
            } else {
                // vout.general(m_vl,"force_recursive: |iQ1|^2 too small: %lf. Set e_iQ=1.\n",norm);
                iGamma.zero();
                e_iQ.unit();
            }

            //! iGamma \f$=i\Lambda\f$
            iGamma.at();

            Mat_SU_N iTheta_tmp(NC);
            iTheta_tmp.mult_nn(iGamma, U_tmp);

            //! iTheta \f$=i\Lambda U_\mu(x)\f$
            iTheta.set_mat(site, mu, iTheta_tmp);

            Mat_SU_N Xi_tmp(NC);
            Xi_tmp.mult_nn(Sigmap_tmp, e_iQ);
            Xi_tmp.multadd_dn(C_tmp, iGamma);

            //! Xi \f$=\Sigma_\mu'(x)\exp(iQ_\mu(x))+C_\mu^\dagger i\Lambda_\mu(x)\f$.
            Xi.set_mat(site, mu, Xi_tmp);
        }
    }

#pragma omp barrier

    // timer.stop();
    // double elapsed_time = timer.elapsed_sec();
    // vout.detailed(m_vl, "  Elapsed time = %14.6f sec\n", elapsed_time);
}

void Projection_Stout_SU3::set_fj(std::complex<double> &f0, std::complex<double> &f1, std::complex<double> &f2, const double &u,
                                  const double &w) {
    const double xi0 = func_xi0(w);
    const double u2 = u * u;
    const double w2 = w * w;
    const double cos_w = cos(w);

    const double cos_u = cos(u);
    const double sin_u = sin(u);

    const std::complex<double> emiu = std::complex<double>(cos_u, -sin_u);
    const std::complex<double> e2iu = std::complex<double>(cos_u * cos_u - sin_u * sin_u, 2.0 * sin_u * cos_u);

    const std::complex<double> h0 = e2iu * std::complex<double>(u2 - w2, 0.0) +
                        emiu * std::complex<double>(8.0 * u2 * cos_w, 2.0 * u * (3.0 * u2 + w2) * xi0);
    const std::complex<double> h1 =
        e2iu * std::complex<double>(2 * u, 0.0) - emiu * std::complex<double>(2.0 * u * cos_w, -(3.0 * u2 - w2) * xi0);
    const std::complex<double> h2 = e2iu - emiu * std::complex<double>(cos_w, 3.0 * u * xi0);

    const double fden = 1.0 / (9.0 * u2 - w2);

    f0 = h0 * fden;
    f1 = h1 * fden;
    f2 = h2 * fden;
}

void Projection_Stout_SU3::set_uw(double &u, double &w, const Mat_SU_N &iQ2, const Mat_SU_N &iQ3) {
    const double c0 = -(iQ3.i(0, 0) + iQ3.i(1, 1) + iQ3.i(2, 2)) / 3.0;
    const double c1 = -0.5 * (iQ2.r(0, 0) + iQ2.r(1, 1) + iQ2.r(2, 2));
    const double c13r = sqrt(c1 / 3.0);
    const double c0max = 2.0 * c13r * c13r * c13r;

    const double theta = acos(c0 / c0max);

    //- 输出
    u = c13r * cos(theta / 3.0);
    w = sqrt(c1) * sin(theta / 3.0);
}

double Projection_Stout_SU3::func_xi0(const double w) {
    if (w == 0.0) {
        return 1.0;
    } else {
        return sin(w) / w;
    }
}

double Projection_Stout_SU3::func_xi1(const double w) {
    if (w < 0.25) {
        const double w2 = w * w;
        const static double c0 = -1.0 / 3.0;
        const static double c1 = 1.0 / 30.0;
        const static double c2 = -1.0 / 840.0;
        const static double c3 = 1.0 / 45360.0;
        const static double c4 = -1.0 / 3991680.0;

        return c0 + w2 * (c1 + w2 * (c2 + w2 * (c3 + w2 * c4)));
    } else {
        return (w * cos(w) - sin(w)) / (w * w * w);
    }
}

void Projection_Stout_SU3::exp_iQ_bf(Field_G &e_iQ, const Field_G &iQ) {
#pragma omp barrier
    // 指数运算的暴力版本：用于检查

    // const static int Nprec = 32;
    const int Nprec = 32;

    const int Nvol = iQ.nvol();
    const int Nex = iQ.nex();

    int ith, nth, is, ns;
    set_threadtask(ith, nth, is, ns, Nvol);

    for (int ex = 0; ex < Nex; ++ex) {
        for (int site = is; site < ns; ++site) {
            Mat_SU_N u0(NC);
            u0.unit();

            Mat_SU_N u1(NC);
            u1.unit();

            Mat_SU_N h1 = iQ.mat(site, ex);

            for (int iprec = 0; iprec < Nprec; ++iprec) {
                double exf = 1.0 / (Nprec - iprec);
                Mat_SU_N u2 = h1 * u1;

                u2 *= exf;
                u1 = u2;
                u1 += u0;
            }

            u1.reunit();
            e_iQ.set_mat(site, ex, u1);
        }
    }

#pragma omp barrier
}
