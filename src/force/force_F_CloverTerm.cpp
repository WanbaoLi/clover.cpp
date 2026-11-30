/*!
    @file    force_F_CloverTerm.cpp
    @brief   Clover 项对 Clover 费米子作用量贡献的力实现。
    @author  Hideo Matsufuru (matufuru)
*/

#include "force/force_F_CloverTerm.h"
#include "runtime/threadManager.h"

const std::string Force_F_CloverTerm::class_name = "Force_F_CloverTerm";

void Force_F_CloverTerm::init(const Parameters &params) {
    ThreadManager::assert_single_thread(class_name);

    std::string vlevel;
    if (!params.fetch_string("verbose_level", vlevel)) {
        m_vl = vout.set_verbose_level(vlevel);
    } else {
        m_vl = CommonParameters::Vlevel();
    }

    vout.general(m_vl, "%s: construction\n", class_name.c_str());
    vout.increase_indent();

    std::string repr;
    if (!params.fetch_string("gamma_matrix_type", repr)) {
        m_repr = repr;
    } else {
        m_repr = "Dirac"; // 默认 gamma 矩阵类型
        vout.general(m_vl, "gamma_matrix_type is not given: defalt = %s\n", m_repr.c_str());
    }

    if ((m_repr != "Dirac") && (m_repr != "Chiral")) {
        vout.crucial("Error at %s: unsupported gamma-matrix type: %s\n", class_name.c_str(),
                     m_repr.c_str());
        exit(EXIT_FAILURE);
    }

    m_Ndim = CommonParameters::Ndim();
    const int Nvol = CommonParameters::Nvol();

    m_boundary.resize(m_Ndim);

    // m_fopr_csw = new Fopr_CloverTerm(m_repr);
    m_fopr_csw = new Fopr_CloverTerm(params);

    set_parameters_impl(params);

    m_shift = new ShiftField_lex();
    m_staple = new Staple_lex();

    m_eta = new Field_F(Nvol, 1);
    m_zeta = new Field_F(Nvol, 1);

    m_force1 = new Field_G(Nvol, 1);
    m_force2 = new Field_G(Nvol, m_Ndim);

    m_Cud = new Field_G(Nvol, m_Ndim * m_Ndim);
    m_Ut1 = new Field_G(Nvol, 1);
    m_Ut2 = new Field_G(Nvol, 1);
    m_Unu = new Field_G(Nvol, 1);

    m_eta2 = new Field_F(Nvol, 1);
    m_eta3 = new Field_F(Nvol, 1);
    m_zeta_mu = new Field_F(Nvol, 1);
    m_U_zeta_mu = new Field_F(Nvol, 1);

    m_vt1 = new Field_F(Nvol, 1);
    m_vt2 = new Field_F(Nvol, 1);
    m_vt3 = new Field_F(Nvol, 1);
    m_vt4 = new Field_F(Nvol, 1);

    vout.decrease_indent();
    vout.general(m_vl, "%s: construction finished.\n", class_name.c_str());
}

void Force_F_CloverTerm::init(const std::string repr) {
    ThreadManager::assert_single_thread(class_name);

    m_vl = CommonParameters::Vlevel();

    vout.general(m_vl, "%s: construction (obsolete)\n", class_name.c_str());
    vout.increase_indent();

    m_repr = repr;

    m_Ndim = CommonParameters::Ndim();
    const int Nvol = CommonParameters::Nvol();

    m_boundary.resize(m_Ndim);

    m_fopr_csw = new Fopr_CloverTerm(m_repr);

    m_shift = new ShiftField_lex();
    m_staple = new Staple_lex();

    m_eta = new Field_F(Nvol, 1);
    m_zeta = new Field_F(Nvol, 1);

    m_force1 = new Field_G(Nvol, 1);
    m_force2 = new Field_G(Nvol, m_Ndim);

    m_Cud = new Field_G(Nvol, m_Ndim * m_Ndim);
    m_Ut1 = new Field_G(Nvol, 1);
    m_Ut2 = new Field_G(Nvol, 1);
    m_Unu = new Field_G(Nvol, 1);

    m_eta2 = new Field_F(Nvol, 1);
    m_eta3 = new Field_F(Nvol, 1);
    m_zeta_mu = new Field_F(Nvol, 1);
    m_U_zeta_mu = new Field_F(Nvol, 1);

    m_vt1 = new Field_F(Nvol, 1);
    m_vt2 = new Field_F(Nvol, 1);
    m_vt3 = new Field_F(Nvol, 1);
    m_vt4 = new Field_F(Nvol, 1);

    vout.decrease_indent();
    vout.general(m_vl, "%s: construction finished.\n", class_name.c_str());
}

void Force_F_CloverTerm::tidyup() {
    ThreadManager::assert_single_thread(class_name);

    delete m_fopr_csw;
    delete m_shift;
    delete m_staple;

    delete m_eta;
    delete m_zeta;

    delete m_Cud;
    delete m_Ut1;
    delete m_Ut2;
    delete m_Unu;

    delete m_force1;
    delete m_force2;

    delete m_eta2;
    delete m_eta3;
    delete m_zeta_mu;
    delete m_U_zeta_mu;

    delete m_vt1;
    delete m_vt2;
    delete m_vt3;
    delete m_vt4;
}

void Force_F_CloverTerm::set_parameters(const Parameters &params) {
    set_parameters_impl(params);
    m_fopr_csw->set_parameters(params);
}

void Force_F_CloverTerm::set_parameters_impl(const Parameters &params) {
#pragma omp barrier

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        std::string vlevel;
        if (!params.fetch_string("verbose_level", vlevel)) {
            m_vl = vout.set_verbose_level(vlevel);
        }
    }
#pragma omp barrier

    //- 读取并检查输入参数
    double kappa, cSW;
    std::vector<int> bc;

    int err = 0;
    err += params.fetch_double("hopping_parameter", kappa);
    err += params.fetch_double("clover_coefficient", cSW);
    err += params.fetch_int_vector("boundary_condition", bc);

    if (err) {
        vout.crucial(m_vl, "Error at %s: input parameter not found.\n", class_name.c_str());
        exit(EXIT_FAILURE);
    }

    set_parameters_impl(kappa, cSW, bc);
}

void Force_F_CloverTerm::set_parameters(const double kappa, const double cSW,
                                        const std::vector<int> bc) {
    set_parameters_impl(kappa, cSW, bc);
    m_fopr_csw->set_parameters(m_kappa, m_cSW, m_boundary);
}

void Force_F_CloverTerm::set_parameters_impl(const double kappa, const double cSW,
                                             const std::vector<int> bc) {
#pragma omp barrier

    //- 范围检查
    assert(bc.size() == m_Ndim);

    int ith = ThreadManager::get_thread_id();
    if (ith == 0) {
        m_kappa = kappa;
        m_cSW = cSW;
        m_boundary = bc;
    }
#pragma omp barrier

    //- 打印输入参数
    vout.general(m_vl, "%s: parameters\n", class_name.c_str());
    vout.general(m_vl, "  kappa = %12.8f\n", m_kappa);
    vout.general(m_vl, "  cSW   = %12.8f\n", m_cSW);
    for (int mu = 0; mu < m_Ndim; ++mu) {
        vout.general(m_vl, "  boundary[%d] = %2d\n", mu, m_boundary[mu]);
    }
}

void Force_F_CloverTerm::get_parameters(Parameters &params) const {
    params.set_double("hopping_parameter", m_kappa);
    params.set_double("clover_coefficient", m_cSW);
    params.set_int_vector("boundary_condition", m_boundary);
    params.set_string("gamma_matrix_type", m_repr);

    params.set_string("verbose_level", vout.get_verbose_level(m_vl));
}

void Force_F_CloverTerm::set_config(Field *U) {
#pragma omp barrier

    int ith = ThreadManager::get_thread_id();
    if (ith == 0)
        m_U = (Field_G *)U;
#pragma omp barrier

    m_fopr_csw->set_config(m_U);
    set_component();
}

// 覆盖基类的默认 force_core()
void Force_F_CloverTerm::force_core(Field &force, const Field &eta) {
    vout.crucial(m_vl, "Error at %s: force_core() is not available.\n", class_name.c_str());
    exit(EXIT_FAILURE);
}

void Force_F_CloverTerm::force_udiv(Field &force, const Field &eta) {
    vout.crucial(m_vl, "Error at %s: force_udiv() is not available.\n", class_name.c_str());
    exit(EXIT_FAILURE);
}

void Force_F_CloverTerm::force_udiv1(Field &force_, const Field &zeta_, const Field &eta_) {
#pragma omp barrier

    copy(*m_eta, eta_);
    copy(*m_zeta, zeta_);
#pragma omp barrier

    force_udiv1_impl(*m_force2, *m_zeta, *m_eta);

    copy(force_, *m_force2); // force_ = force;

#pragma omp barrier
}

void Force_F_CloverTerm::force_udiv1_impl(Field_G &force, const Field_F &zeta, const Field_F &eta) {
#pragma omp barrier

    m_force2->set(0.0);
#pragma omp barrier

    m_fopr_csw->mult_gm5(*m_eta2, eta);

    double fac = -m_kappa * m_cSW / 8.0;

    for (int mu = 0; mu < m_Ndim; ++mu) {
        // These transported fields depend on mu only. Reuse them for all nu.
        m_shift->backward(*m_zeta_mu, zeta, mu);
        mult_Field_Gn(*m_U_zeta_mu, 0, *m_U, mu, *m_zeta_mu, 0);
        for (int nu = 0; nu < m_Ndim; ++nu) {
            if (nu == mu)
                continue;

            m_fopr_csw->mult_isigma(*m_eta3, *m_eta2, mu, nu);

            copy(*m_Unu, 0, *m_U, nu);
#pragma omp barrier

            // R(1) 与 R(5)
            mult_Field_Gd(*m_vt1, 0, *m_Cud, index_dir(mu, nu), *m_eta3, 0);
            tensorProd_Field_F(*m_force1, zeta, *m_vt1);
            axpy(force, mu, 1.0, *m_force1, 0);
#pragma omp barrier

            // R(2)
            mult_Field_Gd(*m_vt3, 0, *m_U, mu, *m_eta3, 0);
            m_shift->backward(*m_vt2, zeta, nu);
            m_shift->backward(*m_vt1, *m_vt3, nu);
            m_shift->backward(*m_Ut1, *m_Unu, mu);
            mult_Field_Gn(*m_vt3, 0, *m_Ut1, 0, *m_vt1, 0);
            mult_Field_Gn(*m_vt4, 0, *m_U, nu, *m_vt2, 0);
            tensorProd_Field_F(*m_force1, *m_vt4, *m_vt3);
            axpy(force, mu, 1.0, *m_force1, 0);
#pragma omp barrier

            // R(4) 与 R(8)
            m_shift->backward(*m_vt1, *m_eta3, mu);
            mult_Field_Gn(*m_vt4, 0, *m_Cud, index_dir(mu, nu), *m_zeta_mu, 0);
            tensorProd_Field_F(*m_force1, *m_vt4, *m_vt1);
            axpy(force, mu, 1.0, *m_force1, 0);
#pragma omp barrier

            // R(3)
            m_shift->backward(*m_vt1, *m_eta3, nu);
            mult_Field_Gn(*m_vt3, 0, *m_U, nu, *m_vt1, 0);
            m_shift->backward(*m_vt1, *m_vt3, mu);
            m_shift->backward(*m_vt2, *m_U_zeta_mu, nu);
            mult_Field_Gn(*m_vt4, 0, *m_U, nu, *m_vt2, 0);
            tensorProd_Field_F(*m_force1, *m_vt4, *m_vt1);
            axpy(force, mu, 1.0, *m_force1, 0);
#pragma omp barrier

            // R(6) reuses the shifted gauge link from R(2).
            mult_Field_Gdd(*m_Ut2, 0, *m_Ut1, 0, *m_U, mu);
            mult_Field_Gn(*m_vt1, 0, *m_Ut2, 0, *m_eta3, 0);
            mult_Field_Gd(*m_vt2, 0, *m_U, nu, zeta, 0);
            m_shift->forward(*m_vt3, *m_vt1, nu);
            m_shift->forward(*m_vt4, *m_vt2, nu);
            tensorProd_Field_F(*m_force1, *m_vt4, *m_vt3);
            axpy(force, mu, -1.0, *m_force1, 0);
#pragma omp barrier

            // R(7)
            mult_Field_Gd(*m_vt1, 0, *m_U, nu, *m_eta3, 0);
            m_shift->backward(*m_vt3, *m_vt1, mu);
            m_shift->forward(*m_vt1, *m_vt3, nu);
            mult_Field_Gd(*m_vt4, 0, *m_U, nu, *m_U_zeta_mu, 0);
            m_shift->forward(*m_vt2, *m_vt4, nu);
            tensorProd_Field_F(*m_force1, *m_vt2, *m_vt1);
            axpy(force, mu, -1.0, *m_force1, 0);
#pragma omp barrier

        } // nu 循环

        scal(force, mu, fac);
#pragma omp barrier

    } // mu 循环
}

namespace {
int plane_index(int lo, int hi) { return hi * (hi - 1) / 2 + lo; }
}

void Force_F_CloverTerm::accumulate_tensor(Field_G &tensor, const Field_F &zeta,
                                          const Field_F &eta, double weight) {
    assert(tensor.nex() == m_Ndim * (m_Ndim - 1) / 2);
    m_fopr_csw->mult_gm5(*m_eta2, eta);
    for (int nu = 1; nu < m_Ndim; ++nu) {
        for (int mu = 0; mu < nu; ++mu) {
            m_fopr_csw->mult_isigma(*m_eta3, *m_eta2, mu, nu);
            tensorProd_Field_F(*m_force1, zeta, *m_eta3);
            axpy(tensor, plane_index(mu, nu), weight, *m_force1, 0);
#pragma omp barrier
        }
    }
}

void Force_F_CloverTerm::add_tensor_force(Field_G &force, const Field_G &tensor) {
    assert(tensor.nex() == m_Ndim * (m_Ndim - 1) / 2);
    const int n = force.nvol();
    Field_G t(n, 1), t_mu(n, 1), u_mu(n, 1), u_mu_nu(n, 1), a(n, 1), b(n, 1);
#pragma omp parallel if (ThreadManager::get_num_threads_available() > 1)
    {
        for (int mu = 0; mu < m_Ndim; ++mu) {
            copy(u_mu, 0, *m_U, mu);
            for (int nu = 0; nu < m_Ndim; ++nu) {
                if (mu == nu)
                    continue;

                // T = (i sigma[mu,nu] gamma5 eta) zeta^dagger. Transport
                // the color matrix after summing bilinears over the sources.
                const int plane = mu < nu ? plane_index(mu, nu) : plane_index(nu, mu);
                const double weight = (mu < nu ? -1. : 1.) * m_kappa * m_cSW / 8.;
                const int orient = index_dir(mu, nu);
                copy(t, 0, tensor, plane);
                copy(*m_Unu, 0, *m_U, nu);
#pragma omp barrier
                m_shift->backward(t_mu, t, mu);
                m_shift->backward(*m_Ut1, *m_Unu, mu);
                m_shift->backward(u_mu_nu, u_mu, nu);

                // R(1), R(5), R(4), and R(8).
                multadd_Field_Gdn(force, mu, *m_Cud, orient, t, 0, weight);
                multadd_Field_Gnd(force, mu, t_mu, 0, *m_Cud, orient, weight);

                // R(2).
                mult_Field_Gdn(a, 0, *m_U, mu, t, 0);
#pragma omp barrier
                m_shift->backward(b, a, nu);
                mult_Field_Gnn(a, 0, *m_Ut1, 0, b, 0);
                multadd_Field_Gnd(force, mu, a, 0, *m_U, nu, weight);

                // R(3).
                m_shift->backward(b, t_mu, nu);
                mult_Field_Gnn(a, 0, *m_Ut1, 0, b, 0);
                mult_Field_Gnd(b, 0, a, 0, u_mu_nu, 0);
                multadd_Field_Gnd(force, mu, b, 0, *m_U, nu, weight);

                // R(6).
                mult_Field_Gdd(*m_Ut2, 0, *m_Ut1, 0, *m_U, mu);
                mult_Field_Gnn(a, 0, *m_Ut2, 0, t, 0);
                mult_Field_Gnn(b, 0, a, 0, *m_U, nu);
#pragma omp barrier
                m_shift->forward(a, b, nu);
                axpy(force, mu, -weight, a, 0);

                // R(7).
                mult_Field_Gdn(a, 0, *m_Ut1, 0, t_mu, 0);
                mult_Field_Gnd(b, 0, a, 0, *m_U, mu);
                mult_Field_Gnn(a, 0, b, 0, *m_U, nu);
#pragma omp barrier
                m_shift->forward(b, a, nu);
                axpy(force, mu, -weight, b, 0);
#pragma omp barrier
            }
        }
    }
}

void Force_F_CloverTerm::set_component() {
#pragma omp barrier

    for (int mu = 0; mu < m_Ndim; ++mu) {
        for (int nu = 0; nu < m_Ndim; ++nu) {
            if (nu == mu)
                continue;

            m_staple->upper(*m_Ut1, *m_U, mu, nu);
            copy(*m_Cud, index_dir(mu, nu), *m_Ut1, 0);
#pragma omp barrier

            m_staple->lower(*m_Ut1, *m_U, mu, nu);
            axpy(*m_Cud, index_dir(mu, nu), -1.0, *m_Ut1, 0);
#pragma omp barrier
        }
    }
}
