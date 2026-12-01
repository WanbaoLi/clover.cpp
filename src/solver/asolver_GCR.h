#ifndef ASOLVER_GCR_H
#define ASOLVER_GCR_H

#include "solver/asolver.h"
#include "solver/aprecond_MG.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

// 使用 Bridge++ 场与现有多重网格循环的重启灵活 GCR。
// 成对的方向/镜像基沿用 multigrid.cpp 原生 GCR 的做法。
template <class Field> class ASolver_GCR : public ASolver<Field> {
    using Real = typename Field::real_t;
    using Complex = typename Field::complex_t;
    using Preconditioner = APrecond_MG<Field, AField<float, Field::IMPL>>;

public:
    ASolver_GCR(AFopr<Field> *op, Preconditioner *preconditioner)
        : m_op(op), m_preconditioner(preconditioner) {}

    void set_parameters(const Parameters &parameters) override {
        const long long budget =
            static_cast<long long>(parameters.get_int("maximum_number_of_iteration")) *
            parameters.get_int("maximum_number_of_restart");
        const int restart =
            parameters.is_set("gcr_restart") ? parameters.get_int("gcr_restart") : 16;
        if (budget < 1 || budget > (std::numeric_limits<int>::max() - 2) / 2 || restart < 1)
            throw std::runtime_error("invalid GCR iteration budget or restart length");
        m_budget = static_cast<int>(budget);
        const int window = std::min(restart, m_budget);
        m_recursive = parameters.get_double("convergence_criterion_squared");
        m_verified = parameters.is_set("gcr_verified_criterion_squared")
                         ? parameters.get_double("gcr_verified_criterion_squared")
                         : m_recursive;
        m_directions.resize(window);
        m_images.resize(window);
        const int nin = m_op->field_nin(), nvol = m_op->field_nvol(), nex = m_op->field_nex();
        m_residual.reset(nin, nvol, nex);
        for (int i = 0; i < window; ++i) {
            m_directions[i].reset(nin, nvol, nex);
            m_images[i].reset(nin, nvol, nex);
        }
        // 预分配 4-RHS 批处理前 17 阶 Krylov 空间，消除首批次缺页尖峰
        m_b_directions.resize(4 * window);
        m_b_images.resize(4 * window);
        const int pre_k = (window < 17) ? window : 17;
        for (int r = 0; r < 4; ++r) {
            m_b_residuals[r].reset(nin, nvol, nex);
            for (int k = 0; k < pre_k; ++k) {
                m_b_directions[r * window + k].reset(nin, nvol, nex);
                m_b_images[r * window + k].reset(nin, nvol, nex);
            }
        }
    }

    int iterations() const { return m_iterations; }

    double flop_count() override {
        return m_preconditioner->flop_count() + m_applications * m_op->flop_count() +
               m_vector_flops;
    }

    void solve(Field &x, const Field &b, int &nconv, Real &diff) override {
        solve_with_guess(x, b, nconv, diff, false);
    }

    void solve_with_guess(Field &x, const Field &b, int &nconv, Real &diff, bool warm) {
#pragma omp master
        {
            m_preconditioner->reset_flop_count();
        }
#pragma omp barrier
        const double b2 = norm2(b);
        int iterations = 0, applications = 0, active = 0;
        double vector_cost = 0, residual2 = 0;
        bool refreshed = true;
        if (b2 > 0) {
            if (warm)
                residual2 = refresh(x, b, applications, vector_cost);
            if (!warm || !(residual2 < .25 * b2)) {
                x.set(Real(0));
                copy(m_residual, b);
                residual2 = b2;
            }
            while (iterations < m_budget && std::isfinite(residual2) &&
                   (refreshed ? residual2 > b2 * m_verified : residual2 > 0)) {
                Field &z = m_directions[active];
                Field &q = m_images[active];
                // 灵活 GCR 用 z = B_i⁻¹ r 生成搜索方向，计算 q = D z。
                // 正交化 q 时同步修改 z，保持 q = D z。
                // 新方向的步长为 α = (q†r)/(q†q)，用于更新 x 与 r。
                m_preconditioner->mult(z, m_residual);
                m_op->mult(q, z);
                ++applications;

                // 融合经典 Gram-Schmidt（按 QXS VLEN SoA 布局: [re(0..vlen-1), im(0..vlen-1)]）
                const int ith = ThreadManager::get_thread_id();
                const int nth = ThreadManager::get_num_threads();
                const int vlen = (sizeof(Real) == 8) ? VLEND : VLENS;
                const int ntot = q.ntot();
                const int nblk = ntot / (2 * vlen);
                const int b_s = (nblk * ith) / nth;
                const int b_e = (nblk * (ith + 1)) / nth;

                Real *qp = q.ptr(0);
                Real *zp = z.ptr(0);
                Real *xp = x.ptr(0);
                Real *rp = m_residual.ptr(0);

                double image2_d = 0.0, rhs2_d = 0.0;
                double proj_r = 0.0, proj_i = 0.0;

                if (active > 0) {
                    std::vector<double> beta_buf(2 * active, 0.0);
                    for (int j = 0; j < active; ++j) {
                        const Real *qj = m_images[j].ptr(0);
                        double dr = 0.0, di = 0.0;
                        for (int blk = b_s; blk < b_e; ++blk) {
                            const int kr = blk * 2 * vlen;
                            const int ki = kr + vlen;
                            for (int l = 0; l < vlen; ++l) {
                                const double qjr = qj[kr + l], qji = qj[ki + l];
                                const double qr = qp[kr + l], qi = qp[ki + l];
                                dr += qjr * qr + qji * qi;
                                di += qjr * qi - qji * qr;
                            }
                        }
                        beta_buf[2 * j] = dr;
                        beta_buf[2 * j + 1] = di;
                    }
                    ThreadManager::reduce_sum_global(beta_buf.data(), 2 * active, ith, nth);

                    for (int j = 0; j < active; ++j) {
                        const Real br = static_cast<Real>(beta_buf[2 * j]);
                        const Real bi = static_cast<Real>(beta_buf[2 * j + 1]);
                        const Real *qj = m_images[j].ptr(0);
                        const Real *zj = m_directions[j].ptr(0);
                        for (int blk = b_s; blk < b_e; ++blk) {
                            const int kr = blk * 2 * vlen;
                            const int ki = kr + vlen;
                            for (int l = 0; l < vlen; ++l) {
                                qp[kr + l] -= br * qj[kr + l] - bi * qj[ki + l];
                                qp[ki + l] -= br * qj[ki + l] + bi * qj[kr + l];
                                zp[kr + l] -= br * zj[kr + l] - bi * zj[ki + l];
                                zp[ki + l] -= br * zj[ki + l] + bi * zj[kr + l];
                            }
                        }
                    }
                    double red3[4] = {0.0, 0.0, 0.0, 0.0};
                    for (int blk = b_s; blk < b_e; ++blk) {
                        const int kr = blk * 2 * vlen;
                        const int ki = kr + vlen;
                        for (int l = 0; l < vlen; ++l) {
                            const double qr = qp[kr + l], qi = qp[ki + l];
                            const double rr = rp[kr + l], ri = rp[ki + l];
                            red3[0] += qr * rr + qi * ri;
                            red3[1] += qr * ri - qi * rr;
                            red3[2] += qr * qr + qi * qi;
                            red3[3] += rr * rr + ri * ri;
                        }
                    }
                    ThreadManager::reduce_sum_global(red3, 4, ith, nth);
                    proj_r = red3[0];
                    proj_i = red3[1];
                    image2_d = red3[2];
                    rhs2_d = red3[3];
                } else {
                    double red3[4] = {0.0, 0.0, 0.0, 0.0};
                    for (int blk = b_s; blk < b_e; ++blk) {
                        const int kr = blk * 2 * vlen;
                        const int ki = kr + vlen;
                        for (int l = 0; l < vlen; ++l) {
                            const double qr = qp[kr + l], qi = qp[ki + l];
                            const double rr = rp[kr + l], ri = rp[ki + l];
                            red3[0] += qr * rr + qi * ri;
                            red3[1] += qr * ri - qi * rr;
                            red3[2] += qr * qr + qi * qi;
                            red3[3] += rr * rr + ri * ri;
                        }
                    }
                    ThreadManager::reduce_sum_global(red3, 4, ith, nth);
                    proj_r = red3[0];
                    proj_i = red3[1];
                    image2_d = red3[2];
                    rhs2_d = red3[3];
                }

                vector_cost += 24.0 * active + 16.0;
                if (!(image2_d > static_cast<double>(std::numeric_limits<Real>::min())) ||
                    !std::isfinite(image2_d))
                    break;

                const Real norm = static_cast<Real>(std::sqrt(image2_d));
                const Real inv_norm = Real(1) / norm;
                const Complex alpha(static_cast<Real>(proj_r) * inv_norm,
                                    static_cast<Real>(proj_i) * inv_norm);
                const Real ar = alpha.real(), ai = alpha.imag();

                for (int blk = b_s; blk < b_e; ++blk) {
                    const int kr = blk * 2 * vlen;
                    const int ki = kr + vlen;
                    for (int l = 0; l < vlen; ++l) {
                        const Real qr = qp[kr + l] * inv_norm, qi = qp[ki + l] * inv_norm;
                        const Real zr = zp[kr + l] * inv_norm, zi = zp[ki + l] * inv_norm;
                        qp[kr + l] = qr;
                        qp[ki + l] = qi;
                        zp[kr + l] = zr;
                        zp[ki + l] = zi;
                        xp[kr + l] += ar * zr - ai * zi;
                        xp[ki + l] += ar * zi + ai * zr;
                        rp[kr + l] -= ar * qr - ai * qi;
                        rp[ki + l] -= ar * qi + ai * qr;
                    }
                }
#pragma omp barrier
                residual2 = std::max<double>(0.0, rhs2_d - static_cast<double>(std::norm(alpha)));
                vector_cost += 24.0;
                ++iterations;
                ++active;
                refreshed = false;
                if (residual2 <= b2 * m_recursive || active == static_cast<int>(m_images.size())) {
                    residual2 = refresh(x, b, applications, vector_cost);
                    refreshed = true;
                    active = 0;
                }
            }
            if (!refreshed)
                residual2 = refresh(x, b, applications, vector_cost);
        } else {
            x.set(Real(0));
        }

#pragma omp master
        {
            m_iterations = iterations;
            nconv = m_applications = applications;
            diff = b2 == 0 ? Real(0) : static_cast<Real>(std::sqrt(residual2 / b2));
            m_vector_flops = vector_cost * (b.nin() / 2) * b.nex() * CommonParameters::Lvol();
            vout.general(
                this->m_vl,
                "GCR: %d iterations, %d fine operator applications, relative residual %.8e\n",
                iterations, applications, static_cast<double>(diff));
        }
#pragma omp barrier
    }

    // 多右端项同步 GCR（nrhs <= 4）：复用 4-RHS 批处理 MG 预条件器，显著摊销测试向量与粗算子访存。
    void solve_batch(Field *const *xs, const Field *const *bs, int nrhs, int nconvs[],
                     Real diffs[], int iters_out[]) {
        if (nrhs < 2 || nrhs > 4) {
            for (int r = 0; r < nrhs; ++r) {
                solve(*xs[r], *bs[r], nconvs[r], diffs[r]);
                iters_out[r] = m_iterations;
            }
            return;
        }

        const int ith = ThreadManager::get_thread_id();
        const int nth = ThreadManager::get_num_threads();
        const int vlen = (sizeof(Real) == 8) ? VLEND : VLENS;
        const int restart = static_cast<int>(m_images.size());
        const int nin = bs[0]->nin(), nvol = bs[0]->nvol(), nex = bs[0]->nex();

#pragma omp master
        {
            m_preconditioner->reset_flop_count();
            if (static_cast<int>(m_b_directions.size()) != 4 * restart) {
                m_b_directions.resize(4 * restart);
                m_b_images.resize(4 * restart);
            }
        }
#pragma omp barrier
#pragma omp master
        {
            for (int r = 0; r < 4; ++r) {
                if (m_b_residuals[r].ntot() != bs[0]->ntot())
                    m_b_residuals[r].reset(nin, nvol, nex);
            }
        }
#pragma omp barrier

        double b2[4] = {0, 0, 0, 0};
        double residual2[4] = {0, 0, 0, 0};
        int iterations[4] = {0, 0, 0, 0};
        int applications[4] = {0, 0, 0, 0};
        int active_k[4] = {0, 0, 0, 0};
        bool refreshed[4] = {true, true, true, true};
        bool alive[4] = {false, false, false, false};

        const int nblk = bs[0]->ntot() / (2 * vlen);
        const int b_s = (nblk * ith) / nth;
        const int b_e = (nblk * (ith + 1)) / nth;

        // 融合 4-RHS 初始范数计算 + x=0 + r=b（1 次 MPI_Allreduce）
        for (int r = 0; r < nrhs; ++r) {
            const Real *bp = bs[r]->ptr(0);
            Real *xp = xs[r]->ptr(0);
            Real *rp = m_b_residuals[r].ptr(0);
            double sum = 0.0;
            for (int blk = b_s; blk < b_e; ++blk) {
                const int kr = blk * 2 * vlen;
                for (int l = 0; l < 2 * vlen; ++l) {
                    const Real v = bp[kr + l];
                    xp[kr + l] = Real(0);
                    rp[kr + l] = v;
                    sum += static_cast<double>(v) * static_cast<double>(v);
                }
            }
            b2[r] = sum;
        }
        ThreadManager::reduce_sum_global(b2, nrhs, ith, nth);
        for (int r = 0; r < nrhs; ++r) {
            if (b2[r] > 0.0) {
                residual2[r] = b2[r];
                alive[r] = true;
            }
        }
#pragma omp barrier

        while (true) {
            int act_idx[4], nact = 0;
            Field *z_ptrs[4];
            const Field *r_ptrs[4];
            for (int r = 0; r < nrhs; ++r) {
                if (alive[r] && iterations[r] < m_budget && std::isfinite(residual2[r]) &&
                    (refreshed[r] ? residual2[r] > b2[r] * m_verified : residual2[r] > 0.0)) {
                    act_idx[nact] = r;
                    z_ptrs[nact] = &m_b_directions[r * restart + active_k[r]];
                    r_ptrs[nact] = &m_b_residuals[r];
                    ++nact;
                } else {
                    alive[r] = false;
                }
            }
            if (nact == 0)
                break;

            // 按需分配当前步 Krylov 基向量（无条件 barrier 避免 OpenMP 竞态）
#pragma omp master
            {
                for (int a = 0; a < nact; ++a) {
                    const int idx = act_idx[a] * restart + active_k[act_idx[a]];
                    if (m_b_directions[idx].ntot() != bs[0]->ntot()) {
                        m_b_directions[idx].reset(nin, nvol, nex);
                        m_b_images[idx].reset(nin, nvol, nex);
                    }
                }
            }
#pragma omp barrier

            // 1. 批量调用 MG 预条件器
            m_preconditioner->mult_batch(z_ptrs, r_ptrs, nact);

            // 2. 细格点双精度算符作用 q = D z
            for (int a = 0; a < nact; ++a) {
                const int r = act_idx[a];
                const int act = active_k[r];
                m_op->mult(m_b_images[r * restart + act], m_b_directions[r * restart + act]);
                ++applications[r];
            }

            // 3. L1 分块融合经典 Gram-Schmidt + <q, r>, |q|^2, |r|^2（q/z 只流经 DRAM 1 次！）
            const int TILE = 128; // 128 * 16 * 8B = 16 KB，常驻 L1d
            int beta_off[4] = {0, 0, 0, 0};
            int total_beta = 0;
            for (int a = 0; a < nact; ++a) {
                beta_off[a] = total_beta;
                total_beta += 2 * active_k[act_idx[a]];
            }
            double red_all[16] = {0};
            if (total_beta > 0) {
                std::vector<double> beta_all(total_beta, 0.0);
                for (int a = 0; a < nact; ++a) {
                    const int r = act_idx[a];
                    const int act = active_k[r];
                    const Real *qp = m_b_images[r * restart + act].ptr(0);
                    double *bptr = &beta_all[beta_off[a]];
                    for (int tb = b_s; tb < b_e; tb += TILE) {
                        const int te = (tb + TILE < b_e) ? (tb + TILE) : b_e;
                        for (int j = 0; j < act; ++j) {
                            const Real *qj = m_b_images[r * restart + j].ptr(0);
                            double sr = 0.0, si = 0.0;
                            for (int blk = tb; blk < te; ++blk) {
                                const int kr = blk * 2 * vlen;
                                const int ki = kr + vlen;
                                for (int l = 0; l < vlen; ++l) {
                                    const double qjr = qj[kr + l], qji = qj[ki + l];
                                    const double qpr = qp[kr + l], qpi = qp[ki + l];
                                    sr += qjr * qpr + qji * qpi;
                                    si += qjr * qpi - qji * qpr;
                                }
                            }
                            bptr[2 * j] += sr;
                            bptr[2 * j + 1] += si;
                        }
                    }
                }
                ThreadManager::reduce_sum_global(beta_all.data(), total_beta, ith, nth);

                // Pass 2: 分块更新 q, z 并趁 q 在 L1 中热着同步累算 <q, r>, |q|^2, |r|^2
                for (int a = 0; a < nact; ++a) {
                    const int r = act_idx[a];
                    const int act = active_k[r];
                    Real *qp = m_b_images[r * restart + act].ptr(0);
                    Real *zp = m_b_directions[r * restart + act].ptr(0);
                    const Real *rp = m_b_residuals[r].ptr(0);
                    const double *bptr = &beta_all[beta_off[a]];
                    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
                    for (int tb = b_s; tb < b_e; tb += TILE) {
                        const int te = (tb + TILE < b_e) ? (tb + TILE) : b_e;
                        for (int j = 0; j < act; ++j) {
                            const Real br = static_cast<Real>(bptr[2 * j]);
                            const Real bi = static_cast<Real>(bptr[2 * j + 1]);
                            const Real *qj = m_b_images[r * restart + j].ptr(0);
                            const Real *zj = m_b_directions[r * restart + j].ptr(0);
                            for (int blk = tb; blk < te; ++blk) {
                                const int kr = blk * 2 * vlen;
                                const int ki = kr + vlen;
                                for (int l = 0; l < vlen; ++l) {
                                    qp[kr + l] -= br * qj[kr + l] - bi * qj[ki + l];
                                    qp[ki + l] -= br * qj[ki + l] + bi * qj[kr + l];
                                    zp[kr + l] -= br * zj[kr + l] - bi * zj[ki + l];
                                    zp[ki + l] -= br * zj[ki + l] + bi * zj[kr + l];
                                }
                            }
                        }
                        for (int blk = tb; blk < te; ++blk) {
                            const int kr = blk * 2 * vlen;
                            const int ki = kr + vlen;
                            for (int l = 0; l < vlen; ++l) {
                                const double qr = qp[kr + l], qi = qp[ki + l];
                                const double rr = rp[kr + l], ri = rp[ki + l];
                                s0 += qr * rr + qi * ri;
                                s1 += qr * ri - qi * rr;
                                s2 += qr * qr + qi * qi;
                                s3 += rr * rr + ri * ri;
                            }
                        }
                    }
                    red_all[4 * a + 0] = s0;
                    red_all[4 * a + 1] = s1;
                    red_all[4 * a + 2] = s2;
                    red_all[4 * a + 3] = s3;
                }
            } else {
                for (int a = 0; a < nact; ++a) {
                    const int r = act_idx[a];
                    const int act = active_k[r];
                    const Real *qp = m_b_images[r * restart + act].ptr(0);
                    const Real *rp = m_b_residuals[r].ptr(0);
                    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
                    for (int blk = b_s; blk < b_e; ++blk) {
                        const int kr = blk * 2 * vlen;
                        const int ki = kr + vlen;
                        for (int l = 0; l < vlen; ++l) {
                            const double qr = qp[kr + l], qi = qp[ki + l];
                            const double rr = rp[kr + l], ri = rp[ki + l];
                            s0 += qr * rr + qi * ri;
                            s1 += qr * ri - qi * rr;
                            s2 += qr * qr + qi * qi;
                            s3 += rr * rr + ri * ri;
                        }
                    }
                    red_all[4 * a + 0] = s0;
                    red_all[4 * a + 1] = s1;
                    red_all[4 * a + 2] = s2;
                    red_all[4 * a + 3] = s3;
                }
            }
            ThreadManager::reduce_sum_global(red_all, 4 * nact, ith, nth);

            // 5. 更新所有活跃 RHS 的 q, z, x, r（仅 1 次 barrier）
            for (int a = 0; a < nact; ++a) {
                const int r = act_idx[a];
                const int act = active_k[r];
                const double proj_r = red_all[4 * a + 0];
                const double proj_i = red_all[4 * a + 1];
                const double image2_d = red_all[4 * a + 2];
                const double rhs2_d = red_all[4 * a + 3];
                if (!(image2_d > static_cast<double>(std::numeric_limits<Real>::min())) ||
                    !std::isfinite(image2_d)) {
                    alive[r] = false;
                    continue;
                }
                const Real inv_norm = Real(1) / static_cast<Real>(std::sqrt(image2_d));
                const Complex alpha(static_cast<Real>(proj_r) * inv_norm,
                                    static_cast<Real>(proj_i) * inv_norm);
                const Real ar = alpha.real(), ai = alpha.imag();
                Real *qp = m_b_images[r * restart + act].ptr(0);
                Real *zp = m_b_directions[r * restart + act].ptr(0);
                Real *xp = xs[r]->ptr(0);
                Real *rp = m_b_residuals[r].ptr(0);
                for (int blk = b_s; blk < b_e; ++blk) {
                    const int kr = blk * 2 * vlen;
                    const int ki = kr + vlen;
                    for (int l = 0; l < vlen; ++l) {
                        const Real qr = qp[kr + l] * inv_norm, qi = qp[ki + l] * inv_norm;
                        const Real zr = zp[kr + l] * inv_norm, zi = zp[ki + l] * inv_norm;
                        qp[kr + l] = qr;
                        qp[ki + l] = qi;
                        zp[kr + l] = zr;
                        zp[ki + l] = zi;
                        xp[kr + l] += ar * zr - ai * zi;
                        xp[ki + l] += ar * zi + ai * zr;
                        rp[kr + l] -= ar * qr - ai * qi;
                        rp[ki + l] -= ar * qi + ai * qr;
                    }
                }
                residual2[r] =
                    std::max<double>(0.0, rhs2_d - static_cast<double>(std::norm(alpha)));
                ++iterations[r];
                ++active_k[r];
                refreshed[r] = false;
            }
#pragma omp barrier

            for (int a = 0; a < nact; ++a) {
                const int r = act_idx[a];
                if (!alive[r])
                    continue;
                if (residual2[r] <= b2[r] * m_recursive || active_k[r] == restart) {
                    m_op->mult(m_b_residuals[r], *xs[r]);
                    ++applications[r];
                    residual2[r] = m_b_residuals[r].residual_norm2(*bs[r]);
                    refreshed[r] = true;
                    active_k[r] = 0;
                }
            }
        }

        for (int r = 0; r < nrhs; ++r) {
            if (!refreshed[r] && b2[r] > 0.0) {
                m_op->mult(m_b_residuals[r], *xs[r]);
                ++applications[r];
                residual2[r] = m_b_residuals[r].residual_norm2(*bs[r]);
            }
        }

#pragma omp master
        {
            for (int r = 0; r < nrhs; ++r) {
                iters_out[r] = iterations[r];
                nconvs[r] = applications[r];
                diffs[r] = b2[r] == 0.0 ? Real(0) : static_cast<Real>(std::sqrt(residual2[r] / b2[r]));
                vout.general(
                    this->m_vl,
                    "GCR: %d iterations, %d fine operator applications, relative residual %.8e\n",
                    iterations[r], applications[r], static_cast<double>(diffs[r]));
            }
        }
#pragma omp barrier
    }

private:
    double refresh(const Field &x, const Field &b, int &applications, double &vector_cost) {
        m_op->mult(m_residual, x);
        ++applications;
        vector_cost += 6.0;
        return m_residual.residual_norm2(b);
    }

    AFopr<Field> *m_op;
    Preconditioner *m_preconditioner;
    std::vector<Field> m_directions, m_images;
    Field m_residual;
    std::vector<Field> m_b_directions, m_b_images;
    Field m_b_residuals[4];
    int m_budget = 0, m_iterations = 0, m_applications = 0;
    double m_recursive = 0, m_verified = 0, m_vector_flops = 0;
};

#endif
