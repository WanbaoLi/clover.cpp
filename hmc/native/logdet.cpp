#include "runtime/bridge_setup.h"
#include "operator/fopr_CloverTerm.h"
#include "force/force_F_Smeared.h"
#include "force/force_F_CloverTerm.h"
#include "gauge/forceSmear_APE.h"
#include "gauge/projection_Stout_SU3.h"
#include "gauge/smear_APE.h"
#include "runtime/threadManager.h"
#include "field.hpp"
#include <array>
#include <complex>
#include <fstream>
#include <iomanip>
#include <vector>

namespace {
// A = LL†。log det A = 2Σ_i log L_ii，随后用三角回代求 A⁻¹ 的各列。
using Z = std::complex<double>;
using Mat12 = std::array<Z, 144>;
inline double factor(Mat12 &block) {
    double logdet = 0;
    for (int i = 0; i < 12; ++i)
        for (int j = 0; j <= i; ++j) {
            if (std::abs(block[12 * i + j] - std::conj(block[12 * j + i])) > 1e-12)
                throw std::runtime_error("Clover block is not Hermitian");
            Z s = block[12 * i + j];
            for (int k = 0; k < j; ++k)
                s -= block[12 * i + k] * std::conj(block[12 * j + k]);
            if (i == j) {
                if (s.real() <= 0 || std::abs(s.imag()) > 1e-12)
                    throw std::runtime_error("Nonpositive pivot");
                block[12 * i + j] = std::sqrt(s.real());
                logdet += std::log(s.real());
            } else {
                block[12 * i + j] = s / block[12 * j + j].real();
            }
        }
    return logdet;
}
inline std::array<Z, 12> inverse_column(const Mat12 &l, int col) {
    std::array<Z, 12> v{};
    for (int i = 0; i < 12; ++i) {
        Z s = (i == col) ? 1. : 0.;
        for (int j = 0; j < i; ++j)
            s -= l[12 * i + j] * v[j];
        v[i] = s / l[12 * i + i].real();
    }
    for (int i = 11; i >= 0; --i) {
        Z s = v[i];
        for (int j = i + 1; j < 12; ++j)
            s -= std::conj(l[12 * j + i]) * v[j];
        v[i] = s / l[12 * i + i].real();
    }
    return v;
}
} // namespace

void evaluate(double mass, int nf, bool unit, double h) {
    const double kap = 0.5 / (4. + mass);
    Parameters sp;
    sp.set_double("rho_uniform", rho);
    Projection_Stout_SU3 proj;
    Smear_APE smear(&proj, sp);
    ForceSmear_APE ds(&proj, sp);
    Director_Smear director(&smear);
    director.set_parameters(1);
    Imp::Fopr_CloverTerm kernel("Dirac");
    kernel.set_parameters(kap, coeff, {1, 1, 1, -1});
    Field_G u(volume, 4), f(volume, 4), tensor(volume, 6);
    Field_F e(volume, 1), v(volume, 1), g5v(volume, 1);
    for (int i = 0; i < volume; ++i)
        for (int mu = 0; mu < 4; ++mu) {
            const Matrix m = unit ? eye() : link_matrix(i, mu);
            for (int n = 0; n < 9; ++n)
                u.set_ri(n, i, mu, m[n].real(), m[n].imag());
        }
    director.set_config(&u);
    kernel.set_config(director.get_config());
    kernel.set_mode("D");
    // Both vectors lie on the same parity. The Wilson hopping derivative vanishes.
    Force_F_CloverTerm derivative("Dirac");
    derivative.set_parameters(kap, coeff, {1, 1, 1, -1});
    Force_F_Smeared force(&derivative, &ds, &director);
    if (!unit && h == 0.)
        force.set_config(&u);
    for (int cb = 0; cb < 2; ++cb) {
        // 局部 x 长度为偶数时，每个 x 对中恰好有一个该宇称的格点。
        std::vector<int> sites(half_volume);
        for (int i = 0; i < half_volume; ++i)
            sites[i] = 2 * i + (parity(2 * i) != cb);
        std::vector<Mat12> blocks(half_volume);
        const int threads = ThreadManager::get_num_threads_available();
        for (int j = 0; j < 12; ++j) {
            e.set(0.);
#pragma omp parallel for if (threads > 1)
            for (int i = 0; i < half_volume; ++i)
                e.set_ri(j % 3, j / 3, sites[i], 0, 1., 0.);
            // The Wilson hopping term joins opposite parities. Only I - sigmaF
            // enters the local determinant block.
#pragma omp parallel if (threads > 1)
            {
                kernel.mult(v, e);
            }
#pragma omp parallel for if (threads > 1)
            for (int i = 0; i < half_volume; ++i)
                for (int k = 0; k < 12; ++k) {
                    const auto value = Z(v.cmp_r(k % 3, k / 3, sites[i]), v.cmp_i(k % 3, k / 3, sites[i]));
                    blocks[i][12 * k + j] = double(k == j) - value;
                }
        }
        long double total = 0;
        for (auto &block : blocks)
            total -= nf * factor(block);
        total = hmc_mpi::sum_determinant(total);
        hmc_mpi::report("LOGDET %d %d %d %.17g %.17g\n", nf, cb, int(unit), h, double(total));
        if (!unit && h == 0.) {
            f.set(0.);
            tensor.set(0.);
            for (int j = 0; j < 12; ++j) {
                e.set(0.);
                v.set(0.);
#pragma omp parallel for if (threads > 1)
                for (int i = 0; i < half_volume; ++i) {
                    const auto site = sites[i];
                    e.set_ri(j % 3, j / 3, site, 0, 1., 0.);
                    const auto col = inverse_column(blocks[i], j);
                    for (int k = 0; k < 12; ++k)
                        v.set_ri(k % 3, k / 3, site, 0, col[k].real(), col[k].imag());
                }
#pragma omp parallel if (threads > 1)
                {
                    kernel.mult_gm5(g5v, v);
                    derivative.accumulate_tensor(tensor, g5v, e, double(nf));
                }
            }
            derivative.add_tensor_force(f, tensor);
#pragma omp parallel if (threads > 1)
            {
                force.project_fat_force(f);
            }
            hmc_mpi::report("DERIV %d %d %.17g\n", nf, cb, f.cmp_r(3, 0, 0) - f.cmp_r(1, 0, 0));
            save_force(f, "nf" + std::to_string(nf) + "_cb" + std::to_string(cb) + ".bin");
        }
    }
}
int main(int argc, char **argv) {
    initialize(argc, argv, "CLOVER_HMC_LOGDET_THREADS");
    int mode;
    double num, den;
    while (hmc_mpi::request(mode, num, den, target, max_iterations)) {
        read_binary_field(gauge_store, "u.bin");
        evaluate(light_mass, 2, false, 0.);
        evaluate(-.24, 1, false, 0.);
        done();
    }
    bridge_finalize();
}
