#pragma once
#include "force/force_F_Clover_Nf2.h"
#include <stdexcept>
#include <array>
#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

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

// 一次 HMC 力请求提供固定不变的涂抹规范场。Bridge++ 的
// 涂抹封装会在每个双线性前重新调用 set_config；对同一个场与同一个质量，
// Clover 项及其 staple 只需准备一次。
class FixedGaugeCloverForce final : public Force_F_Clover_Nf2 {
    Field *const links_;

  public:
    FixedGaugeCloverForce(Field_G *links, double kappa, double csw,
                          const std::vector<int> &boundary)
        : Force_F_Clover_Nf2("Dirac"), links_(links) {
        set_parameters(kappa, csw, boundary);
        Force_F_Clover_Nf2::set_config(links);
    }
    void set_config(Field *links) override {
        if (links != links_)
            throw std::logic_error("HMC force used with a different gauge field");
    }
};
