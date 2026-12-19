#pragma once
#include <algorithm>
#include <cmath>
#include "rk/tableau.hpp"

namespace rk {

// err = x_{n+1} - x_hat_{n+1} = h sum_i (b_i - b_hat_i) Xdot_i,  K = (Xdot_1, ..., Xdot_s)
inline Vec error_estimate(const ButcherTableau& tab, const Mat& K, double h) {
    // TODO (gap 1)
    return Vec::Zero(K.rows());
}

// r = sqrt(1/n sum_i (err_i / sc_i)^2),  sc_i = atol + max(|x_{n,i}|, |x_{n+1,i}|) rtol
inline double error_norm(const Vec& err, const Vec& x_n, const Vec& x_np1, double atol,
                         double rtol) {
    // TODO (gap 2)
    return 0.0;
}

// h_{n+1} / h_n = max(tau_min, min(fac tau, tau_max)),  tau = (1 / r)^(1 / (q + 1)),  q = min(p, p_hat)
inline double step_size_factor(double r, int q, double fac = 0.9, double tau_min = 0.2,
                               double tau_max = 5.0) {
    // TODO (gap 3)
    return 1.0;
}

}  // namespace rk
