#pragma once
#include <algorithm>
#include <stdexcept>
#include <vector>
#include "rk/solve_ivp.hpp"

namespace rk {

// Cubic Hermite polynomial q(t_n + theta h) through (x_n, xdot_n) and (x_{n+1}, xdot_{n+1}).
inline Vec hermite(const Vec& x_n, const Vec& x_np1, const Vec& xdot_n, const Vec& xdot_np1,
                   double h, double theta) {
    const Vec q0 = x_n;
    const Vec q1 = h * xdot_n;
    // BEGIN SOLUTION
    const Vec q2 = 3 * (x_np1 - x_n) - h * (2 * xdot_n + xdot_np1);
    const Vec q3 = -2 * (x_np1 - x_n) + h * (xdot_n + xdot_np1);
    // END SOLUTION
    //S // TODO (gap 1)
    //S const Vec q2 = Vec::Zero(x_n.size());
    //S const Vec q3 = Vec::Zero(x_n.size());
    return q0 + theta * (q1 + theta * (q2 + theta * q3));  // Horner scheme
}

// x(t_n + theta h) = x_n + h sum_i b_i(theta) Xdot_i,  b_i(theta) = sum_k P(i,k) theta^(k+1)
inline Vec continuous_extension(const ButcherTableau& tab, const Vec& x_n, const Mat& K, double h,
                                double theta) {
    const int deg = static_cast<int>(tab.P.cols());
    Vec powers(deg);
    // BEGIN SOLUTION
    double th = theta;
    for (int k = 0; k < deg; ++k) {
        powers(k) = th;
        th *= theta;
    }
    const Vec b_theta = tab.P * powers;
    // END SOLUTION
    //S // TODO (gap 2): powers = (theta, theta^2, ..., theta^deg), b_theta = P powers
    //S const Vec b_theta = tab.b;
    return x_n + h * K * b_theta;
}

// Evaluate a solution of solve_ivp at arbitrary times in [t_0, t_N].
// Default: cubic Hermite interpolation (works for every method).
// With use_extension = true, the continuous extension tab.P of the tableau is used instead.
inline std::vector<Vec> dense_output(const Solution& sol, const ButcherTableau& tab,
                                     const std::vector<double>& t_eval, bool use_extension = false) {
    std::vector<Vec> out;
    out.reserve(t_eval.size());
    const std::ptrdiff_t N = static_cast<std::ptrdiff_t>(sol.t.size()) - 1;  // number of steps
    for (double t : t_eval) {
        if (t < sol.t.front() || t > sol.t.back()) throw std::out_of_range("t outside [t0, t1]");
        // step n with t_n <= t <= t_{n+1}: upper_bound finds the first t_k > t (binary search)
        const std::ptrdiff_t k = std::upper_bound(sol.t.begin(), sol.t.end(), t) - sol.t.begin();
        const std::size_t n = static_cast<std::size_t>(std::clamp<std::ptrdiff_t>(k - 1, 0, N - 1));
        // BEGIN SOLUTION
        const double h = sol.t[n + 1] - sol.t[n];
        const double theta = (t - sol.t[n]) / h;
        // END SOLUTION
        //S // TODO (gap 3): step size h_n and theta in [0, 1]
        //S const double h = 1.0, theta = 0.0;
        if (use_extension && tab.P.size() > 0) {
            out.push_back(continuous_extension(tab, sol.x[n], sol.K[n], h, theta));
        } else {
            out.push_back(hermite(sol.x[n], sol.x[n + 1], sol.xdot[n], sol.xdot[n + 1], h, theta));
        }
    }
    return out;
}

inline std::vector<double> linspace(double a, double b, int n) {
    std::vector<double> v(n);
    for (int i = 0; i < n; ++i) v[i] = a + (b - a) * i / (n - 1);
    v.back() = b;
    return v;
}

}  // namespace rk
