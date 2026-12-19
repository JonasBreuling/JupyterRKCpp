#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include "rk/error_control.hpp"
#include "rk/explicit_rk.hpp"

namespace rk {

struct Options {
    double rtol = 1e-3;
    double atol = 1e-6;
    double h0 = 0.0;  // initial step size, 0 = automatic
    double h_max = std::numeric_limits<double>::infinity();
    double fac = 0.9;      // safety factor
    double tau_min = 0.2;  // smallest step-size factor
    double tau_max = 5.0;  // largest step-size factor
    int max_steps = 1000000;
};

struct Solution {
    std::vector<double> t;  // accepted time points t_0, ..., t_N
    std::vector<Vec> x;     // x_n
    std::vector<Vec> xdot;  // f(t_n, x_n)
    std::vector<Mat> K;     // stage derivatives of step n (t_n -> t_{n+1}), for dense output
    int n_eval = 0;         // evaluations of f
    int n_accepted = 0;
    int n_rejected = 0;
    bool success = false;
    std::string message;
};

// Initial step size (Hairer, Norsett & Wanner, Vol. I, Sec. II.4). One evaluation of f.
inline double initial_step_size(const Rhs& f, double t0, const Vec& x0, const Vec& f0, int q,
                                double atol, double rtol, int& n_eval) {
    const Eigen::ArrayXd sc = atol + x0.cwiseAbs().array() * rtol;
    auto norm = [&sc](const Vec& v) { return std::sqrt((v.array() / sc).square().mean()); };
    const double d0 = norm(x0), d1 = norm(f0);
    const double h0 = (d0 < 1e-5 || d1 < 1e-5) ? 1e-6 : 0.01 * d0 / d1;
    const Vec f1 = f(t0 + h0, x0 + h0 * f0);
    ++n_eval;
    const double d2 = norm(f1 - f0) / h0;
    const double dmax = std::max(d1, d2);
    const double h1 = dmax <= 1e-15 ? std::max(1e-6, 1e-3 * h0) : std::pow(0.01 / dmax, 1.0 / (q + 1));
    return std::min(100 * h0, h1);
}

// Adaptive integration of xdot = f(t, x) on [t0, t1] with an embedded explicit RK tableau.
inline Solution solve_ivp(const Rhs& f, double t0, double t1, const Vec& x0,
                          const ButcherTableau& tab, const Options& opt = {}) {
    Solution sol;
    const int s = tab.stages();
    const int q = std::min(tab.p, tab.p_hat);

    double t = t0;
    Vec x = x0;
    Vec f0 = f(t, x);
    sol.n_eval = 1;
    sol.t.push_back(t);
    sol.x.push_back(x);
    sol.xdot.push_back(f0);

    double h = opt.h0 > 0 ? opt.h0
                          : initial_step_size(f, t, x, f0, q, opt.atol, opt.rtol, sol.n_eval);
    bool last_rejected = false;

    while (t < t1) {
        if (sol.n_accepted + sol.n_rejected >= opt.max_steps) {
            sol.message = "maximum number of steps reached";
            return sol;
        }
        h = std::min(h, opt.h_max);
        // TODO (gap 1): hit t1 exactly (and avoid a tiny last step)
        // ===== BEGIN SOLUTION (gap 1) =====
        if (t + 1.01 * h >= t1) h = t1 - t;
        // ===== END SOLUTION (gap 1) =====
        if (h < 10 * std::numeric_limits<double>::epsilon() * std::abs(t)) {
            sol.message = "step size too small";
            return sol;
        }

        // TODO (gap 2): trial step: stages K (first stage f0), x_new, error norm r; count evaluations
        // ===== BEGIN SOLUTION (gap 2) =====
        const Mat K = stage_derivatives(f, tab, t, x, h, &f0);
        sol.n_eval += s - 1;
        const Vec x_new = x + h * K * tab.b;
        const double r = error_norm(error_estimate(tab, K, h), x, x_new, opt.atol, opt.rtol);
        // ===== END SOLUTION (gap 2) =====

        if (r <= 1.0) {  // accept
            // TODO (gap 3): new t (exactly t1 in the last step), x and f0 = f(t, x) (FSAL!)
            // ===== BEGIN SOLUTION (gap 3) =====
            t = (h == t1 - t) ? t1 : t + h;
            x = x_new;
            if (tab.fsal) {
                f0 = K.col(s - 1);
            } else {
                f0 = f(t, x);
                ++sol.n_eval;
            }
            // ===== END SOLUTION (gap 3) =====
            sol.t.push_back(t);
            sol.x.push_back(x);
            sol.xdot.push_back(f0);
            sol.K.push_back(K);
            ++sol.n_accepted;
            // TODO (gap 4a): next step size (no growth directly after a rejection)
            // ===== BEGIN SOLUTION (gap 4a) =====
            double tau = step_size_factor(r, q, opt.fac, opt.tau_min, opt.tau_max);
            if (last_rejected) tau = std::min(tau, 1.0);
            h *= tau;
            // ===== END SOLUTION (gap 4a) =====
            last_rejected = false;
        } else {  // reject
            // TODO (gap 4b): smaller step size for the retry
            // ===== BEGIN SOLUTION (gap 4b) =====
            h *= step_size_factor(r, q, opt.fac, opt.tau_min, 1.0);
            // ===== END SOLUTION (gap 4b) =====
            ++sol.n_rejected;
            last_rejected = true;
        }
    }
    sol.success = true;
    sol.message = "reached t1";
    return sol;
}

}  // namespace rk
