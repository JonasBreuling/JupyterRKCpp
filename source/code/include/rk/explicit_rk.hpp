#pragma once
#include <vector>
#include "rk/tableau.hpp"

namespace rk {

// Stage derivatives Xdot_i = f(T_i, X_i), T_i = t_n + c_i h, X_i = x_n + h sum_{j<i} a_ij Xdot_j,
// returned as the columns of K (n x s). If Xdot1 != nullptr it is used as the first stage f(t_n, x_n).
inline Mat stage_derivatives(const Rhs& f, const ButcherTableau& tab, double t, const Vec& x,
                             double h, const Vec* Xdot1 = nullptr) {
    const int s = tab.stages();
    Mat K(x.size(), s);
    for (int i = 0; i < s; ++i) {
        if (i == 0 && Xdot1 != nullptr) {
            K.col(0) = *Xdot1;
            continue;
        }
        // BEGIN SOLUTION
        Vec X = x;
        for (int j = 0; j < i; ++j) {
            X += h * tab.A(i, j) * K.col(j);
        }
        K.col(i) = f(t + tab.c(i) * h, X);
        // END SOLUTION
        //S // TODO (gap 2): stage value X_i
        //S Vec X = x;
        //S // TODO (gap 3): stage derivative Xdot_i = f(T_i, X_i) into column i of K
        //S K.col(i) = Vec::Zero(x.size());
    }
    return K;
}

// One step x_n -> x_{n+1} = x_n + h sum_i b_i Xdot_i.
inline Vec rk_step(const Rhs& f, const ButcherTableau& tab, double t, const Vec& x, double h) {
    const Mat K = stage_derivatives(f, tab, t, x, h);
    // BEGIN SOLUTION
    return x + h * K * tab.b;
    // END SOLUTION
    //S // TODO (gap 4): return x_{n+1}
    //S return x;
}

struct FixedStepResult {
    std::vector<double> t;
    std::vector<Vec> x;
    int n_eval = 0;  // number of evaluations of f
};

// N steps of constant size h = (t1 - t0) / N.
inline FixedStepResult integrate_fixed(const Rhs& f, const ButcherTableau& tab, double t0,
                                       double t1, const Vec& x0, int N) {
    FixedStepResult res;
    const double h = (t1 - t0) / N;
    Vec x = x0;
    res.t.push_back(t0);
    res.x.push_back(x);
    for (int n = 0; n < N; ++n) {
        x = rk_step(f, tab, t0 + n * h, x, h);
        res.t.push_back(t0 + (n + 1) * h);  // not t += h: avoids accumulating round-off in t
        res.x.push_back(x);
    }
    // BEGIN SOLUTION
    res.n_eval = N * tab.stages();
    // END SOLUTION
    //S // TODO (gap 5): number of f evaluations of N steps
    return res;
}

}  // namespace rk
