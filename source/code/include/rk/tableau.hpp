#pragma once
#include <string>
#include "rk/types.hpp"

namespace rk {

// Butcher tableau of an explicit Runge-Kutta method
//   c | A
//   --+------
//     | b^T       order p
//     | b_hat^T   order p_hat (optional embedded method, notebook 05)
struct ButcherTableau {
    std::string name;
    Mat A;              // s x s, strictly lower triangular
    Vec b;              // weights
    Vec c;              // nodes
    int p = 0;          // order of the method with weights b
    Vec b_hat;          // weights of the embedded method (empty if there is none)
    int p_hat = 0;      // order of the embedded method
    bool fsal = false;  // first same as last (notebook 06)
    Mat P;              // dense output coefficients (notebook 08), empty if none

    int stages() const { return static_cast<int>(b.size()); }
    bool has_embedded() const { return b_hat.size() > 0; }
};

inline ButcherTableau explicit_euler() {
    ButcherTableau t;
    t.name = "Euler";
    t.A = Mat::Zero(1, 1);
    t.b = Vec::Ones(1);
    t.c = Vec::Zero(1);
    t.p = 1;
    return t;
}

// Heun's method (trapezoidal rule); the explicit Euler method is embedded (used in notebook 05).
inline ButcherTableau heun() {
    ButcherTableau t;
    t.name = "Heun";
    t.A = Mat::Zero(2, 2);
    t.A(1, 0) = 1.0;
    t.b = Vec(2);
    t.b << 0.5, 0.5;
    t.c = Vec(2);
    t.c << 0.0, 1.0;
    t.p = 2;
    t.b_hat = Vec(2);
    t.b_hat << 1.0, 0.0;
    t.p_hat = 1;
    return t;
}

inline ButcherTableau rk4() {
    ButcherTableau t;
    t.name = "RK4";
    // BEGIN SOLUTION
    t.A = Mat::Zero(4, 4);
    t.A(1, 0) = 0.5;
    t.A(2, 1) = 0.5;
    t.A(3, 2) = 1.0;
    t.b = Vec(4);
    t.b << 1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6;
    t.c = Vec(4);
    t.c << 0.0, 0.5, 0.5, 1.0;
    // END SOLUTION
    //S // TODO (gap 1): set t.A, t.b and t.c of classic RK4
    //S t.A = Mat::Zero(4, 4);
    //S t.b = Vec::Zero(4);
    //S t.c = Vec::Zero(4);
    t.p = 4;
    return t;
}

}  // namespace rk
