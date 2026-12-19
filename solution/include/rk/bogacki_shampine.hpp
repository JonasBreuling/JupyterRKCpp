#pragma once
#include "rk/tableau.hpp"

namespace rk {

// Bogacki & Shampine (1989): 3(2) pair with FSAL, the method of MATLAB's ode23 and SciPy's RK23.
inline ButcherTableau bogacki_shampine() {
    ButcherTableau t;
    t.name = "ode23";
    t.A = Mat::Zero(4, 4);
    t.A(1, 0) = 1.0 / 2;
    t.A(2, 1) = 3.0 / 4;
    t.A(3, 0) = 2.0 / 9;
    t.A(3, 1) = 1.0 / 3;
    t.A(3, 2) = 4.0 / 9;
    t.c = Vec(4);
    t.c << 0.0, 1.0 / 2, 3.0 / 4, 1.0;
    t.b = Vec(4);
    t.b << 2.0 / 9, 1.0 / 3, 4.0 / 9, 0.0;
    t.p = 3;
    t.b_hat = Vec(4);
    t.b_hat << 7.0 / 24, 1.0 / 4, 1.0 / 3, 1.0 / 8;
    t.p_hat = 2;
    t.fsal = true;
    // dense output (notebook 08): cubic Hermite interpolation written in stage form
    t.P = Mat(4, 3);
    t.P << 1.0, -4.0 / 3, 5.0 / 9,
           0.0, 1.0, -2.0 / 3,
           0.0, 4.0 / 3, -8.0 / 9,
           0.0, -1.0, 1.0;
    return t;
}

}  // namespace rk
