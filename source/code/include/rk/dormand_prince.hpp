#pragma once
#include "rk/tableau.hpp"

namespace rk {

// Dormand & Prince (1980): 5(4) pair with FSAL, the method of MATLAB's ode45 and SciPy's RK45.
inline ButcherTableau dormand_prince() {
    ButcherTableau t;
    t.name = "ode45";
    t.A = Mat::Zero(7, 7);
    t.A.row(1).head(1) << 1.0 / 5;
    t.A.row(2).head(2) << 3.0 / 40, 9.0 / 40;
    t.A.row(3).head(3) << 44.0 / 45, -56.0 / 15, 32.0 / 9;
    t.A.row(4).head(4) << 19372.0 / 6561, -25360.0 / 2187, 64448.0 / 6561, -212.0 / 729;
    t.A.row(5).head(5) << 9017.0 / 3168, -355.0 / 33, 46732.0 / 5247, 49.0 / 176, -5103.0 / 18656;
    t.A.row(6).head(6) << 35.0 / 384, 0.0, 500.0 / 1113, 125.0 / 192, -2187.0 / 6784, 11.0 / 84;
    t.c = Vec(7);
    t.c << 0.0, 1.0 / 5, 3.0 / 10, 4.0 / 5, 8.0 / 9, 1.0, 1.0;
    // BEGIN SOLUTION
    t.b = t.A.row(6).transpose();
    t.b_hat = Vec(7);
    t.b_hat << 5179.0 / 57600, 0.0, 7571.0 / 16695, 393.0 / 640, -92097.0 / 339200, 187.0 / 2100,
        1.0 / 40;
    // END SOLUTION
    //S // TODO (gap 1): weights b (FSAL: last row of A) and b_hat
    //S t.b = Vec::Zero(7);
    //S t.b_hat = Vec::Zero(7);
    t.p = 5;
    t.p_hat = 4;
    t.fsal = true;
    // Continuous extension of order 4 (notebook 08): b_i(theta) = sum_k P(i,k) theta^(k+1),
    // coefficients as in Hairer's DOPRI5 and SciPy's RK45.
    t.P = Mat(7, 4);
    t.P << 1.0, -8048581381.0 / 2820520608, 8663915743.0 / 2820520608, -12715105075.0 / 11282082432,
           0.0, 0.0, 0.0, 0.0,
           0.0, 131558114200.0 / 32700410799, -68118460800.0 / 10900136933, 87487479700.0 / 32700410799,
           0.0, -1754552775.0 / 470086768, 14199869525.0 / 1410260304, -10690763975.0 / 1880347072,
           0.0, 127303824393.0 / 49829197408, -318862633887.0 / 49829197408, 701980252875.0 / 199316789632,
           0.0, -282668133.0 / 205662961, 2019193451.0 / 616988883, -1453857185.0 / 822651844,
           0.0, 40617522.0 / 29380423, -110615467.0 / 29380423, 69997945.0 / 29380423;
    return t;
}

}  // namespace rk
