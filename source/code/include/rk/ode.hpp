#pragma once
#include "rk/bogacki_shampine.hpp"
#include "rk/dormand_prince.hpp"
#include "rk/solve_ivp.hpp"

namespace rk {

inline Solution ode23(const Rhs& f, double t0, double t1, const Vec& x0, const Options& opt = {}) {
    return solve_ivp(f, t0, t1, x0, bogacki_shampine(), opt);
}

inline Solution ode45(const Rhs& f, double t0, double t1, const Vec& x0, const Options& opt = {}) {
    // BEGIN SOLUTION
    return solve_ivp(f, t0, t1, x0, dormand_prince(), opt);
    // END SOLUTION
    //S // TODO (gap 2): replace this wrong line
    //S return solve_ivp(f, t0, t1, x0, bogacki_shampine(), opt);
}

}  // namespace rk
