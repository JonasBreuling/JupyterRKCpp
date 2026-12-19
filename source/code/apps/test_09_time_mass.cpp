#include <cmath>
#include <iostream>
#include "rk/check.hpp"
#include "rk/linearly_implicit.hpp"
#include "rk/ode.hpp"

using namespace rk;
using namespace rk::check;

int main() {
    const double eta = 0.5;
    // BEGIN SOLUTION
    MassMatrix M = [eta](double t, const Vec&) -> Mat {
        Mat m(2, 2);
        m << 1.0, eta * t,
             0.0, 1.0;
        return m;
    };
    Rhs h = [eta](double t, const Vec& x) -> Vec {
        Vec r(2);
        r << -(1.0 + eta) * x(1) + std::sin(t), 2.0 * std::cos(t);
        return r;
    };
    // END SOLUTION
    //S // TODO (gap 3): M(t) and h(t, x)
    //S MassMatrix M = [eta](double, const Vec&) -> Mat { return Mat::Identity(2, 2); };
    //S Rhs h = [eta](double, const Vec&) -> Vec { return Vec::Zero(2); };
    Vec x0(2);
    x0 << 1.0, 0.0;
    const double t1 = 10.0;
    const Vec x_exact = (Vec(2) << std::cos(t1) - 2 * eta * t1 * std::sin(t1), 2 * std::sin(t1)).finished();
    double previous = 1.0;
    for (double tol : {1e-4, 1e-6, 1e-8}) {
        Options opt;
        opt.rtol = opt.atol = tol;
        const Solution sol = ode23(linearly_implicit(M, h), 0.0, t1, x0, opt);
        const double err = (sol.x.back() - x_exact).norm();
        std::cout << "tol " << tol << ": " << sol.n_accepted << " steps, error " << err << '\n';
        expect(sol.success && err < 100 * tol && err < previous, "  error of the size of the tolerance");
        previous = err;
    }
    return summary();
}
