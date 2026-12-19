#include <cmath>
#include <iostream>
#include "rk/check.hpp"
#include "rk/explicit_rk.hpp"

using namespace rk;
using namespace rk::check;

int main() {
    for (const ButcherTableau& tab : {explicit_euler(), heun(), rk4()}) {
        std::cout << tab.name << ":\n";
        const Vec rowsum = tab.A.rowwise().sum();
        expect_near((rowsum - tab.c).norm(), 0.0, 1e-15, "sum_j a_ij = c_i");
        expect_near(tab.b.sum(), 1.0, 1e-15, "sum_i b_i = 1");

        // one step on x' = lambda x: x_1 = R(z) x_0 with the Taylor polynomial of exp(z) up to order p
        const double lambda = -0.7, h = 0.3, z = h * lambda;
        Rhs dahlquist = [lambda](double, const Vec& x) -> Vec { return lambda * x; };
        double R = 0.0, term = 1.0;
        for (int k = 0; k <= tab.p; ++k) {
            R += term;
            term *= z / (k + 1);
        }
        const Vec x1 = rk_step(dahlquist, tab, 0.0, Vec::Ones(1), h);
        expect_near(x1(0), R, 1e-14, "one step on x' = lambda x");
    }

    // non-autonomous problem x' = cos(t), x(0) = 0, exact x = sin(t)
    Rhs g = [](double t, const Vec&) -> Vec { return Vec::Constant(1, std::cos(t)); };
    const FixedStepResult r = integrate_fixed(g, rk4(), 0.0, 1.0, Vec::Zero(1), 10);
    expect_near(r.x.back()(0), std::sin(1.0), 1e-6, "RK4 on x' = cos t uses the nodes c_i");
    expect(r.n_eval == 40, "10 RK4 steps cost 40 evaluations of f");
    return summary();
}
