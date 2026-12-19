#include <cmath>
#include <fstream>
#include <iostream>
#include "rk/bogacki_shampine.hpp"
#include "rk/check.hpp"
#include "rk/error_control.hpp"
#include "rk/explicit_rk.hpp"

using namespace rk;
using namespace rk::check;

int main() {
    // --- unit tests ---
    Vec xn(2), xn1(2), err(2);
    xn << 1.0, -2.0;
    xn1 << 3.0, 0.5;
    err << 1e-3, -4e-3;
    // sc = (1e-3 + 3e-2, 1e-3 + 2e-2) for atol = 1e-3, rtol = 1e-2
    const double r_expected = std::sqrt(0.5 * (std::pow(1e-3 / 0.031, 2) + std::pow(4e-3 / 0.021, 2)));
    expect_near(error_norm(err, xn, xn1, 1e-3, 1e-2), r_expected, 1e-14, "error_norm");
    expect_near(step_size_factor(1.0 / 32, 4), 1.8, 1e-14, "factor for r = 1/32, q = 4: 0.9 * 2");
    expect_near(step_size_factor(1e-12, 2), 5.0, 1e-14, "factor limited by tau_max");
    expect_near(step_size_factor(1e6, 2), 0.2, 1e-14, "factor limited by tau_min");
    expect_near(step_size_factor(0.0, 2), 5.0, 1e-14, "r = 0 gives tau_max");

    Rhs osc = [](double, const Vec& x) -> Vec { Vec d(2); d << x(1), -x(0); return d; };
    auto exact = [](double t) -> Vec { Vec e(2); e << std::cos(t), -std::sin(t); return e; };
    {
        const ButcherTableau tab = heun();
        const double h = 0.1;
        const Mat K = stage_derivatives(osc, tab, 0.0, exact(0.0), h);
        const Vec x1 = exact(0.0) + h * K * tab.b, x1_hat = exact(0.0) + h * K * tab.b_hat;
        expect_near((error_estimate(tab, K, h) - (x1 - x1_hat)).norm(), 0.0, 1e-15,
                    "error_estimate = x_{n+1} - x_hat_{n+1}");
    }

    // --- quality of the estimate: one step from the exact solution at t_n = 0.3 ---
    std::ofstream out("embedded.csv");
    out << "method,h,le,le_hat,est\n";
    out.precision(16);
    const double tn = 0.3;
    for (const ButcherTableau& tab : {heun(), bogacki_shampine()}) {
        for (double h = 0.5; h > 1e-3; h /= 2) {
            const Mat K = stage_derivatives(osc, tab, tn, exact(tn), h);
            const Vec x1 = exact(tn) + h * K * tab.b;
            const Vec x1_hat = exact(tn) + h * K * tab.b_hat;
            out << tab.name << ',' << h << ',' << (exact(tn + h) - x1).norm() << ','
                << (exact(tn + h) - x1_hat).norm() << ',' << error_estimate(tab, K, h).norm() << '\n';
        }
    }
    return summary();
}
