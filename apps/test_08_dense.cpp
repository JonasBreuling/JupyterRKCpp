#include <cmath>
#include <iostream>
#include "rk/check.hpp"
#include "rk/dense_output.hpp"
#include "rk/io.hpp"
#include "rk/ode.hpp"

using namespace rk;
using namespace rk::check;

int main() {
    Rhs osc = [](double, const Vec& x) -> Vec { Vec d(2); d << x(1), -x(0); return d; };
    auto exact = [](double t) -> Vec { Vec e(2); e << std::cos(t), -std::sin(t); return e; };
    Options opt;
    opt.rtol = opt.atol = 1e-6;
    const std::vector<double> te = linspace(0.0, 10.0, 1001);

    for (const ButcherTableau& tab : {bogacki_shampine(), dormand_prince()}) {
        const Solution sol = solve_ivp(osc, 0.0, 10.0, Vec::Unit(2, 0), tab, opt);
        const std::size_t n = sol.t.size() / 2;  // some step in the middle
        const double h = sol.t[n + 1] - sol.t[n];
        std::cout << tab.name << " (" << sol.n_accepted << " steps):\n";
        expect_near((continuous_extension(tab, sol.x[n], sol.K[n], h, 0.0) - sol.x[n]).norm(), 0.0, 1e-15, "theta = 0 gives x_n");
        expect_near((continuous_extension(tab, sol.x[n], sol.K[n], h, 1.0) - sol.x[n + 1]).norm(), 0.0, 1e-14, "theta = 1 gives x_{n+1}");
        expect_near((hermite(sol.x[n], sol.x[n + 1], sol.xdot[n], sol.xdot[n + 1], h, 1.0) - sol.x[n + 1]).norm(), 0.0, 1e-14, "Hermite: theta = 1 gives x_{n+1}");

        double err_steps = 0.0, err_hermite = 0.0, err_ext = 0.0;
        for (std::size_t k = 0; k < sol.t.size(); ++k) err_steps = std::max(err_steps, (sol.x[k] - exact(sol.t[k])).norm());
        const std::vector<Vec> xh = dense_output(sol, tab, te);         // Hermite
        const std::vector<Vec> xe = dense_output(sol, tab, te, true);   // continuous extension
        for (std::size_t k = 0; k < te.size(); ++k) {
            err_hermite = std::max(err_hermite, (xh[k] - exact(te[k])).norm());
            err_ext = std::max(err_ext, (xe[k] - exact(te[k])).norm());
        }
        std::cout << "  max error at steps " << err_steps << ", Hermite " << err_hermite << ", extension " << err_ext << '\n';
        if (tab.name == "ode23") {
            expect(err_hermite < 3 * err_steps, "Hermite is about as accurate as the steps of ode23");
            expect_near((continuous_extension(tab, sol.x[n], sol.K[n], h, 0.37) -
                         hermite(sol.x[n], sol.x[n + 1], sol.xdot[n], sol.xdot[n + 1], h, 0.37)).norm(), 0.0, 1e-14,
                        "ode23: stage form = Hermite polynomial");
        } else {
            expect(err_hermite < 10 * err_steps, "Hermite with ode45: at most 10 times the step error");
            expect(err_ext < 3 * err_steps, "continuous extension is about as accurate as the steps of ode45");
        }
        write_csv("dense_" + tab.name + "_steps.csv", sol.t, sol.x, {"q", "u"});
        write_csv("dense_" + tab.name + "_hermite.csv", te, xh, {"q", "u"});
        write_csv("dense_" + tab.name + "_extension.csv", te, xe, {"q", "u"});
    }
    return summary();
}
