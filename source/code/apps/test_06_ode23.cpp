#include <cmath>
#include <iostream>
#include <vector>
#include "rk/bogacki_shampine.hpp"
#include "rk/check.hpp"
#include "rk/io.hpp"
#include "rk/solve_ivp.hpp"

using namespace rk;
using namespace rk::check;

int main() {
    Rhs osc = [](double, const Vec& x) -> Vec { Vec d(2); d << x(1), -x(0); return d; };
    Vec x0(2);
    x0 << 1.0, 0.0;
    double previous = 1.0;
    for (double tol : {1e-3, 1e-5, 1e-7, 1e-9}) {
        Options opt;
        opt.rtol = opt.atol = tol;
        const Solution sol = solve_ivp(osc, 0.0, 10.0, x0, bogacki_shampine(), opt);
        const double err = std::abs(sol.x.back()(0) - std::cos(10.0));
        std::cout << "tol " << tol << ": " << sol.n_accepted << " accepted, " << sol.n_rejected
                  << " rejected, " << sol.n_eval << " evaluations, error " << err << '\n';
        expect(sol.success && sol.t.back() == 10.0, "  reaches t1 = 10 exactly");
        expect(err < 30 * tol && err < previous, "  error is of the size of the tolerance and decreases");
        expect(sol.n_eval == 2 + 3 * (sol.n_accepted + sol.n_rejected), "  FSAL: 3 evaluations per step attempt");
        previous = err;
    }

    const double mu = 1.0;
    Rhs vdp = [mu](double, const Vec& x) -> Vec {
        Vec d(2);
        d << x(1), mu * (1.0 - x(0) * x(0)) * x(1) - x(0);
        return d;
    };
    Vec y0(2);
    y0 << 2.0, 0.0;
    const Solution sol = solve_ivp(vdp, 0.0, 20.0, y0, bogacki_shampine());  // rtol 1e-3, atol 1e-6
    write_csv("vdp_ode23.csv", sol.t, sol.x, {"y", "ydot"});
    std::cout << "van der Pol: " << sol.n_accepted << " accepted, " << sol.n_rejected << " rejected, "
              << sol.n_eval << " evaluations\n";
    expect(sol.success, "van der Pol: success");
    return summary();
}
