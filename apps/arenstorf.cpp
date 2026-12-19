#include <cmath>
#include <iostream>
#include "rk/io.hpp"
#include "rk/ode.hpp"

using namespace rk;

int main() {
    const double mu = 0.012277471, mu1 = 1.0 - mu;
    Rhs arenstorf = [mu, mu1](double, const Vec& x) -> Vec {
        Vec d(4);
        // TODO (gap 4): d = (y1', y2', y1'', y2'')
        // ===== BEGIN SOLUTION (gap 4) =====
        const double y1 = x(0), y2 = x(1), v1 = x(2), v2 = x(3);
        const double D1 = std::pow((y1 + mu) * (y1 + mu) + y2 * y2, 1.5);
        const double D2 = std::pow((y1 - mu1) * (y1 - mu1) + y2 * y2, 1.5);
        d << v1, v2,
             y1 + 2 * v2 - mu1 * (y1 + mu) / D1 - mu * (y1 - mu1) / D2,
             y2 - 2 * v1 - mu1 * y2 / D1 - mu * y2 / D2;
        // ===== END SOLUTION (gap 4) =====
        return d;
    };
    const double T = 17.0652165601579625588917206249;
    Vec x0(4);
    x0 << 0.994, 0.0, 0.0, -2.00158510637908252240537862224;

    Options opt;
    opt.rtol = 1e-8;
    opt.atol = 1e-8;
    const Solution s23 = ode23(arenstorf, 0.0, T, x0, opt);
    const Solution s45 = ode45(arenstorf, 0.0, T, x0, opt);
    write_csv("arenstorf_ode23.csv", s23.t, s23.x, {"y1", "y2", "v1", "v2"});
    write_csv("arenstorf_ode45.csv", s45.t, s45.x, {"y1", "y2", "v1", "v2"});
    for (const Solution* s : {&s23, &s45}) {
        std::cout << (s == &s23 ? "ode23" : "ode45") << ": " << s->n_accepted << " accepted, " << s->n_rejected
                  << " rejected, " << s->n_eval << " evaluations, |x(T) - x(0)| = "
                  << (s->x.back() - x0).norm() << '\n';
    }
    return 0;
}
