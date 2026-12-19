#include <cmath>
#include <iostream>
#include "rk/check.hpp"
#include "rk/io.hpp"
#include "rk/linearly_implicit.hpp"
#include "rk/ode.hpp"

using namespace rk;
using namespace rk::check;

const double m1 = 1.0, m2 = 1.0, l1 = 1.0, l2 = 1.0, g = 9.81;

Mat mass(const Vec& q) {
    Mat M(2, 2);
    const double c = m2 * l1 * l2 * std::cos(q(0) - q(1));
    M << (m1 + m2) * l1 * l1, c,
         c, m2 * l2 * l2;
    return M;
}

double energy(const Vec& x) {
    const Vec q = x.head(2), u = x.tail(2);
    return 0.5 * u.dot(mass(q) * u) - (m1 + m2) * g * l1 * std::cos(q(0)) - m2 * g * l2 * std::cos(q(1));
}

int main() {
    MechMassMatrix M = [](double, const Vec& q) -> Mat { return mass(q); };
    Force k = [](double, const Vec& q, const Vec& u) -> Vec {
        const double s = m2 * l1 * l2 * std::sin(q(0) - q(1));
        Vec f(2);
        // TODO (gap 7): the generalized forces k(q, u)
        // ===== BEGIN SOLUTION (gap 7) =====
        f << -s * u(1) * u(1) - (m1 + m2) * g * l1 * std::sin(q(0)),
              s * u(0) * u(0) - m2 * g * l2 * std::sin(q(1));
        // ===== END SOLUTION (gap 7) =====
        return f;
    };
    Vec x0(4);
    x0 << 2.0, 2.5, 0.0, 0.0;  // released from a high position: chaotic motion
    double previous = 1e300;
    for (double tol : {1e-6, 1e-8, 1e-10}) {
        Options opt;
        opt.rtol = opt.atol = tol;
        const Solution sol = ode45(mechanical(M, k), 0.0, 20.0, x0, opt);
        double drift = 0.0;
        for (const Vec& x : sol.x) drift = std::max(drift, std::abs(energy(x) - energy(x0)));
        std::cout << "tol " << tol << ": " << sol.n_accepted << " steps, max energy drift " << drift << '\n';
        expect(sol.success && drift < previous / 10, "  energy drift decreases with the tolerance");
        previous = drift;
        if (tol == 1e-8) write_csv("double_pendulum.csv", sol.t, sol.x, {"phi1", "phi2", "u1", "u2"});
    }
    expect(previous < 1e-6, "energy drift below 1e-6 for tol = 1e-10");
    return summary();
}
