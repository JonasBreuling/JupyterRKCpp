#include <cmath>
#include <iostream>
#include "rk/check.hpp"
#include "rk/io.hpp"
#include "rk/ode.hpp"
#include "rk/saddle_point.hpp"

using namespace rk;
using namespace rk::check;

const double m = 1.0, theta = 1.0, Omega = 1.0, grav = 9.81, slope = 35.0 * M_PI / 180;

Vec accelerations(const Vec& x) {
    const double phi = x(2), u = x(3), v = x(4), om = x(5);
    const Vec diag = (Vec(3) << m, m, theta).finished();
    const Mat M = diag.asDiagonal();
    // BEGIN SOLUTION
    Mat W(3, 1);
    W << -std::cos(phi), std::sin(phi), 0.0;
    Vec h(3);
    h << 0.0, m * grav * std::sin(slope), 0.0;
    const Vec zeta = Vec::Constant(1, om * (u * std::sin(phi) + v * std::cos(phi)));
    // END SOLUTION
    //S // TODO (gap 3): W, h and zeta
    //S const Mat W = Mat::Zero(3, 1);
    //S const Vec h = Vec::Zero(3);
    //S const Vec zeta = Vec::Zero(1);
    return saddle_point_solve(M, W, h, zeta);
}

int main() {
    Vec x0 = Vec::Zero(6);
    x0(5) = Omega;
    Rhs rhs = [](double, const Vec& x) -> Vec {
        Vec d(6);
        d << x.tail(3), accelerations(x).head(3);
        return d;
    };
    const double c = grav * std::sin(slope);
    for (double tol : {1e-4, 1e-6, 1e-8}) {
        Options opt;
        opt.rtol = opt.atol = tol;
        const Solution sol = ode45(rhs, 0.0, 4 * M_PI / Omega, x0, opt);
        std::vector<Vec> out;
        double err_q = 0.0, err_lambda = 0.0;
        for (std::size_t k = 0; k < sol.t.size(); ++k) {
            const double t = sol.t[k];
            const Vec& x = sol.x[k];
            const Vec q_exact = (Vec(3) << c / Omega * (t / 2 - std::sin(2 * Omega * t) / (4 * Omega)),
                                 c / (2 * Omega * Omega) * std::pow(std::sin(Omega * t), 2), Omega * t).finished();
            const double lambda_exact = -2 * m * c * std::sin(Omega * t);
            const double gamma = x(4) * std::sin(x(2)) - x(3) * std::cos(x(2));
            Vec row(5);
            row << x(0), x(1), (x.head(3) - q_exact).norm(), gamma, accelerations(x)(3) - lambda_exact;
            err_q = std::max(err_q, row(2));
            err_lambda = std::max(err_lambda, std::abs(row(4)));
            out.push_back(row);
        }
        std::cout << "tol " << tol << ": " << sol.n_accepted << " steps, max error q " << err_q << ", lambda "
                  << err_lambda << ", |gamma(t1)| " << std::abs(out.back()(3)) << '\n';
        expect(sol.success && err_q < 100 * tol, "  follows the closed-form solution");
        if (tol == 1e-6) write_csv("knife.csv", sol.t, out, {"x", "y", "err_q", "gamma", "err_lambda"});
    }
    return summary();
}
