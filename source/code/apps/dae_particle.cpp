#include <cmath>
#include <iostream>
#include "rk/check.hpp"
#include "rk/io.hpp"
#include "rk/ode.hpp"
#include "rk/saddle_point.hpp"

using namespace rk;
using namespace rk::check;

const double omega = 2 * M_PI;

// returns (udot, lambda) for x = (x, y, u, v); alpha = beta = baumgarte (0: no stabilization)
Vec accelerations(double t, const Vec& x, double baumgarte) {
    const Vec q = x.head(2), u = x.tail(2);
    const Mat M = Mat::Identity(2, 2);
    // BEGIN SOLUTION
    const Mat W = q;  // 2 x 1
    const Vec h = -omega * std::sin(t) / q.norm() * Vec((Vec(2) << -q(1), q(0)).finished());
    const double g = 0.5 * (q.squaredNorm() - 1.0);
    const double gdot = q.dot(u);
    const Vec zeta = Vec::Constant(1, u.squaredNorm() + 2 * baumgarte * gdot + baumgarte * baumgarte * g);
    // END SOLUTION
    //S // TODO (gap 2): W, h and zeta (with the Baumgarte terms 2 alpha gdot + beta^2 g, alpha = beta = baumgarte)
    //S const Mat W = Mat::Zero(2, 1);
    //S const Vec h = Vec::Zero(2);
    //S const Vec zeta = Vec::Zero(1);
    return saddle_point_solve(M, W, h, zeta);
}

int main() {
    Vec x0(4);
    x0 << 1.0, 0.0, 0.0, omega;
    const double t1 = 10 * 2 * M_PI;  // ten periods
    Options opt;
    opt.rtol = opt.atol = 1e-6;
    for (double baumgarte : {0.0, 10.0}) {
        Rhs rhs = [baumgarte](double t, const Vec& x) -> Vec {
            Vec d(4);
            d << x.tail(2), accelerations(t, x, baumgarte).head(2);
            return d;
        };
        const Solution sol = ode45(rhs, 0.0, t1, x0, opt);
        std::vector<Vec> out;  // t-wise: error of q, g, gdot, lambda - lambda_exact
        double err_q = 0.0, err_lambda = 0.0;
        for (std::size_t k = 0; k < sol.t.size(); ++k) {
            const double t = sol.t[k], phi = omega * std::sin(t);
            const Vec& x = sol.x[k];
            const double lambda = accelerations(t, x, baumgarte)(2);
            Vec row(4);
            row << (x.head(2) - Vec((Vec(2) << std::cos(phi), std::sin(phi)).finished())).norm(),
                0.5 * (x.head(2).squaredNorm() - 1.0), x.head(2).dot(x.tail(2)),
                lambda + std::pow(omega * std::cos(t), 2);
            err_q = std::max(err_q, row(0));
            err_lambda = std::max(err_lambda, std::abs(row(3)));
            out.push_back(row);
        }
        const std::string name = baumgarte > 0 ? "baumgarte" : "plain";
        write_csv("particle_" + name + ".csv", sol.t, out, {"err_q", "g", "gdot", "err_lambda"});
        std::cout << name << ": " << sol.n_accepted << " steps, max error q " << err_q << ", lambda " << err_lambda
                  << ", |g(t1)| " << std::abs(out.back()(1)) << '\n';
        // without stabilization the drift spoils the solution over ten periods; with it, it stays close
        expect(sol.success && err_q < (baumgarte > 0 ? 1e-3 : 0.2), "  " + name + ": error against the closed form as expected");
    }
    return summary();
}
