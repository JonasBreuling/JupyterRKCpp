#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include "rk/ode.hpp"

using namespace rk;

struct Problem {
    std::string name;
    Rhs f;
    double t1;
    Vec x0;
};

int main() {
    std::vector<Problem> problems;

    problems.push_back({"oscillator", [](double, const Vec& x) -> Vec { Vec d(2); d << x(1), -x(0); return d; },
                        10.0, Vec::Unit(2, 0)});

    const double e = 0.5;
    Vec k0(4);
    k0 << 1 - e, 0.0, 0.0, std::sqrt((1 + e) / (1 - e));
    Rhs kepler = [](double, const Vec& x) -> Vec {
        Vec d(4);
        // TODO (gap 1)
        // ===== BEGIN SOLUTION (gap 1) =====
        const double r3 = std::pow(x.head(2).squaredNorm(), 1.5);
        d << x(2), x(3), -x(0) / r3, -x(1) / r3;
        // ===== END SOLUTION (gap 1) =====
        return d;
    };
    problems.push_back({"kepler", kepler, 6 * M_PI, k0});

    const double mu = 0.012277471, mu1 = 1.0 - mu;
    Vec a0(4);
    a0 << 0.994, 0.0, 0.0, -2.00158510637908252240537862224;
    problems.push_back({"arenstorf", [mu, mu1](double, const Vec& x) -> Vec {
                            const double D1 = std::pow((x(0) + mu) * (x(0) + mu) + x(1) * x(1), 1.5);
                            const double D2 = std::pow((x(0) - mu1) * (x(0) - mu1) + x(1) * x(1), 1.5);
                            Vec d(4);
                            d << x(2), x(3), x(0) + 2 * x(3) - mu1 * (x(0) + mu) / D1 - mu * (x(0) - mu1) / D2,
                                x(1) - 2 * x(2) - mu1 * x(1) / D1 - mu * x(1) / D2;
                            return d;
                        },
                        17.0652165601579625588917206249, a0});

    Vec v0(2);
    v0 << 2.0, 0.0;
    problems.push_back({"vanderpol", [](double, const Vec& x) -> Vec {
                            Vec d(2); d << x(1), (1 - x(0) * x(0)) * x(1) - x(0); return d; },
                        20.0, v0});

    for (double lambda : {-10.0, -1000.0}) {
        Rhs pr = [lambda](double t, const Vec& x) -> Vec {
            // TODO (gap 2)
            // ===== BEGIN SOLUTION (gap 2) =====
            return Vec::Constant(1, lambda * (x(0) - std::sin(t)) + std::cos(t));
            // ===== END SOLUTION (gap 2) =====
        };
        problems.push_back({"prothero" + std::to_string(int(-lambda)), pr, 10.0, Vec::Zero(1)});
    }

    std::ofstream out("benchmarks.csv");
    out.precision(17);
    out << "problem,method,tol,n_eval,n_accepted,n_rejected,x0,x1,x2,x3\n";
    for (const Problem& pb : problems) {
        for (const ButcherTableau& tab : {bogacki_shampine(), dormand_prince()}) {
            for (int k = 3; k <= 10; ++k) {
                Options opt;
                opt.rtol = opt.atol = std::pow(10.0, -k);
                const Solution sol = solve_ivp(pb.f, 0.0, pb.t1, pb.x0, tab, opt);
                out << pb.name << ',' << tab.name << ',' << opt.rtol << ',' << sol.n_eval << ','
                    << sol.n_accepted << ',' << sol.n_rejected;
                for (int i = 0; i < 4; ++i) out << ',' << (i < sol.x.back().size() ? sol.x.back()(i) : 0.0);
                out << '\n';
            }
        }
        std::cout << "done: " << pb.name << '\n';
    }
    return 0;
}
