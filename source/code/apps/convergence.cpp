#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <vector>
#include "rk/explicit_rk.hpp"

using namespace rk;

ButcherTableau explicit_midpoint() {
    ButcherTableau t;
    t.name = "Midpoint";
    // BEGIN SOLUTION
    t.A = Mat::Zero(2, 2);
    t.A(1, 0) = 0.5;
    t.b = Vec(2);
    t.b << 0.0, 1.0;
    t.c = Vec(2);
    t.c << 0.0, 0.5;
    // END SOLUTION
    //S // TODO (gap 1): A, b and c of the explicit midpoint rule
    //S t.A = Mat::Zero(2, 2);
    //S t.b = Vec::Zero(2);
    //S t.c = Vec::Zero(2);
    t.p = 2;
    return t;
}

struct Problem {
    std::string name;
    Rhs f;
    double t0, t1;
    Vec x0;
    std::function<Vec(double)> exact;
};

int main() {
    std::vector<Problem> problems;
    problems.push_back({"oscillator",
                        [](double, const Vec& x) -> Vec { Vec d(2); d << x(1), -x(0); return d; },
                        0.0, 10.0, Vec::Unit(2, 0),
                        [](double t) -> Vec { Vec e(2); e << std::cos(t), -std::sin(t); return e; }});
    problems.push_back({"nonlinear",
                        [](double t, const Vec& x) -> Vec { return -t * x.cwiseProduct(x); },
                        0.0, 5.0, Vec::Ones(1),
                        [](double t) -> Vec { return Vec::Constant(1, 1.0 / (1.0 + 0.5 * t * t)); }});

    std::ofstream out("convergence.csv");
    out << "problem,method,N,h,n_eval,error\n";
    out.precision(16);
    for (const Problem& pb : problems) {
        for (const ButcherTableau& tab : {explicit_euler(), explicit_midpoint(), heun(), rk4()}) {
            for (int N = 10; N <= 10 * 1024; N *= 2) {
                const FixedStepResult r = integrate_fixed(pb.f, tab, pb.t0, pb.t1, pb.x0, N);
                // BEGIN SOLUTION
                const double err = (r.x.back() - pb.exact(pb.t1)).norm();
                // END SOLUTION
                //S // TODO (gap 2): global error at t1
                //S const double err = 0.0;
                out << pb.name << ',' << tab.name << ',' << N << ',' << (pb.t1 - pb.t0) / N << ','
                    << r.n_eval << ',' << err << '\n';
            }
        }
    }
    std::cout << "wrote convergence.csv\n";
    return 0;
}
