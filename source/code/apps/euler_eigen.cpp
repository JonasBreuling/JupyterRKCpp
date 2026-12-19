#include <cmath>
#include <iostream>
#include <vector>
#include "rk/check.hpp"
#include "rk/io.hpp"
#include "rk/types.hpp"

using namespace rk;
using namespace rk::check;

// N explicit Euler steps of size h = (t1 - t0) / N. Returns x_0, ..., x_N.
std::vector<Vec> explicit_euler(const Rhs& f, double t0, double t1, const Vec& x0, int N) {
    const double h = (t1 - t0) / N;
    std::vector<Vec> x{x0};  // x[0] = x0
    for (int n = 0; n < N; ++n) {
        const double t = t0 + n * h;
        // BEGIN SOLUTION
        x.push_back(x[n] + h * f(t, x[n]));
        // END SOLUTION
        //S // TODO (gap 4): append x_{n+1} = x_n + h f(t_n, x_n) to x (use x.push_back(...))
        //S x.push_back(x[n]);  // wrong on purpose: replace this line
    }
    return x;
}

int main() {
    const double m = 1.0, k = 4.0, t0 = 0.0, t1 = 10.0;
    const int N = 400;
    const double h = (t1 - t0) / N;

    // BEGIN SOLUTION
    Rhs oscillator = [m, k](double /*t*/, const Vec& x) -> Vec {
        Vec xdot(2);
        xdot << x(1), -k / m * x(0);
        return xdot;
    };
    // END SOLUTION
    //S // TODO (gap 5): right-hand side of the harmonic oscillator, x = (q, u)
    //S Rhs oscillator = [m, k](double /*t*/, const Vec& x) -> Vec { return Vec::Zero(x.size()); };

    Vec x0(2);
    x0 << 1.0, 0.0;
    const std::vector<Vec> x = explicit_euler(oscillator, t0, t1, x0, N);

    std::vector<double> t(N + 1);
    for (int n = 0; n <= N; ++n) t[n] = t0 + n * h;
    write_csv("euler_eigen.csv", t, x, {"q", "u"});

    Mat G(2, 2);
    G << 1.0, h, -h * k / m, 1.0;
    Vec xN = x0;
    for (int n = 0; n < N; ++n) xN = G * xN;
    expect_near((x[N] - xN).norm(), 0.0, 1e-10, "oscillator: x_N = G^N x_0");

    const double lambda = -1.5;
    Rhs dahlquist = [lambda](double, const Vec& x) -> Vec { return lambda * x; };
    const std::vector<Vec> y = explicit_euler(dahlquist, 0.0, 2.0, Vec::Ones(3), 20);
    expect_near(y.back()(2), std::pow(1.0 + 0.1 * lambda, 20), 1e-14, "Dahlquist: (1 + h lambda)^N");
    expect(y.back().size() == 3, "works for a system of size 3");
    return summary();
}
