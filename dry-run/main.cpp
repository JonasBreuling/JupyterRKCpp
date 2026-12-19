#include <Eigen/Dense>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>

using Vec = Eigen::VectorXd;

// Right-hand side of the harmonic oscillator x'' = -x as a first-order system.
Vec f(double /*t*/, const Vec& y) {
    Vec dy(2);
    dy << y(1), -y(0);
    return dy;
}

int main(int argc, char** argv) {
    const std::string csv = argc > 1 ? argv[1] : "solution.csv";
    std::cout << "Eigen " << EIGEN_WORLD_VERSION << '.' << EIGEN_MAJOR_VERSION << '.'
              << EIGEN_MINOR_VERSION << ", C++ " << __cplusplus << '\n';

    // Classic RK4 with fixed step size.
    const double T = 10.0;
    const int N = 200;
    const double h = T / N;
    double t = 0.0;
    Vec y(2);
    y << 1.0, 0.0;

    std::ofstream out(csv);
    out << "t,x,v,x_exact\n";
    double max_err = 0.0;
    for (int n = 0; n <= N; ++n) {
        out << t << ',' << y(0) << ',' << y(1) << ',' << std::cos(t) << '\n';
        max_err = std::max(max_err, std::abs(y(0) - std::cos(t)));
        if (n == N) break;
        const Vec k1 = f(t, y);
        const Vec k2 = f(t + h / 2, y + h / 2 * k1);
        const Vec k3 = f(t + h / 2, y + h / 2 * k2);
        const Vec k4 = f(t + h, y + h * k3);
        y += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
        t += h;
    }

    // A linear solve, as needed later for M(t,x) x' = g(t,x).
    Eigen::Matrix3d M;
    M << 4, 1, 0,
         1, 4, 1,
         0, 1, 4;
    const Eigen::Vector3d g(1, 2, 3);
    const Eigen::Vector3d xdot = M.partialPivLu().solve(g);
    const double residual = (M * xdot - g).norm();

    std::cout << "RK4 max error: " << max_err << "\nLU residual:   " << residual << '\n';
    const bool ok = max_err < 1e-5 && residual < 1e-12;
    std::cout << (ok ? "CHECK PASSED" : "CHECK FAILED") << '\n';
    return ok ? 0 : 1;
}
