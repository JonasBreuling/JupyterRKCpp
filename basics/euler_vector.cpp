#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>

#include "energy.hpp"  // our own header: found via -I basics/include

int main(int argc, char** argv) {
    const double m = 1.0, kappa = 1.0;
    const double t0 = 0.0, t1 = 10.0;
    const int N = (argc > 1) ? std::atoi(argv[1]) : 200;  // number of steps, from the command line
    const double h = (t1 - t0) / N;

    std::vector<double> t(N + 1), q(N + 1), u(N + 1);
    t[0] = t0;
    q[0] = 1.0;
    u[0] = 0.0;

    for (int n = 0; n < N; ++n) {
        // TODO (gap 3): explicit Euler step from n to n + 1 (t, q and u)
        // ===== BEGIN SOLUTION (gap 3) =====
        t[n + 1] = t0 + (n + 1) * h;
        q[n + 1] = q[n] + h * u[n];
        u[n + 1] = u[n] - h * kappa / m * q[n];
        // ===== END SOLUTION (gap 3) =====
    }

    std::ofstream out("euler_vector.csv");
    out << "t,q,u,E\n";
    for (int n = 0; n <= N; ++n) {
        // TODO (gap 4): write t, q, u and the energy, separated by commas, then '\n'
        // ===== BEGIN SOLUTION (gap 4) =====
        out << t[n] << ',' << q[n] << ',' << u[n] << ',' << energy(q[n], u[n], m, kappa) << '\n';
        // ===== END SOLUTION (gap 4) =====
    }

    std::cout << "N = " << N << ", h = " << h << ", q(t1) = " << q[N]
              << ", exact cos(t1) = " << std::cos(t1) << '\n';
    return 0;
}
