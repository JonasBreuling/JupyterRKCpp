#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>

// Energy E = 1/2 m u^2 + 1/2 k q^2 of the harmonic oscillator.
double energy(double q, double u, double m, double k) {
    // BEGIN SOLUTION
    return 0.5 * m * u * u + 0.5 * k * q * q;
    // END SOLUTION
    //S // TODO (gap 2): return the energy
    //S return 0.0;
}

int main(int argc, char** argv) {
    const double m = 1.0, k = 1.0;
    const double t0 = 0.0, t1 = 10.0;
    const int N = (argc > 1) ? std::atoi(argv[1]) : 200;  // number of steps, from the command line
    const double h = (t1 - t0) / N;

    std::vector<double> t(N + 1), q(N + 1), u(N + 1);
    t[0] = t0;
    q[0] = 1.0;
    u[0] = 0.0;

    for (int n = 0; n < N; ++n) {
        // BEGIN SOLUTION
        t[n + 1] = t0 + (n + 1) * h;
        q[n + 1] = q[n] + h * u[n];
        u[n + 1] = u[n] - h * k / m * q[n];
        // END SOLUTION
        //S // TODO (gap 3): explicit Euler step from n to n + 1 (t, q and u)
    }

    std::ofstream out("euler_vector.csv");
    out << "t,q,u,E\n";
    for (int n = 0; n <= N; ++n) {
        // BEGIN SOLUTION
        out << t[n] << ',' << q[n] << ',' << u[n] << ',' << energy(q[n], u[n], m, k) << '\n';
        // END SOLUTION
        //S // TODO (gap 4): write t, q, u and the energy, separated by commas, then '\n'
    }

    std::cout << "N = " << N << ", h = " << h << ", q(t1) = " << q[N]
              << ", exact cos(t1) = " << std::cos(t1) << '\n';
    return 0;
}
