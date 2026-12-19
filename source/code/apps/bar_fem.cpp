#include <chrono>
#include <cmath>
#include <iostream>
#include <Eigen/Eigenvalues>
#include "rk/check.hpp"
#include "rk/io.hpp"
#include "rk/linearly_implicit.hpp"
#include "rk/ode.hpp"

using namespace rk;
using namespace rk::check;

int main(int argc, char** argv) {
    const int Ne = argc > 1 ? std::atoi(argv[1]) : 40;  // number of elements
    const int n = Ne - 1;                              // free nodes
    const double ell = 1.0 / Ne;

    Mat M = Mat::Zero(n, n), K = Mat::Zero(n, n);
    for (int i = 0; i < n; ++i) {
        // BEGIN SOLUTION
        M(i, i) = 4.0 * ell / 6;
        K(i, i) = 2.0 / ell;
        if (i + 1 < n) {
            M(i, i + 1) = M(i + 1, i) = ell / 6;
            K(i, i + 1) = K(i + 1, i) = -1.0 / ell;
        }
        // END SOLUTION
        //S // TODO (gap 4): diagonal and off-diagonal entries of M and K
        //S M(i, i) = 1.0;
    }

    // first-order system x = (q, u):  diag(1, M) xdot = h(t, x) = (u, -K q)
    // BEGIN SOLUTION
    Mat Mx = Mat::Identity(2 * n, 2 * n);
    Mx.bottomRightCorner(n, n) = M;
    Rhs h = [K, n](double, const Vec& x) -> Vec {
        Vec d(2 * n);
        d << x.tail(n), -K * x.head(n);
        return d;
    };
    // END SOLUTION
    //S // TODO (gap 5): block mass matrix Mx and right-hand side h
    //S Mat Mx = Mat::Identity(2 * n, 2 * n);
    //S Rhs h = [n](double, const Vec& x) -> Vec { return Vec::Zero(2 * n); };

    // initial value: "plucked" bar, triangle with peak 0.01 at s = 0.3, at rest
    Vec x0 = Vec::Zero(2 * n);
    for (int i = 0; i < n; ++i) {
        const double s = (i + 1) * ell;
        x0(i) = 0.01 * (s < 0.3 ? s / 0.3 : (1.0 - s) / 0.7);
    }

    // exact solution by modal decomposition
    Eigen::GeneralizedSelfAdjointEigenSolver<Mat> ges(K, M);
    const Mat Phi = ges.eigenvectors();  // M-orthonormal
    const Vec omega = ges.eigenvalues().cwiseSqrt();
    const double T = 2.0;
    const Vec modal0 = Phi.transpose() * M * x0.head(n);
    const Vec q_exact = Phi * (omega * T).array().cos().matrix().cwiseProduct(modal0);
    std::cout << n << " unknowns, eigenfrequencies from " << omega.minCoeff() << " to " << omega.maxCoeff() << '\n';
    expect_near(omega.minCoeff(), M_PI, 1e-2, "lowest eigenfrequency close to the continuous bar's pi");

    Options opt;
    opt.rtol = opt.atol = 1e-6;
    Eigen::SparseMatrix<double> Mx_sparse = Mx.sparseView();
    struct Variant { std::string name; Rhs rhs; };
    const std::vector<Variant> variants = {{"LU every evaluation", linearly_implicit([Mx](double, const Vec&) { return Mx; }, h)},
                                           {"Cholesky once", linearly_implicit_constant(Mx, h)},
                                           {"sparse LDLT once", linearly_implicit_sparse(Mx_sparse, h)}};
    for (const Variant& v : variants) {
        const auto start = std::chrono::steady_clock::now();
        const Solution sol = ode45(v.rhs, 0.0, T, x0, opt);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        const double err = (sol.x.back().head(n) - q_exact).cwiseAbs().maxCoeff();
        std::cout << v.name << ": " << sol.n_accepted << " steps, " << sol.n_eval << " evaluations, " << ms
                  << " ms, max error " << err << '\n';
        expect(sol.success && err < 1e-4, "  " + v.name + ": matches the modal solution");
        if (v.name == "Cholesky once") {
            write_csv("bar_fem.csv", sol.t, sol.x);
        }
    }
    return summary();
}
