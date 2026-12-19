#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <vector>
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

    // Element matrices: fixed-size 2x2 Eigen matrices (size known at compile time, no heap allocation)
    Eigen::Matrix2d Me, Ke;
    Me << 2, 1,
          1, 2;
    Me *= ell / 6;
    Ke << 1, -1,
         -1, 1;
    Ke /= ell;

    // Sparse storage: column major (CSC, Eigen's default) for M, which is factorized by the sparse solvers;
    // row major (CSR) for K, which is only used in the product K q.
    using SpMat = Eigen::SparseMatrix<double, Eigen::ColMajor>;
    using SpMatRow = Eigen::SparseMatrix<double, Eigen::RowMajor>;

    // Assembly with triplets (row, column, value): every element adds Me and Ke at its two nodes.
    // Element e connects the nodes e and e+1 (0 and Ne are fixed, free node j has index j-1).
    // Entries with the same (row, column) are summed by setFromTriplets.
    std::vector<Eigen::Triplet<double>> trip_M, trip_K;
    for (int e = 0; e < Ne; ++e) {
        const Eigen::Vector2i idx(e - 1, e);  // free-node indices of the two nodes (-1 or n: fixed)
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                if (idx(a) < 0 || idx(a) >= n || idx(b) < 0 || idx(b) >= n) continue;  // fixed node
                // TODO (gap 5): add the entries of Me and Ke as triplets
                // ===== BEGIN SOLUTION (gap 5) =====
                trip_M.emplace_back(idx(a), idx(b), Me(a, b));
                trip_K.emplace_back(idx(a), idx(b), Ke(a, b));
                // ===== END SOLUTION (gap 5) =====
            }
        }
    }
    SpMat M_sparse(n, n);
    SpMatRow K_sparse(n, n);
    M_sparse.setFromTriplets(trip_M.begin(), trip_M.end());
    K_sparse.setFromTriplets(trip_K.begin(), trip_K.end());
    const Mat M = Mat(M_sparse), K = Mat(K_sparse);  // dense copies for the dense variants and the eigensolver
    std::cout << "M: " << n << " x " << n << " with " << M_sparse.nonZeros() << " nonzeros (dense: " << n * n << ")\n";

    // How much does the storage order matter for K q? Measure it.
    {
        const SpMat K_col = K_sparse;  // the same matrix, column major
        const Vec q = Vec::Random(n);
        Vec y(n);
        const int reps = std::max(100, 20000000 / static_cast<int>(K_sparse.nonZeros()));
        auto time_ms = [&](auto&& A) {
            const auto start = std::chrono::steady_clock::now();
            for (int r = 0; r < reps; ++r) y.noalias() = A * q;
            return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        };
        const double t_row = time_ms(K_sparse), t_col = time_ms(K_col), t_dense = time_ms(K);
        std::cout << reps << " products K q: row major " << t_row << " ms, column major " << t_col
                  << " ms, dense " << t_dense << " ms\n";
    }

    // mechanical system  qdot = u,  M udot = k(t, q, u) = -K q   (sparse matrix-vector product)
    // TODO (gap 6): the force k(t, q, u) = -K q, with the sparse K
    // ===== BEGIN SOLUTION (gap 6) =====
    Force k = [K_sparse](double, const Vec& q, const Vec&) -> Vec { return -(K_sparse * q); };
    // ===== END SOLUTION (gap 6) =====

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
    struct Variant { std::string name; Rhs rhs; };
    const std::vector<Variant> variants = {
        {"LU every evaluation", mechanical([M](double, const Vec&) { return M; }, k)},
        {"Cholesky once", mechanical_constant(M, k)},
        {"sparse LDLT once", mechanical_sparse(M_sparse, k)},
        {"sparse LU once", mechanical_sparse<Eigen::SparseLU<SpMat>>(M_sparse, k)}};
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
