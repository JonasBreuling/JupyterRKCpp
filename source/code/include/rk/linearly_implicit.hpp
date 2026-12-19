#pragma once
#include <memory>
#include <stdexcept>
#include <Eigen/Sparse>
#include "rk/types.hpp"

namespace rk {

using MassMatrix = std::function<Mat(double, const Vec&)>;

// M(t, x) xdot = h(t, x)  ->  f(t, x) = M(t, x)^{-1} h(t, x): one LU factorization and solve per evaluation.
inline Rhs linearly_implicit(MassMatrix M, Rhs h) {
    return [M, h](double t, const Vec& x) -> Vec {
        // BEGIN SOLUTION
        return M(t, x).partialPivLu().solve(h(t, x));
        // END SOLUTION
        //S // TODO (gap 1)
        //S return h(t, x);  // wrong on purpose: replace this line
    };
}

// Constant symmetric positive definite M: Cholesky factorization once, only solves afterwards.
inline Rhs linearly_implicit_constant(const Mat& M, Rhs h) {
    auto llt = std::make_shared<const Eigen::LLT<Mat>>(M);
    if (llt->info() != Eigen::Success) throw std::runtime_error("M is not symmetric positive definite");
    return [llt, h](double t, const Vec& x) -> Vec {
        // BEGIN SOLUTION
        return llt->solve(h(t, x));
        // END SOLUTION
        //S // TODO (gap 2)
        //S return h(t, x);  // wrong on purpose: replace this line
    };
}

// Constant sparse SPD M: sparse LDL^T factorization once.
inline Rhs linearly_implicit_sparse(const Eigen::SparseMatrix<double>& M, Rhs h) {
    auto ldlt = std::make_shared<Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>>>(M);
    if (ldlt->info() != Eigen::Success) throw std::runtime_error("M is not symmetric positive definite");
    return [ldlt, h](double t, const Vec& x) -> Vec { return ldlt->solve(h(t, x)); };
}

}  // namespace rk
