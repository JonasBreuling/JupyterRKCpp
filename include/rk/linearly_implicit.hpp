#pragma once
#include <memory>
#include <stdexcept>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include "rk/types.hpp"

namespace rk {

// ---- general linearly implicit system  M(t, x) xdot = k(t, x) ----------------------------

using MassMatrix = std::function<Mat(double, const Vec&)>;

// f(t, x) = M(t, x)^{-1} k(t, x): one LU factorization and solve per evaluation.
inline Rhs linearly_implicit(MassMatrix M, Rhs k) {
    return [M, k](double t, const Vec& x) -> Vec {
        // TODO (gap 1)
        // ===== BEGIN SOLUTION (gap 1) =====
        return M(t, x).partialPivLu().solve(k(t, x));
        // ===== END SOLUTION (gap 1) =====
    };
}

// ---- mechanical system  qdot = u,  M(t, q) udot = k(t, q, u),  x = (q, u) ------------------
// The kinematic equation qdot = u needs no linear solve: only M(t, q) (size nq) is factorized,
// never the block matrix diag(1, M).

using MechMassMatrix = std::function<Mat(double, const Vec& q)>;
using Force = std::function<Vec(double, const Vec& q, const Vec& u)>;

// M(t, q) depends on time and/or configuration: LU factorization and solve per evaluation.
inline Rhs mechanical(MechMassMatrix M, Force k) {
    return [M, k](double t, const Vec& x) -> Vec {
        const Eigen::Index nq = x.size() / 2;
        const Vec q = x.head(nq), u = x.tail(nq);
        Vec xdot(2 * nq);
        // TODO (gap 2): qdot = u and the solve M(t, q) udot = k(t, q, u)
        // ===== BEGIN SOLUTION (gap 2) =====
        xdot.head(nq) = u;
        xdot.tail(nq) = M(t, q).partialPivLu().solve(k(t, q, u));
        // ===== END SOLUTION (gap 2) =====
        return xdot;
    };
}

// Constant symmetric positive definite M: Cholesky factorization once, only solves afterwards.
inline Rhs mechanical_constant(const Mat& M, Force k) {
    auto llt = std::make_shared<const Eigen::LLT<Mat>>(M);
    if (llt->info() != Eigen::Success) throw std::runtime_error("M is not symmetric positive definite");
    return [llt, k](double t, const Vec& x) -> Vec {
        const Eigen::Index nq = x.size() / 2;
        const Vec q = x.head(nq), u = x.tail(nq);
        Vec xdot(2 * nq);
        // TODO (gap 3): as in gap 2, but with the factorization llt computed once
        // ===== BEGIN SOLUTION (gap 3) =====
        xdot.head(nq) = u;
        xdot.tail(nq) = llt->solve(k(t, q, u));
        // ===== END SOLUTION (gap 3) =====
        return xdot;
    };
}

// Constant sparse M: sparse factorization once, only solves afterwards.
// Solver: any Eigen sparse solver, e.g. Eigen::SimplicialLDLT (symmetric positive definite, default),
// Eigen::SimplicialLLT (SPD) or Eigen::SparseLU (general).
template <class Solver = Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>>>
inline Rhs mechanical_sparse(const Eigen::SparseMatrix<double>& M, Force k) {
    auto solver = std::make_shared<Solver>();
    solver->compute(M);  // analyzePattern + factorize
    if (solver->info() != Eigen::Success) throw std::runtime_error("sparse factorization of M failed");
    return [solver, k](double t, const Vec& x) -> Vec {
        const Eigen::Index nq = x.size() / 2;
        const Vec q = x.head(nq), u = x.tail(nq);
        Vec xdot(2 * nq);
        xdot.head(nq) = u;
        xdot.tail(nq) = solver->solve(k(t, q, u));
        return xdot;
    };
}

}  // namespace rk
