#pragma once
#include <stdexcept>
#include <Eigen/Sparse>
#include "rk/types.hpp"

namespace rk {

// Solve  M udot = h + W lambda,  W^T udot = -zeta  for (udot, lambda).
// Written with y = (udot, -lambda), the matrix is symmetric:
//     [ M    W ] [  udot   ]   [  h    ]
//     [ W^T  0 ] [ -lambda ] = [ -zeta ]
// With u first and lambda last, LDL^T exists without pivoting (natural ordering): the first pivots are
// those of the positive definite M, the last ones those of the negative definite Schur complement -W^T M^{-1} W.
// Returns the stacked vector (udot, lambda).
inline Vec saddle_point_solve(const Mat& M, const Mat& W, const Vec& h, const Vec& zeta) {
    const Eigen::Index nq = M.rows(), nl = W.cols();
    Mat B = Mat::Zero(nq + nl, nq + nl);
    Vec r(nq + nl);
    // TODO (gap 1): fill the symmetric matrix B and the right-hand side r
    // ===== BEGIN SOLUTION (gap 1) =====
    B.topLeftCorner(nq, nq) = M;
    B.topRightCorner(nq, nl) = W;
    B.bottomLeftCorner(nl, nq) = W.transpose();
    r << h, -zeta;
    // ===== END SOLUTION (gap 1) =====
    using SpMat = Eigen::SparseMatrix<double>;
    Eigen::SimplicialLDLT<SpMat, Eigen::Lower, Eigen::NaturalOrdering<SpMat::StorageIndex>> ldlt(B.sparseView());
    if (ldlt.info() != Eigen::Success) throw std::runtime_error("LDL^T of the saddle-point matrix failed");
    Vec y = ldlt.solve(r);
    y.tail(nl) *= -1.0;  // -lambda -> lambda
    return y;
}

}  // namespace rk
