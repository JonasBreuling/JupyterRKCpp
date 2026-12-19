#pragma once
#include "rk/types.hpp"

namespace rk {

// Solve [M -W; W^T 0] (udot, lambda) = (h, -zeta). Returns the stacked vector (udot, lambda).
inline Vec saddle_point_solve(const Mat& M, const Mat& W, const Vec& h, const Vec& zeta) {
    const Eigen::Index nq = M.rows(), nl = W.cols();
    Mat B = Mat::Zero(nq + nl, nq + nl);
    Vec r(nq + nl);
    // BEGIN SOLUTION
    B.topLeftCorner(nq, nq) = M;
    B.topRightCorner(nq, nl) = -W;
    B.bottomLeftCorner(nl, nq) = W.transpose();
    r << h, -zeta;
    // END SOLUTION
    //S // TODO (gap 1): fill B and r
    //S B.setIdentity();
    //S r.setZero();
    return B.partialPivLu().solve(r);
}

}  // namespace rk
