#pragma once
#include <Eigen/Dense>
#include <functional>

namespace rk {

using Vec = Eigen::VectorXd;  // state vector x in R^n
using Mat = Eigen::MatrixXd;  // dense matrix

// Right-hand side f(t, x) of the ODE  xdot = f(t, x).
using Rhs = std::function<Vec(double, const Vec&)>;

}  // namespace rk
