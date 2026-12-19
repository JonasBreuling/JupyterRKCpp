#include <cmath>
#include <iostream>
#include "rk/check.hpp"
#include "rk/types.hpp"

using namespace rk;
using namespace rk::check;

int main() {
    Mat A(2, 2);
    A << 2.0, 1.0,
         1.0, 3.0;
    Vec x(2);
    x << 1.0, -1.0;

    // TODO (gap 3): replace the three zero vectors / values
    // ===== BEGIN SOLUTION (gap 3) =====
    const Vec y = A * x;                      // matrix-vector product
    const double nx = x.norm();               // Euclidean norm of x
    const Vec z = A.partialPivLu().solve(x);  // solve A z = x
    // ===== END SOLUTION (gap 3) =====

    std::cout << "A =\n" << A << "\ny = " << y.transpose() << "\nz = " << z.transpose() << '\n';
    expect_near(y(0), 1.0, 1e-14, "y(0)");
    expect_near(y(1), -2.0, 1e-14, "y(1)");
    expect_near(nx, std::sqrt(2.0), 1e-14, "norm of x");
    expect_near((A * z - x).norm(), 0.0, 1e-14, "residual of A z = x");
    return summary();
}
