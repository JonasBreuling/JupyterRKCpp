#include <cmath>
#include <iostream>
#include "rk/check.hpp"
#include "rk/ode.hpp"

using namespace rk;
using namespace rk::check;

// Residuals of the order conditions up to order 4 for weights b.
// Index k = 0: order 1, 1: order 2, 2-3: order 3, 4-7: order 4.
Vec order_conditions(const Vec& b, const Mat& A, const Vec& c) {
    Vec res(8);
    res(0) = b.sum() - 1.0;
    res(1) = b.dot(c) - 1.0 / 2;
    // BEGIN SOLUTION
    const Vec c2 = c.array().square().matrix();
    const Vec c3 = c.array().cube().matrix();
    res(2) = b.dot(c2) - 1.0 / 3;
    res(3) = b.dot(A * c) - 1.0 / 6;
    res(4) = b.dot(c3) - 1.0 / 4;
    res(5) = b.dot(c.cwiseProduct(A * c)) - 1.0 / 8;
    res(6) = b.dot(A * c2) - 1.0 / 12;
    res(7) = b.dot(A * A * c) - 1.0 / 24;
    // END SOLUTION
    //S // TODO (gap 3): residuals of the two order-3 and the four order-4 conditions
    //S res.tail(6).setConstant(1.0);
    return res;
}

// number of conditions that belong to order <= p (1, 2, 4, 8 for p = 1, 2, 3, 4)
int n_conditions(int p) { return p == 1 ? 1 : p == 2 ? 2 : p == 3 ? 4 : 8; }

int main() {
    for (const ButcherTableau& tab : {bogacki_shampine(), dormand_prince()}) {
        std::cout << tab.name << ":\n";
        expect_near((tab.A.rowwise().sum() - tab.c).norm(), 0.0, 1e-14, "sum_j a_ij = c_i");
        expect_near((tab.A.row(tab.stages() - 1).transpose() - tab.b).norm(), 0.0, 0.0, "FSAL: last row of A = b");
        const Vec rb = order_conditions(tab.b, tab.A, tab.c);
        const Vec rbh = order_conditions(tab.b_hat, tab.A, tab.c);
        const int nb = n_conditions(std::min(tab.p, 4)), nbh = n_conditions(tab.p_hat);
        expect(rb.head(nb).cwiseAbs().maxCoeff() < 1e-14, "b satisfies the conditions up to order " + std::to_string(std::min(tab.p, 4)));
        expect(rbh.head(nbh).cwiseAbs().maxCoeff() < 1e-14, "b_hat satisfies the conditions up to order " + std::to_string(tab.p_hat));
        expect(rbh.cwiseAbs().maxCoeff() > 1e-6 || nbh == 8, "b_hat violates a condition of order p_hat + 1");
    }
    Rhs osc = [](double, const Vec& x) -> Vec { Vec d(2); d << x(1), -x(0); return d; };
    const Solution sol = ode45(osc, 0.0, 10.0, Vec::Unit(2, 0));
    expect(sol.success && sol.n_eval == 2 + 6 * (sol.n_accepted + sol.n_rejected), "ode45 runs, 6 evaluations per step");
    expect(std::abs(sol.x.back()(0) - std::cos(10.0)) < 1e-2, "ode45 on the oscillator");
    return summary();
}
