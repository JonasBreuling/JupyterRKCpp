#include <iostream>
#include "rk/ode.hpp"

using namespace rk;

int main() {
    Vec x0(2);
    x0 << 2.0, 0.0;
    for (double mu : {1.0, 10.0, 100.0, 1000.0}) {
        Rhs vdp = [mu](double, const Vec& x) -> Vec {
            Vec d(2);
            d << x(1), mu * (1 - x(0) * x(0)) * x(1) - x(0);
            return d;
        };
        const Solution s = ode45(vdp, 0.0, 20.0, x0);
        std::cout << "van der Pol mu = " << mu << ": " << s.n_accepted << " accepted, " << s.n_rejected
                  << " rejected, " << s.n_eval << " evaluations\n";
    }
    return 0;
}
