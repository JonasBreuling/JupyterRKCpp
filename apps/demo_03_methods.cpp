#include "rk/explicit_rk.hpp"
#include "rk/io.hpp"

using namespace rk;

int main() {
    Rhs oscillator = [](double, const Vec& x) -> Vec {
        Vec xdot(2);
        xdot << x(1), -x(0);
        return xdot;
    };
    Vec x0(2);
    x0 << 1.0, 0.0;
    for (const ButcherTableau& tab : {explicit_euler(), heun(), rk4()}) {
        const FixedStepResult r = integrate_fixed(oscillator, tab, 0.0, 20.0, x0, 40);
        write_csv("demo_03_" + tab.name + ".csv", r.t, r.x, {"q", "u"});
    }
    return 0;
}
