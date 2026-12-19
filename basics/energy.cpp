#include "energy.hpp"

// Energy E = 1/2 m u^2 + 1/2 k q^2 of the harmonic oscillator.
double energy(double q, double u, double m, double k) {
    // TODO (gap 2): return the energy
    // ===== BEGIN SOLUTION (gap 2) =====
    return 0.5 * m * u * u + 0.5 * k * q * q;
    // ===== END SOLUTION (gap 2) =====
}
