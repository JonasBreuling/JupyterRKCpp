#pragma once
#include <cmath>
#include <iostream>
#include <string>

// Tiny test helper used by the check programs in apps/:
// expect(condition, text), expect_near(a, b, tol, text), and summary() for the exit code of main.
namespace rk::check {

inline int& failures() {
    static int n = 0;
    return n;
}

inline bool expect(bool ok, const std::string& what) {
    std::cout << (ok ? "  ok    " : "  FAIL  ") << what << '\n';
    if (!ok) ++failures();
    return ok;
}

// |a - b| <= tol, printed with both values so you can see how far off you are
inline bool expect_near(double a, double b, double tol, const std::string& what) {
    const bool ok = std::abs(a - b) <= tol;  // false for NaN, too
    std::cout << (ok ? "  ok    " : "  FAIL  ") << what << "  (got " << a << ", expected " << b
              << ", tol " << tol << ")\n";
    if (!ok) ++failures();
    return ok;
}

inline int summary() {
    if (failures() == 0) {
        std::cout << "CHECK PASSED\n";
        return 0;
    }
    std::cout << "CHECK FAILED (" << failures() << " failed)\n";
    return 1;
}

}  // namespace rk::check
