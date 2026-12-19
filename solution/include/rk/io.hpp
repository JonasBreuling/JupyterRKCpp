#pragma once
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>
#include "rk/types.hpp"

namespace rk {

// Write t and the components of x to a CSV file. Header "t,x0,x1,..." unless names are given.
inline void write_csv(const std::string& filename, const std::vector<double>& t,
                      const std::vector<Vec>& x, const std::vector<std::string>& names = {}) {
    std::ofstream out(filename);
    if (!out) throw std::runtime_error("cannot open " + filename);
    out << std::setprecision(16) << "t";
    const int n = x.empty() ? 0 : static_cast<int>(x[0].size());
    for (int i = 0; i < n; ++i) {
        out << ',' << (i < static_cast<int>(names.size()) ? names[i] : "x" + std::to_string(i));
    }
    out << '\n';
    for (std::size_t k = 0; k < t.size(); ++k) {
        out << t[k];
        for (int i = 0; i < n; ++i) out << ',' << x[k](i);
        out << '\n';
    }
}

}  // namespace rk
