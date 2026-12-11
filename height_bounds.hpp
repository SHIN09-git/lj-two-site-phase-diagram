#pragma once
#include "shear_lattice.hpp"
#include <cfenv>
#include <iomanip>
#include <iostream>

namespace height {
using namespace shear;
// The first number is a strict lower bound on the rectangular critical height.
constexpr double low = 2 + 35. / 256, high = 2 + 5. / 32;
constexpr double max_shear = 1. / 16, radius = 1. / 16;

inline void check_arithmetic() {
    static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
    if (std::fegetround() != FE_TONEAREST)
        throw std::runtime_error("round-to-nearest required");
}
} // namespace height
