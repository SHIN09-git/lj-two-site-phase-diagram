// Continuous aspect ratios for the two-site rectangular Lennard-Jones problem.
// C++17, IEEE binary64. Compile without fast math or floating-point contraction.
#include "lattice_bounds.hpp"

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

Sums lattice(I b, I x, I y, bool background, Need need, Axis axis) {
    Sums sums{};
    I a = axis == Axis::x ? I(1) : b;
    for (int n = -cutoff; n <= cutoff; ++n) {
        I v = I(n) + y, v2 = squared(v), by2 = b * v2;
        for (int m = -cutoff; m <= cutoff; ++m) {
            if (background && m == 0 && n == 0)
                continue;
            I u = I(m) + x, u2 = squared(u);
            I inv = reciprocal(u2 + by2);
            I f3 = squared(inv) * inv;
            I f6 = squared(f3);
            I z = axis == Axis::x ? u : v;
            I dir2 = axis == Axis::x ? u2 : by2;
            I w;
            if (!background && need != Need::value) {
                w = dir2 * inv;
                // This fraction of the squared distance always lies in [0,1].
                w.lo = std::max(0., w.lo);
                w.hi = std::min(1., w.hi);
            }
            for (int j = 0; j < 2; ++j) {
                const int p = j == 0 ? 3 : 6;
                Jet &s = sums[j];
                I f = j == 0 ? f3 : f6;
                s.t = s.t + f;
                if (need == Need::value)
                    continue;
                I fi = f * inv;
                if (need == Need::parameter)
                    s.db = s.db - I(p) * v2 * fi;
                if (background)
                    continue;
                s.first = s.first - I(2 * p) * a * z * fi;
                s.second = s.second + I(2 * p) * a * fi * (I(2 * (p + 1)) * w - I(1));
                if (need == Need::parameter) {
                    // Only the y derivative is requested together with db.
                    s.db_second = s.db_second - I(p) * fi *
                                                    (I(2) - I(10 * (p + 1)) * w +
                                                     I(4 * (p + 1) * (p + 2)) * squared(w));
                }
                if (need == Need::fourth) {
                    I common = I(4 * p * (p + 1)) * squared(a) * fi * inv;
                    s.third = s.third + common * z * (I(3) - I(2 * (p + 2)) * w);
                    s.fourth = s.fourth + common * (I(3) - I(12 * (p + 2)) * w +
                                                    I(4 * (p + 2) * (p + 3)) * squared(w));
                }
            }
        }
    }
    for (int j = 0; j < 2; ++j) {
        int p = j == 0 ? 3 : 6;
        Jet &s = sums[j];
        s.t = s.t + I(0, tails[2 * p]);
        if (need == Need::value)
            continue;
        if (need == Need::parameter)
            s.db = s.db + I(-(I(p) * tails[2 * p]).hi, 0);
        if (background)
            continue;
        // All finite parameter checks have b<=9. The x direction has a=1.
        const int root_bound = axis == Axis::x ? 1 : 3;
        s.first = s.first + sym((I(2 * p * root_bound) * tails[2 * p + 1]).hi);
        s.second = s.second + sym((I(2 * p * (2 * p + 1)) * a * tails[2 * p + 2]).hi);
        if (need == Need::parameter)
            s.db_second =
                s.db_second +
                sym((I(p * (2 + 10 * (p + 1) + 4 * (p + 1) * (p + 2))) * tails[2 * p + 2]).hi);
        if (need == Need::fourth) {
            s.third =
                s.third +
                sym((I(4 * p * (p + 1) * root_bound * (2 * p + 1)) * a * tails[2 * p + 3]).hi);
            s.fourth =
                s.fourth + sym((I(4 * p * (p + 1) * (3 + 12 * (p + 2) + 4 * (p + 2) * (p + 3))) *
                                squared(a) * tails[2 * p + 4])
                                   .hi);
        }
    }
    return sums;
}

using Key = std::pair<double, double>;
struct Ref {
    Sums bg;
    I center_ratio;
};
std::map<Key, Ref> anchors;
const Ref &reference(I b) {
    Key k{b.lo, b.hi};
    auto found = anchors.find(k);
    if (found != anchors.end())
        return found->second;
    auto bg = lattice(b, 0, 0, true, Need::value, Axis::x);
    auto c = lattice(b, .5, .5, false, Need::value, Axis::x);
    for (int j = 0; j < 2; ++j)
        c[j].t = c[j].t + bg[j].t;
    return anchors.emplace(k, Ref{bg, ratio(c)}).first->second;
}
Sums total(I b, I x, I y, Need need, Axis axis) {
    auto s = lattice(b, x, y, false, need, axis);
    const auto &ref = reference(b);
    for (int j = 0; j < 2; ++j)
        s[j].t = s[j].t + ref.bg[j].t;
    if (need == Need::parameter) {
        auto bg = lattice(b, 0, 0, true, need, axis);
        for (int j = 0; j < 2; ++j)
            s[j].db = s[j].db + bg[j].db;
    }
    return s;
}
I slope_third(const Sums &s) {
    const auto &t = s[0], &u = s[1];
    return u.fourth * t.t + u.third * t.first - I(3) * u.second * t.second -
           I(5) * u.first * t.third - I(2) * u.t * t.fourth;
}
I curvature_db(const Sums &s) {
    const auto &t = s[0], &u = s[1];
    return u.db_second * t.t + u.second * t.db - I(2) * (t.db_second * u.t + t.second * u.db);
}

struct Box {
    I b, x, y;
};
enum class Test { outer, along_x, along_y, fourth_y, decreasing, unstable };
struct Stats {
    std::uint64_t leaves = 0, nodes = 0;
    int max_depth = 0;
};

bool passed(const Box &z, Test test) {
    if (test == Test::outer) {
        if (z.x.hi <= .125 && z.y.hi <= .125)
            return reference(z.b).center_ratio.lo > 2;
        auto s = total(z.b, z.x, z.y, Need::value, Axis::x);
        if (ratio(s).hi < reference(z.b).center_ratio.lo)
            return true;
        // A global minimum on the periodic displacement torus must be stationary.
        // Away from a reflection axis a nonzero first derivative can exclude a box.
        for (Axis axis : {Axis::y, Axis::x}) {
            I coord = axis == Axis::x ? z.x : z.y;
            if (coord.lo == 0 || coord.hi == .5)
                continue;
            I w = slope(total(z.b, z.x, z.y, Need::second, axis));
            if (w.lo > 0 || w.hi < 0)
                return true;
        }
        return false;
    }
    if (test == Test::along_x || test == Test::along_y) {
        Axis axis = test == Test::along_x ? Axis::x : Axis::y;
        auto s = total(z.b, z.x, z.y, Need::second, axis);
        // The slope is zero at 1/2. If it is nonnegative at an earlier
        // coordinate, it must be increasing there and cannot return to zero.
        return slope(s).hi < 0 || slope_prime(s).lo > 0;
    }
    if (test == Test::fourth_y)
        return slope_third(total(z.b, z.x, z.y, Need::fourth, Axis::y)).lo > 0;
    if (test == Test::unstable) {
        const auto s = total(z.b, .5, .5, Need::second, Axis::y);
        return (s[1].second * s[0].t - I(2) * s[0].second * s[1].t).hi < 0;
    }
    return curvature_db(total(z.b, z.x, z.y, Need::parameter, Axis::y)).hi < 0;
}
void cover(Box z, Test test, Stats &stats, int depth = 0) {
    ++stats.nodes;
    if (passed(z, test)) {
        ++stats.leaves;
        stats.max_depth = std::max(stats.max_depth, depth);
        return;
    }
    // Split the longest rescaled coordinate. Each pair of closed children
    // covers its parent, even when a representable midpoint is rounded.
    double wb = (z.b.hi - z.b.lo) / 8, wx = z.x.hi - z.x.lo, wy = z.y.hi - z.y.lo;
    Box other = z;
    I *left = &z.b, *right = &other.b;
    if (wx >= wb && wx >= wy) {
        left = &z.x;
        right = &other.x;
    } else if (wy >= wb) {
        left = &z.y;
        right = &other.y;
    }
    double mid = (left->lo + left->hi) / 2;
    if (depth >= 65 || !(left->lo < mid && mid < left->hi)) {
        std::cerr << "Unresolved b,x,y: " << std::setprecision(16) << z.b.lo << " " << z.b.hi << " "
                  << z.x.lo << " " << z.x.hi << " " << z.y.lo << " " << z.y.hi << std::endl;
        throw std::runtime_error("unresolved box");
    }
    left->hi = mid;
    right->lo = mid;
    cover(z, test, stats, depth + 1);
    cover(other, test, stats, depth + 1);
}

int main(int argc, char **argv) {
    static_assert(std::numeric_limits<double>::is_iec559 &&
                  std::numeric_limits<double>::digits == 53);
    if (std::fegetround() != FE_TONEAREST)
        throw std::runtime_error("round-to-nearest required");
    if (argc > 1) {
        int n = std::stoi(argv[1]);
        if (n < 4 || n > 64)
            throw std::runtime_error("expected cutoff from 4 to 64");
        set_cutoff(n);
    } else
        set_cutoff(6);
    const I all(1, 147. / 32), low(1, 4.5), high(4.5, 147. / 32);
    const double x0 = 5. / 16, y0 = 3. / 8;
    I background3 = I(10) * (I(1) + power(I(8) * reciprocal(7), 6));
    I q0 = (I(1) + I(all.hi)) * I(1. / 64);
    if (!(squared(I(1) + power(q0, 3) * background3).hi < 2))
        throw std::runtime_error("collision bound");
    const auto far = total(9, .5, .5, Need::value, Axis::x);
    if (!(far[0].t.hi < 2.5))
        throw std::runtime_error("long cells");
    // The independent integer verifier encloses the critical aspect in this interval.
    const I critical_h = I(21384052141., 21384052143.) * reciprocal(10000000000.);
    const I critical_b = squared(critical_h);
    const I k_b = curvature_db(total(critical_b, .5, .5, Need::parameter, Axis::y));
    const I w3 = slope_third(total(critical_b, .5, .5, Need::fourth, Axis::y));
    const I amplitude_squared = I(-12) * critical_h * k_b * reciprocal(w3);
    std::cout << "Squared displacement amplitude: " << std::setprecision(17) << amplitude_squared.lo
              << " " << amplitude_squared.hi << std::endl;
    auto run = [&](const char *name, Test test, Box z) {
        Stats s;
        cover(z, test, s);
        std::cout << name << "  " << s.leaves << " closed boxes, depth " << s.max_depth
                  << std::endl;
    };
    run("Decreasing central curvature numerator K", Test::decreasing, {high, .5, .5});
    run("Negative central curvature up to aspect 3", Test::unstable, {{high.hi, 9}, .5, .5});
    std::cout << "Aspect 3 upper bound for T3: " << std::setprecision(17) << far[0].t.hi
              << std::endl;
    run("Long direction near transition", Test::fourth_y, {high, .5, {y0, .5}});
    run("Long direction below transition", Test::along_y, {low, .5, {y0, .5}});
    run("Short direction", Test::along_x, {all, {x0, .5}, {y0, .5}});
    // The first two boxes put the collision square on exact split boundaries.
    run("Collision square", Test::outer, {all, {0, .125}, {0, .125}});
    run("Lower left strip", Test::outer, {all, {0, .125}, {.125, y0}});
    run("Lower remaining strip", Test::outer, {all, {.125, .5}, {0, y0}});
    run("Upper left strip", Test::outer, {all, {0, x0}, {y0, .5}});
    return 0;
}
