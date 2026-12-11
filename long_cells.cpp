// Global continuation of the shifted two-row state. Coordinates are the
// inverse aspect k, horizontal phase x, and near row spacing d in short-edge units.
#include "lattice_bounds.hpp"

#include <cfenv>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <utility>

constexpr double max_k = 239. / 512;
constexpr double left_x = 5. / 16;
constexpr double low_d = 3. / 4;
constexpr double high_d = 17. / 16;

// For k=0 only n=0 remains. If k varies over a box containing zero,
// multiply both coordinates of a remote row by k before taking a reciprocal.
Sums row_sums(I k, I x, I d, bool background, bool derivatives, Axis axis) {
    Sums result{};
    const bool direct = k.lo > 0;
    const I height = direct ? reciprocal(k) : I(0);
    for (int n = -cutoff; n <= cutoff; ++n) {
        if (n != 0 && k.hi == 0)
            continue;
        const bool scaled = n != 0 && !direct;
        const I scale = scaled ? k : I(1);
        const I scale2 = squared(scale);
        const I vertical = n == 0 ? d : (scaled ? I(n) + k * d : I(n) * height + d);
        const I vertical2 = squared(vertical);
        for (int m = -cutoff; m <= cutoff; ++m) {
            if (background && m == 0 && n == 0)
                continue;
            I horizontal = I(m) + x;
            if (scaled)
                horizontal = scale * horizontal;
            I horizontal2 = squared(horizontal);
            I inv_q = reciprocal(horizontal2 + vertical2);
            I inv = scaled ? scale2 * inv_q : inv_q;
            I f = squared(inv) * inv;
            I u = squared(f);
            result[0].t = result[0].t + f;
            result[1].t = result[1].t + u;
            if (!derivatives)
                continue;
            const I z = axis == Axis::x ? horizontal : vertical;
            const I z2 = axis == Axis::x ? horizontal2 : vertical2;
            I part = z2 * inv_q;
            part.lo = std::max(0., part.lo);
            part.hi = std::min(1., part.hi);
            const I z_over_q = scaled ? scale * z * inv_q : z * inv_q;
            for (int j = 0; j < 2; ++j) {
                const int p = j == 0 ? 3 : 6;
                const I term = j == 0 ? f : u;
                result[j].first = result[j].first - I(2 * p) * z_over_q * term;
                result[j].second =
                    result[j].second + I(2 * p) * inv * term * (I(2 * (p + 1)) * part - I(1));
            }
        }
    }
    for (int j = 0; j < 2; ++j) {
        int p = j == 0 ? 3 : 6;
        Jet &s = result[j];
        s.t = s.t + I(0, tails[2 * p]);
        if (!derivatives)
            continue;
        s.first = s.first + sym((I(2 * p) * tails[2 * p + 1]).hi);
        s.second = s.second + sym((I(2 * p * (2 * p + 1)) * tails[2 * p + 2]).hi);
        if ((axis == Axis::x && x.lo == x.hi && (x.lo == 0 || x.lo == .5)) ||
            (axis == Axis::y && d.lo == 0 && d.hi == 0))
            s.first = I(0);
    }
    return result;
}

struct Reference {
    Sums background;
    double trial_lower;
};
std::map<std::pair<double, double>, Reference> refs;
const Reference &reference(I k) {
    const auto key = std::make_pair(k.lo, k.hi);
    const auto it = refs.find(key);
    if (it != refs.end())
        return it->second;
    Reference r{row_sums(k, 0, 0, true, false, Axis::x), 4};
    for (double d : {.875, .9375, 1., 1.03125}) {
        auto s = row_sums(k, .5, d, false, false, Axis::x);
        for (int j = 0; j < 2; ++j)
            s[j].t = s[j].t + r.background[j].t;
        r.trial_lower = std::max(r.trial_lower, ratio(s).lo);
    }
    return refs.emplace(key, r).first->second;
}
Sums total(I k, I x, I d, bool derivatives, Axis axis) {
    auto s = row_sums(k, x, d, false, derivatives, axis);
    const auto &base = reference(k).background;
    for (int j = 0; j < 2; ++j)
        s[j].t = s[j].t + base[j].t;
    return s;
}

struct Box {
    I k, x, d;
};
enum class Test { outside, horizontal, vertical };
struct Stats {
    std::uint64_t leaves = 0;
    int depth = 0;
};

bool accepted(Box z, Test test) {
    if ((z.k * z.d).lo > .5)
        return true;
    if (test == Test::horizontal) {
        const auto s = total(z.k, z.x, z.d, true, Axis::x);
        return slope(s).hi < 0 || slope_prime(s).lo > 0;
    }
    if (test == Test::vertical) {
        const auto s = total(z.k, z.x, z.d, true, Axis::y);
        const I w = slope(s);
        return w.hi < 0 || w.lo > 0 || slope_prime(s).lo > 0;
    }
    if (ratio(total(z.k, z.x, z.d, false, Axis::x)).hi < reference(z.k).trial_lower)
        return true;
    for (Axis axis : {Axis::y, Axis::x}) {
        const auto s = total(z.k, z.x, z.d, true, axis);
        const I w = slope(s);
        if (w.lo > 0 || w.hi < 0 || slope_prime(s).hi < 0)
            return true;
    }
    return false;
}
void cover(Box z, Test test, Stats &stats, int depth = 0) {
    if (accepted(z, test)) {
        ++stats.leaves;
        stats.depth = std::max(stats.depth, depth);
        return;
    }
    const double wk = 3 * (z.k.hi - z.k.lo), wx = z.x.hi - z.x.lo, wd = z.d.hi - z.d.lo;
    Box other = z;
    I *left = &z.k, *right = &other.k;
    if (wx >= wk && wx >= wd) {
        left = &z.x;
        right = &other.x;
    } else if (wd >= wk) {
        left = &z.d;
        right = &other.d;
    }
    const double mid = (left->lo + left->hi) / 2;
    if (depth >= 70 || !(left->lo < mid && mid < left->hi)) {
        std::cerr << std::setprecision(17) << "Unresolved k, x, d: " << z.k.lo << " " << z.k.hi
                  << " " << z.x.lo << " " << z.x.hi << " " << z.d.lo << " " << z.d.hi << std::endl;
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
    int n = argc > 1 ? std::stoi(argv[1]) : 8;
    if (n < 4 || n > 64)
        throw std::runtime_error("expected cutoff from 4 to 64");
    set_cutoff(n);
    I b3 = I(10) * (I(1) + power(I(8) * reciprocal(7), 6));
    if (!(squared(I(1) + power(I(1. / 32), 3) * b3).hi < 2))
        throw std::runtime_error("collision bound");
    // Two row families lie at least j*d away, one on each side in the
    // counting bound. The same-row contribution is at most 2*(1+1/5).
    I zeta6 = I(1) + reciprocal(5), zeta5 = I(1) + reciprocal(4);
    I far_t = I(2) * zeta6 + I(4) * zeta6 * I(1. / 64) + I(24) * reciprocal(5) * zeta5 * I(1. / 32);
    if (!(squared(far_t).hi < 8))
        throw std::runtime_error("separated rows");
    if (!((I(3) * squared(I(max_k))).hi < 1 &&
          squared(reciprocal(I(max_k))).hi < 147. / 32))
        throw std::runtime_error("four-neighbor trial or overlap with the bifurcation certificate");
    if (!((I(max_k) * I(high_d)).hi < .5))
        throw std::runtime_error("core crosses a symmetry line");
    auto run = [](const char *name, Test test, I x, I d) {
        Stats s;
        cover({{0, max_k}, x, d}, test, s);
        std::cout << name << ": " << s.leaves << " closed boxes, depth " << s.depth << std::endl;
    };
    run("Positive derivative at every vertical stationary point in the core", Test::vertical, .5,
        {low_d, high_d});
    run("Horizontal minimum at half a period in the core", Test::horizontal, {left_x, .5},
        {low_d, high_d});
    run("Lower left", Test::outside, {0, .125}, {.125, low_d});
    run("Lower right", Test::outside, {.125, .5}, {0, low_d});
    run("Left of the core", Test::outside, {0, left_x}, {low_d, high_d});
    run("Above the core", Test::outside, {0, .5}, {high_d, 2});
    return 0;
}
