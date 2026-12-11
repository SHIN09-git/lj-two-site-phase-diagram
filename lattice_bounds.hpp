// Outward-rounded lattice sums shared by the two continuous parameter certificates.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

struct I {
    double lo, hi;
    I(double x = 0) : lo(x), hi(x) {}
    I(double l, double h) : lo(l), hi(h) {}
};

inline const double inf = std::numeric_limits<double>::infinity();
inline double down(double x) {
    return std::nextafter(x, -inf);
}
inline double up(double x) {
    return std::nextafter(x, inf);
}
inline I operator+(I a, I b) {
    return {down(a.lo + b.lo), up(a.hi + b.hi)};
}
inline I operator-(I a, I b) {
    return {down(a.lo - b.hi), up(a.hi - b.lo)};
}
inline I operator*(I a, I b) {
    if (a.lo >= 0) {
        if (b.lo >= 0)
            return {down(a.lo * b.lo), up(a.hi * b.hi)};
        if (b.hi <= 0)
            return {down(a.hi * b.lo), up(a.lo * b.hi)};
        return {down(a.hi * b.lo), up(a.hi * b.hi)};
    }
    if (a.hi <= 0) {
        if (b.lo >= 0)
            return {down(a.lo * b.hi), up(a.hi * b.lo)};
        if (b.hi <= 0)
            return {down(a.hi * b.hi), up(a.lo * b.lo)};
        return {down(a.lo * b.hi), up(a.lo * b.lo)};
    }
    if (b.lo >= 0)
        return {down(a.lo * b.hi), up(a.hi * b.hi)};
    if (b.hi <= 0)
        return {down(a.hi * b.lo), up(a.lo * b.lo)};
    return {down(std::min(a.lo * b.hi, a.hi * b.lo)), up(std::max(a.lo * b.lo, a.hi * b.hi))};
}
inline I squared(I a) {
    double near = a.lo >= 0 ? a.lo : (a.hi <= 0 ? -a.hi : 0);
    double far = std::max(std::abs(a.lo), std::abs(a.hi));
    return {near == 0 ? 0 : down(near * near), up(far * far)};
}
inline I reciprocal(I a) {
    if (!(a.lo > 0))
        throw std::runtime_error("nonpositive denominator");
    return {down(1 / a.hi), up(1 / a.lo)};
}
inline I power(I a, int n) {
    I p(1);
    while (n) {
        if (n % 2)
            p = p * a;
        n /= 2;
        if (n)
            a = squared(a);
    }
    return p;
}

// At every cutoff, truncate both index squares and enclose the omitted rings.
inline int cutoff = 6;
inline std::array<double, 20> tails;
inline void set_cutoff(int n) {
    cutoff = n;
    for (int s = 6; s <= 16; ++s) {
        I scale = I(2 * (n + 1)) * reciprocal(2 * n + 1);
        tails[s] = (I(8) * reciprocal(s - 2) * power(scale, s) * power(reciprocal(n), s - 2)).hi;
    }
}
inline I sym(double r) {
    return {-r, r};
}

struct Jet {
    I t, first, second, third, fourth, db, db_second;
};
using Sums = std::array<Jet, 2>; // p=3 and p=6
enum class Need { value, second, fourth, parameter };
enum class Axis { x, y };

inline I ratio(const Sums &s) {
    return squared(s[0].t) * reciprocal(s[1].t);
}
inline I slope(const Sums &s) {
    const auto &t = s[0], &u = s[1];
    return u.first * t.t - I(2) * t.first * u.t;
}
inline I slope_prime(const Sums &s) {
    const auto &t = s[0], &u = s[1];
    return u.second * t.t - u.first * t.first - I(2) * u.t * t.second;
}
