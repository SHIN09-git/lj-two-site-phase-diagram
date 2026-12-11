// Lattice sums for a sheared basis and Taylor coefficients in the two displacements.
#pragma once
#include "lattice_bounds.hpp"
#include <cstdint>

namespace shear {

// The three successive coordinate charts of the continuation to the long-edge midpoint.
constexpr double edge_start = 4579. / 2048, regular_start = 289. / 128, midpoint_start = 369. / 128,
                 edge_end = 741. / 256;
// In the (a2-3*a1, -a1) basis use lambda=cot(theta/2)^2/36 as the parameter.
constexpr int strip_basis = 4;
constexpr double strip_start = 1589. / 1024, strip_turn = 69. / 16, strip_end = 35. / 8;
constexpr double strip_radius = 1. / 32;
constexpr double bridge_end = 71. / 16, bridge_radius_u = 1. / 16;
constexpr int order_max = 5;
struct Poly {
    I c[order_max + 1][order_max + 1]{};
    I &at(int i, int j) { return c[i][j]; }
    I at(int i, int j) const { return c[i][j]; }
};
using Pair = std::array<Poly, 2>;

inline I negate(I a) { return {-a.hi, -a.lo}; }
inline double mid(I a) { return (a.lo + a.hi) * .5; }
inline double width(I a) { return a.hi - a.lo; }
inline bool excludes(I a) { return a.lo > 0 || a.hi < 0; }
inline double absmax(I a) { return std::max(std::abs(a.lo), std::abs(a.hi)); }
inline I intersect(I a, I b) {
    I c{std::max(a.lo, b.lo), std::min(a.hi, b.hi)};
    if (c.lo > c.hi)
        throw std::runtime_error("inconsistent enclosures");
    return c;
}
inline long long choose(int n, int k) {
    long long v = 1;
    for (int j = 1; j <= k; j++)
        v = v * (n - j + 1) / j;
    return v;
}

struct Model {
    int k, n;
    I g, t, h2, length2, ring_stretch;
    Pair bg{};
    double tail[2][order_max + 1][order_max + 1]{};
    Model(int basis, int limit, I parameter)
        : k(basis), n(limit), g(parameter), t(k == strip_basis ? reciprocal(6) : g - I(k)),
          h2(k == strip_basis ? g : I(9) - squared(g)),
          length2(k == strip_basis ? g + squared(t) : I(9 + k * k) - I(2 * k) * g) {
        if (k == strip_basis && !(strip_start <= g.lo && g.hi <= bridge_end))
            throw std::runtime_error("outside the fixed-shear continuation");
        if (h2.lo < 9. / 16 || absmax(t) > .501 || (I(31) * h2 - I(225) * squared(t)).lo <= 0 ||
            length2.hi > 16 || n < 3)
            throw std::runtime_error("basis outside tail bounds");
        // r>=15|X|/16 and r>=h|Y|. On each omitted ring, at least
        // one of |X|,|Y| is >=j for all fractional shifts in [0,1]^2.
        ring_stretch = h2.lo >= 225. / 256 ? I(16) * reciprocal(15) : I(4) * reciprocal(3);
        for (int l = 0; l < 2; l++) {
            int p = l == 0 ? 3 : 6;
            for (int d = 0; d <= order_max; d++) {
                int e = 2 * p + d;
                I h = ring(e);
                for (int j = 0; j <= d; j++)
                    tail[l][d - j][j] =
                        (h * I(choose(2 * p + d - 1, d)) * I(choose(d, j)) * power(I(4), j)).hi;
            }
        }
        bg = sum(0, 0, 0, true);
    }

    I ring(int e) const {
        return power(ring_stretch, e) * (I(8) + I(4) * reciprocal(n)) *
               power(reciprocal(n - 1), e - 2) * reciprocal(e - 2);
    }

    Pair sum(I u, I v, int order, bool background = false) const {
        Pair a{};
        for (int row = -n; row < n; row++) {
            I y = I(row) + v;
            I ty = t * y, height = h2 * squared(y);
            for (int col = -n; col < n; col++) {
                if (background && col == 0 && row == 0)
                    continue;
                I x = I(col) + u, qx = x + ty;
                I denominator = squared(qx) + height;
                denominator.lo = std::max(denominator.lo, (I(225. / 256) * squared(x)).lo);
                I inv = reciprocal(denominator);
                I qy = t * qx + h2 * y;
                I f3 = squared(inv) * inv;
                for (int l = 0; l < 2; l++) {
                    int p = l == 0 ? 3 : 6;
                    if (order <= 2) {
                        auto &z = a[l];
                        I f = l == 0 ? f3 : squared(f3);
                        z.at(0, 0) = z.at(0, 0) + f;
                        if (!order)
                            continue;
                        I pf = I(p) * f * inv;
                        z.at(1, 0) = z.at(1, 0) - I(2) * pf * qx;
                        z.at(0, 1) = z.at(0, 1) - I(2) * pf * qy;
                        if (order == 1)
                            continue;
                        I factor = I(2 * (p + 1)) * inv;
                        z.at(2, 0) = z.at(2, 0) + pf * (factor * squared(qx) - I(1));
                        z.at(1, 1) = z.at(1, 1) + I(2) * pf * (factor * qx * qy - t);
                        z.at(0, 2) = z.at(0, 2) + pf * (factor * squared(qy) - length2);
                        continue;
                    }
                    Poly f;
                    f.at(0, 0) = l == 0 ? f3 : squared(f3);
                    a[l].at(0, 0) = a[l].at(0, 0) + f.at(0, 0);
                    for (int d = 1; d <= order; d++)
                        for (int j = 0; j <= d; j++) {
                            int i = d - j;
                            I first(0), second(0);
                            if (i)
                                first = qx * f.at(i - 1, j);
                            if (j)
                                first = first + qy * f.at(i, j - 1);
                            if (i >= 2)
                                second = f.at(i - 2, j);
                            if (i && j)
                                second = second + I(2) * t * f.at(i - 1, j - 1);
                            if (j >= 2)
                                second = second + length2 * f.at(i, j - 2);
                            I value = negate(inv) *
                                      (I(2 * (d + p - 1)) * first + I(d + 2 * (p - 1)) * second) *
                                      reciprocal(I(d));
                            f.at(i, j) = value;
                            a[l].at(i, j) = a[l].at(i, j) + value;
                        }
                }
            }
        }
        for (int l = 0; l < 2; l++)
            for (int d = 0; d <= order; d++)
                for (int j = 0; j <= d; j++) {
                    int i = d - j;
                    a[l].at(i, j) = a[l].at(i, j) + (d ? sym(tail[l][i][j]) : I(0, tail[l][0][0]));
                }
        return a;
    }

    // F=-T^2/U is twice the minimized per-atom energy, with identical minimizers.
    Poly energy(I u, I v, int order) const {
        Pair f = sum(u, v, order);
        for (int l = 0; l < 2; l++)
            f[l].at(0, 0) = f[l].at(0, 0) + bg[l].at(0, 0);
        const bool fixed = u.lo == u.hi && v.lo == v.hi && (u.lo == 0 || u.lo == .5 || u.lo == 1) &&
                           (v.lo == 0 || v.lo == .5 || v.lo == 1);
        Poly e;
        I inv = reciprocal(f[1].at(0, 0));
        if (order <= 2) {
            const auto &t0 = f[0], &u0 = f[1];
            I a = t0.at(0, 0) * inv;
            e.at(0, 0) = negate(a) * t0.at(0, 0);
            if (!order)
                return e;
            I dx(0), dy(0);
            if (!fixed) {
                dx = t0.at(1, 0) - a * u0.at(1, 0);
                dy = t0.at(0, 1) - a * u0.at(0, 1);
                e.at(1, 0) = negate(a) * (t0.at(1, 0) + dx);
                e.at(0, 1) = negate(a) * (t0.at(0, 1) + dy);
            }
            if (order == 2) {
                e.at(2, 0) = a * (a * u0.at(2, 0) - I(2) * t0.at(2, 0)) - inv * squared(dx);
                e.at(1, 1) = a * (a * u0.at(1, 1) - I(2) * t0.at(1, 1)) - I(2) * inv * dx * dy;
                e.at(0, 2) = a * (a * u0.at(0, 2) - I(2) * t0.at(0, 2)) - inv * squared(dy);
            }
            return e;
        }
        // Separate the affine part in the two sums. The constant multiplier
        // is arbitrary in this exact completion of the square.
        const I alpha(mid(f[0].at(0, 0) * inv));
        Poly delta, correction;
        for (int d = 0; d <= order; d++)
            for (int j = 0; j <= d; j++) {
                int i = d - j;
                if (fixed && d % 2) {
                    f[0].at(i, j) = f[1].at(i, j) = I(0);
                    continue;
                }
                delta.at(i, j) = f[0].at(i, j) - alpha * f[1].at(i, j);
                I s(0);
                for (int h = 0; h <= i; h++)
                    for (int k2 = 0; k2 <= j; k2++) {
                        s = s + delta.at(h, k2) * delta.at(i - h, j - k2);
                        if (h + k2)
                            s = s - f[1].at(h, k2) * correction.at(i - h, j - k2);
                    }
                correction.at(i, j) = s * inv;
                e.at(i, j) =
                    alpha * (alpha * f[1].at(i, j) - I(2) * f[0].at(i, j)) - correction.at(i, j);
            }
        return e;
    }
};

inline I ipow(I x, int n) { return n ? power(x, n) : I(1); }

// Spatial Taylor coefficients through degree d-1 at a point. The degree d
// coefficients enclose derivatives over the whole patch (Taylor's theorem).
struct Patch {
    I u, v;
    double x, y;
    int degree;
    Poly center, remainder;
    template <class Energy> Patch(const Energy &m, I a, I b, int d)
        : u(a), v(b), x(mid(a)), y(mid(b)), degree(d), center(m.energy(x, y, d - 1)),
          remainder(m.energy(a, b, d)) {}
    Patch(const Model &m, I a, I b, int d, double ax, double ay)
        : u(a), v(b), x(ax), y(ay), degree(d), center(m.energy(ax, ay, d - 1)),
          remainder(m.energy(a, b, d)) {}
    I coeff(I a, I b, int i, int j) const {
        I dx = a - I(x), dy = b - I(y);
        I xp[order_max + 1] = {I(1)}, yp[order_max + 1] = {I(1)};
        for (int h = 1; h <= degree - i - j; h++) {
            xp[h] = ipow(dx, h);
            yp[h] = ipow(dy, h);
        }
        I r(0);
        for (int d = i + j; d <= degree; d++)
            for (int l = j; l <= d - i; l++) {
                int k = d - l;
                I c = (d == degree ? remainder : center).at(k, l);
                r = r + c * I(choose(k, i) * choose(l, j)) * xp[k - i] * yp[l - j];
            }
        return r;
    }
};

} // namespace shear
