// Cartesian row sums for the uniform-height proof. The two closest translated
// rows are evaluated separately. All more distant rows have phase-independent
// enclosures, including their spatial derivatives.
#pragma once
#include "height_bounds.hpp"
#include <array>
#include <map>

namespace height {
struct Derivatives {
    I value, x, y, xx, xy, yy;
};
inline Derivatives operator+(const Derivatives &a, const Derivatives &b) {
    return {a.value + b.value, a.x + b.x, a.y + b.y, a.xx + b.xx, a.xy + b.xy, a.yy + b.yy};
}
inline Derivatives reflect_y(Derivatives a) {
    a.y = negate(a.y);
    a.xy = negate(a.xy);
    return a;
}
using Fields = std::array<Derivatives, 2>;
using Key = std::array<double, 4>;

constexpr int columns = 16;
inline I horizontal_tail(int s) {
    return I(2) * power(reciprocal(columns - 1), s - 1) * reciprocal(s - 1);
}

// Derivatives through order three at the midpoint and a common absolute bound
// on all fourth derivatives on the rectangle.
struct Cubic {
    I v, x, y, xx, xy, yy, xxx, xxy, xyy, yyy;
    double fourth = 0;
    void add(I X, I Y, I g, I f, I range, int p) {
        const I a = I(2 * p) * f * g, b = I(2 * p + 2) * a * g, c = I(2 * p + 4) * b * g;
        const I X2 = squared(X), Y2 = squared(Y);
        v = v + f;
        x = x - a * X;
        y = y - a * Y;
        xx = xx + b * X2 - a;
        xy = xy + b * X * Y;
        yy = yy + b * Y2 - a;
        xxx = xxx + X * (I(3) * b - c * X2);
        xxy = xxy + Y * (b - c * X2);
        xyy = xyy + X * (b - c * Y2);
        yyy = yyy + Y * (I(3) * b - c * Y2);
        fourth = up(fourth + range.hi);
    }
    void finish(int s) {
        v = v + I(0, horizontal_tail(s).hi);
        const I a = sym((I(s) * horizontal_tail(s + 1)).hi);
        const I b = sym((I(s * (s + 1)) * horizontal_tail(s + 2)).hi);
        const I c = sym((I(s * (s + 1) * (s + 2)) * horizontal_tail(s + 3)).hi);
        x = x + a;
        y = y + a;
        xx = xx + b;
        xy = xy + b;
        yy = yy + b;
        xxx = xxx + c;
        xxy = xxy + c;
        xyy = xyy + c;
        yyy = yyy + c;
        fourth = (I(s * (s + 1) * (s + 2) * (s + 3)) * (I(fourth) + horizontal_tail(s + 4))).hi;
    }
};

struct Row {
    Cubic t, u;
    I dx, dy, dist;
    Row(I a, I d) : dx(a - I(mid(a))), dy(d - I(mid(d))), dist(I(absmax(dx)) + I(absmax(dy))) {
        const I Y(mid(d));
        for (int m = -columns; m < columns; m++) {
            const I X = I(m) + I(mid(a));
            const I g = reciprocal(squared(X) + squared(Y)), f = g * squared(g);
            const I h = reciprocal(squared(I(m) + a) + squared(d)), b = squared(h), h4 = squared(b);
            t.add(X, Y, g, f, h4 * h, 3);
            u.add(X, Y, g, squared(f), squared(h4), 6);
        }
        t.finish(6);
        u.finish(12);
    }
    // Form the linear combination before the Taylor enclosure so that the
    // leading variations of U and T can cancel.
    Derivatives evaluate(I ct, I cu) const {
        const I v = ct * t.v + cu * u.v, x = ct * t.x + cu * u.x, y = ct * t.y + cu * u.y;
        const I xx = ct * t.xx + cu * u.xx, xy = ct * t.xy + cu * u.xy, yy = ct * t.yy + cu * u.yy;
        const I xxx = ct * t.xxx + cu * u.xxx, xxy = ct * t.xxy + cu * u.xxy;
        const I xyy = ct * t.xyy + cu * u.xyy, yyy = ct * t.yyy + cu * u.yyy;
        const I rest = I(absmax(ct)) * I(t.fourth) + I(absmax(cu)) * I(u.fourth);
        const I r2 = sym((rest * squared(dist) * I(.5)).hi);
        const I r1 = sym((rest * power(dist, 3) * reciprocal(6)).hi);
        const I r0 = sym((rest * power(dist, 4) * reciprocal(24)).hi);
        const I a = xxx * dx + xxy * dy, b = xxy * dx + xyy * dy, c = xyy * dx + yyy * dy;
        const I lx = xx * dx + xy * dy, ly = xy * dx + yy * dy;
        const I qx = I(.5) * (a * dx + b * dy), qy = I(.5) * (b * dx + c * dy);
        return {v + x * dx + y * dy + I(.5) * (lx * dx + ly * dy) +
                    reciprocal(3) * (qx * dx + qy * dy) + r0,
                x + lx + qx + r1,
                y + ly + qy + r1,
                xx + a + r2,
                xy + b + r2,
                yy + c + r2};
    }
};
inline const Row &row(I x, I y) {
    static std::map<Key, Row> cache;
    return cache.try_emplace(Key{x.lo, x.hi, y.lo, y.hi}, x, y).first->second;
}

// Bounds on the nonconstant Fourier modes for a row at distance at least D.
// The polynomial factors come from successive -d/dD /(2pD) derivatives
// of the Fourier transform of (x^2+D^2)^(-1).
const I pi = I(3141592653589793., 3141592653589794.) * reciprocal(1000000000000000.);
inline I integral_constant(int p) { return pi * (p == 3 ? I(3. / 8) : I(63. / 256)); }
struct FourierError {
    I val, first, second;
    FourierError(int p, int D2) {
        const I z = pi * I(D2), d = I(D2) * I(.5);
        I v(1), sum(1);
        for (int j = 1; j <= 42; j++) {
            v = v * z * reciprocal(j);
            sum = sum + v;
        }
        const I exponential = reciprocal(sum);
        const I poly = p == 3 ? I(1) + z + squared(z) * reciprocal(3)
                              : I(1) + z + I(4) * squared(z) * reciprocal(9) +
                                    power(z, 3) * reciprocal(9) + power(z, 4) * reciprocal(63) +
                                    power(z, 5) * reciprocal(945);
        const int s = 2 * p - 1;
        const I r = I(2) * pi + I(s) * reciprocal(d);
        const I factor = reciprocal(I(1) - I(1 << (p + 1)) * exponential);
        const I lead =
            I(2) * integral_constant(p) * power(reciprocal(d), s) * poly * exponential * factor;
        val = sym(lead.hi);
        first = sym((lead * r).hi);
        second = sym((lead * (squared(r) + I(s) * reciprocal(squared(d)))).hi);
    }
};
inline const FourierError &fourier(int p, double d) {
    static const FourierError table[][4] = {{{3, 4}, {3, 5}, {3, 6}, {3, 8}},
                                            {{6, 4}, {6, 5}, {6, 6}, {6, 8}}};
    return table[p == 6][d >= 4 ? 3 : (d >= 3 ? 2 : (d >= 2.5 ? 1 : 0))];
}
inline Derivatives distant(I d, int p) {
    if (d.lo < 2)
        throw std::runtime_error("near row in Fourier tail");
    const auto &e = fourier(p, d.lo);
    const int s = 2 * p - 1;
    const I inv = reciprocal(d), main = integral_constant(p) * power(inv, s);
    return {main + e.val, e.first,  negate(I(s) * inv * main) + e.first,
            e.second,     e.second, I(s * (s + 1)) * squared(inv) * main + e.second};
}
constexpr int remote = 4;
inline I far_tail(int s) {
    // For n>remote at distance >=2n, bound a complete row by two leading
    // terms and two monotone integrals, then sum over n.
    return I(2) * power(I(.5), s) * power(reciprocal(remote), s - 1) * reciprocal(s - 1) +
           I(2 * s) * reciprocal(s - 1) * power(I(.5), s - 1) * power(reciprocal(remote), s - 2) *
               reciprocal(s - 2);
}
inline Derivatives far_part(I d, I e, int p, bool unbounded) {
    const I h = I(std::max(low, (d + e).lo), (d + e).hi);
    I background(0);
    for (int m = 1; m <= columns; m++)
        background = background + I(2) * power(reciprocal(m), 2 * p);
    background = background + I(0, horizontal_tail(2 * p).hi);
    Derivatives z{};
    for (int n = 1; n <= remote; n++) {
        const I a = I(n) * h;
        background = background + I(2) * distant(a, p).value;
        z = z + distant(a + d, p) + reflect_y(distant(a + e, p));
    }
    if (unbounded)
        z = z + reflect_y(distant(e, p));
    const int s = 2 * p;
    z.value = z.value + background + I(0, (I(4) * far_tail(s)).hi);
    const I first = sym((I(2 * s) * far_tail(s + 1)).hi),
            second = sym((I(2 * s * (s + 1)) * far_tail(s + 2)).hi);
    z.x = z.x + first;
    z.y = z.y + first;
    z.xx = z.xx + second;
    z.xy = z.xy + second;
    z.yy = z.yy + second;
    return z;
}
inline const Fields &far(I d, I e) {
    static std::map<Key, Fields> cache;
    const Key key{d.lo, d.hi, e.lo, e.hi};
    auto [it, inserted] = cache.try_emplace(key);
    if (inserted) {
        const bool unbounded = e.hi == inf;
        it->second = {far_part(d, e, 3, unbounded), far_part(d, e, 6, unbounded)};
    }
    return it->second;
}
} // namespace height
