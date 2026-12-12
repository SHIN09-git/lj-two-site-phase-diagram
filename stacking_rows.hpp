// Cartesian row sums expressed in c=cos(2*pi*horizontal_position).
// Height y>0. R, Rc, Ry, Rcc, Rcy, Ryy are evaluated together.
// The double instantiation is for seeding only. All certificates use I.
#pragma once
#include "height_rows.hpp"
#include <type_traits>
namespace stacklj {
using namespace shear;
inline double low(double x) { return x; }
inline double low(I x) { return x.lo; }
inline double high(double x) { return x; }
inline double high(I x) { return x.hi; }
inline double sq(double x) { return x * x; }
inline I sq(I x) { return squared(x); }
inline double inv(double x) { return 1 / x; }
inline I inv(I x) { return reciprocal(x); }
inline double neg(double x) { return -x; }
inline I neg(I x) { return negate(x); }
inline double root(double x) { return std::sqrt(x); }
inline I root(I x) {
    if (x.lo <= 0)
        throw std::runtime_error("sqrt domain");
    double lo = std::sqrt(x.lo), hi = std::sqrt(x.hi);
    while (squared(I(lo)).hi > x.lo)
        lo = down(lo);
    while (squared(I(hi)).lo < x.hi)
        hi = up(hi);
    if (!(lo > 0 && squared(I(lo)).hi <= x.lo && squared(I(hi)).lo >= x.hi))
        throw std::runtime_error("sqrt certificate");
    return {lo, hi};
}
inline double pw(double x, int n) {
    double z = 1;
    while (n) {
        if (n % 2)
            z *= x;
        x *= x;
        n /= 2;
    }
    return z;
}
inline I pw(I x, int n) { return power(x, n); }
template <class S> S cv(I x) {
    if constexpr (std::is_same_v<S, I>)
        return x;
    else
        return mid(x);
}
template <class S> S omega() { return cv<S>(I(2) * height::pi); }
inline double decay(double y) { return std::exp(-omega<double>() * y); }
inline I decay(I y) {
    // exp(-2*pi*y), by a positive series including a geometric remainder.
    if (y.lo < 0 || y.hi > 16)
        throw std::runtime_error("exp domain");
    const I z = omega<I>() * I(1. / 128) * y;
    I t = 1, s = 1;
    for (int j = 1; j <= 16; ++j) {
        t = t * z * reciprocal(j);
        s = s + t;
    }
    return power(reciprocal(s + I(0, (I(2) * t * z * reciprocal(17)).hi)), 128);
}
template <class S> struct Amplitude {
    S v{}, y{}, yy{};
};
template <class S> struct Row {
    S v{}, c{}, y{}, cc{}, cy{}, yy{};
};
template <class S> struct Factors {
    S v, mean, base;
    int p;
    Factors(int p_, S y)
        : v(inv(y)), mean(cv<S>(height::integral_constant(p_)) * pw(v, 2 * p_ - 1)),
          base(S(2) * cv<S>(height::integral_constant(p_)) * pw(v, p_)), p(p_) {}
    Amplitude<S> amp(S w, S e) const {
        static const std::array<S, 6> a{S(1),      S(1),       S(4) * inv(S(9)),
                                        inv(S(9)), inv(S(63)), inv(S(945))};
        int l = 2 * p - 1;
        S q = 0, dy = 0, dd = 0, b = 1;
        for (int j = 0; j < p; ++j) {
            S m = b * (p == 3 && j == 2 ? inv(S(3)) : a[j]);
            q = q * v + m;
            dy = dy * v + S(l - j) * m;
            dd = dd * v + S((l - j) * (l - j + 1)) * m;
            b = b * w;
        }
        S factor = base * e;
        return {factor * q, neg(factor * (w * q + v * dy)),
                factor * (sq(w) * q + S(2) * w * v * dy + sq(v) * dd)};
    }
    Row<S> dc() const {
        S l(2 * p - 1);
        return {mean, S(0), neg(l * v * mean), S(0), S(0), l * S(2 * p) * sq(v) * mean};
    }
};
inline I unit(I c) { return intersect(c, {-1, 1}); }
inline double unit(double c) { return c; }

// Evaluate a row; k^2 and k^4 bound the two Chebyshev derivatives.
template <class S> Row<S> row(int p, S c, S y) {
    if (low(y) < .75 || high(y) > 16)
        throw std::runtime_error("row height");
    c = unit(c);
    const double l = low(y);
    int N = l >= 3 ? 2 : (l >= 2 ? 3 : (l >= 1.5 ? 5 : (l >= 1.125 ? 7 : (l >= .9375 ? 9 : 12))));
    Factors<S> fac(p, y);
    const auto e = decay(y);
    S ek = e;
    auto r = fac.dc();
    S a = 1, b = c, da = 0, db = 1, dda = 0, ddb = 0;
    for (int k = 1; k <= N; ++k) {
        auto A = fac.amp(omega<S>() * S(k), ek);
        r.v = r.v + A.v * b;
        r.c = r.c + A.v * db;
        r.y = r.y + A.y * b;
        r.cc = r.cc + A.v * ddb;
        r.cy = r.cy + A.y * db;
        r.yy = r.yy + A.yy * b;
        ek = ek * e;
        if (k < N) {
            auto q = unit(S(2) * c * b - a), dq = S(2) * (b + c * db) - da,
                 ddq = S(2) * (S(2) * db + c * ddb) - dda;
            if constexpr (std::is_same_v<S, I>) {
                dq = intersect(dq, sym((k + 1) * (k + 1)));
                ddq = intersect(ddq, sym((k + 1) * (k + 1) * (k + 1) * (k + 1)));
            }
            a = b;
            b = q;
            da = db;
            db = dq;
            dda = ddb;
            ddb = ddq;
        }
    }
    if constexpr (std::is_same_v<S, I>) {
        // Each omitted term, in absolute value, is bounded by A_k times
        // 1,k^2,24k,k^4,24k^3,(24k)^2 respectively. Ratio <= e*((k+1)/k)^9.
        I k = N + 1;
        auto rem =
            fac.amp(omega<I>() * k, ek).v * reciprocal(I(1) - e * power(I(1) + reciprocal(k), 9));
        r.v = r.v + sym(rem.hi);
        r.c = r.c + sym((rem * squared(k)).hi);
        r.y = r.y + sym((I(24) * rem * k).hi);
        r.cc = r.cc + sym((rem * power(k, 4)).hi);
        r.cy = r.cy + sym((I(24) * rem * power(k, 3)).hi);
        r.yy = r.yy + sym((rem * squared(I(24) * k)).hi);
    }
    return r;
}

inline I zeta_tail(int l, int N) {
    I out = 0;
    for (int n = N + 1; n <= 512; ++n)
        out = out + power(reciprocal(n), l);
    return out + I(0, (power(reciprocal(512), l - 1) * reciprocal(l - 1)).hi);
}
struct DCData {
    static constexpr int J = 8;
    I same, bg;
    std::array<I, J + 1> a;
    DCData(int p) {
        int l = 2 * p - 1;
        same = I(2) * (I(1) + zeta_tail(2 * p, 1));
        bg = I(2) * zeta_tail(l, 2);
        for (int j = 0; j <= J; ++j)
            a[j] = I(2 * choose(l + 2 * j - 1, 2 * j)) * zeta_tail(l + 2 * j, 2);
    }
};
inline const DCData &dcdata(int p) {
    static const DCData t(3), u(6);
    return p == 3 ? t : u;
}
// n>=3 zero modes. Partial derivatives with d,H independent.
template <class S> struct Far {
    S v, d, h, dd, dh;
};
template <class S> Far<S> far(int p, S d, S h) {
    const auto &A = dcdata(p);
    const int l = 2 * p - 1;
    const S vh = inv(h), vd = inv(d);
    S r = sq(d * vh), f = cv<S>(height::integral_constant(p)) * pw(vh, l);
    S v = cv<S>(A.bg) * f, ad = 0, add = 0, ah = neg(S(l) * v), adh = 0;
    for (int j = 0; j < A.J; ++j) {
        auto term = cv<S>(A.a[j]) * f;
        v = v + term;
        ad = ad + S(2 * j) * term;
        ah = ah - S(l + 2 * j) * term;
        add = add + S(2 * j * (2 * j - 1)) * term;
        adh = adh - S(2 * j * (l + 2 * j)) * term;
        f = f * r;
    }
    if constexpr (std::is_same_v<S, I>) {
        // First omitted moment j=8, with weights of degree <=2.
        // d/H<=1/2; subsequent ratio <1/2 including these weights.
        I rem = I(2) * A.a[A.J] * f;
        const int m = 2 * A.J;
        v = v + I(0, rem.hi);
        ad = ad + I(0, (I(m) * rem).hi);
        add = add + I(0, (I(m * (m - 1)) * rem).hi);
        ah = ah - I(0, (I(l + m) * rem).hi);
        adh = adh - I(0, (I(m * (l + m)) * rem).hi);
    }
    return {v + cv<S>(A.same), ad * vd, ah * vh, add * sq(vd), adh * vd * vh};
}
// All n>=3 nonconstant modes, summed for all four rows.
// Y >= n*5H/6, so A_{n,k} <= A_{3,1} k^{p-1} exp(-(nk-3)*5*pi*H/3).
inline I angular_tail(int p, I h) {
    I y = I(2.5) * h;
    auto first = Factors<I>(p, y).amp(omega<I>(), decay(y)).v;
    I e = decay(I(5) * reciprocal(6) * h);
    // For n>=3, k>=1, nk-3 >= n-3 + 3(k-1).
    return I(4 * 600 * 81) * first * reciprocal(I(1) - I(4) * e) *
           reciprocal(I(1) - I(512) * power(e, 3));
}
} // namespace stacklj
