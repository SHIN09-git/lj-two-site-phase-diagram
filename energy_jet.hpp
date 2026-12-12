// Derivatives of centered or off-center scale-relaxed energy through order two.
#pragma once
#include "phase_series.hpp"
namespace energies {
using namespace phase;
using Sheet = Atlas<4>;
struct Shape {
    I v, t, h, tt, th, hh;
    I first(I r) const { return r * t + h; }
    I second(I r) const { return squared(r) * tt + I(2) * r * th + hh; }
};
inline Shape jet(const Sheet::Local &s, int z, int d = 0, int i = 0) {
    return {s.coeff(z, d, i),       s.coeff(z, d, i, 1, 0), s.coeff(z, d, i, 0, 1),
            s.coeff(z, d, i, 2, 0), s.coeff(z, d, i, 1, 1), s.coeff(z, d, i, 0, 2)};
}
inline Shape operator-(Shape a, Shape b) {
    return {a.v - b.v, a.t - b.t, a.h - b.h, a.tt - b.tt, a.th - b.th, a.hh - b.hh};
}
inline Shape operator*(Shape a, Shape b) {
    return {a.v * b.v,
            a.t * b.v + a.v * b.t,
            a.h * b.v + a.v * b.h,
            a.tt * b.v + I(2) * a.t * b.t + a.v * b.tt,
            a.th * b.v + a.t * b.h + a.h * b.t + a.v * b.th,
            a.hh * b.v + I(2) * a.h * b.h + a.v * b.hh};
}
inline Shape operator*(I a, Shape b) {
    return {a * b.v, a * b.t, a * b.h, a * b.tt, a * b.th, a * b.hh};
}

inline Shape per_atom(Shape a, Shape b) {
    const I beta = b.v * reciprocal(a.v), k = I(.5) * squared(a.v * reciprocal(b.v));
    I q = b.t - beta * a.t, r = b.h - beta * a.h, c = I(2) * reciprocal(b.v);
    return {negate(I(.5) * squared(a.v) * reciprocal(b.v)),
            k * (b.t - I(2) * beta * a.t),
            k * (b.h - I(2) * beta * a.h),
            k * (b.tt - I(2) * beta * a.tt - c * squared(q)),
            k * (b.th - I(2) * beta * a.th - c * q * r),
            k * (b.hh - I(2) * beta * a.hh - c * squared(r))};
}

constexpr long long lo = 1732050807LL, hi = lo + 1;
static_assert(lo * lo < 3000000000000000000LL && hi * hi > 3000000000000000000LL);
inline const I root = I(lo, hi) * reciprocal(1e9);

} // namespace energies
