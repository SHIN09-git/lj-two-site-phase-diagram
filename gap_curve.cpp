// Shape coercivity of the centered branch and uniqueness of the minimum
// along D=0. All shape derivatives are taken with the center moving.
#include "phase_series.hpp"
#include <memory>
using namespace phase;
using Sheet = Atlas<4>;
namespace {
struct Shape {
    I v, t, h, tt, th, hh;
    I first(I r) const { return r * t + h; }
    I second(I r) const { return squared(r) * tt + I(2) * r * th + hh; }
};
Shape jet(const Sheet::Local &s, int z, int d = 0, int i = 0) {
    return {s.coeff(z, d, i),       s.coeff(z, d, i, 1, 0), s.coeff(z, d, i, 0, 1),
            s.coeff(z, d, i, 2, 0), s.coeff(z, d, i, 1, 1), s.coeff(z, d, i, 0, 2)};
}
Shape operator-(Shape a, Shape b) {
    return {a.v - b.v, a.t - b.t, a.h - b.h, a.tt - b.tt, a.th - b.th, a.hh - b.hh};
}
Shape operator*(Shape a, Shape b) {
    return {a.v * b.v,
            a.t * b.v + a.v * b.t,
            a.h * b.v + a.v * b.h,
            a.tt * b.v + I(2) * a.t * b.t + a.v * b.tt,
            a.th * b.v + a.t * b.h + a.h * b.t + a.v * b.th,
            a.hh * b.v + I(2) * a.h * b.h + a.v * b.hh};
}
Shape operator*(I a, Shape b) { return {a * b.v, a * b.t, a * b.h, a * b.tt, a * b.th, a * b.hh}; }

Shape per_atom(Shape a, Shape b) {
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
const I root = I(lo, hi) * reciprocal(1e9);
const I limit = I(132802) * reciprocal(100000);
const I offset = I(338212) * reciprocal(100000);
struct Counts {
    std::uint64_t outside = 0, energy = 0, square = 0, triangle = 0, invertible = 0, slope = 0,
                  bowl = 0;
} counts;

bool centered(const Sheet &s, I t, I h) {
    const bool square = t.hi <= 1. / 16 && h.lo >= 63. / 64 && h.hi <= 67. / 64;
    if (!square && (squared(t) + squared(h)).hi < 1) {
        ++counts.outside;
        return true;
    }
    const Sheet::Local p(s, t, h);
    const Shape a = jet(p, 0), b = jet(p, 1);
    if (a.v.lo <= 0 || b.v.lo <= 0)
        return false;
    const auto E = per_atom(a, b);
    const I eh = E.h - I(2) * limit * (h - root), et = E.t - I(2) * limit * t;
    if (square) {
        // The exact sharp coefficient lies between 1 and limit.
        const I deriv = E.h - I(2) * I(1, limit.hi) * (h - root);
        if (deriv.lo > 0 && deriv.hi < 8 && (E.tt - I(2) * limit).lo > 10) {
            ++counts.square;
            return true;
        }
        return false;
    }
    if (t.hi <= 1. / 16 && h.lo >= 107. / 64 && h.hi <= 115. / 64) {
        I x = E.tt - I(2) * limit, y = E.hh - I(2) * limit;
        if (x.lo > 0 && (x * y - squared(E.th)).lo > 0) {
            ++counts.triangle;
            return true;
        }
        return false;
    }
    const I center_t(mid(t)), center_h(mid(h));
    const Sheet::Local m(s, center_t, center_h);
    const I val = negate(I(.5) * squared(m.coeff(0, 0, 0)) * reciprocal(m.coeff(1, 0, 0)));
    const I lower = val + offset - limit * (squared(center_t) + squared(center_h - root)) +
                    et * (t - center_t) + eh * (h - center_h);
    if (lower.lo > 0) {
        ++counts.energy;
        return true;
    }
    return false;
}
bool boundary(const Sheet &s, I t, I h) {
    const Sheet::Local p(s, t, h);
    const Shape T = jet(p, 0), U = jet(p, 1);
    auto read_hessian = [&](int i) {
        return I(i == 1 ? 1 : 2) * (T * jet(p, 1, 2, i) - I(2) * U * jet(p, 0, 2, i));
    };
    const Shape A = read_hessian(2), B = read_hessian(1), C = read_hessian(0);
    const Shape D = A * C - B * B;
    if (excludes(D.v)) {
        ++counts.invertible;
        return true;
    }
    const I wt = T.v * U.t - I(2) * U.v * T.t, wh = T.v * U.h - I(2) * U.v * T.h;
    if (excludes(wh * D.t - wt * D.h)) {
        ++counts.slope;
        return true;
    }
    if (D.t.hi >= 0)
        return false;
    const I inv = reciprocal(negate(D.t)), r = D.h * inv;
    // V=(r,1) is tangent to D=0. At a constrained stationary point this
    // is d²E/dH² along the curve divided by T/(2U²)>0.
    I q = T.v * U.second(r) - I(2) * U.v * T.second(r) - T.first(r) * U.first(r) +
          wt * inv * D.second(r);
    if (q.lo > 0) {
        ++counts.bowl;
        return true;
    }
    return false;
}
void cover(const Sheet &s, I t, I h, bool center, int depth = 0) {
    if (center ? centered(s, t, h) : boundary(s, t, h))
        return;
    if (depth >= 34) {
        std::cerr << std::setprecision(14) << "unresolved center=" << center << " t=" << t.lo << ","
                  << t.hi << " H=" << h.lo << "," << h.hi << std::endl;
        throw std::runtime_error("shape");
    }
    if (width(t) > width(h) * .73) {
        cover(s, {t.lo, mid(t)}, h, center, depth + 1);
        cover(s, {mid(t), t.hi}, h, center, depth + 1);
    } else {
        cover(s, t, {h.lo, mid(h)}, center, depth + 1);
        cover(s, t, {mid(h), h.hi}, center, depth + 1);
    }
}
void run(bool center) {
    const double h1 = center ? bottom : 11. / 8, h2 = center ? top : 2.;
    for (double a = h1; a < h2; a += 1. / 16) {
        const I h(a, std::min(h2, a + 1. / 16));
        counts = {};
        for (int i = center ? 0 : 3; i < 8; i++) {
            I t(i / 16., (i + 1) / 16.);
            auto p = std::make_unique<Sheet>(mid(t), mid(h));
            cover(*p, t, h, center);
        }
        std::cout << center << "," << h.lo << "," << h.hi << "," << counts.outside << ","
                  << counts.energy << "," << counts.square << "," << counts.triangle << ","
                  << counts.invertible << "," << counts.slope << "," << counts.bowl << std::endl;
    }
}
} // namespace
int main() {
    height::check_arithmetic();
    std::cout << std::setprecision(15)
              << "center,h_lo,h_hi,outside,energy,square,triangle,invertible,slope,bowl"
              << std::endl;
    run(true);
    run(false);
}
