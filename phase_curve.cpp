// Certify the entire loss-of-stability curve on the remaining reduced strip.
#include "phase_series.hpp"
#include <memory>
using namespace phase;

using ShapePatch = Atlas<4>;
struct Jet2 {
    I v, t, h, hh;
};
Jet2 read(const ShapePatch::Local &a, int z, int d, int i) {
    return {a.coeff(z, d, i), a.coeff(z, d, i, 1, 0), a.coeff(z, d, i, 0, 1),
            a.coeff(z, d, i, 0, 2)};
}
Jet2 operator-(Jet2 a, Jet2 b) { return {a.v - b.v, a.t - b.t, a.h - b.h, a.hh - b.hh}; }
Jet2 operator*(Jet2 a, Jet2 b) {
    return {a.v * b.v, a.v * b.t + a.t * b.v, a.v * b.h + a.h * b.v,
            a.v * b.hh + I(2) * a.h * b.h + a.hh * b.v};
}
Jet2 operator*(I a, Jet2 b) { return {a * b.v, a * b.t, a * b.h, a * b.hh}; }
struct Count {
    unsigned long long positive = 0, negative = 0, rising = 0, falling = 0, fold = 0;
};
Count count;
void show(I a) { std::cerr << " [" << a.lo << "," << a.hi << "]"; }
bool accept(const ShapePatch::Local &a, I t, I h, bool explain = false) {
    const Jet2 T = read(a, 0, 0, 0), U = read(a, 1, 0, 0);
    const auto J = [&](int i) {
        return I(i == 1 ? 1 : 2) * (T * read(a, 1, 2, i) - I(2) * U * read(a, 0, 2, i));
    };
    const Jet2 A = J(2), B = J(1), C = J(0), D = A * C - B * B;
    if (explain) {
        std::cerr << std::setprecision(15) << "t,h,A,B,C,D,Dt,Dh,Dhh";
        for (I s : {t, h, A.v, B.v, C.v, D.v, D.t, D.h, D.hh})
            show(s);
        std::cerr << std::endl;
    }
    if ((A.v + C.v).lo <= 0)
        return false;
    if (D.v.lo > 0 && t.hi < .5) {
        ++count.positive;
        return true;
    }
    if (D.v.hi < 0 && t.lo > 0) {
        ++count.negative;
        return true;
    }
    if (t.lo <= 0 || t.hi >= .5 || D.t.hi >= 0 || B.v.hi >= 0)
        return false;
    // Possible null vectors of J. Check the fourth-order coefficient.
    const bool horizontal = C.v.lo > A.v.lo;
    if (std::max(C.v.lo, A.v.lo) <= 0)
        return false;
    I r = negate(B.v) * reciprocal(horizontal ? C.v : A.v);
    auto derivative = [&](int z, int d) {
        I val(0);
        for (int i = 0; i <= d; ++i)
            val = val + a.coeff(z, d, i) * ipow(r, horizontal ? d - i : i);
        return val * I(d == 2 ? 2 : 24);
    };
    I q4 = T.v * derivative(1, 4) - I(2) * U.v * derivative(0, 4) -
           I(3) * derivative(0, 2) * derivative(1, 2);
    if (explain) {
        std::cerr << "q4";
        show(q4);
        std::cerr << std::endl;
    }
    if (q4.lo <= 0 || (squared(T.v) - I(3) * U.v).lo <= 0)
        return false;
    if (h.hi < root_change_hi && D.h.lo > 0) {
        ++count.rising;
        return true;
    }
    if (h.lo > root_change_lo && D.h.hi < 0) {
        ++count.falling;
        return true;
    }
    if (h.lo > root_change_lo && h.hi < root_change_hi && D.hh.hi < 0) {
        ++count.fold;
        return true;
    }
    return false;
}
void cover(const ShapePatch &a, I t, I h, int depth = 0) {
    const ShapePatch::Local p(a, t, h);
    if (accept(p, t, h))
        return;
    if (depth >= 30) {
        accept(p, t, h, true);
        throw std::runtime_error("unresolved curvature box");
    }
    if (width(t) > width(h) * .72) {
        cover(a, {t.lo, mid(t)}, h, depth + 1);
        cover(a, {mid(t), t.hi}, h, depth + 1);
    } else {
        cover(a, t, {h.lo, mid(h)}, depth + 1);
        cover(a, t, {mid(h), h.hi}, depth + 1);
    }
}
int main() {
    height::check_arithmetic();
    std::cout << "h_lo,h_hi,positive,negative,rising,falling,turn" << std::endl
              << std::setprecision(15);
    for (double lower = bottom; lower < top; lower += 1. / 16) {
        const I h(lower, std::min(top, lower + 1. / 16));
        count = {};
        for (int i = 0; i < 8; ++i) {
            const I t(i / 16., (i + 1) / 16.);
            auto p = std::make_unique<ShapePatch>(mid(t), mid(h));
            cover(*p, t, h);
        }
        std::cout << h.lo << "," << h.hi << "," << count.positive << "," << count.negative << ","
                  << count.rising << "," << count.falling << "," << count.fold << std::endl;
    }
}
