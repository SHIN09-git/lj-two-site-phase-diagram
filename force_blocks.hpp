// Four-dimensional energy enclosures shared by the critical-point and loop proofs.
#pragma once
#include "phase_rows.hpp"
#include <cstdint>
#include <string>

namespace allcrit {
using namespace phase_rows;

struct Block {
    I a, b, c; // two diagonal entries and a mixed entry in (a,b;b,c)
    void add(I w, int i, int j) {
        a = a + I(i * i) * w;
        b = b + I(i * j) * w;
        c = c + I(j * j) * w;
    }
    void pad(I w) {
        a = a + w;
        b = b + w;
        c = c + w;
    }
    int index() const {
        I det = a * c - squared(b);
        if (det.hi < 0)
            return 1;
        if (det.lo > 0 && a.lo > 0)
            return 0;
        if (det.lo > 0 && a.hi < 0)
            return 2;
        return -1;
    }
};

struct Sum {
    I v, x, z, d, e;
    Block horizontal, vertical_part;
    void add(Derivatives r, int i, int j, int mult = 1, bool hessian = false) {
        v = v + I(mult) * r.value;
        x = x + I(mult * i) * r.x;
        z = z + I(mult * j) * r.x;
        d = d + I(mult * std::abs(i)) * r.y;
        e = e + I(mult * std::abs(j)) * r.y;
        if (hessian) {
            horizontal.add(I(mult) * r.xx, i, j);
            vertical_part.add(I(mult) * r.yy, std::abs(i), std::abs(j));
        }
    }
    void pad(I h, int l, int n, bool hessian) {
        I a = reciprocal(h.lo), b = reciprocal(n);
        I error = I(4) * (I(2) * power(a, l) * power(b, l - 1) * reciprocal(l - 1) +
                          I(2 * l) * reciprocal(l - 1) * power(a, l - 1) * power(b, l - 2) *
                              reciprocal(l - 2));
        I ratio = I(n + 1) * a * b;
        I g = sym((I(l) * ratio * error).hi);
        v = v + I(0, error.hi);
        x = x + g;
        z = z + g;
        d = d + g;
        e = e + g;
        if (hessian) {
            I k = sym((I(l * (l + 1)) * squared(ratio) * error).hi);
            horizontal.pad(k);
            vertical_part.pad(k);
        }
    }
};

// Reduce any phase modulo one with reflection. For intervals crossing
// a symmetry axis use an enclosure of both signs of the first derivative.
Derivatives term(I x, I y, I ct, I cu) {
    x = x - I(std::round(mid(x)));
    I a = abs_interval(x);
    if (a.hi > 1)
        throw std::runtime_error("phase interval");
    auto r = stored(a, y).evaluate(ct, cu);
    if (x.hi <= 0)
        r.x = negate(r.x);
    else if (x.lo < 0)
        r.x = sym(absmax(r.x));
    return r; // mixed xy is not used
}
Sum complete(Box q, int p, bool hessian = true) {
    auto [x, d, z, e] = q;
    I t = x - z, h = d + e;
    Sum S{};
    S.v = ref_row(p);
    auto put = [&](I pos, I y, int i, int j, int mult = 1) {
        auto r = y.lo >= 2.5 ? vertical(y, p) : term(pos, y, p == 3, p == 6);
        S.add(r, i, j, mult, hessian);
    };
    put(x, d, 1, 0);
    put(z, e, 0, 1);
    for (int n = 1; n <= 24; n++) {
        I nt = I(n) * t, nh = I(n) * h;
        put(nt, nh, n, -n, 2);
        put(nt + x, nh + d, n + 1, -n);
        put(z - nt, nh + e, -n, n + 1);
    }
    S.pad(h, 2 * p, 24, hessian);
    return S;
}
Block hess(const Sum &t, const Sum &u, bool vert) {
    auto a = vert ? t.vertical_part : t.horizontal, b = vert ? u.vertical_part : u.horizontal;
    I beta = u.v * reciprocal(t.v), m = I(2) * beta, k = I(2) * reciprocal(u.v);
    I i = vert ? u.d - beta * t.d : u.x - beta * t.x;
    I j = vert ? u.e - beta * t.e : u.z - beta * t.z;
    return {b.a - m * a.a - k * squared(i), b.b - m * a.b - k * i * j,
            b.c - m * a.c - k * squared(j)};
}
} // namespace allcrit
