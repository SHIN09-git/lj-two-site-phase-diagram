// Uniform punctured neighborhood of the inversion center. Both V=(1,r)
// and V=(r,1) are needed. The radial variable is w=s*s for (X,Y)=s V.
#include "phase_series.hpp"
#include <memory>
#include <string>
using namespace phase;
namespace {
constexpr int order = 14, half = order / 2;
using ShapeMap = Atlas<order>;
struct Tail {
    I val, grad, sec, gradw;
};
struct Expansion {
    I c[half + 1][order + 1]{};
    Tail error;
    Expansion(const ShapeMap::Local &a, int z, I upper_s, I h) {
        for (int j = 0; j <= half; j++)
            for (int i = 0; i <= 2 * j; i++)
                c[j][i] = a.coeff(z, 2 * j, i);
        const int l = z ? 12 : 6;
        const I inv = I(2) * reciprocal(h.lo), dir(23. / 16);
        auto rest = [&](int d, bool dw) {
            const int b = order + 2 - d, start = b / 2;
            const I leading = c[0][0] * rising(l, d) * ipow(inv, d) * bin(l + d + b - 1, b) *
                              power(dir * inv, b) * power(upper_s, 2 * (start - (dw ? 1 : 0)));
            const I ratio = I(l + d + b) * dir * inv * upper_s * reciprocal(b + 1);
            const I denom = reciprocal(I(1) - ratio);
            const I factor = dw ? (I(start) * denom + ratio * squared(denom)) : denom;
            return sym((leading * factor).hi);
        };
        error = {rest(0, false), rest(1, false), rest(2, false), rest(1, true)};
    }
};
struct Point {
    I v, x, y, xx, wx, wy;
};
// x denotes the transverse coordinate, y the other coordinate. V=(r,1).
Point project(const Expansion &a, const I *p, I w, bool flip) {
    I value(0), x(0), y(0), xx(0), wx(0), wy(0);
    for (int j = half; j >= 1; --j) {
        I v(0), u(0), b(0), g(0);
        int d = 2 * j;
        for (int i = 0; i <= d; ++i) {
            const I c = a.c[j][flip ? d - i : i];
            const I z = c * p[i];
            v = v + z;
            if (i)
                u = u + I(i) * c * p[i - 1];
            if (d > i)
                b = b + I(d - i) * z;
            if (i >= 2)
                g = g + I(i * (i - 1)) * c * p[i - 2];
        }
        value = value * w + v;
        x = x * w + u;
        y = y * w + b;
        xx = xx * w + g;
        if (j > 1) {
            wx = wx * w + I(j - 1) * u;
            wy = wy * w + I(j - 1) * b;
        }
    }
    const auto &e = a.error;
    return {a.c[0][0] + value * w + e.val,
            x + e.grad,
            y + e.grad,
            xx + e.sec,
            wx + e.gradw,
            wy + e.gradw};
}
struct Counts {
    std::uint64_t slab = 0, gradient = 0, positive = 0;
} count;
struct ModelRadial {
    I t, h, maxs, wmax;
    Expansion T, U;
    ModelRadial(const ShapeMap::Local &a, I shear, I height)
        : t(shear), h(height), maxs(std::min(1. / 16, (I(h.hi) * reciprocal(24)).hi)),
          wmax(squared(maxs)), T(a, 0, maxs, h), U(a, 1, maxs, h) {}
    bool test(I r, I w, bool flip, bool explain = false) {
        I p[order + 1];
        p[0] = 1;
        for (int i = 1; i <= order; i++)
            p[i] = ipow(r, i);
        const auto a = project(T, p, w, flip), b = project(U, p, w, flip);
        if (a.v.lo <= 0 || b.v.lo <= 0)
            return false;
        const I beta = b.v * reciprocal(a.v), lambda = I(2) * beta;
        const I g = b.x - lambda * a.x, f = b.y - lambda * a.y;
        if (excludes(g) || excludes(f)) {
            ++count.gradient;
            return true;
        }
        const I factor = beta * reciprocal(a.v), dot = r * a.x + a.y;
        const I x = b.wx - lambda * a.wx - factor * dot * a.x,
                y = b.wy - lambda * a.wy - factor * dot * a.y;
        const I xx = b.xx - lambda * a.xx - I(2) * factor * w * squared(a.x);
        const I m = xx * (r * x + y) - I(2) * w * squared(x);
        if (explain) {
            std::cerr << std::setprecision(12) << "t,H,r,w,T,U,level,g,f,xx,m flip=" << flip;
            for (I v : {t, h, r, w, a.v, b.v, squared(a.v) * reciprocal(b.v), g, f, xx, m})
                std::cerr << " [" << v.lo << "," << v.hi << "]";
            std::cerr << std::endl;
        }
        if (xx.lo > 0 && m.lo > 0 && r.lo > 0 && t.lo > 0 && (squared(a.v) - I(3) * b.v).lo > 0 &&
            (squared(a.v) - I(6.5) * b.v).hi < 0) {
            ++count.positive;
            return true;
        }
        return false;
    }
    bool directions(I r, I w, bool flip, bool explain, int depth = 0) {
        if (test(r, w, flip))
            return true;
        if (depth >= 20) {
            if (explain)
                test(r, w, flip, true);
            return false;
        }
        if (width(r) > .65 * width(w) / wmax.hi)
            return directions({r.lo, mid(r)}, w, flip, explain, depth + 1) &&
                   directions({mid(r), r.hi}, w, flip, explain, depth + 1);
        return directions(r, {w.lo, mid(w)}, flip, explain, depth + 1) &&
               directions(r, {mid(w), w.hi}, flip, explain, depth + 1);
    }
};
void cover(const ShapeMap &atlas, I t, I h, int depth = 0) {
    ShapeMap::Local shape(atlas, t, h);
    ModelRadial m(shape, t, h);
    const auto before = count;
    if (m.directions({-1, 1}, {0, m.wmax.hi}, false, depth >= 26) &&
        m.directions({-1, 1}, {0, m.wmax.hi}, true, depth >= 26)) {
        ++count.slab;
        return;
    }
    if (depth >= 26)
        throw std::runtime_error("radial");
    count = before;
    if (width(t) > .625 * width(h)) {
        cover(atlas, {t.lo, mid(t)}, h, depth + 1);
        cover(atlas, {mid(t), t.hi}, h, depth + 1);
    } else {
        cover(atlas, t, {h.lo, mid(h)}, depth + 1);
        cover(atlas, t, {mid(h), h.hi}, depth + 1);
    }
}
} // namespace
int main(int argc, char **argv) {
    height::check_arithmetic();
    int start = argc >= 2 ? std::stoi(argv[1]) : 0, stop = argc >= 3 ? std::stoi(argv[2]) : 21;
    int a = argc >= 4 ? std::stoi(argv[3]) : 0, b = argc >= 5 ? std::stoi(argv[4]) : 5;
    if (start < 0 || stop > 21 || start >= stop || a < 0 || b > 5 || a >= b)
        throw std::runtime_error("arguments");
    std::cout << "h_index,t_index,slabs,gradient,positive" << std::endl;
    for (int j = start; j < stop; j++)
        for (int i = a; i < b; ++i) {
            I t(i / 16., (i + 1) / 16.), h(bottom + j / 16., std::min(top, bottom + (j + 1) / 16.));
            count = {};
            auto atlas = std::make_unique<ShapeMap>(mid(t), mid(h));
            cover(*atlas, t, h);
            std::cout << j << "," << i << "," << count.slab << "," << count.gradient << ","
                      << count.positive << std::endl;
        }
}
