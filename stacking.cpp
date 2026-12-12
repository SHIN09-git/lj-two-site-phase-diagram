// Fixed-height free shear. Verify the minimizing shift and the sign or
// transversality of its shear derivative over continuous parameter rectangles.
#include "stacking_jet.hpp"
#include <string>

namespace stacklj {
constexpr double change_low = 2.1474609375, change_high = 2.1611328125;
struct Box {
    I s, h;
};
struct Root {
    double w, d;
};
struct Bounds {
    I w, d, energy, eh, g, gs, gh;
    bool valid = false;
};
struct Count {
    long long steps{}, leaves{}, transverse{}, seeds{}, pd{}, contract{}, sign{};
    int depth{};
    double least_s = inf, least_h = inf;
};
using F = System<double>;
using R = System<I>;

Root guess(double s, double h) {
    double d = .872 + .09 * std::exp(-5 * (h - 2.14)), w = 0;
    for (int k = 0; k < 30; ++k) {
        F r(w, d, s, h);
        const auto &a = r.x.g, &b = r.y.g;
        double det = a[0] * b[1] - a[1] * b[0];
        if (!(det > 0))
            return {0, 0};
        double dw = (a[1] * r.y.v - b[1] * r.x.v) / det, dd = (b[0] * r.x.v - a[0] * r.y.v) / det;
        if (!(std::abs(dw) < 1 && std::abs(dd) < 1))
            return {0, 0};
        double factor = 1;
        while (d + factor * dd >= h / 2 || d + factor * dd < .8 || std::abs(w + factor * dw) > .55)
            if ((factor *= .5) < 1.e-9)
                return {0, 0};
        w += factor * dw;
        d += factor * dd;
        if (std::max(std::abs(dw), std::abs(dd)) < 1.e-12)
            break;
    }
    return {w, d};
}

I residual(I x, double y) { return x - I(y); }
I inv_signed(I a) {
    if (a.lo > 0)
        return reciprocal(a);
    if (a.hi < 0)
        return negate(reciprocal(negate(a)));
    throw std::runtime_error("singular inverse");
}
struct Matrix {
    I a, b, c, d;
    bool positive() const { return (a * d - b * c).lo > 0; }
    Matrix inverse() const {
        I z = inv_signed(a * d - b * c);
        return {d * z, negate(b * z), negate(c * z), a * z};
    }
    Matrix precondition() const {
        auto r = inverse();
        return {mid(r.a), mid(r.b), mid(r.c), mid(r.d)};
    }
    I row1(I x, I y) const { return a * x + b * y; }
    I row2(I x, I y) const { return c * x + d * y; }
};
Matrix jac(const R &r) { return {r.x.g[0], r.x.g[1], r.y.g[0], r.y.g[1]}; }
bool pd(const R &r) {
    return r.energy.hi < -2 && r.x.g[0].lo > 0 &&
           (negate(r.r) * r.x.g[0] * r.y.g[1] - r.b2 * squared(r.x.g[1])).lo > 0;
}
Bounds certify(Box p, Count &stat) {
    double s = mid(p.s), h = mid(p.h);
    Root v = guess(s, h);
    if (!v.d) {
        ++stat.seeds;
        return {};
    }
    const R center(v.w, v.d, s, h);
    if (!jac(center).positive() || !pd(center)) {
        ++stat.pd;
        return {};
    }
    auto C = jac(center).precondition();
    if (!C.positive())
        throw std::runtime_error("bad preconditioner");
    const I ds = residual(p.s, s), dh = residual(p.h, h);
    auto fix = [&](const R &r, int i) { return neg(C.row1(r.x.g[i], r.y.g[i])); };
    auto fiy = [&](const R &r, int i) { return neg(C.row2(r.x.g[i], r.y.g[i])); };
    I fw = neg(C.row1(center.x.v, center.y.v)), fd = neg(C.row2(center.x.v, center.y.v));
    double rw = 1.65 * absmax(fw + fix(center, 2) * ds + fix(center, 3) * dh) + 1.e-10;
    double rd = 1.4 * absmax(fd + fiy(center, 2) * ds + fiy(center, 3) * dh) + 1.e-10;
    // The initial box is only a proposal. The interval test below is decisive.
    for (int attempt = 0; attempt < 3; ++attempt) {
        I W = I(v.w) + sym(rw), D = I(v.d) + sym(rd);
        if (2 * D.hi >= p.h.lo || D.lo < .8 || absmax(W) > .625) {
            ++stat.contract;
            return {};
        }
        const R full(W, D, p.s, p.h);
        if (!jac(full).positive() || !pd(full)) {
            ++stat.pd;
            return {};
        }
        I dw = W - I(v.w), dd = D - I(v.d);
        I kw = fw + (I(1) + fix(full, 0)) * dw + fix(full, 1) * dd + fix(full, 2) * ds +
               fix(full, 3) * dh;
        I kd = fd + fiy(full, 0) * dw + (I(1) + fiy(full, 1)) * dd + fiy(full, 2) * ds +
               fiy(full, 3) * dh;
        const I cw = I(v.w) + kw, cd = I(v.d) + kd;

        if (W.lo < cw.lo && cw.hi < W.hi && D.lo < cd.lo && cd.hi < D.hi) {
            auto B = jac(full).inverse();
            auto response = [&](int j) {
                return full.g.g[j] - full.g.g[0] * B.row1(full.x.g[j], full.y.g[j]) -
                       full.g.g[1] * B.row2(full.x.g[j], full.y.g[j]);
            };
            I gs = response(2), gh = response(3);
            I g = intersect(full.g.v, center.g.v + full.g.g[0] * kw + full.g.g[1] * kd +
                                          full.g.g[2] * ds + full.g.g[3] * dh);

            return {cw, cd, full.energy, full.eh, g, gs, gh, true};
        }
        if (absmax(kw) > rw * 30 || absmax(kd) > rd * 30)
            break;
        rw = std::max(rw, absmax(kw) * 1.4);
        rd = std::max(rd, absmax(kd) * 1.4);
    }
    ++stat.contract;
    return {};
}

bool cover(Box p, Count &stat) {
    auto v = certify(p, stat);
    if (!v.valid)
        return false;
    if (p.h.hi == 4 && v.d.hi >= 1)
        return false;
    if (p.h.hi <= change_low) {
        if (v.g.lo > 0)
            return true;
    } else if (p.h.lo >= change_high) {
        if (v.g.hi < 0)
            return true;
    } else if (p.h.lo >= change_low && p.h.hi <= change_high) {
        if (excludes(v.g))
            return true;
        if (v.gs.lo > 0 && v.gh.hi < 0) {
            ++stat.transverse;
            stat.least_s = std::min(stat.least_s, v.gs.lo);
            stat.least_h = std::min(stat.least_h, -v.gh.hi);
            return true;
        }
    }
    ++stat.sign;
    return false;
}
void split(Box p, Count &stat, int depth, bool endpoint = false) {
    ++stat.steps;
    stat.depth = std::max(stat.depth, depth);
    bool done;
    if (endpoint) {
        auto a = certify({I(1), p.h}, stat), b = certify({I(-1), p.h}, stat);
        done = a.valid && b.valid && b.eh.hi < a.eh.lo;
    } else
        done = cover(p, stat);
    if (done) {
        ++stat.leaves;
        return;
    }
    if (depth >= 48 || stat.steps > 10000000) {
        std::cerr << std::setprecision(17) << "unresolved " << p.s.lo << " " << p.s.hi << " "
                  << p.h.lo << " " << p.h.hi << " after " << stat.steps << "\n";
        throw std::runtime_error("subdivision failure");
    }
    double stretch = p.h.lo >= 2.5 ? 2 : (p.h.lo >= 2.25 ? 10 : 42);
    Box a = p, b = p;
    if (!endpoint && width(p.s) > stretch * width(p.h))
        a.s.hi = b.s.lo = mid(p.s);
    else
        a.h.hi = b.h.lo = mid(p.h);
    split(a, stat, depth + 1, endpoint);
    split(b, stat, depth + 1, endpoint);
}

// A bound for the isolated-row horizontal force in the tall-cell anchor.
// For e>=3 all other rows together add <1/16 to T and <1/(16*3^6) to U.
void anchor() {
    const I c(-1, -.96875);
    for (int j = 0; j < 128; ++j) {
        I d(27. / 32 + j / 2048., 27. / 32 + (j + 1) / 2048.);
        auto t = row(3, c, d), u = row(6, c, d);
        I beta = (dcdata(6).same + u.v + I(0, reciprocal(16 * 729).hi)) *
                 reciprocal(dcdata(3).same + t.v + I(0, 1. / 16));
        I a = u.c - I(2) * beta * t.c;
        if (!(beta.lo > .5 && beta.hi < 2 && a.lo > .1))
            throw std::runtime_error("unbounded-height horizontal force");
    }
}
struct Slice {
    double left, right, lo, hi;
};
constexpr double first = 2.14453125;
const Slice slices[] = {{-1, 0, first, change_low},
                        {0, .75, first, change_low},
                        {.75, .9375, first, change_low},
                        {.9375, 1, first, change_low},
                        {-1, 0, change_low, change_high},
                        {0, .75, change_low, change_high},
                        {.75, 1, change_low, change_high},
                        {-1, 1, change_high, 2.25},
                        {-1, 1, 2.25, 2.5},
                        {-1, 1, 2.5, 4},
                        {2, 2, change_low, change_high}};
} // namespace stacklj

int main(int argc, char **argv) try {
    using namespace stacklj;
    height::check_arithmetic();
    anchor();
    const int n = int(sizeof(slices) / sizeof(slices[0]));
    int start = argc > 1 ? std::stoi(argv[1]) : 0, end = argc > 2 ? std::stoi(argv[2]) : n;
    if (start < 0 || end > n || start >= end)
        throw std::runtime_error("bad slice");
    std::cout << "part,s0,s1,h0,h1,leaves,transverse,depth,pd,contract,sign,minGs,minNegGh\n"
              << std::setprecision(16);
    for (int j = start; j < end; ++j) {
        const auto &p = slices[j];
        Count stat;
        split({{p.left, p.right}, {p.lo, p.hi}}, stat, 0, p.left == 2);
        std::cout << j << "," << p.left << "," << p.right << "," << p.lo << "," << p.hi << ","
                  << stat.leaves << "," << stat.transverse << "," << stat.depth << "," << stat.pd
                  << "," << stat.contract << "," << stat.sign;
        if (stat.transverse)
            std::cout << "," << stat.least_s << "," << stat.least_h;
        else
            std::cout << ",,";
        std::cout << std::endl;
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
