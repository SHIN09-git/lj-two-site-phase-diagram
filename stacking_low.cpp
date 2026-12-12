// Shear extrema below the high-cell transition. At a simultaneous stationary
// point in x,z,d, freeze beta=U/T. Both horizontal derivatives of U-2beta*T
// must vanish. Factor each nearby-row force at the closest half-period phase.
#include "phase_rows.hpp"
#include "stacking_rows.hpp"
#include <cstdint>
#include <string>
using namespace phase_rows;
namespace {
constexpr double end_height = 549. / 256;
struct Count {
    std::uint64_t unused = 0, collision = 0, energy = 0, gradient = 0, negative = 0, horizontal = 0,
                  axis = 0;
} count;
bool upper;

struct Size {
    I grad, hess;
    Size operator+(Size b) const { return {grad + b.grad, hess + b.hess}; }
    Size times(I a) const { return {a * grad, a * hess}; }
};
// Uniform horizontal derivative bounds for the entire row at distance y.
// Use k A_k and k^2 A_k with k>=1, with a geometric tail.
Size at_height(int p, double y) {
    int j = std::min(768, int(128 * y));
    if (j < 110)
        throw std::runtime_error("background too close");
    static std::array<std::array<Size, 769>, 2> data{};
    auto &v = data[p == 6][j];
    if (v.grad.hi == 0) {
        I d(j / 128.), e = stacklj::decay(d), ek = e;
        stacklj::Factors<I> fac(p, d);
        for (int k = 1; k <= 10; ++k) {
            I w = I(2 * k) * pi;
            I a = fac.amp(w, ek).v;
            if (k == 10)
                a = a * I(2); // next ratio <= (11/10)^7 / 200
            v.grad = v.grad + a * w;
            v.hess = v.hess + a * squared(w);
            ek = ek * e;
        }
    }
    return v;
}
struct Rest {
    I gx, gz, xx, xz, zz;
};
Rest horizontal(I d, I e, I h, I beta) {
    auto term = [&](I y) { return at_height(6, y.lo) + at_height(3, y.lo).times(I(2) * beta); };
    // For all n>=1: background phases n(x-z) and displaced phases
    // (n+1)x-nz, (n+1)z-nx. The next weighted bound is <=4/200 times this one.
    I k = I(50) * reciprocal(49);
    auto a = term(h).times(I(2) * k), b = term(I(std::max(h.lo, (h + d).lo))).times(k),
         c = term(I(std::max(h.lo, (h + e).lo))).times(k);
    return {a.grad + I(2) * b.grad + c.grad, a.grad + b.grad + I(2) * c.grad,
            a.hess + I(4) * b.hess + c.hess, a.hess + I(2) * (b.hess + c.hess),
            a.hess + b.hess + I(4) * c.hess};
}
I secant(I x, I force, I xx) {
    I diff = x - I(.5 * std::round(2 * mid(x)));
    if (diff.lo > 0)
        return force * reciprocal(diff);
    if (diff.hi < 0)
        return negate(force) * reciprocal(negate(diff));
    return xx;
}
bool check(const Box &b, bool explain = false) {
    auto [x, d, z, e] = b;
    I h = d + e;
    if (d.lo > e.hi || h.lo > (upper ? end_height : top) || h.hi < (upper ? top : bottom)) {
        ++count.unused;
        return true;
    }
    h = intersect(h, upper ? I(top, end_height) : I(bottom, top));
    if ((squared(x) + squared(d)).hi <= (5. / 16) * (5. / 16)) {
        ++count.collision;
        return true;
    }
    if (width(x) > .125 || width(z) > .25 || width(d) > .125 || width(e) > .25 ||
        (squared(x) + squared(d)).lo < .03125)
        return false;
    if (rows.size() > 65536)
        rows.clear();
    const auto &base = upper ? height::far(d, e) : outer(x, d, z, e);
    const Row &aa = stored(x, d), &bb = stored(z, e);
    auto local = [&](I t, I u) { return aa.evaluate(t, u) + reflect_y(bb.evaluate(t, u)); };
    auto t = local(1, 0) + base[0], u = local(0, 1) + base[1];
    const I T = t.value, U = u.value;
    if (T.lo <= 0 || U.lo <= 0)
        return false;
    const I level = squared(T) - I(upper ? 4 : 3) * U;
    if (level.hi < 0) {
        ++count.energy;
        return true;
    }
    const I alpha(mid(U) / mid(T));
    const I delta =
        (local(negate(alpha), 1).value + base[1].value - alpha * base[0].value) * reciprocal(T);
    const I beta = intersect(U * reciprocal(T), alpha + delta);
    const auto s = local(I(-2) * alpha, 1);
    auto combine = [&](I v, I ft, I fu, I total) {
        return v + fu - I(2) * (alpha * ft + delta * total);
    };
    I dx = combine(s.x, base[0].x, base[1].x, t.x), dy = combine(s.y, base[0].y, base[1].y, t.y);
    if (excludes(dx) || excludes(dy)) {
        ++count.gradient;
        return true;
    }
    const I scale = I(2) * beta * reciprocal(T);
    const I xx = combine(s.xx, base[0].xx, base[1].xx, t.xx) - scale * squared(t.x);
    const I xy = combine(s.xy, base[0].xy, base[1].xy, t.xy) - scale * t.x * t.y;
    const I yy = combine(s.yy, base[0].yy, base[1].yy, t.yy) - scale * squared(t.y);
    const I det = xx * yy - squared(xy);
    if (xx.hi < 0 || yy.hi < 0 || det.hi < 0) {
        ++count.negative;
        return true;
    }
    auto neutral = [&](const height::Row &r) {
        auto t0 = r.evaluate(1, 0), a = r.evaluate(I(-2) * alpha, 1);
        return std::array<I, 2>{a.x - I(2) * delta * t0.x, a.xx - I(2) * delta * t0.xx};
    };
    auto a = neutral(aa), b0 = neutral(bb);
    auto r = horizontal(d, e, h, beta);
    if (excludes(a[0] + sym(r.gx.hi)) || excludes(b0[0] + sym(r.gz.hi))) {
        ++count.horizontal;
        return true;
    }
    auto A = secant(x, a[0], a[1]), B = secant(z, b0[0], b0[1]);
    I test = (A + sym(r.xx.hi)) * (B + sym(r.zz.hi)) - squared(sym(r.xz.hi));
    if (excludes(test)) {
        ++count.axis;
        return true;
    }
    if (explain) {
        std::cerr << "T,U,dx,dy,det,beta,ax,bz,A,B,rx,rz,xx,zz,xz,det2 ";
        for (I v : {T, U, dx, dy, det, beta, a[0], b0[0], A, B, r.gx, r.gz, r.xx, r.zz, r.xz, test})
            std::cerr << " [" << v.lo << "," << v.hi << "]";
        std::cerr << "\n";
    }
    return false;
}
void cover(Box b, int depth = 0) {
    if (check(b))
        return;
    Box next = b;
    const double r = std::min(1., std::pow((b.d.hi + .23) / b.e.lo, 3));
    double w[] = {width(b.x), width(b.d), r * width(b.z), r * width(b.e)};
    if (width(b.z) > .25)
        w[2] = width(b.z);
    if (width(b.e) > .25 || b.d.hi > b.e.lo)
        w[3] = width(b.e);
    int k = int(std::max_element(w, w + 4) - w);
    I *p[] = {&b.x, &b.d, &b.z, &b.e}, *q[] = {&next.x, &next.d, &next.z, &next.e};
    double c = mid(*p[k]);
    if (depth >= 74 || !(p[k]->lo < c && c < p[k]->hi)) {
        std::cerr << std::setprecision(15) << "unresolved x,d,z,e";
        for (auto f : p)
            std::cerr << " [" << f->lo << "," << f->hi << "]";
        std::cerr << std::endl;
        check(b, true);
        throw std::runtime_error("low shear");
    }
    p[k]->hi = q[k]->lo = c;
    cover(b, depth + 1);
    cover(next, depth + 1);
}
} // namespace
int main(int argc, char **argv) {
    height::check_arithmetic();
    const int start = argc >= 2 ? std::stoi(argv[1]) : 0,
              stop = argc >= 3 ? std::stoi(argv[2]) : 28;
    const int a = argc >= 4 ? std::stoi(argv[3]) : 0, b = argc >= 5 ? std::stoi(argv[4]) : 8;
    if (start < 0 || stop > 28 || start >= stop || a < 0 || b > 8 || a >= b)
        throw std::runtime_error("arguments");
    std::cout << "d_index,x_index,unused,collision,energy,gradient,negative,horizontal,axis"
              << std::endl;
    for (int j = start; j < stop; ++j)
        for (int k = a; k < b; ++k) {
            count = {};
            upper = j >= 18;
            int l = upper ? j - 10 : j;
            cover({{k / 16., (k + 1) / 16.},
                   {l / 16., (l + 1) / 16.},
                   {0, 1},
                   upper ? I(1, 2) : I(3. / 8, 19. / 8)});
            std::cout << j << "," << k << "," << count.unused << "," << count.collision << ","
                      << count.energy << "," << count.gradient << "," << count.negative << ","
                      << count.horizontal << "," << count.axis << std::endl;
        }
}
