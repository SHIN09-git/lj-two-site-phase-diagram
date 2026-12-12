// Cover also the high-energy shifts that the phase-diagram proof discarded.
// At any stationary point with PSD shift Hessian we certify the energy cutoff.
#include "phase_rows.hpp"
#include <cstdint>
#include <string>
using namespace phase_rows;
namespace {
struct Count {
    std::uint64_t unused = 0, collision = 0, radial = 0, low_energy = 0, gradient = 0, negative = 0;
} count;
bool upper;
bool check(const Box &b, bool explain = false) {
    auto [x, d, z, e] = b;
    I h = d + e;
    const bool tall = e.hi == inf;
    if (d.lo > e.hi || (!upper && h.lo > top) || h.hi < (upper ? top : bottom)) {
        ++count.unused;
        return true;
    }
    // Only reduced bases are needed. Reflection and a horizontal period
    // change neither the shape nor the Hessian test.
    I tau = I(.5) - abs_interval(abs_interval(x - z) - I(.5));
    if ((squared(h) + squared(tau)).hi < 1) {
        ++count.unused;
        return true;
    }
    if ((squared(x) + squared(d)).hi <= (29. / 64) * (29. / 64)) {
        ++count.collision;
        return true;
    }
    if (width(x) > .125 || (!tall && width(z) > .25) || width(d) > .125 ||
        (!tall && width(e) > .25) || (squared(x) + squared(d)).lo < .03125)
        return false;
    if (rows.size() > 65536)
        rows.clear();
    const auto &base = upper ? height::far(d, e) : outer(x, d, z, e);
    const Row &aa = stored(x, d);
    const Row *bb = tall ? nullptr : &stored(z, e);
    auto local = [&](I t, I u) {
        auto a = aa.evaluate(t, u);
        return tall ? a : a + reflect_y(bb->evaluate(t, u));
    };
    auto t = local(1, 0) + base[0], u = local(0, 1) + base[1];
    const I T = t.value, U = u.value;
    if (T.lo <= 0 || U.lo <= 0)
        return false;
    const I k(upper ? 4 : 3);
    I level = squared(T) - k * U;
    if (level.lo > 0) {
        ++count.low_energy;
        return true;
    }
    I t0(mid(T)), q = I(2) * t0;
    level = local(q, negate(k)).value + q * base[0].value - k * base[1].value - squared(t0) +
            squared(T - t0);
    if (level.lo > 0) {
        ++count.low_energy;
        return true;
    }
    const I alpha(mid(U) / mid(T));
    const I delta =
        (local(negate(alpha), 1).value + base[1].value - alpha * base[0].value) * reciprocal(T);
    const I beta = intersect(U * reciprocal(T), alpha + delta);
    // Relative to any one translated atom, the other normalized weights
    // all grow along the outward radial ray if the chosen one is closest.
    I w = I(.5) - abs_interval(z - I(.5));
    I ra = squared(x) + squared(d), rb = squared(w) + squared(e);
    auto radial = [&](I first, I other, I next) {
        I sigma(std::min({1., squared(h + d).lo, other.lo, next.lo}));
        return first.hi < sigma.lo && (beta * power(sigma, 3)).lo > 1;
    };
    if (radial(ra, rb, squared(I(1) - x) + squared(d)) ||
        radial(rb, ra, squared(I(1) - w) + squared(e))) {
        ++count.radial;
        return true;
    }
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

    if (explain) {
        std::cerr << "T,U,L,dx,dy,xx,xy,yy,det";
        for (I v : {T, U, level, dx, dy, xx, xy, yy, det})
            std::cerr << " [" << v.lo << "," << v.hi << "]";
        std::cerr << std::endl;
    }
    return false;
}
void cover(Box b, int depth = 0) {
    if (check(b))
        return;
    Box next = b;
    const bool tall = b.e.hi == inf;
    const double r = tall ? 0 : std::min(1., std::pow((b.d.hi + .23) / b.e.lo, 3));
    double w[] = {width(b.x), width(b.d), r * width(b.z), tall ? 0 : r * width(b.e)};
    if (!tall && width(b.z) > .25)
        w[2] = width(b.z);
    if (!tall && (width(b.e) > .25 || b.d.hi > b.e.lo))
        w[3] = width(b.e);
    int k = int(std::max_element(w, w + 4) - w);
    I *p[] = {&b.x, &b.d, &b.z, &b.e}, *q[] = {&next.x, &next.d, &next.z, &next.e};
    double c = mid(*p[k]);
    if (depth >= 76 || !(p[k]->lo < c && c < p[k]->hi)) {
        std::cerr << std::setprecision(15) << "unresolved x,d,z,e";
        for (auto f : p)
            std::cerr << " [" << f->lo << "," << f->hi << "]";
        std::cerr << std::endl;
        check(b, true);
        throw std::runtime_error("high-energy well");
    }
    p[k]->hi = q[k]->lo = c;
    cover(b, depth + 1);
    cover(next, depth + 1);
}
} // namespace
int main(int argc, char **argv) {
    height::check_arithmetic();
    const int start = argc >= 2 ? std::stoi(argv[1]) : 0,
              stop = argc >= 3 ? std::stoi(argv[2]) : 50;
    const int a = argc >= 4 ? std::stoi(argv[3]) : 0, b = argc >= 5 ? std::stoi(argv[4]) : 8;
    if (start < 0 || stop > 50 || start >= stop || a < 0 || b > 8 || a >= b)
        throw std::runtime_error("arguments");
    std::cout << "d_index,x_index,unused,collision,radial,low_energy,gradient,negative"
              << std::endl;
    for (int j = start; j < stop; ++j)
        for (int k = a; k < b; ++k) {
            count = {};
            upper = j >= 18;
            int l = upper ? (j - 18) % 16 : j;
            double scale = upper ? 8. : 16.;
            I e = j >= 34 ? I(3, inf) : (upper ? I(1, 3) : I(3. / 8, 19. / 8));
            cover({{k / 16., (k + 1) / 16.}, {l / scale, (l + 1) / scale}, {0, 1}, e});
            std::cout << j << "," << k << "," << count.unused << "," << count.collision << ","
                      << count.radial << "," << count.low_energy << "," << count.gradient << ","
                      << count.negative << std::endl;
        }
}
