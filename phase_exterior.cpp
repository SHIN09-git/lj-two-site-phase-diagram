// Four-dimensional exterior certificate. x,z are the phases of the two
// nearest translated rows, whose vertical coordinates are d and -e.
// H=d+e and tau=x-z modulo one.  A separate argument is required for
// the central neighborhood in near_core().
#include "phase_rows.hpp"
#include <cstdint>
#include <string>
using namespace phase_rows;
namespace {
constexpr double hand_t = 5. / 16;
struct Count {
    std::uint64_t unused = 0, core = 0, collision = 0, energy = 0, gradient = 0, negative = 0,
                  positive = 0;
} count;
bool near_core(const Box &b) {
    auto [x, d, z, e] = b;
    if (absmax(x - z) > hand_t)
        return false;
    const double r = std::min(1. / 16, (I(std::max(bottom, (d + e).lo)) * reciprocal(24)).lo);
    return absmax(x + z - I(1)) * .5 <= r && absmax(d - e) * .5 <= r;
}
bool check(const Box &b, bool explain = false) {
    auto [x, d, z, e] = b;
    I h = d + e;
    if (d.lo > e.hi || h.lo > top || h.hi < bottom) {
        ++count.unused;
        return true;
    }
    if (near_core(b)) {
        ++count.core;
        return true;
    }
    if ((squared(x) + squared(d)).hi <= (5. / 16) * (5. / 16)) {
        ++count.collision;
        return true;
    }
    if (width(x) > .125 || width(z) > .25 || width(d) > .125 || width(e) > .25 ||
        (squared(x) + squared(d)).lo < .03125)
        return false;
    if (rows.size() > 65536)
        rows.clear();
    const auto &base = outer(x, d, z, e);
    const Row &aa = stored(x, d), &bb = stored(z, e);
    auto local = [&](I t, I u) { return aa.evaluate(t, u) + reflect_y(bb.evaluate(t, u)); };
    auto t = local(1, 0) + base[0], u = local(0, 1) + base[1];
    const I T = t.value, U = u.value;
    if (T.lo <= 0 || U.lo <= 0)
        return false;
    const I level = squared(T) - I(3) * U;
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
    I shear = abs_interval(x - z);
    const bool not_anchor = h.hi < 1 || h.lo > 1 || (shear.lo > 0 && shear.hi < 1);
    const I bound = squared(T) - I(6.5) * U;
    if (explain) {
        std::cerr << "T,U,L,dx,dy,xx,xy,yy,det,bound";
        for (I g : {T, U, level, dx, dy, xx, xy, yy, det, bound})
            std::cerr << " [" << g.lo << "," << g.hi << "]";
        std::cerr << std::endl;
    }
    if (xx.lo > 0 && yy.lo > 0 && det.lo > 0 && level.lo > 0 && bound.hi < 0 && not_anchor &&
        d.hi < e.lo && d.lo > 0) {
        ++count.positive;
        return true;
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
    if (depth >= 65 || !(p[k]->lo < c && c < p[k]->hi)) {
        std::cerr << std::setprecision(15) << "unresolved x,d,z,e";
        for (auto f : p)
            std::cerr << " [" << f->lo << "," << f->hi << "]";
        std::cerr << std::endl;
        check(b, true);
        throw std::runtime_error("exterior");
    }
    p[k]->hi = q[k]->lo = c;
    cover(b, depth + 1);
    cover(next, depth + 1);
}
} // namespace
int main(int argc, char **argv) {
    height::check_arithmetic();
    const int start = argc >= 2 ? std::stoi(argv[1]) : 0,
              stop = argc >= 3 ? std::stoi(argv[2]) : 18;
    const int a = argc >= 4 ? std::stoi(argv[3]) : 0, b = argc >= 5 ? std::stoi(argv[4]) : 8;
    if (start < 0 || stop > 18 || start >= stop || a < 0 || b > 8 || a >= b)
        throw std::runtime_error("arguments");
    std::cout << "d_index,x_index,unused,core,collision,energy,gradient,negative,positive"
              << std::endl;
    for (int j = start; j < stop; ++j)
        for (int k = a; k < b; ++k) {
            count = {};
            cover({{k / 16., (k + 1) / 16.}, {j / 16., (j + 1) / 16.}, {0, 1}, {3. / 8, 19. / 8}});
            std::cout << j << "," << k << "," << count.unused << "," << count.core << ","
                      << count.collision << "," << count.energy << "," << count.gradient << ","
                      << count.negative << "," << count.positive << std::endl;
        }
}
