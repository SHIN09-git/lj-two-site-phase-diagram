// Four-dimensional exterior certificate. x,z are the phases of the two
// nearest translated rows, whose vertical coordinates are d and -e.
// H=d+e and tau=x-z modulo one.  A separate argument is required for
// the central neighborhood in near_core().
#include "height_rows.hpp"
#include "phase_series.hpp"
#include <cstdint>
#include <string>
using namespace phase;
using namespace height;
namespace {
constexpr int remote_count = 9;
constexpr double hand_t = 5. / 16;
struct Box {
    I x, d, z, e;
};
struct Count {
    std::uint64_t unused = 0, core = 0, collision = 0, energy = 0, gradient = 0, negative = 0,
                  positive = 0;
} count;
std::map<Key, Row> rows;
const Row &stored(I x, I y) {
    return rows.try_emplace(Key{x.lo, x.hi, y.lo, y.hi}, x, y).first->second;
}
I abs_interval(I x) {
    if (x.lo >= 0)
        return x;
    if (x.hi <= 0)
        return negate(x);
    return I(0, absmax(x));
}
bool near_core(const Box &b) {
    auto [x, d, z, e] = b;
    if (absmax(x - z) > hand_t)
        return false;
    const double r = std::min(1. / 16, (I(std::max(bottom, (d + e).lo)) * reciprocal(24)).lo);
    return absmax(x + z - I(1)) * .5 <= r && absmax(d - e) * .5 <= r;
}
// For y>=1, bound the nonzero modes at a dyadic lower bound.
const FourierError &remote_error(int p, double y) {
    if (y < 1)
        throw std::runtime_error("row too near");
    static const FourierError table[][6] = {{{3, 2}, {3, 3}, {3, 4}, {3, 5}, {3, 6}, {3, 8}},
                                            {{6, 2}, {6, 3}, {6, 4}, {6, 5}, {6, 6}, {6, 8}}};
    return table[p == 6]
                [y >= 4 ? 5 : (y >= 3 ? 4 : (y >= 2.5 ? 3 : (y >= 2 ? 2 : (y >= 1.5 ? 1 : 0))))];
}
Derivatives vertical(I y, int p) {
    const auto &e = remote_error(p, y.lo);
    int s = 2 * p - 1;
    const I inv = reciprocal(y), v = integral_constant(p) * power(inv, s);
    return {v + e.val, e.first,  negate(I(s) * v * inv) + e.first,
            e.second,  e.second, I(s * (s + 1)) * squared(inv) * v + e.second};
}
I tail(I h, int l) {
    I a = reciprocal(h), b = reciprocal(remote_count);
    return I(2) * power(a, l) * power(b, l - 1) * reciprocal(l - 1) +
           I(2 * l) * reciprocal(l - 1) * power(a, l - 1) * power(b, l - 2) * reciprocal(l - 2);
}
I ref_row(int p) {
    I v(0);
    for (int j = 1; j <= 32; ++j)
        v = v + I(2) * power(reciprocal(j), 2 * p);
    return v + I(0, (I(2) * power(reciprocal(32), 2 * p - 1) * reciprocal(2 * p - 1)).hi);
}
I background(int p, I phase, I h) {
    // Only the first pair of background rows can require a phase.
    static const I center[] = {ref_row(3), ref_row(6)};
    I bg = center[p == 6];
    if (h.lo >= 1.5)
        return bg + I(2) * vertical(h, p).value;
    I x = abs_interval(phase);
    x = intersect(x, {0, 1});
    const auto &near = stored(x, h);
    return bg + I(2) * near.evaluate(p == 3, p == 6).value;
}
Fields higher(I d, I e) {
    I h = intersect(d + e, {bottom, top});
    Fields all{};
    for (int i = 0; i < 2; ++i) {
        int p = i ? 6 : 3, l = 2 * p;
        auto &out = all[i];
        for (int n = 2; n <= remote_count; ++n) {
            I y = I(n) * h;
            out = out + vertical(y + d, p) + reflect_y(vertical(y + e, p));
            out.value = out.value + I(2) * vertical(y, p).value;
        }
        out.value = out.value + I(0, (I(4) * tail(h.lo, l)).hi);
        I a = sym((I(2 * l) * tail(h.lo, l + 1)).hi),
          b = sym((I(2 * l * (l + 1)) * tail(h.lo, l + 2)).hi);
        out.x = out.x + a;
        out.y = out.y + a;
        out.xx = out.xx + b;
        out.xy = out.xy + b;
        out.yy = out.yy + b;
    }
    return all;
}
const Fields &cache_higher(I d, I e) {
    static std::map<Key, Fields> cache;
    if (cache.size() > 32768)
        cache.clear();
    auto [it, added] = cache.try_emplace(Key{d.lo, d.hi, e.lo, e.hi});
    if (added)
        it->second = higher(d, e);
    return it->second;
}
Derivatives distant_one(I x, I y, int p) {
    if (y.lo >= 1.5)
        return vertical(y, p);
    I arg = x - I(std::floor(mid(x)));
    if (arg.hi > 1)
        arg = arg - I(1);
    bool reflect = arg.hi <= 0;
    if (reflect)
        arg = negate(arg);
    // When straddling phase zero evaluate by symmetry and enclose odd terms.
    bool both = arg.lo < 0;
    arg = abs_interval(arg);
    if (arg.hi > 1)
        throw std::runtime_error("phase range");
    auto val = stored(arg, y).evaluate(p == 3, p == 6);
    if (reflect) {
        val.x = negate(val.x);
        val.xy = negate(val.xy);
    }
    if (both) {
        val.x = sym(absmax(val.x));
        val.xy = sym(absmax(val.xy));
    }
    return val;
}
Fields outer(I x, I d, I z, I e) {
    const I h = intersect(d + e, {bottom, top}), t = x - z;
    Fields s = cache_higher(d, e);
    for (int i = 0; i < 2; ++i) {
        int p = i ? 6 : 3;
        auto &a = s[i];
        a = a + distant_one(x + t, h + d, p) + reflect_y(distant_one(z - t, h + e, p));
        a.value = a.value + background(p, t, h);
    }
    return s;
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
