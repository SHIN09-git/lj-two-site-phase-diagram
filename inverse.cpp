// Quantitative inverse bound for all configurations at low energy.
// The finite strip 11/8 < H < 2 follows from gap_global.cpp.
#include "energy_jet.hpp"
#include "phase_rows.hpp"
#include <memory>
#include <string>
using namespace phase_rows;
using namespace energies;
namespace {
constexpr double tcut = 1. / 16, hmin = 107. / 64, hmax = 115. / 64, qcut = 3. / 64;
const I twice_triangle = I(676424) * reciprocal(100000);
struct Counts {
    std::uint64_t empty = 0, core = 0, energy = 0, passed = 0;
} counts;

bool lower(Shape e, double target) {
    I x = e.tt - I(target), y = e.hh - I(target);
    return x.lo > 0 && (x * y - squared(e.th)).lo > 0;
}
void shape_bound(const Sheet &s, I t, I h, int depth = 0) {
    Sheet::Local m(s, t, h);
    const auto a = jet(m, 0), b = jet(m, 1);
    if (a.v.lo > 0 && b.v.lo > 0 && lower(per_atom(a, b), 5.)) {
        ++counts.passed;
        return;
    }
    if (depth >= 32)
        throw std::runtime_error("shape Hessian");
    if (width(t) > width(h)) {
        shape_bound(s, {t.lo, mid(t)}, h, depth + 1);
        shape_bound(s, {mid(t), t.hi}, h, depth + 1);
    } else {
        shape_bound(s, t, {h.lo, mid(h)}, depth + 1);
        shape_bound(s, t, {mid(h), h.hi}, depth + 1);
    }
}
// In the low-energy core use an actual row for the first background pair.
Fields remote_terms(I x, I d, I z, I e) {
    const I h = intersect(d + e, {11. / 8, 2}), t = x - z;
    Fields s = cache_higher(d, e);
    const auto &ref = stored(intersect(abs_interval(t), {0, 1}), h);
    static const I same[] = {ref_row(3), ref_row(6)};
    for (int i = 0; i < 2; ++i) {
        int p = i ? 6 : 3;
        auto &a = s[i];
        a = a + distant_one(x + t, h + d, p) + reflect_y(distant_one(z - t, h + e, p));
        a.value = a.value + same[i] + I(2) * ref.evaluate(p == 3, p == 6).value;
    }
    return s;
}
Shape jet_of(Derivatives q) { return {q.value, q.x, q.y, q.xx, q.xy, q.yy}; }
bool check(Box b, bool inside) {
    auto [x, d, z, e] = b;
    if (inside) {
        // Input box coordinates are (t,H,X,Y).
        x = I(.5) + I(.5) * b.x + b.z;
        z = I(.5) - I(.5) * b.x + b.z;
        d = I(.5) * b.d + b.e;
        e = I(.5) * b.d - b.e;
    }
    const I h = d + e, t = x - z, X = (x + z - I(1)) * I(.5), Y = (d - e) * I(.5);
    if (!inside) {
        if (d.lo > e.hi || h.hi < 11. / 8 || h.lo > 2 ||
            (squared(x) + squared(d)).hi <= 25. / 256) {
            ++counts.empty;
            return true;
        }
        if (absmax(t) <= tcut && h.lo >= hmin && h.hi <= hmax && absmax(X) <= qcut &&
            absmax(Y) <= qcut) {
            ++counts.core;
            return true;
        }
        if (width(x) > .125 || width(d) > .125 || width(z) > .25 || width(e) > .25 ||
            (squared(x) + squared(d)).lo < .03125)
            return false;
    }
    if (rows.size() > 65536)
        rows.clear();
    const auto bg = remote_terms(x, d, z, e);
    const auto &a = stored(x, d), &c = stored(z, e);
    const auto T = a.evaluate(1, 0) + reflect_y(c.evaluate(1, 0)) + bg[0];
    const auto U = a.evaluate(0, 1) + reflect_y(c.evaluate(0, 1)) + bg[1];
    const I v = T.value, u = U.value;
    if (v.lo <= 0 || u.lo <= 0)
        return false;
    if (inside) {
        if (lower(per_atom(jet_of(T), jet_of(U)), 12.)) {
            ++counts.passed;
            return true;
        }
        return false;
    }
    const I m(mid(v)), k = I(2) * m;
    auto below = [&](I B) {
        if ((squared(v) - B * u).hi < 0)
            return true;
        const I q = negate(B);
        const I s =
            a.evaluate(k, q).value + c.evaluate(k, q).value + k * bg[0].value + q * bg[1].value;
        return (s - squared(m) + squared(v - m)).hi < 0;
    };
    if (below(I(25. / 4))) {
        ++counts.energy;
        return true;
    }
    if (absmax(t) > .5)
        return false;
    const I mu = squared(t) + squared(h - root), rho = squared(X) + squared(Y);
    const I cost1 = I(4) * mu + I(12) * rho, cost2 = I(5) * (mu + rho);
    if (below(twice_triangle - I(std::max(cost1.hi, cost2.hi)))) {
        ++counts.passed;
        return true;
    }
    return false;
}
void cover(Box b, bool core, int depth = 0) {
    if (check(b, core))
        return;
    Box c = b;
    I *u[] = {&b.x, &b.d, &b.z, &b.e}, *v[] = {&c.x, &c.d, &c.z, &c.e};
    double a = core ? .5 : 1., r = core ? 1. : std::min(1., std::pow((b.d.hi + .18) / b.e.lo, 2));
    double w[] = {a * width(b.x), a * width(b.d), r * width(b.z), r * width(b.e)};
    if (!core && width(b.e) > .25)
        w[3] = width(b.e);
    if (!core && width(b.z) > .25)
        w[2] = width(b.z);
    int k = int(std::max_element(w, w + 4) - w);
    double m = mid(*u[k]);
    if (depth >= 62 || !(u[k]->lo < m && m < u[k]->hi)) {
        std::cerr << std::setprecision(14) << "unresolved core=" << core;
        for (auto i : u)
            std::cerr << " [" << i->lo << "," << i->hi << "]";
        std::cerr << std::endl;
        throw std::runtime_error("inverse bound");
    }
    u[k]->hi = v[k]->lo = m;
    cover(b, core, depth + 1);
    cover(c, core, depth + 1);
}
} // namespace
int main(int argc, char **argv) {
    height::check_arithmetic();
    const int a = argc > 1 ? std::stoi(argv[1]) : -2, b = argc > 2 ? std::stoi(argv[2]) : 16;
    if (a < -2 || b > 16 || a >= b)
        throw std::runtime_error("invalid range");
    std::cout << "slice,empty,core,energy,passed" << std::endl;
    for (int j = a; j < b; ++j) {
        counts = {};
        if (j == -2) {
            for (double low = hmin; low < hmax; low += 1. / 16) {
                auto p = std::make_unique<Sheet>(tcut / 2, low + 1. / 32);
                shape_bound(*p, {0, tcut}, {low, low + 1. / 16});
            }
        } else if (j == -1)
            cover({{0, tcut}, {hmin, hmax}, {-qcut, qcut}, {-qcut, qcut}}, true);
        else
            cover({{0, .5}, {j / 16., (j + 1) / 16.}, {0, 1}, {.5, 2.5}}, false);
        std::cout << j << "," << counts.empty << "," << counts.core << "," << counts.energy << ","
                  << counts.passed << std::endl;
    }
}
