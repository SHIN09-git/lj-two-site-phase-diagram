// Two dividing sections for the component theorem. Use unconstrained
// first derivatives inside each section. The two critical neighborhoods
// are separated by strict block convexity, without a Hessian spectral gap
// on the full four-dimensional space.
#include "force_blocks.hpp"
namespace sections {
using namespace allcrit;
struct Count {
    std::uint64_t empty{}, near{}, energy{}, gradient{}, target{};
} count;
constexpr double step = 1. / 1048576;
constexpr double md = 919855 * step, me = 1040988 * step;
constexpr double rc = 1. / 2048, rz = 1. / 256;
Box critical(bool unit) {
    auto square = [](double v, double r) { return I(v - r, v + r); };
    I a = square(.5, rc);
    if (unit)
        return {a, a, a, a};
    return {square(.5, rz), square(md, rz), 0, square(me, rz)};
}
bool subset(I a, I b) { return a.lo >= b.lo && a.hi <= b.hi; }
void local(bool unit) {
    auto q = critical(unit);
    auto t = complete(q, 3), u = complete(q, 6);
    auto X = hess(t, u, false), Y = hess(t, u, true);
    if (unit) {
        if (!(X.index() == 0 && (Y.a - I(2) * Y.b + Y.c).lo > 0))
            throw std::runtime_error("unit isolator");
    } else if (!(X.a.lo > 0 && Y.index() == 0))
        throw std::runtime_error("phase isolator");
}
bool check(Box b, bool unit, bool debug = false) {
    auto [x, d, z, e] = b;
    I h = d + e;
    if (h.hi < bottom || h.lo > top) {
        ++count.empty;
        return true;
    }
    I w = I(.5) - abs_interval(z - I(.5));
    I a1 = squared(d) + squared(x), a2 = squared(e) + squared(w);
    if (std::min(a1.hi, a2.hi) <= 25. / 256) {
        ++count.near;
        return true;
    }
    auto core = critical(unit);
    if (subset(x, core.x) && subset(z, core.z) && subset(d, core.d) && subset(e, core.e)) {
        ++count.target;
        return true;
    }
    if (width(x) > .125 || width(z) > .125 || width(d) > .125 || width(e) > .125 ||
        std::min(a1.lo, a2.lo) < .04)
        return false;
    if (rows.size() > 32768)
        rows.clear();
    auto a = complete(b, 3, false), c = complete(b, 6, false);
    if (a.v.lo <= 0 || c.v.lo <= 0)
        return false;
    I threshold = unit ? I(267) * reciprocal(50) : I(6);
    if ((squared(a.v) - threshold * c.v).hi < 0) {
        ++count.energy;
        return true;
    }
    I k = I(2) * c.v * reciprocal(a.v);
    I X = c.x - k * a.x, Z = c.z - k * a.z, D = c.d - k * a.d, E = c.e - k * a.e;
    if (unit ? (excludes(X) || excludes(Z) || excludes(D - E))
             : (h.lo > bottom && d.lo > 0 && e.lo > 0 &&
                (excludes(X) || excludes(D) || excludes(E)))) {
        ++count.gradient;
        return true;
    }
    if (debug) {
        std::cerr << std::setprecision(16) << "x,d,z,e,h,E,X,Z,D,E";
        for (I v : {x, d, z, e, h, negate(I(.5) * squared(a.v) * reciprocal(c.v)), X, Z, D, E})
            std::cerr << " [" << v.lo << "," << v.hi << "]";
        std::cerr << "\n";
    }
    return false;
}
void cover(Box b, bool unit, int depth = 0) {
    if (unit)
        b.e = {1 - b.d.hi, 1 - b.d.lo};
    if (check(b, unit))
        return;
    if (depth > 54) {
        check(b, unit, true);
        throw std::runtime_error("section");
    }
    Box p = b;
    I *a[] = {&b.x, &b.d, &b.z, &b.e}, *c[] = {&p.x, &p.d, &p.z, &p.e};
    double W[] = {width(b.x), width(b.d), width(b.z), unit ? 0 : width(b.e)};
    int k = int(std::max_element(W, W + 4) - W);
    double midpt = mid(*a[k]);
    if (!(a[k]->lo < midpt && midpt < a[k]->hi))
        throw std::runtime_error("subdivision");
    a[k]->hi = c[k]->lo = midpt;
    cover(b, unit, depth + 1);
    cover(p, unit, depth + 1);
}
} // namespace sections
int main(int argc, char **argv) try {
    using namespace sections;
    height::check_arithmetic();
    local(true);
    local(false);
    int a = argc >= 2 ? std::stoi(argv[1]) : 0, b = argc >= 3 ? std::stoi(argv[2]) : 22;
    if (a < 0 || a >= b || b > 22)
        throw std::runtime_error("range");
    std::cout << "part,empty,collision,energy,gradient,isolator" << std::endl;
    for (int i = a; i < b; ++i) {
        count = {};
        if (i < 4)
            cover({{0, .5}, {i / 8., (i + 1) / 8.}, {0, 1}, 0}, true);
        else
            cover({{0, .5}, {(i - 4) / 8., (i - 3) / 8.}, 0, {0, 2.25}}, false);
        std::cout << i << "," << count.empty << "," << count.near << "," << count.energy << ","
                  << count.gradient << "," << count.target << std::endl;
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
