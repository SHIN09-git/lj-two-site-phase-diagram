// Exclude singular low local minima for the full two-parameter family.
// Fold by inversion, then reflect horizontally, so 0<=d<=e, 0<=x<=1/2.
// The two closest translated rows have phases x,z and vertical coordinates d,-e.
#include "height_rows.hpp"
#include <string>

using namespace height;
struct Box {
    I x, d, z, e;
};
struct Counts {
    std::uint64_t empty = 0, center = 0, energy = 0, gradient = 0, negative = 0, positive = 0;
};
Counts counts;

bool in_core(const Box &b) {
    const auto &[x, d, z, e] = b;
    if (x.lo < .375 || z.lo < .375 || z.hi > .625)
        return false;
    return (d + e).hi <= high && absmax(x - z) <= max_shear &&
           absmax((x + z) * I(.5) - I(.5)) <= radius && absmax((d - e) * I(.5)) <= radius;
}

// This small rectangle supplies the initial count at H=6.
constexpr double pmin = 15. / 32, dmin = 27. / 32, dmax = 29. / 32;

bool check(const Box &b, bool anchor) {
    const auto &[x, d, z, e] = b;
    if (d.lo > e.hi || (d + e).hi < low) {
        ++counts.empty;
        return true;
    }
    if (in_core(b)) {
        ++counts.center;
        return true;
    }
    const bool tall = e.hi == inf;
    if (width(x) > .25 || width(d) > .25 || (!tall && (width(z) > .5 || width(e) > .5)))
        return false;
    const auto &base = far(d, e);
    const Row &a = row(x, d);
    const Row *second = tall ? nullptr : &row(z, e);
    auto local = [&](I t, I u) {
        auto s = a.evaluate(t, u);
        if (second)
            s = s + reflect_y(second->evaluate(t, u));
        return s;
    };
    const auto t = local(1, 0) + base[0], u = local(0, 1) + base[1];
    const I T = t.value, U = u.value;
    if (!(T.lo > 0 && U.lo > 0))
        return false;
    const I level = squared(T) - I(4) * U;
    if (!anchor && level.hi < 0) {
        ++counts.energy;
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
    if (!anchor && (excludes(combine(s.x, base[0].x, base[1].x, t.x)) ||
                    excludes(combine(s.y, base[0].y, base[1].y, t.y)))) {
        ++counts.gradient;
        return true;
    }
    // Hessian of -T^2/U divided by (T/U)^2. At a stationary point
    // U_i=2 beta T_i; in the anchor rectangle use the unrestricted Hessian.
    const I qx = anchor ? u.x - beta * t.x : beta * t.x;
    const I qy = anchor ? u.y - beta * t.y : beta * t.y;
    const I factor = I(2) * reciprocal(U);
    const I xx = combine(s.xx, base[0].xx, base[1].xx, t.xx) - factor * squared(qx);
    const I xy = combine(s.xy, base[0].xy, base[1].xy, t.xy) - factor * qx * qy;
    const I yy = combine(s.yy, base[0].yy, base[1].yy, t.yy) - factor * squared(qy);
    const I det = xx * yy - squared(xy);
    if (!anchor && (xx.hi < 0 || yy.hi < 0 || det.hi < 0)) {
        ++counts.negative;
        return true;
    }
    const bool interior = d.hi < e.lo && d.lo > .5 && d.hi < 2;
    const bool localized = !tall || (x.lo >= pmin && d.lo >= dmin && d.hi <= dmax);
    if (xx.lo > 0 && yy.lo > 0 && det.lo > 0 && (anchor || (interior && localized && level.lo > 0))) {
        ++counts.positive;
        return true;
    }
    return false;
}

void cover(Box b, bool anchor = false, int depth = 0) {
    if (check(b, anchor))
        return;
    const bool tall = b.e.hi == inf;
    const double weight = tall ? 0 : std::min(1., std::pow((b.d.hi + .06) / b.e.lo, 5));
    double widths[] = {width(b.x), width(b.d), weight * width(b.z), tall ? 0 : weight * width(b.e)};
    if (!tall && width(b.e) > .5)
        widths[3] = width(b.e);
    if (!tall && width(b.z) > .5)
        widths[2] = width(b.z);
    if (!tall && b.d.hi >= b.e.lo)
        widths[3] = width(b.e);
    int i = int(std::max_element(widths, widths + 4) - widths);
    Box other = b;
    I *a[] = {&b.x, &b.d, &b.z, &b.e}, *c[] = {&other.x, &other.d, &other.z, &other.e};
    double center = mid(*a[i]);
    if (depth >= 68 || !(a[i]->lo < center && center < a[i]->hi)) {
        std::cerr << std::setprecision(15) << "unresolved (x,d,z,e) anchor=" << anchor;
        for (auto q : a)
            std::cerr << " [" << q->lo << "," << q->hi << "]";
        std::cerr << std::endl;
        throw std::runtime_error("unresolved box");
    }
    a[i]->hi = c[i]->lo = center;
    cover(b, anchor, depth + 1);
    cover(other, anchor, depth + 1);
}

void report(const std::string &label) {
    std::cout << label << "," << counts.empty << "," << counts.center << "," << counts.energy << ","
              << counts.gradient << "," << counts.negative << "," << counts.positive << std::endl;
    counts = {};
}
int main(int argc, char **argv) {
    check_arithmetic();
    const int first = argc > 1 ? std::stoi(argv[1]) : -1, last = argc > 2 ? std::stoi(argv[2]) : 16;
    if (first < -1 || last > 16 || first >= last)
        throw std::runtime_error("invalid range");
    std::cout << "slice,empty,central,energy,gradient,negative,positive" << std::endl;
    if (first < 0) {
        cover({{pmin, .5}, {dmin, dmax}, {0, 1}, {3, inf}}, true);
        report("anchor");
        cover({{0, .5}, {.5, 2}, {0, 1}, {3, inf}});
        report("far");
    }
    for (int j = std::max(first, 0); j < last; j++) {
        cover({{0, .5}, {.5, 2}, {j / 16., (j + 1) / 16.}, {1, 3}});
        report(std::to_string(j));
    }
}
