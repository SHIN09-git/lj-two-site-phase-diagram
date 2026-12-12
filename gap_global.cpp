// The branch gap can only close on D=0. Rule out an interior shear
// stationary point below -25/8 per atom. Also certify the tall-cell cutoff.
#include "phase_rows.hpp"
#include <string>
using namespace phase_rows;
namespace {
constexpr double B = 25. / 4, min_t = 3. / 16, min_h = 11. / 8, max_h = 2;
struct Counts {
    std::uint64_t empty = 0, collision = 0, energy = 0, gradient = 0, shear = 0;
} count;

// Bound the shear derivative (the atom is carried by the center).
// For n>=1 the two background rows have weight n, the two shifted
// rows weight n+1/2. Each horizontal derivative has zero Fourier mean.
I shear_error(I h, I d, I e, int p) {
    I sum(0);
    for (int n = 1; n <= remote_count; ++n) {
        I y = I(n) * h;
        sum = sum + I(2 * n) * remote_error(p, y.lo).first +
              I(n + .5) * (remote_error(p, (y + d).lo).first + remote_error(p, (y + e).lo).first);
    }
    // At n>N the total weight is <=5n. Integrate from N.
    const int l = 2 * p + 1;
    const I a = reciprocal(h.lo), b = reciprocal(remote_count);
    I rest = I(5 * (l - 1)) *
             (I(2) * power(a, l) * power(b, l - 2) * reciprocal(l - 2) +
              I(2 * l) * reciprocal(l - 1) * power(a, l - 1) * power(b, l - 3) * reciprocal(l - 3));
    return sum + sym(rest.hi);
}
bool check(Box box, bool high, bool explain = false) {
    auto [x, d, z, e] = box;
    const bool tall = e.hi == inf;
    I h = d + e, delta = abs_interval(x - z);
    if (d.lo > e.hi || h.hi < (high ? top : bottom) || (!high && h.lo > top)) {
        ++count.empty;
        return true;
    }
    // The only low-energy interior critical points needed have
    // t=dist(x-z,Z)>=3/16. End strips are checked at every t.
    if (!high && h.lo > min_h && h.hi < max_h && (delta.hi < min_t || delta.lo > 1 - min_t)) {
        ++count.empty;
        return true;
    }
    if ((squared(x) + squared(d)).hi <= 25. / 256) {
        ++count.collision;
        return true;
    }
    if (width(x) > .125 || width(d) > .125 || (!tall && (width(z) > .25 || width(e) > .25)) ||
        (squared(x) + squared(d)).lo < .03125)
        return false;
    if (rows.size() > 65536)
        rows.clear();
    Fields rest = high ? height::far(d, e) : outer(x, d, z, e);
    const auto &aa = stored(x, d);
    const auto *bb = tall ? nullptr : &stored(z, e);
    auto eval = [&](I t, I u) {
        auto v = aa.evaluate(t, u);
        if (bb)
            v = v + reflect_y(bb->evaluate(t, u));
        return v;
    };
    const auto T = eval(1, 0) + rest[0], U = eval(0, 1) + rest[1];
    I level = squared(T.value) - I(B) * U.value;
    if (level.hi < 0) {
        ++count.energy;
        return true;
    }
    if (T.value.lo <= 0 || U.value.lo <= 0)
        return false;
    const I center(mid(T.value));
    I q = I(2) * center;
    level = eval(q, -B).value + q * rest[0].value - I(B) * rest[1].value - squared(center) +
            squared(T.value - center);
    if (level.hi < 0) {
        ++count.energy;
        return true;
    }
    if (high || h.lo <= min_h || h.hi >= max_h)
        return false;
    const I alpha(mid(U.value) / mid(T.value));
    const I diff = (eval(negate(alpha), 1).value + rest[1].value - alpha * rest[0].value) *
                   reciprocal(T.value);
    const auto a = aa.evaluate(I(-2) * alpha, 1), b = bb->evaluate(I(-2) * alpha, 1);
    I dx = a.x + b.x + rest[1].x - I(2) * (alpha * rest[0].x + diff * T.x);
    I dy = a.y - b.y + rest[1].y - I(2) * (alpha * rest[0].y + diff * T.y);
    if (excludes(dx) || excludes(dy)) {
        ++count.gradient;
        return true;
    }
    if (h.lo < 1.5)
        return false;
    I g = shear_error(h, d, e, 3), k = shear_error(h, d, e, 6);
    I first = I(.5) * (aa.evaluate(1, 0).x - bb->evaluate(1, 0).x) + g;
    I dt = I(.5) * (a.x - b.x) + k - I(2) * (alpha * g + diff * first);
    if (excludes(dt)) {
        ++count.shear;
        return true;
    }
    if (explain) {
        std::cerr << "R,dx,dy,dt ";
        for (I v : {squared(T.value) * reciprocal(U.value), dx, dy, dt})
            std::cerr << "[" << v.lo << "," << v.hi << "]";
        std::cerr << std::endl;
    }
    return false;
}

void cover(Box b, bool high, int depth = 0) {
    if (check(b, high))
        return;
    const bool tall = b.e.hi == inf;
    double ratio = std::min(1., std::pow((b.d.hi + .25) / b.e.lo, 3));
    double w[] = {width(b.x), width(b.d), tall ? 0 : ratio * width(b.z),
                  tall ? 0 : ratio * width(b.e)};
    if (!tall && (width(b.e) > .25 || b.d.hi > b.e.lo))
        w[3] = width(b.e);
    if (!tall && width(b.z) > .25)
        w[2] = width(b.z);
    const int k = int(std::max_element(w, w + 4) - w);
    Box next = b;
    I *a[] = {&b.x, &b.d, &b.z, &b.e}, *c[] = {&next.x, &next.d, &next.z, &next.e};
    const double m = mid(*a[k]);
    if (depth >= 64 || !(a[k]->lo < m && m < a[k]->hi)) {
        std::cerr << std::setprecision(12) << "unresolved high=" << high << " x,d,z,e ";
        for (I *v : a)
            std::cerr << "[" << v->lo << "," << v->hi << "]";
        std::cerr << std::endl;
        check(b, high, true);
        throw std::runtime_error("gap global");
    }
    a[k]->hi = c[k]->lo = m;
    cover(b, high, depth + 1);
    cover(next, high, depth + 1);
}
} // namespace

int main(int argc, char **argv) {
    height::check_arithmetic();
    int a = argc > 1 ? std::stoi(argv[1]) : -2, b = argc > 2 ? std::stoi(argv[2]) : 18;
    if (a < -2 || b > 18 || a >= b)
        throw std::runtime_error("invalid range");
    std::cout << "slice,empty,collision,energy,gradient,shear" << std::endl;
    for (int j = a; j < b; ++j) {
        count = {};
        if (j == -2)
            cover({{0, .5}, {.5, 2}, {0, 1}, {3, inf}}, true);
        else if (j == -1)
            cover({{0, .5}, {.5, 2}, {0, 1}, {1, 3}}, true);
        else
            cover({{0, .5}, {j / 16., (j + 1) / 16.}, {0, 1}, {3. / 8, 19. / 8}}, false);
        std::cout << j << "," << count.empty << "," << count.collision << "," << count.energy << ","
                  << count.gradient << "," << count.shear << std::endl;
    }
}
