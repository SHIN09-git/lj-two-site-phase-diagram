// All critical points before minimizing over the relative displacement.
// x,z are the phases of the two nearest shifted rows, d,e their distances.
// Neither a positive displacement Hessian nor an energy cutoff is assumed.
#include "phase_rows.hpp"
#include <cstdint>
#include <string>

namespace allcrit {
using namespace phase_rows;

struct Block {
    I a, b, c; // two diagonal entries and a mixed entry in (a,b;b,c)
    void add(I w, int i, int j) {
        a = a + I(i * i) * w;
        b = b + I(i * j) * w;
        c = c + I(j * j) * w;
    }
    void pad(I w) {
        a = a + w;
        b = b + w;
        c = c + w;
    }
    int index() const {
        I det = a * c - squared(b);
        if (det.hi < 0)
            return 1;
        if (det.lo > 0 && a.lo > 0)
            return 0;
        if (det.lo > 0 && a.hi < 0)
            return 2;
        return -1;
    }
};

struct Sum {
    I v, x, z, d, e;
    Block horizontal, vertical_part;
    void add(Derivatives r, int i, int j, int mult = 1, bool hessian = false) {
        v = v + I(mult) * r.value;
        x = x + I(mult * i) * r.x;
        z = z + I(mult * j) * r.x;
        d = d + I(mult * std::abs(i)) * r.y;
        e = e + I(mult * std::abs(j)) * r.y;
        if (hessian) {
            horizontal.add(I(mult) * r.xx, i, j);
            vertical_part.add(I(mult) * r.yy, std::abs(i), std::abs(j));
        }
    }
    void pad(I h, int l, int n, bool hessian) {
        I a = reciprocal(h.lo), b = reciprocal(n);
        I error = I(4) * (I(2) * power(a, l) * power(b, l - 1) * reciprocal(l - 1) +
                          I(2 * l) * reciprocal(l - 1) * power(a, l - 1) * power(b, l - 2) *
                              reciprocal(l - 2));
        I ratio = I(n + 1) * a * b;
        I g = sym((I(l) * ratio * error).hi);
        v = v + I(0, error.hi);
        x = x + g;
        z = z + g;
        d = d + g;
        e = e + g;
        if (hessian) {
            I k = sym((I(l * (l + 1)) * squared(ratio) * error).hi);
            horizontal.pad(k);
            vertical_part.pad(k);
        }
    }
};

// Reduce any phase modulo one with reflection. For intervals crossing
// a symmetry axis use an enclosure of both signs of the first derivative.
Derivatives term(I x, I y, I ct, I cu) {
    x = x - I(std::round(mid(x)));
    I a = abs_interval(x);
    if (a.hi > 1)
        throw std::runtime_error("phase interval");
    auto r = stored(a, y).evaluate(ct, cu);
    if (x.hi <= 0)
        r.x = negate(r.x);
    else if (x.lo < 0)
        r.x = sym(absmax(r.x));
    return r; // mixed xy is not used
}
Sum complete(Box q, int p, bool hessian = true) {
    auto [x, d, z, e] = q;
    I t = x - z, h = d + e;
    Sum S{};
    S.v = ref_row(p);
    auto put = [&](I pos, I y, int i, int j, int mult = 1) {
        auto r = y.lo >= 2.5 ? vertical(y, p) : term(pos, y, p == 3, p == 6);
        S.add(r, i, j, mult, hessian);
    };
    put(x, d, 1, 0);
    put(z, e, 0, 1);
    for (int n = 1; n <= 24; n++) {
        I nt = I(n) * t, nh = I(n) * h;
        put(nt, nh, n, -n, 2);
        put(nt + x, nh + d, n + 1, -n);
        put(z - nt, nh + e, -n, n + 1);
    }
    S.pad(h, 2 * p, 24, hessian);
    return S;
}
Block hess(const Sum &t, const Sum &u, bool vert) {
    auto a = vert ? t.vertical_part : t.horizontal, b = vert ? u.vertical_part : u.horizontal;
    I beta = u.v * reciprocal(t.v), m = I(2) * beta, k = I(2) * reciprocal(u.v);
    I i = vert ? u.d - beta * t.d : u.x - beta * t.x;
    I j = vert ? u.e - beta * t.e : u.z - beta * t.z;
    return {b.a - m * a.a - k * squared(i), b.b - m * a.b - k * i * j,
            b.c - m * a.c - k * squared(j)};
}
struct Target {
    const char *name;
    double x, d, z, e, r;
    int ix, iy;
};
constexpr double step = 1. / 1048576;
constexpr Target target[] = {{"triangle", .5, 908093 * step, .5, 908093 * step, 1. / 512, 0, 0},
                             {"square_C", .5, .5, .5, .5, 1. / 2048, 0, 1},
                             {"honeycomb", .5, 302698 * step, 0, 605396 * step, 1. / 4096, 1, 1},
                             {"zigzag", .5, 919855 * step, 0, 1040988 * step, 1. / 256, 1, 0},
                             {"square_V", 0, 1, 0, 1, 1. / 256, 2, 0}};
constexpr int number = sizeof(target) / sizeof(target[0]);
Box isolator(Target c, double r) {
    auto near = [&](double x) { return I(x - r, x + r); };
    return {near(c.x), near(c.d), near(c.z), near(c.e)};
}
Box cubes[number];

// Verify existence separately from uniqueness. On the two half-period
// axes both horizontal derivatives vanish identically. The map below sends
// the closed vertical square strictly into itself, by a mean-value bound.
void existence(Target c, bool verbose) {
    constexpr double r = 1. / 32768;
    Box point{c.x, c.d, c.z, c.e};
    auto box = isolator(c, r);
    box.x = point.x;
    box.z = point.z;
    auto t = complete(point, 3), u = complete(point, 6);
    I m = I(2) * u.v * reciprocal(t.v), k = I(.5) * squared(t.v * reciprocal(u.v));
    I gd = k * (u.d - m * t.d), ge = k * (u.e - m * t.e);
    auto a = complete(box, 3), b = complete(box, 6);
    I scale = I(.5) * squared(a.v * reciprocal(b.v));
    auto H = hess(a, b, true);
    I A = scale * H.a, B = scale * H.b, C = scale * H.c;
    double det = mid(A) * mid(C) - mid(B) * mid(B);
    I p(mid(C) / det), q(-mid(B) / det), s(mid(A) / det);
    if (!excludes(p * s - squared(q)))
        throw std::runtime_error("preconditioner");
    I d = negate(p * gd + q * ge) + (I(1) - p * A - q * B) * sym(r) - (p * B + q * C) * sym(r);
    I e = negate(q * gd + s * ge) - (q * A + s * B) * sym(r) + (I(1) - q * B - s * C) * sym(r);
    I val = negate(I(.5) * squared(a.v) * reciprocal(b.v));
    if (verbose)
        std::cerr << c.name << " E = [" << val.lo << "," << val.hi << "] image/r " << absmax(d) / r
                  << " " << absmax(e) / r << "\n";
    if (!(absmax(d) < .1796875 * r && absmax(e) < .1796875 * r && r < c.r))
        throw std::runtime_error("existence");
}
// At H>=547/256, d,e in [1,9/8], exclude equilibrium by beta>e^(-6).
void high_check(bool verbose) {
    const I base = height::far_part({1., 9. / 8}, {1., 9. / 8}, 3, false).value;
    I gamma = power(reciprocal(top / 2), 6);
    double lowest = inf;
    for (int i = 0; i < 16; ++i)
        for (int j = 0; j < 32; ++j) {
            I y(1 + i / 128., 1 + (i + 1) / 128.), x(j / 64., (j + 1) / 64.);
            auto S = Row(x, y).evaluate(negate(gamma), 1);
            I residual = I(1) + S.value - I(.5) * gamma * base;
            lowest = std::min(lowest, residual.lo);
            if (!(residual.lo > .03125 && base.hi < 2.1015625))
                throw std::runtime_error("high force");
        }
    if (verbose)
        std::cerr << "remote T upper endpoint ~ " << base.hi << ", lower margin ~ " << lowest
                  << "\n";
}
void prepare(bool verbose) {
    high_check(verbose);
    for (int i = 0; i < number; ++i) {
        auto c = target[i];
        auto b = isolator(c, c.r);
        auto t = complete(b, 3), u = complete(b, 6);
        if (t.v.lo <= 0 || u.v.lo <= 0)
            throw std::runtime_error(c.name);
        auto X = hess(t, u, false), Y = hess(t, u, true);
        if (verbose) {
            std::cerr << c.name << " r=" << c.r << " index " << X.index() << " " << Y.index();
            for (auto v : {X.a, X.b, X.c, Y.a, Y.b, Y.c})
                std::cerr << " [" << v.lo << "," << v.hi << "]";
            std::cerr << "\n";
        }
        if (!(X.index() == c.ix && Y.index() == c.iy))
            throw std::runtime_error(c.name);
        I sx = X.a + I(2) * X.b + X.c, sy = Y.a - I(2) * Y.b + Y.c;
        if (!(sy.lo > 0 && (c.ix == 2 ? sx.hi < 0 : sx.lo > 0)))
            throw std::runtime_error("shift inertia");
        cubes[i] = b;
        existence(c, verbose);
    }
}
bool subset(I a, I b) { return a.lo >= b.lo && a.hi <= b.hi; }
int known(Box b) {
    for (int i = 0; i < number; ++i) {
        auto q = cubes[i];
        if (subset(b.x, q.x) && subset(b.d, q.d) && subset(b.e, q.e) &&
            (subset(b.z, q.z) || subset(b.z - I(1), q.z)))
            return i;
    }
    return -1;
}
struct Count {
    std::uint64_t outside{}, collision{}, stretch{}, shift{}, joint{}, core[number]{};
} count;
bool check(Box q, bool explain = false) {
    auto [x, d, z, e] = q;
    I h = d + e;
    if (d.lo > e.hi || h.lo > top || h.hi < bottom ||
        (squared(h) + squared(I(.5) - abs_interval(abs_interval(x - z) - I(.5)))).hi < 1) {
        ++count.outside;
        return true;
    }
    auto dist = squared(x) + squared(d);
    if (dist.hi <= (29. / 64) * (29. / 64)) {
        ++count.collision;
        return true;
    }
    if (width(z) > .25 || width(e) > .25 || dist.lo < .0625)
        return false;
    if (int i = known(q); i >= 0) {
        ++count.core[i];
        return true;
    }
    if (rows.size() > 65536)
        rows.clear();
    const auto base = outer(x, d, z, e);
    const auto &A = stored(x, d), &B = stored(z, e);
    auto local = [&](I t, I u) { return A.evaluate(t, u) + reflect_y(B.evaluate(t, u)); };
    auto t = local(1, 0) + base[0], u = local(0, 1) + base[1];
    const I T = t.value, U = u.value;
    if (T.lo <= 0 || U.lo <= 0)
        return false;
    const I alpha(mid(U) / mid(T));
    const I delta =
        (local(negate(alpha), 1).value + base[1].value - alpha * base[0].value) * reciprocal(T);
    const I beta = intersect(U * reciprocal(T), alpha + delta);
    if ((beta * power(e, 6)).lo > 1) {
        ++count.stretch;
        return true;
    }
    auto s = local(I(-2) * alpha, 1);
    I dx = s.x + base[1].x - I(2) * (alpha * base[0].x + delta * t.x),
      dy = s.y + base[1].y - I(2) * (alpha * base[0].y + delta * t.y);
    if (excludes(dx) || excludes(dy)) {
        ++count.shift;
        return true;
    }
    // An independent, longer row expansion for all four forces.
    // Wait until all row arguments are sufficiently narrow.
    if (width(z) > .125 || width(e) > .125)
        return false;
    auto a = complete(q, 3, false), b = complete(q, 6, false);
    const I c = I(2) * (a.v.lo > 0 ? intersect(beta, b.v * reciprocal(a.v)) : beta);
    const I X = b.x - c * a.x, Z = b.z - c * a.z, D = b.d - c * a.d, E = b.e - c * a.e;
    if (excludes(X) || excludes(Z) || excludes(D) || excludes(E)) {
        ++count.joint;
        return true;
    }
    if (explain) {
        std::cerr << std::setprecision(15) << "x,d,z,e,beta,dx,dy,X,D,Z,E";
        for (I v : {x, d, z, e, beta, dx, dy, X, D, Z, E})
            std::cerr << " [" << v.lo << "," << v.hi << "]";
        std::cerr << "\n";
    }
    return false;
}
void cover(Box b, int depth = 0) {
    if (check(b))
        return;
    if (depth >= 68) {
        check(b, true);
        throw std::runtime_error("unresolved");
    }
    Box next = b;
    double w[] = {width(b.x), width(b.d), width(b.z), width(b.e)};
    int k = int(std::max_element(w, w + 4) - w);
    I *p[] = {&b.x, &b.d, &b.z, &b.e}, *q[] = {&next.x, &next.d, &next.z, &next.e};
    double c = mid(*p[k]);
    if (!(p[k]->lo < c && c < p[k]->hi))
        throw std::runtime_error("empty subdivision");
    p[k]->hi = q[k]->lo = c;
    cover(b, depth + 1);
    cover(next, depth + 1);
}
} // namespace allcrit
int main(int argc, char **argv) try {
    using namespace allcrit;
    height::check_arithmetic();
    if (argc == 2 && std::string(argv[1]) == "--local") {
        prepare(true);
        return 0;
    }
    prepare(false);
    const int start = argc >= 2 ? std::stoi(argv[1]) : 0,
              stop = argc >= 3 ? std::stoi(argv[2]) : 18;
    const int a = argc >= 4 ? std::stoi(argv[3]) : 0, b = argc >= 5 ? std::stoi(argv[4]) : 8;
    if (start < 0 || stop > 18 || start >= stop || a < 0 || b > 8 || a >= b)
        throw std::runtime_error("arguments");
    std::cout << "d_index,x_index,outside,collision,stretch,shift,joint";
    for (auto c : target)
        std::cout << "," << c.name;
    std::cout << std::endl;
    for (int j = start; j < stop; j++)
        for (int k = a; k < b; k++) {
            count = {};
            cover({{k / 16., (k + 1) / 16.}, {j / 16., (j + 1) / 16.}, {0, 1}, {3. / 8, 19. / 8}});
            std::cout << j << "," << k << "," << count.outside << "," << count.collision << ","
                      << count.stretch << "," << count.shift << "," << count.joint;
            for (auto n : count.core)
                std::cout << "," << n;
            std::cout << std::endl;
        }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
}
