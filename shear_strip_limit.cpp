// Last acute-angle branch of the sheared ratio-three two-site Lennard-Jones cell.
// P is the Cartesian phase along a row, d the distance from the reference row,
// and k the reciprocal distance between two rows of the same sublattice.
#include "shear_lattice.hpp"
#include <cfenv>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <memory>
#include <string>

using namespace shear;
constexpr double max_inverse_height = 487. / 1024;
struct Box {
    I p, d;
};
bool contains(Box a, Box b) {
    return a.p.lo <= b.p.lo && b.p.hi <= a.p.hi && a.d.lo <= b.d.lo && b.d.hi <= a.d.hi;
}

struct Rows {
    I k, h;
    int n;
    I tail[2][3], base[2];
    Rows(I parameter, int cutoff) : k(parameter), h(k.lo > 0 ? reciprocal(k) : I(0)), n(cutoff) {
        if (!(0 <= k.lo && k.lo <= k.hi && k.hi <= .5 && n >= 4))
            throw std::runtime_error("invalid inverse-height interval or cutoff");
        for (int j = 0; j < 2; j++)
            for (int order = 0; order <= 2; order++) {
                const int s = (j ? 12 : 6) + order;
                const I stretch = I(2 * n) * reciprocal(2 * n - 1);
                tail[j][order] = (I(8) + I(4) * reciprocal(n)) * power(stretch, s) *
                                 power(reciprocal(n - 1), s - 2) * reciprocal(s - 2);
            }
        auto background = sums(0, 0, 0, true);
        for (int j = 0; j < 2; j++)
            base[j] = background[j].at(0, 0);
    }

    Pair sums(I phase, I d, int order, bool background = false) const {
        if (phase.lo < 0 || phase.hi > 1 || d.lo < 0 || d.hi > 2)
            throw std::runtime_error("outside the spatial tail bound");
        Pair result{};
        for (int row = -n; row < n; row++) {
            if (row && !k.hi)
                continue;
            const bool scaled = row && !k.lo;
            const I scale = scaled ? k : I(1);
            const I y = row == 0 ? d : (scaled ? I(row) + k * d : I(row) * h + d);
            const I yy = squared(y), scale2 = squared(scale);
            const int residue = row % 6;
            const int balanced = residue > 3 ? residue - 6 : (residue < -3 ? residue + 6 : residue);
            const I offset = phase + I(balanced) * reciprocal(6);
            for (int col = -n; col < n; col++) {
                if (background && !col && !row)
                    continue;
                const I x = scaled ? scale * (I(col) + offset) : I(col) + offset;
                const I invq = reciprocal(squared(x) + yy);
                const I inv = scaled ? scale2 * invq : invq;
                const I f3 = squared(inv) * inv, f6 = squared(f3);
                result[0].at(0, 0) = result[0].at(0, 0) + f3;
                result[1].at(0, 0) = result[1].at(0, 0) + f6;
                if (!order)
                    continue;
                const I z = scaled ? scale * invq : invq;
                const I sx = x * z, sy = y * z;
                const I xx = squared(sx), xy = sx * sy, y2 = squared(sy);
                for (int j = 0; j < 2; j++) {
                    const int p = j ? 6 : 3;
                    const I pf = I(p) * (j ? f6 : f3), two = I(2) * pf;
                    auto &v = result[j];
                    v.at(1, 0) = v.at(1, 0) - two * sx;
                    v.at(0, 1) = v.at(0, 1) - two * sy;
                    if (order == 1)
                        continue;
                    const I a(2 * (p + 1));
                    v.at(2, 0) = v.at(2, 0) + pf * (a * xx - inv);
                    v.at(1, 1) = v.at(1, 1) + two * a * xy;
                    v.at(0, 2) = v.at(0, 2) + pf * (a * y2 - inv);
                }
            }
        }
        for (int j = 0; j < 2; j++) {
            const int p = j ? 6 : 3;
            auto &v = result[j];
            v.at(0, 0) = v.at(0, 0) + I(0, tail[j][0].hi);
            if (!order)
                continue;
            const I first = sym((I(2 * p) * tail[j][1]).hi);
            v.at(1, 0) = v.at(1, 0) + first;
            v.at(0, 1) = v.at(0, 1) + first;
            if (order == 1)
                continue;
            const I diagonal = sym((I(p * (2 * p + 1)) * tail[j][2]).hi);
            v.at(2, 0) = v.at(2, 0) + diagonal;
            v.at(0, 2) = v.at(0, 2) + diagonal;
            v.at(1, 1) = v.at(1, 1) + sym((I(2 * p * (p + 1)) * tail[j][2]).hi);
        }
        return result;
    }

    Poly energy(I p, I d, int order) const {
        auto s = sums(p, d, order);
        const auto &t = s[0], &u = s[1];
        I T = base[0] + t.at(0, 0), inv = reciprocal(base[1] + u.at(0, 0)), a = T * inv;
        Poly f;
        f.at(0, 0) = negate(a) * T;
        if (!order)
            return f;
        I dx = t.at(1, 0) - a * u.at(1, 0), dy = t.at(0, 1) - a * u.at(0, 1);
        f.at(1, 0) = negate(a) * (t.at(1, 0) + dx);
        f.at(0, 1) = negate(a) * (t.at(0, 1) + dy);
        if (order == 1)
            return f;
        f.at(2, 0) = a * (a * u.at(2, 0) - I(2) * t.at(2, 0)) - inv * squared(dx);
        f.at(1, 1) = a * (a * u.at(1, 1) - I(2) * t.at(1, 1)) - I(2) * inv * dx * dy;
        f.at(0, 2) = a * (a * u.at(0, 2) - I(2) * t.at(0, 2)) - inv * squared(dy);
        return f;
    }
};

// Floating guides only choose trial sites and the rectangles on which convexity
// is tested. The tests themselves use outward-rounded intervals at every k.
Box target_at(double k) {
    const double anchors[][3] = {
        {0, .5, .87182},           {.20, .5, .87204},       {.25, .5, .87265},
        {.30, .5, .87457},         {.35, .49999, .88013},   {.375, .49997, .88605},
        {.4, .49986, .89626},      {.425, .49941, .91473},  {.44, .49862, .93376},
        {.45, .49766, .95299},     {.46, .49766, .98134},   {.465, .50166, .99835},
        {.46875, .50986, 1.00968}, {.47, .51388, 1.01293},  {.472, .52176, 1.01767},
        {.474, .53168, 1.02220},   {.475, .53762, 1.02458}, {.476, .54453, 1.02725}};
    for (size_t i = 1; i < std::size(anchors); i++)
        if (k <= anchors[i][0]) {
            const auto &a = anchors[i - 1], &b = anchors[i];
            const double f = (k - a[0]) / (b[0] - a[0]);
            const double p = a[1] + f * (b[1] - a[1]), d = a[2] + f * (b[2] - a[2]);
            double wp = .032, wd = .023;
            if (k > .425) {
                wp = .017;
                wd = .013;
            }
            if (k > .46) {
                wp = .009;
                wd = .006;
            }
            if (k > .472) {
                wp = .004;
                wd = .0025;
            }
            return {{p - wp, p + wp}, {d - wd, d + wd}};
        }
    throw std::runtime_error("missing branch guide");
}

bool positive(const Poly &f) {
    const I a = I(2) * f.at(2, 0), b = f.at(1, 1), c = I(2) * f.at(0, 2);
    return a.lo > 0 && c.lo > 0 && (a * c - squared(b)).lo > 0;
}
struct Counts {
    std::uint64_t exterior = 0, convex = 0;
};
struct Slice {
    I k;
    Box target;
    Rows coarse;
    double trial;
    std::unique_ptr<Rows> fine, finer;
    std::unique_ptr<Slice> lower, upper;
    Counts &counts;
    Slice(I k_, Box box, Counts &out)
        : k(k_), target(box), coarse(k, 5),
          trial(std::min(-4., coarse.energy(mid(box.p), mid(box.d), 0).at(0, 0).hi)), counts(out) {}
    const Rows &model(int level) {
        if (!level)
            return coarse;
        auto &ptr = level == 1 ? fine : finer;
        if (!ptr)
            ptr = std::make_unique<Rows>(k, level == 1 ? 9 : 18);
        return *ptr;
    }
    void bisect() {
        if (lower)
            return;
        const double m = mid(k);
        if (!(k.lo < m && m < k.hi))
            throw std::runtime_error("parameter division stalled");
        lower = std::make_unique<Slice>(I(k.lo, m), target, counts);
        upper = std::make_unique<Slice>(I(m, k.hi), target, counts);
    }
    bool prune(const Patch &p, Box z) const {
        if (p.coeff(z.p, z.d, 0, 0).lo > trial)
            return true;
        const I a = I(2) * p.remainder.at(2, 0), b = p.remainder.at(1, 1),
                c = I(2) * p.remainder.at(0, 2);
        if (a.hi < 0 || c.hi < 0 || (a * c - squared(b)).hi < 0)
            return true;
        const I x = z.p - I(p.x), y = z.d - I(p.y), fx = p.center.at(1, 0), fy = p.center.at(0, 1);
        if (excludes(fx + a * x + b * y) || excludes(fy + b * x + c * y))
            return true;
        const I aa(mid(a)), bb(mid(b)), cc(mid(c));
        return excludes(cc * fx - bb * fy + (cc * a - bb * b) * x + (cc * b - bb * c) * y) ||
               excludes(aa * fy - bb * fx + (aa * b - bb * a) * x + (aa * c - bb * b) * y);
    }
    static std::pair<Box, Box> halves(Box z) {
        Box other = z;
        if (width(z.p) > width(z.d))
            z.p.hi = other.p.lo = mid(z.p);
        else
            z.d.hi = other.d.lo = mid(z.d);
        return {z, other};
    }
    void exterior(Box z, int depth = 0, const Patch *parent = nullptr, int age = 0) {
        if (contains(target, z) || (k * z.d).lo > .5 ||
            (z.d.hi <= 1. / 16 && (z.p.hi <= 1. / 16 || z.p.lo >= 15. / 16)) ||
            (parent && prune(*parent, z))) {
            ++counts.exterior;
            return;
        }
        const double w = std::max(width(z.p), width(z.d));
        if (w < 4 * width(k) && width(k) > 1. / 1048576) {
            bisect();
            lower->exterior(z, depth);
            upper->exterior(z, depth);
            return;
        }
        const bool pole = z.d.lo == 0 && (z.p.lo == 0 || z.p.hi == 1);
        std::unique_ptr<Patch> patch;
        if (!pole && (!parent || age >= 4)) {
            const auto &m = model(w > .04 ? 0 : (w > .003 ? 1 : 2));
            if (m.energy(z.p, z.d, 0).at(0, 0).lo > trial) {
                ++counts.exterior;
                return;
            }
            patch = std::make_unique<Patch>(m, z.p, z.d, 2);
            parent = patch.get();
            age = 0;
            if (prune(*parent, z)) {
                ++counts.exterior;
                return;
            }
        }
        if (depth >= 45) {
            std::cerr << std::setprecision(16) << "unresolved exterior k, P, d " << mid(k) << " "
                      << mid(z.p) << " " << mid(z.d) << std::endl;
            throw std::runtime_error("exterior cover failed");
        }
        auto [a, b] = halves(z);
        exterior(a, depth + 1, parent, age + 1);
        exterior(b, depth + 1, parent, age + 1);
    }
    void convex(Box z, int depth = 0) {
        if (positive(model(1).energy(z.p, z.d, 2))) {
            ++counts.convex;
            return;
        }
        const double w = std::max(width(z.p), width(z.d));
        if (w < 4 * width(k) && width(k) > 1. / 1048576) {
            bisect();
            lower->convex(z, depth);
            upper->convex(z, depth);
            return;
        }
        if (depth >= 25)
            throw std::runtime_error("convexity cover failed");
        auto [a, b] = halves(z);
        convex(a, depth + 1);
        convex(b, depth + 1);
    }
};

void verify_analytic_bounds() {
    const I b = I(20) * power(I(16) * reciprocal(7), 6);
    const I far = I(213) * reciprocal(80);
    if (!(squared(I(1) + power(I(1. / 32), 3) * b).hi < 2 && squared(far).hi < 8 &&
          (squared(I(max_inverse_height)) * I(bridge_end)).lo > 1))
        throw std::runtime_error("analytic bound or bridge overlap failed");
}
double slab_end(double a, double end) {
    const double step =
        a < .375 ? 1. / 32 : (a < .4375 ? 1. / 128 : (a < .46875 ? 1. / 512 : 1. / 4096));
    return std::min(end, a + step);
}

void sample(I k, double p, double d) {
    const Rows m(k, 96);
    const I r = sym(1. / 4194304);
    const Box box{I(p) + r, I(d) + r};
    const auto at = m.energy(p, d, 2), full = m.energy(box.p, box.d, 2);
    const double a = 2 * mid(at.at(2, 0)), b = mid(at.at(1, 1)), c = 2 * mid(at.at(0, 2));
    const double det = a * c - b * b;
    if (!(det > 0))
        throw std::runtime_error("sample Hessian");
    const I A(c / det), B(-b / det), C(a / det);
    const I xx = I(2) * full.at(2, 0), xy = full.at(1, 1), yy = I(2) * full.at(0, 2);
    const I fx = at.at(1, 0), fy = at.at(0, 1);
    const I dp = negate(A * fx + B * fy) + (I(1) - A * xx - B * xy) * r - (A * xy + B * yy) * r;
    const I dd = negate(B * fx + C * fy) - (B * xx + C * xy) * r + (I(1) - B * xy - C * yy) * r;
    if ((A * C - squared(B)).lo <= 0 || absmax(dp) >= r.hi || absmax(dd) >= r.hi)
        throw std::runtime_error("sample interval inclusion");
    // Identify this stationary point with the minimum in every overlapping
    // slab of the complete default run, including shared parameter endpoints.
    for (double left = 0; left < max_inverse_height;) {
        double right = slab_end(left, max_inverse_height);
        if (k.hi >= left && k.lo <= right && !contains(target_at(mid({left, right})), box))
            throw std::runtime_error("sample outside the certified convex rectangle");
        left = right;
    }
    const I D = I(d) + dd, P = I(p) + dp, v = k * D, y = P - v * reciprocal(6),
            x = I(2) - I(3) * P - I(.5) * v;
    const I E = I(.5) * (at.at(0, 0) + full.at(1, 0) * dp + full.at(0, 1) * dd);
    auto print = [](I z) { std::cout << " [" << z.lo << ", " << z.hi << "]"; };
    std::cout << "k, P, d, original x, original y, per-atom E:";
    for (I z : {k, P, D, x, y, E})
        print(z);
    std::cout << std::endl;
}

int main(int argc, char **argv) {
    static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
    if (std::fegetround() != FE_TONEAREST)
        throw std::runtime_error("round-to-nearest required");
    verify_analytic_bounds();
    std::cout << std::setprecision(17);
    if (argc > 1 && std::string(argv[1]) == "points") {
        sample(7. / 16, .498797985, .929930724);
        sample(reciprocal(3), .499997907, .877601764);
        sample(reciprocal(6), .5, .871896521);
        sample(reciprocal(12), .5, .871822174);
        return 0;
    }
    const double lo = argc > 1 ? std::stod(argv[1]) : 0;
    const double hi = argc > 2 ? std::stod(argv[2]) : max_inverse_height;
    if (!(0 <= lo && lo < hi && hi <= max_inverse_height))
        throw std::runtime_error("invalid range");
    for (double a = lo; a < hi;) {
        const double b = slab_end(a, hi);
        const I k(a, b);
        auto target = target_at(mid(k));
        if (!(target.p.lo > 0 && target.p.hi < 1 && target.d.lo > 0 && (k * target.d).hi < .5))
            throw std::runtime_error("branch box meets a seam");
        Counts out;
        Slice s(k, target, out);
        s.convex(target);
        s.exterior({{0, 1}, {0, 2}});
        std::cout << a << "," << b << "," << out.exterior << "," << out.convex << std::endl;
        a = b;
    }
}
