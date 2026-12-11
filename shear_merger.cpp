// Count minima near inversion centers and enclose critical angles.
#include "shear_series.hpp"
#include <cfenv>
#include <iostream>
#include <iomanip>
#include <string>

using namespace shear;
constexpr double start_g = 2.125, end_g = 2.1357421875;
constexpr double descending_g = 285. / 128, acute_end = 4579. / 2048;
constexpr double max_x = 1. / 16, max_y = 5. / 128, inner_x = 5. / 256;
struct GJet {
    I val, dg;
};
GJet operator+(GJet a, GJet b) { return {a.val + b.val, a.dg + b.dg}; }
GJet operator-(GJet a, GJet b) { return {a.val - b.val, a.dg - b.dg}; }
GJet operator*(GJet a, GJet b) { return {a.val * b.val, a.dg * b.val + a.val * b.dg}; }
struct Central {
    GJet determinant;
    I hard, scale;
};

Central central(I g, int n, int basis = 2) {
    Model m(basis, n, g);
    const bool fixed_shear = basis == strip_basis;
    GJet values[2]{}, hess[2][3]{};
    for (int bg = 0; bg < 2; bg++)
        for (int row = -n; row < n; row++) {
            GJet rv[2]{}, rh[2][3]{};
            for (int col = -n; col < n; col++) {
                if (bg && row == 0 && col == 0)
                    continue;
                I y = row + (bg ? 0 : .5), x = col + (bg ? 0 : .5);
                I a = x + m.t * y, b = m.t * x + m.length2 * y;
                I inv = reciprocal(squared(a) + m.h2 * squared(y)),
                  qg = fixed_shear ? squared(y) : I(2) * y * (x - I(basis) * y);
                I z[2] = {a, b},
                  dz[2] = {fixed_shear ? I(0) : y, fixed_shear ? y : x - I(2 * basis) * y},
                  metric[3] = {I(1), m.t, m.length2};
                I dm[3] = {I(0), I(fixed_shear ? 0 : 1), I(fixed_shear ? 1 : -2 * basis)};
                I f3 = power(inv, 3);
                for (int l = 0; l < 2; l++) {
                    int p = l == 0 ? 3 : 6;
                    I f = l == 0 ? f3 : squared(f3), fi = f * inv, fii = fi * inv;
                    rv[l] = rv[l] + GJet{f, negate(I(p)) * qg * fi};
                    if (bg)
                        continue;
                    for (int k = 0; k < 3; k++) {
                        int i = k == 2, j = k > 0;
                        I zz = z[i] * z[j], dzz = dz[i] * z[j] + z[i] * dz[j];
                        I h = I(4 * p * (p + 1)) * zz * fii - I(2 * p) * metric[k] * fi;
                        I hg = I(4 * p * (p + 1)) * fii * (dzz - I(p + 2) * zz * qg * inv) -
                               I(2 * p) * dm[k] * fi + I(2 * p * (p + 1)) * metric[k] * qg * fii;
                        rh[l][k] = rh[l][k] + GJet{h, hg};
                    }
                }
            }
            for (int l = 0; l < 2; l++) {
                values[l] = values[l] + rv[l];
                for (int k = 0; k < 3; k++)
                    hess[l][k] = hess[l][k] + rh[l][k];
            }
        }
    for (int l = 0; l < 2; l++) {
        int p = l == 0 ? 3 : 6;
        // |q_g|<=Q*r^2; |(q_i/2)_g|<=J*L_i*r with L=(1,4).
        // In the wider chart |X|<=16r/15 and |Y|<=4r/3.
        const bool tall = basis == 2 && m.h2.lo >= 4;
        const int Q = fixed_shear ? 1 : (tall ? 3 : 16), J = fixed_shear || tall ? 1 : 3;
        I tail = m.ring(2 * p);
        values[l] = values[l] + GJet{I(0, (I(2) * tail).hi), sym((I(2 * Q * p) * tail).hi)};
        I tail2 = m.ring(2 * p + 2);
        for (int k = 0; k < 3; k++) {
            I L = power(I(4), k);
            double hb = (I(4 * p * (p + 1) + 2 * p) * L * tail2).hi;
            double gb = (I(4 * p * (p + 1) * (2 * J + Q * (p + 2)) + 4 * p + 2 * Q * p * (p + 1)) *
                         L * tail2)
                            .hi;
            hess[l][k] = hess[l][k] + GJet{sym(hb), sym(gb)};
        }
    }
    GJet w[3];
    for (int k = 0; k < 3; k++)
        w[k] = values[0] * hess[1][k] - GJet{2, 0} * values[1] * hess[0][k];
    // At the inversion center F_ij is a positive multiple of W_ij.
    return {w[0] * w[2] - w[1] * w[1], w[basis == 3 ? 0 : 2].val,
            values[0].val * reciprocal(squared(values[1].val))};
}

std::uint64_t monotone = 0, slabs = 0, leaves = 0;
enum class CenterCheck { increasing, positive, negative, decreasing };
void center_check(I g, CenterCheck test, int basis = 2) {
    auto c = central(g, 12, basis);
    const bool passed = test == CenterCheck::positive     ? c.determinant.val.lo > 0
                        : test == CenterCheck::negative   ? c.determinant.val.hi < 0
                        : test == CenterCheck::increasing ? c.determinant.dg.lo > 0
                                                          : c.determinant.dg.hi < 0;
    if (c.hard.lo > 0 && passed) {
        ++monotone;
        return;
    }
    if (width(g) < 1e-7)
        throw std::runtime_error("unresolved center check");
    center_check({g.lo, mid(g)}, test, basis);
    center_check({mid(g), g.hi}, test, basis);
}

enum class Test { bottom, top, hard, quartic, simple };
struct Region {
    I x, y;
};
// In the k=3 chart v is the soft coordinate and u the transverse coordinate.
Poly chart_energy(const CenterSeries &s, I x, I y, int order) {
    if (s.base.k != 3)
        return s.energy(x, y, order);
    auto e = s.energy(y, x, order);
    for (int i = 0; i <= order; i++)
        for (int j = i + 1; i + j <= order; j++)
            std::swap(e.at(i, j), e.at(j, i));
    return e;
}
bool accepted(const CenterSeries &s, Test test, Region z) {
    auto first = chart_energy(s, z.x, z.y, 1);
    I ex = first.at(1, 0), ey = first.at(0, 1);
    if (test == Test::bottom)
        return ey.hi < 0;
    if (test == Test::top)
        return ey.lo > 0;
    if (excludes(ey) || (test == Test::simple && excludes(ex)))
        return true;
    auto e = chart_energy(s, z.x, z.y, 2);
    I a = I(2) * e.at(2, 0), b = e.at(1, 1), c = I(2) * e.at(0, 2);
    if (test == Test::hard)
        return c.lo > 0;
    if (test == Test::simple)
        return c.lo > 0 && (a * c - squared(b)).lo > 0;
    if (c.lo <= 0)
        return false;
    // On the graph F_y=0, interval Newton in y sharpens the fourth derivative.
    I candidate = I(mid(z.y)) - chart_energy(s, z.x, mid(z.y), 1).at(0, 1) * reciprocal(c);
    if (candidate.hi < z.y.lo || z.y.hi < candidate.lo)
        return true;
    z.y = intersect(z.y, candidate);
    e = chart_energy(s, z.x, z.y, 2);
    b = e.at(1, 1);
    c = I(2) * e.at(0, 2);
    if (c.lo <= 0)
        return false;
    I du = negate(b) * reciprocal(c);
    e = chart_energy(s, z.x, z.y, 4);
    I fourth(0);
    for (int j = 0; j <= 4; j++)
        fourth = fourth + I(24) * e.at(4 - j, j) * ipow(du, j);
    I mixed = I(2) * e.at(2, 1) + I(4) * du * e.at(1, 2) + I(6) * squared(du) * e.at(0, 3);
    return (fourth - I(3) * squared(mixed) * reciprocal(c)).lo > 0;
}

bool cover(const CenterSeries &s, Test test, Region z, int depth = 0) {
    if (accepted(s, test, z)) {
        ++leaves;
        return true;
    }
    if (depth >= 25)
        return false;
    Region right = z;
    if (width(z.x) >= 2 * width(z.y))
        z.x.hi = right.x.lo = mid(z.x);
    else
        z.y.hi = right.y.lo = mid(z.y);
    return cover(s, test, z, depth + 1) && cover(s, test, right, depth + 1);
}
void graph(I g, int n, int depth = 0, int basis = 2) {
    const auto before = leaves;
    CenterSeries s(g, n, basis);
    const double X = basis == 2 ? max_x : (basis == strip_basis && g.lo >= strip_end ? bridge_radius_u : strip_radius),
                 Y = basis == 2 ? max_y : strip_radius,
                 inner = basis == 2 ? inner_x : strip_radius / 2;
    const bool regular = basis == strip_basis && g.hi <= strip_turn;
    bool ok = cover(s, Test::bottom, {{0, X}, -Y}) && cover(s, Test::top, {{0, X}, Y}) &&
              cover(s, Test::hard, {{0, X}, {-Y, Y}}) &&
              (regular || cover(s, Test::quartic, {{0, inner}, {-Y, Y}})) &&
              cover(s, Test::simple, {{regular ? 0. : inner, X}, {-Y, Y}});
    if (ok) {
        ++slabs;
        return;
    }
    leaves = before;
    if (depth >= 17)
        throw std::runtime_error("unresolved graph");
    graph({g.lo, mid(g)}, n, depth + 1, basis);
    graph({mid(g), g.hi}, n, depth + 1, basis);
}

// Alternating cosine series for the positive degree angles in the certified brackets.
I cosine_degrees(I d) {
    I pi = I(3141592653589793., 3141592653589794.) * reciprocal(1000000000000000.);
    I x = d * pi * reciprocal(180), z = squared(x), term(1), sum(1);
    for (int j = 1; j <= 14; j++) {
        term = negate(term) * z * reciprocal((2 * j) * (2 * j - 1));
        sum = sum + term;
    }
    return sum + sym((term * z * reciprocal(30 * 29)).hi);
}
// Enclose a split displacement and compare its optimized energy to the inversion center.
void split_example(bool fixed_shear = false) {
    const Model model(fixed_shear ? strip_basis : 2, 192,
                      fixed_shear ? I(strip_end) : I(447) * reciprocal(200));
    const double u = fixed_shear ? .48384089752 : .51213159,
                 v = fixed_shear ? .49540113796 : .5025870545;
    const I radius = sym(1. / 8388608);
    const auto at_point = model.energy(u, v, 2);
    const auto on_box = model.energy(I(u) + radius, I(v) + radius, 2);
    const double a = 2 * mid(at_point.at(2, 0)), b = mid(at_point.at(1, 1)),
                 c = 2 * mid(at_point.at(0, 2));
    const double det = a * c - b * b;
    if (!(det > 0))
        throw std::runtime_error("invalid sample preconditioner");
    const I r11(c / det), r12(-b / det), r22(a / det);
    if ((r11 * r22 - squared(r12)).lo <= 0)
        throw std::runtime_error("singular sample preconditioner");
    const I h11 = I(2) * on_box.at(2, 0), h12 = on_box.at(1, 1), h22 = I(2) * on_box.at(0, 2);
    const I fx = at_point.at(1, 0), fy = at_point.at(0, 1);
    // Mean-value form of z -> z - R grad(F). A box mapped strictly into
    // itself contains a fixed point, which is stationary since R is invertible.
    const I du = negate(r11 * fx + r12 * fy) + (I(1) - r11 * h11 - r12 * h12) * radius -
                 (r11 * h12 + r12 * h22) * radius;
    const I dv = negate(r12 * fx + r22 * fy) - (r12 * h11 + r22 * h12) * radius +
                 (I(1) - r12 * h12 - r22 * h22) * radius;
    if (!(absmax(du) < radius.hi && absmax(dv) < radius.hi))
        throw std::runtime_error("sample inclusion failed");
    const I ub = I(u) + du, vb = I(v) + dv;
    const I x = fixed_shear ? I(2) - vb - I(3) * ub : I(1) + ub - I(2) * vb,
            y = fixed_shear ? ub : vb;
    const I center = model.energy(.5, .5, 0).at(0, 0);
    const I gain =
        I(.5) * (center - at_point.at(0, 0) - on_box.at(1, 0) * du - on_box.at(0, 1) * dv);
    if (!(gain.lo > 0))
        throw std::runtime_error("sample energy gap unresolved");
    std::cout << std::setprecision(14) << (fixed_shear ? "lambda=35/8" : "g=447/200")
              << ", original x " << x.lo << " " << x.hi << ", y " << y.lo << " " << y.hi
              << ", per-atom gain " << gain.lo << " " << gain.hi << std::endl;
}

struct RootShape {
    I curvature_slope, fourth, tangent;
};

RootShape root_shape(int basis, I bracket) {
    const auto cc = central(bracket, 32, basis);
    const auto e = Model(basis, 32, bracket).energy(.5, .5, 4);
    const bool hard_u = basis == 3;
    const I tangent = negate(e.at(1, 1)) * reciprocal(I(2) * (hard_u ? e.at(2, 0) : e.at(0, 2)));
    I fourth(0);
    for (int j = 0; j <= 4; j++)
        fourth = fourth + I(24) * (hard_u ? e.at(j, 4 - j) : e.at(4 - j, j)) * ipow(tangent, j);
    // At the root D=0, so only the D' term in the derivative of K survives.
    return {cc.scale * cc.determinant.dg * reciprocal(cc.hard), fourth, tangent};
}

void edge_certificate(const std::string &mode, int argc, char **argv) {
    if (mode == "edge-root" || mode == "edge") {
        center_check({edge_start, regular_start}, CenterCheck::negative, 2);
        std::cout << "old center negative determinant, slabs " << monotone << std::endl;
        monotone = 0;
        center_check({midpoint_start, edge_end}, CenterCheck::increasing, 3);
        std::cout << "midpoint positive determinant derivative and hard curvature, slabs "
                  << monotone << std::endl;
        I gl = I(289166129814.) * reciprocal(100000000000.),
          gh = I(289166129819.) * reciprocal(100000000000.);
        auto low = central(gl, 512, 3), high = central(gh, 512, 3);
        std::cout << std::setprecision(14) << "endpoint determinants " << low.determinant.val.lo
                  << " " << low.determinant.val.hi << " ; " << high.determinant.val.lo << " "
                  << high.determinant.val.hi << std::endl;
        if (!(low.determinant.val.hi < 0 && high.determinant.val.lo > 0))
            throw std::runtime_error("edge critical bracket");
        I al = I(15444879566.) * reciprocal(1000000000.),
          ah = I(15444879570.) * reciprocal(1000000000.);
        if (!((I(3) * cosine_degrees(al)).lo > gh.hi && (I(3) * cosine_degrees(ah)).hi < gl.lo))
            throw std::runtime_error("edge angle conversion");
        auto [slope, fourth, tangent] = root_shape(3, {gl.lo, gh.hi});
        I amplitude2 = I(6) * slope * reciprocal(fourth);
        if (!(amplitude2.lo > 0))
            throw std::runtime_error("edge bifurcation coefficient");
        std::cout << "squared amplitude for v " << amplitude2.lo << " " << amplitude2.hi
                  << " ; du/dv " << tangent.lo << " " << tangent.hi << std::endl;
    }
    if (mode == "edge" || mode == "edge-graph") {
        double lo = argc > 2 ? std::stod(argv[2]) : edge_start,
               hi = argc > 3 ? std::stod(argv[3]) : edge_end;
        if (!(edge_start <= lo && lo < hi && hi <= edge_end))
            throw std::runtime_error("invalid edge range");
        for (int k : {2, 3}) {
            double a = std::max(lo, k == 2 ? edge_start : midpoint_start);
            double end = std::min(hi, k == 2 ? regular_start : edge_end);
            while (a < end) {
                double b = std::min(a + 1. / 256, end);
                graph({a, b}, 16, 0, k);
                std::cout << std::setprecision(13) << "graph through " << b << " slabs " << slabs
                          << " accepted boxes " << leaves << std::endl;
                a = b;
            }
        }
    }
}

void strip_certificate(const std::string &mode, int argc, char **argv) {
    if (mode == "strip" || mode == "strip-root") {
        center_check({strip_turn, strip_end}, CenterCheck::decreasing, strip_basis);
        I gl = I(43659298990.) * reciprocal(10000000000.),
          gh = I(43659298996.) * reciprocal(10000000000.);
        auto low = central(gl, 512, strip_basis), high = central(gh, 512, strip_basis);
        std::cout << std::setprecision(16)
                  << "decreasing determinant, positive transverse curvature, slabs " << monotone
                  << "; endpoint determinants " << low.determinant.val.lo << " "
                  << low.determinant.val.hi << " ; " << high.determinant.val.lo << " "
                  << high.determinant.val.hi << std::endl;
        if (!(low.determinant.val.lo > 0 && high.determinant.val.hi < 0))
            throw std::runtime_error("fixed-shear root bracket");
        const I al = I(91210424464.) * reciprocal(10000000000.),
                ah = I(91210424473.) * reciprocal(10000000000.);
        const auto cosine = [](I lambda) {
            I b = I(36) * lambda;
            return (b - I(1)) * reciprocal(b + I(1));
        };
        if (!(cosine_degrees(al).lo > cosine(gh).hi && cosine_degrees(ah).hi < cosine(gl).lo))
            throw std::runtime_error("fixed-shear angle conversion");
        auto [Kprime, fourth, tangent] = root_shape(strip_basis, {gl.lo, gh.hi});
        I amplitude2 = I(-6) * Kprime * reciprocal(fourth);
        if (!(fourth.lo > 0 && Kprime.hi < 0 && amplitude2.lo > 0))
            throw std::runtime_error("fixed-shear bifurcation coefficients");
        std::cout << "K prime " << Kprime.lo << " " << Kprime.hi << "; reduced fourth derivative "
                  << fourth.lo << " " << fourth.hi << "; squared amplitude " << amplitude2.lo << " "
                  << amplitude2.hi << "; dv/du " << tangent.lo << " " << tangent.hi << std::endl;
        split_example(true);
    }
    if (mode == "strip" || mode == "strip-local") {
        double a = argc > 2 ? std::stod(argv[2]) : strip_start,
               hi = argc > 3 ? std::stod(argv[3]) : strip_end;
        if (!(strip_start <= a && a < hi && hi <= strip_end))
            throw std::runtime_error("invalid fixed-shear range");
        while (a < hi) {
            double b = std::min(a + 1. / 16, hi);
            if (a < strip_turn)
                b = std::min(b, strip_turn);
            graph({a, b}, a < strip_turn ? 12 : 16, 0, strip_basis);
            std::cout << std::setprecision(17) << "lambda through " << b << " parameter leaves "
                      << slabs << " accepted boxes " << leaves << std::endl;
            a = b;
        }
    }
}

int main(int argc, char **argv) {
    static_assert(std::numeric_limits<double>::is_iec559 &&
                  std::numeric_limits<double>::digits == 53);
    if (std::fegetround() != FE_TONEAREST)
        throw std::runtime_error("round-to-nearest required");
    std::string mode = argc > 1 ? argv[1] : "all";
    if (mode == "strip-bridge") {
        center_check({strip_end, bridge_end}, CenterCheck::negative, strip_basis);
        graph({strip_end, bridge_end}, 16, 0, strip_basis);
        std::cout << "negative determinant slabs " << monotone << ", graph slabs " << slabs
                  << ", graph boxes " << leaves << std::endl;
        return 0;
    }
    if (mode == "strip" || mode == "strip-root" || mode == "strip-local") {
        try {
            strip_certificate(mode, argc, argv);
            return 0;
        } catch (const std::exception &error) {
            std::cerr << error.what() << std::endl;
            return 1;
        }
    }
    if (mode == "edge" || mode == "edge-root" || mode == "edge-graph") {
        edge_certificate(mode, argc, argv);
        return 0;
    }
    bool acute = mode == "acute" || mode == "acute-root" || mode == "acute-graph";
    if (acute)
        mode = mode == "acute" ? "all" : mode.substr(6);
    double start = acute ? end_g : start_g, end = acute ? acute_end : end_g;
    if (mode == "root" || mode == "all") {
        if (acute) {
            center_check({start, descending_g}, CenterCheck::positive);
            std::cout << "positive determinant and hard curvature, slabs " << monotone << std::endl;
            monotone = 0;
        }
        center_check({acute ? descending_g : start, end},
                     acute ? CenterCheck::decreasing : CenterCheck::increasing);
        std::cout << (acute ? "negative" : "positive")
                  << " determinant derivative and positive hard curvature, slabs " << monotone
                  << std::endl;
        I sign(acute ? -1 : 1);
        I gl = I(acute ? 2233124084. : 2133018984.) * reciprocal(1000000000.),
          gh = I(acute ? 2233124086. : 2133018986.) * reciprocal(1000000000.);
        auto low = central(gl, 256), high = central(gh, 256);
        std::cout << std::setprecision(14) << "endpoint determinants " << low.determinant.val.lo
                  << " " << low.determinant.val.hi << " ; " << high.determinant.val.lo << " "
                  << high.determinant.val.hi << std::endl;
        if (!((sign * low.determinant.val).hi < 0 && (sign * high.determinant.val).lo > 0))
            throw std::runtime_error("critical bracket");
        I al = I(acute ? 4189458190. : 4468314789.) * reciprocal(100000000.),
          ah = I(acute ? 4189458200. : 4468314799.) * reciprocal(100000000.);
        if (!((I(3) * cosine_degrees(al)).lo > gh.hi && (I(3) * cosine_degrees(ah)).hi < gl.lo))
            throw std::runtime_error("angle conversion");
        auto [slope, fourth, tangent] = root_shape(2, {gl.lo, gh.hi});
        I amplitude2 = I(6) * sign * slope * reciprocal(fourth);
        if (!(amplitude2.lo > 0))
            throw std::runtime_error("bifurcation coefficient");
        std::cout << "squared amplitude for u " << amplitude2.lo << " " << amplitude2.hi
                  << " ; dv/du " << tangent.lo << " " << tangent.hi << std::endl;
        if (acute)
            split_example();
    }
    if (mode == "graph" || mode == "all") {
        double lo = argc > 2 ? std::stod(argv[2]) : start, hi = argc > 3 ? std::stod(argv[3]) : end;
        if (!(start <= lo && lo < hi && hi <= end))
            throw std::runtime_error("invalid graph range");
        if (acute) {
            for (double a = lo; a < hi;) {
                double b = std::min(hi, a + 13. / 1024);
                graph({a, b}, 16);
                a = b;
            }
        } else {
            graph({lo, hi}, 16);
        }
        std::cout << "center reduction, slabs " << slabs << " accepted boxes " << leaves
                  << std::endl;
    }
    if (mode != "all" && mode != "root" && mode != "graph")
        throw std::runtime_error("unknown mode");
}
