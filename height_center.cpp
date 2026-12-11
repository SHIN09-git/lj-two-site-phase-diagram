// Desingularize the rectangular bifurcation by writing the displacement as s V.
// Even series in w=s^2 control all nonzero stationary points arbitrarily near s=0.
#include "height_bounds.hpp"

using namespace height;
constexpr int degree = 12;
constexpr int terms = degree / 2;

I ring(int exponent, int cutoff_n) {
    const I stretch = I(32) * reciprocal(31);
    return power(stretch, exponent) * (I(8) + I(4) * reciprocal(cutoff_n)) *
           power(reciprocal(cutoff_n - 1), exponent - 2) * reciprocal(exponent - 2);
}

struct Series {
    I c[degree + 1][degree + 1]{};
    // Derivatives with respect to shear of the sum S, S_xy and S_yy.
    I dt, dtt, dt_xx, dt_xy, dt_yy, dtt_yy;
    I dh, dhyy;
};

struct Curvature {
    I xx, xy_t, yy_tt, yy_h, xx_t, xx_h, xy_h;
};

struct Center {
    Series sum[2];
    I tau, h;
    Center(I shear, I height, int cutoff_n = 8) : tau(shear), h(height) {
        if (absmax(tau) > max_shear || h.lo < low || h.hi > high || cutoff_n < 4)
            throw std::runtime_error("outside series parameter range");
        for (int n = -cutoff_n; n < cutoff_n; ++n) {
            for (int m = -cutoff_n; m < cutoff_n; ++m) {
                if (n || m)
                    add(m, n, true);
                if (n >= 0)
                    add(m + .5, n + .5, false);
            }
        }
        for (int l = 0; l < 2; l++) {
            int p = l ? 6 : 3;
            auto &q = sum[l];
            for (int d = 0; d <= degree; d += 2) {
                const I bound = ring(2 * p + d, cutoff_n) * I(double(choose(2 * p + d - 1, d)));
                for (int j = 0; j <= d; ++j) {
                    auto &a = q.c[d - j][j];
                    a = a + (d ? sym((bound * I(double(choose(d, j)))).hi) : I(0, (I(2) * bound).hi));
                }
            }
            // |n+offset| <= r/2, for both parameter derivatives.
            const I v = ring(2 * p, cutoff_n), g = ring(2 * p + 2, cutoff_n);
            q.dh = q.dh + sym((I(2 * p) * v).hi);
            q.dt = q.dt + sym((I(2 * p) * v).hi);
            q.dtt = q.dtt + sym((I(p * (2 * p + 1)) * v).hi);
            const I third = sym((I(p * (2 * p + 1) * (2 * p + 2)) * g).hi);
            q.dt_xx = q.dt_xx + third;
            q.dt_xy = q.dt_xy + third;
            q.dt_yy = q.dt_yy + third;
            q.dhyy = q.dhyy + third;
            q.dtt_yy = q.dtt_yy + sym((I(p * (p + 1) * (2 * p + 1) * (2 * p + 3)) * g).hi);
        }
    }

    void add(double m, double n, bool bg) {
        const I x = I(m) + tau * I(n), y = h * I(n), inv = reciprocal(squared(x) + squared(y));
        for (int l = 0; l < 2; l++) {
            const int p = l ? 6 : 3;
            I f[degree + 1][degree + 1]{};
            f[0][0] = I(bg ? 1 : 2) * power(inv, p);
            auto &q = sum[l];
            q.c[0][0] = q.c[0][0] + f[0][0];
            for (int d = 1; d <= (bg ? 2 : degree); d++) {
                I factor = negate(inv) * reciprocal(d);
                for (int j = 0; j <= d; j++) {
                    int i = d - j;
                    I a(0), b(0);
                    if (i)
                        a = x * f[i - 1][j];
                    if (j)
                        a = a + y * f[i][j - 1];
                    if (i >= 2)
                        b = f[i - 2][j];
                    if (j >= 2)
                        b = b + f[i][j - 2];
                    f[i][j] = factor * (I(2 * (p + d - 1)) * a + I(d + 2 * (p - 1)) * b);
                    if (!bg && d % 2 == 0)
                        q.c[i][j] = q.c[i][j] + f[i][j];
                }
            }
            q.dt = q.dt + I(n) * f[1][0];
            q.dtt = q.dtt + I(2 * n * n) * f[2][0];
            q.dh = q.dh + I(n) * f[0][1];
            if (bg)
                continue;
            q.dt_xx = q.dt_xx + I(6 * n) * f[3][0];
            q.dt_xy = q.dt_xy + I(2 * n) * f[2][1];
            q.dt_yy = q.dt_yy + I(2 * n) * f[1][2];
            q.dtt_yy = q.dtt_yy + I(4 * n * n) * f[2][2];
            q.dhyy = q.dhyy + I(6 * n) * f[0][3];
        }
    }
    Curvature curvature() const {
        const auto &t = sum[0], &u = sum[1];
        const I T = t.c[0][0], U = u.c[0][0], Ty = I(2) * t.c[0][2], Uy = I(2) * u.c[0][2];
        const I a = I(2) * (T * u.c[2][0] - I(2) * U * t.c[2][0]);
        const I b = t.dt * u.c[1][1] + T * u.dt_xy - I(2) * (u.dt * t.c[1][1] + U * t.dt_xy);
        const I c = t.dtt * Uy + I(2) * t.dt * u.dt_yy + T * u.dtt_yy -
                    I(2) * (u.dtt * Ty + I(2) * u.dt * t.dt_yy + U * t.dtt_yy);
        const I dh = t.dh * Uy + T * u.dhyy - I(2) * (u.dh * Ty + U * t.dhyy);
        const I tx = I(2) * t.c[2][0], ux = I(2) * u.c[2][0];
        const I at = t.dt * ux + T * u.dt_xx - I(2) * (u.dt * tx + U * t.dt_xx);
        // Differentiating in H instead of tau changes one x derivative into y.
        const I ah = t.dh * ux + T * u.dt_xy - I(2) * (u.dh * tx + U * t.dt_xy);
        const I bh = t.dh * u.c[1][1] + T * u.dt_yy - I(2) * (u.dh * t.c[1][1] + U * t.dt_yy);
        return {a, b, c, dh, at, ah, bh};
    }
    bool signs() const {
        const auto [a, b, c, dh, at, ah, bh] = curvature();
        // The stronger estimates near H_c give H >= H_c - tau^2.
        if (h.lo <= 2 + 71. / 512)
            return a.lo > 7.5 && a.hi < 8.625 && b.lo > -96 && b.hi < -86 && c.hi < 768 &&
                   dh.lo > -460 && dh.hi < -350 && at.hi < 10 && ah.hi < 0 && absmax(bh) < 130;
        return a.lo > 0 && a.hi < 9.25 && b.hi < -68 && c.hi < 970 && dh.hi < 0;
    }
};

struct Radial {
    I val, slope, dx, dy, dx_w, dy_w, xx;
};

// For a derivative of order d the omitted spatial Taylor terms start at
// index j0 in w. For first derivatives divide out s before differentiating.
I remainder(int p, int d, bool derivative) {
    const int j0 = (degree + 2 - d - (d == 1)) / 2;
    const int b = 2 * j0 + (d == 1);
    const I dir(23. / 16); // upper bound for |V| <= sqrt(2)
    const I leading = I(double(choose(2 * p + d + b - 1, b))) * power(dir, b) *
                      ipow(I(radius * radius), j0 - (derivative ? 1 : 0));
    const I factor = d == 0 ? I(1) : I(d == 1 ? 2 * p : 2 * p * (2 * p + 1));
    const I ratio = I(2 * p + d + b) * reciprocal(b + 1) * dir * I(radius);
    // Sum a geometric majorant in the ordinary (not just even) degree.
    const I inv = reciprocal(I(1) - ratio);
    const I extra = derivative ? I(j0) * inv + ratio * squared(inv) : inv;
    return sym((leading * factor * extra).hi);
}

Radial project(const Series &a, int p, I r, I w, bool horizontal) {
    I powers[degree + 1];
    powers[0] = 1;
    for (int i = 1; i <= degree; i++)
        powers[i] = ipow(r, i);
    I v[terms + 1]{}, x[terms]{}, y[terms]{}, xx[terms]{};
    v[0] = a.c[0][0];
    for (int d = 2; d <= degree; d += 2) {
        int j = d / 2;
        for (int i = 0; i <= d; i++) {
            const int k = d - i;
            const I c = a.c[i][k];
            v[j] = v[j] + c * powers[horizontal ? k : i];
            if (i)
                x[j - 1] = x[j - 1] + I(i) * c * powers[horizontal ? k : i - 1];
            if (k)
                y[j - 1] = y[j - 1] + I(k) * c * powers[horizontal ? k - 1 : i];
            if (i >= 2)
                xx[j - 1] = xx[j - 1] + I(i * (i - 1)) * c * powers[horizontal ? k : i - 2];
        }
    }
    auto horner = [&](const I *coeff, int n, bool derivative) {
        I z(0);
        for (int j = n; j >= (derivative ? 1 : 0); --j)
            z = z * w + (derivative ? I(j) * coeff[j] : coeff[j]);
        return z;
    };
    const I R = a.c[0][0];
    auto bound = [&](int d, bool derivative) { return R * remainder(p, d, derivative); };
    return {
        horner(v, terms, false) + bound(0, false),     horner(v, terms, true) + bound(0, true),
        horner(x, terms - 1, false) + bound(1, false), horner(y, terms - 1, false) + bound(1, false),
        horner(x, terms - 1, true) + bound(1, true),   horner(y, terms - 1, true) + bound(1, true),
        horner(xx, terms - 1, false) + bound(2, false)};
}

bool resolved(const Center &c, I r, I w, bool horizontal) {
    auto t = project(c.sum[0], 3, r, w, horizontal), u = project(c.sum[1], 6, r, w, horizontal);
    if (excludes(t.val * u.dx - I(2) * u.val * t.dx))
        return true;
    if (horizontal)
        return excludes(t.val * u.dy - I(2) * u.val * t.dy);
    if (excludes(t.val * u.dy - I(2) * u.val * t.dy))
        return true;
    if ((squared(t.val) - I(4) * u.val).lo <= 0)
        return false;
    const I a = t.val * u.xx - I(2) * u.val * t.xx - w * t.dx * u.dx;
    const I x = t.slope * u.dx + t.val * u.dx_w - I(2) * (u.slope * t.dx + u.val * t.dx_w);
    const I y = t.slope * u.dy + t.val * u.dy_w - I(2) * (u.slope * t.dy + u.val * t.dy_w);
    return a.lo > 0 && (a * (r * x + y) - I(2) * w * squared(x)).lo > 0;
}

std::uint64_t radial_boxes = 0, slabs = 0;
bool radial(const Center &c, I r, I w, bool horizontal, int depth = 0) {
    if (resolved(c, r, w, horizontal)) {
        ++radial_boxes;
        return true;
    }
    if (depth >= 13)
        return false;
    if (width(r) > width(w) * 128)
        return radial(c, {r.lo, mid(r)}, w, horizontal, depth + 1) &&
               radial(c, {mid(r), r.hi}, w, horizontal, depth + 1);
    return radial(c, r, {w.lo, mid(w)}, horizontal, depth + 1) &&
           radial(c, r, {mid(w), w.hi}, horizontal, depth + 1);
}
void cover(I t, I h, int depth = 0) {
    Center c(t, h);
    const auto before = radial_boxes;
    const I slopes(-1, 1), w(0, radius * radius);
    if (c.signs() && radial(c, slopes, w, true) && radial(c, slopes, w, false)) {
        ++slabs;
        return;
    }
    radial_boxes = before;
    if (depth >= 21) {
        std::cerr << "failed tau=" << mid(t) << " H=" << mid(h) << " signs=" << c.signs() << "\n";
        throw std::runtime_error("unresolved critical slab");
    }
    if (width(t) > width(h) * 2) {
        cover({t.lo, mid(t)}, h, depth + 1);
        cover({mid(t), t.hi}, h, depth + 1);
    } else {
        cover(t, {h.lo, mid(h)}, depth + 1);
        cover(t, {mid(h), h.hi}, depth + 1);
    }
}
int main() {
    check_arithmetic();
    const I critical = I(21384052141., 21384052143.) * reciprocal(10000000000.);
    const auto root = Center(0, critical, 48).curvature();
    const I coefficient =
        (I(.5) * root.yy_tt - squared(root.xy_t) * reciprocal(root.xx)) * reciprocal(negate(root.yy_h));
    std::cout << std::setprecision(16) << "signed quadratic coefficient " << coefficient.lo << " "
              << coefficient.hi << std::endl;
    for (int i = 0; i < 8; i++) {
        cover({max_shear * i / 8, max_shear * (i + 1) / 8}, {low, high});
        std::cout << "through tau=" << max_shear * (i + 1) / 8 << " slabs=" << slabs
                  << " radial boxes=" << radial_boxes << std::endl;
    }
}
