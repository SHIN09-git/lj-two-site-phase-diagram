// Analytic chart even at the two reflection-invariant shear endpoints.
// Coordinates: w=sin(2*pi*P)/sin(2*pi*t), d, s=cos(2*pi*t), H.
// Choose the lift of P near 1/2. All gradients are in this order.
#pragma once
#include "stacking_rows.hpp"

namespace stacklj {
template <class S> struct D {
    S v{};
    std::array<S, 4> g{};
    D() = default;
    D(S a) : v(a) {}
    D(S a, int i) : v(a) { g[i] = 1; }
};
template <class S> D<S> operator+(const D<S> &a, const D<S> &b) {
    D<S> r(a.v + b.v);
    for (int j = 0; j < 4; ++j)
        r.g[j] = a.g[j] + b.g[j];
    return r;
}
template <class S> D<S> operator-(const D<S> &a, const D<S> &b) {
    D<S> r(a.v - b.v);
    for (int j = 0; j < 4; ++j)
        r.g[j] = a.g[j] - b.g[j];
    return r;
}
template <class S> D<S> operator*(const D<S> &a, const D<S> &b) {
    D<S> r(a.v * b.v);
    for (int j = 0; j < 4; ++j)
        r.g[j] = a.g[j] * b.v + a.v * b.g[j];
    return r;
}
template <class S> D<S> operator*(S c, const D<S> &a) {
    D<S> r(c * a.v);
    for (int j = 0; j < 4; ++j)
        r.g[j] = c * a.g[j];
    return r;
}
template <class S> D<S> inverse(const D<S> &x) {
    D<S> r(inv(x.v));
    for (int j = 0; j < 4; ++j)
        r.g[j] = neg(sq(r.v) * x.g[j]);
    return r;
}
template <class S> struct Sums {
    D<S> v, x, y, t; // S, -S_P/(2pi b), S_d, S_t/(2pi b)
    void add(const Row<S> &r, int n, const D<S> &c, const D<S> &a, bool bg) {
        int k = std::abs(n), u = bg ? 0 : (n < 0 ? -1 : 1);
        S m(bg ? 2 : 1);
        D<S> z(r.v), dc(r.c), dy(r.y);
        for (int j = 0; j < 4; ++j) {
            S yj(j == 1 ? u : (j == 3 ? k : 0));
            z.g[j] = r.c * c.g[j] + r.y * yj;
            dc.g[j] = r.cc * c.g[j] + r.cy * yj;
            dy.g[j] = r.cy * c.g[j] + r.yy * yj;
        }
        v = v + m * z;
        D<S> b = a * dc;
        t = t - (m * S(n)) * b;
        if (!bg) {
            x = x + b;
            y = y + S(u) * dy;
        }
    }
    void distant(int p, S d, S h) {
        auto f = far(p, d, h);
        v.v = v.v + f.v;
        v.g[1] = v.g[1] + f.d;
        v.g[3] = v.g[3] + f.h;
        y.v = y.v + f.d;
        y.g[1] = y.g[1] + f.dd;
        y.g[3] = y.g[3] + f.dh;
        if constexpr (std::is_same_v<S, I>) {
            I err = sym(angular_tail(p, h).hi);
            for (auto q : {&v, &x, &y, &t}) {
                q->v = q->v + err;
                for (auto &e : q->g)
                    e = e + err;
            }
        }
    }
};

template <class S> struct System {
    D<S> x, y, g;
    S energy, eh, r, b2, alpha;
    System(S w, S d, S s, S h) {
        if (low(h) < 2 || high(h) > 4.5 || low(d) < .75 || 2 * high(d) > low(h) || low(w) < -.625 ||
            high(w) > .625 || low(s) < -1 || high(s) > 1)
            throw std::runtime_error("outside stacking chart");
        using J = D<S>;
        const J W(w, 0), C(s, 2);
        b2 = S(1) - sq(s);
        if constexpr (std::is_same_v<S, I>)
            b2 = intersect(b2, {0, 1});
        J B(b2);
        B.g[2] = S(-2) * s;
        r = neg(root(S(1) - b2 * sq(w)));
        J R(r);
        R.g[0] = b2 * w * inv(neg(r));
        R.g[2] = neg(s * sq(w) * inv(neg(r)));
        Sums<S> t, u;
        auto add = [&](int n, J c, J a, S height, bool bg = false) {
            t.add(row(3, c.v, height), n, c, a, bg);
            u.add(row(6, c.v, height), n, c, a, bg);
        };
        add(0, R, W, d);
        for (int n = 1; n <= 2; ++n) {
            J cn = n == 1 ? C : S(2) * C * C - J(S(1)), un = n == 1 ? J(S(1)) : S(2) * C;
            add(n, cn, un, S(n) * h, true);
            add(n, R * cn - B * W * un, W * cn + R * un, S(n) * h + d);
            add(-n, R * cn + B * W * un, W * cn - R * un, S(n) * h - d);
        }
        t.distant(3, d, h);
        u.distant(6, d, h);
        J factor = S(2) * u.v * inverse(t.v);
        x = u.x - factor * t.x;
        y = u.y - factor * t.y;
        g = u.t - factor * t.t;
        alpha = t.v.v * inv(u.v.v);
        energy = neg(S(.5) * alpha * t.v.v);
        eh = alpha * (S(.5) * alpha * u.v.g[3] - t.v.g[3]);
    }
};
} // namespace stacklj
