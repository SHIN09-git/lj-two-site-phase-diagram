// Taylor models in the two shape parameters at the inversion center.
// Coefficients of X^i Y^(d-i) include both cosets only for d=0.
#pragma once
#include "height_bounds.hpp"
#include <array>
#include <stdexcept>

namespace phase {
using namespace shear;
constexpr double bottom = 55. / 64, top = 547. / 256;
constexpr double root_change_lo = 117. / 64, root_change_hi = 15. / 8;
inline I rising(int a, int k) {
    I p(1);
    for (int i = 0; i < k; ++i)
        p = p * I(a + i);
    return p;
}
inline I bin(int a, int b) { return I(double(choose(a, b))); }
inline I ring_sum(int ell, int N) {
    // |(m+eta)+tau(n+eta), H(n+eta)| >= (6/7)*max(|m+eta|, |n+eta|).
    return power(I(7) * reciprocal(6), ell) * (I(8) + I(4) * reciprocal(N)) *
           power(reciprocal(N - 1), ell - 2) * reciprocal(ell - 2);
}

template <int L, int K = 8> struct Atlas {
    static_assert(L >= 4 && L % 2 == 0 && L <= 20 && K >= 4 && K <= 10);
    static constexpr int D = L + K;
    struct Table {
        // c[d/2][i][k][a] is the coefficient of X^i Y^(d-i) u^a v^(k-a).
        I c[L / 2 + 1][L + 1][K + 1][K + 1]{};
        I mass[L / 2 + 1]{};
    };
    Table field[2]{};
    I h0, t0;
    static int cutoff_at(int d) { return d == 0 ? 16 : (d == 2 ? 10 : (d == 4 ? 7 : 5)); }
    Atlas(double t, double h) : h0(h), t0(t) {
        if (!(h >= bottom && h <= top && t >= 0 && t <= .5))
            throw std::runtime_error("invalid atlas base point");
        // The negative shifted rows are paired by inversion. Background rows
        // use the full index square to avoid an asymmetric horizontal cutoff.
        const int N = cutoff_at(0);
        for (int n = -N; n < N; ++n)
            for (int m = -N; m < N; ++m) {
                int shell = std::max(std::max(m + 1, -m), std::max(n + 1, -n));
                if (m || n)
                    add(m, n, true, shell);
                if (n >= 0)
                    add(m + .5, n + .5, false, shell);
            }
        for (int z = 0; z < 2; ++z) {
            auto &f = field[z];
            const int l = z ? 12 : 6;
            for (int d = 0; d <= L; d += 2) {
                const I tail = I(d == 0 ? 2 : 1) * ring_sum(l + d, cutoff_at(d));
                f.mass[d / 2] = f.mass[d / 2] + I(0, tail.hi);
                for (int k = 0; k <= K; ++k) {
                    I err =
                        tail * ipow(reciprocal(h0), k) * bin(l + d + k - 1, d + k) * bin(d + k, k);
                    for (int i = 0; i <= d; ++i)
                        for (int a = 0; a <= k; ++a) {
                            auto &x = f.c[d / 2][i][k][a];
                            const double b = (err * bin(d, i) * bin(k, a)).hi;
                            x = x + ((d + k == 0) ? I(0, b) : sym(b));
                        }
                }
            }
        }
    }
    void add(double m, double n, bool bg, int shell) {
        const I x = I(m) + t0 * I(n), y = h0 * I(n);
        const I g = reciprocal(squared(x) + squared(y));
        int last = bg ? 0 : L;
        while (cutoff_at(last) < shell)
            last -= 2;
        I np[K + 1];
        np[0] = 1;
        for (int a = 1; a <= K; ++a)
            np[a] = np[a - 1] * I(n);
        for (int z = 0; z < 2; ++z) {
            const int p = z ? 6 : 3;
            auto &f = field[z];
            I a[D + 1][D + 1]{};
            a[0][0] = I(bg ? 1 : 2) * power(g, p);
            for (int j = 1; j <= last + K; ++j) {
                const I factor = negate(g) * reciprocal(j);
                for (int i = 0; i <= j; ++i) {
                    I s(0), b(0);
                    if (i)
                        s = x * a[j - 1][i - 1];
                    if (i < j)
                        s = s + y * a[j - 1][i];
                    if (i >= 2)
                        b = a[j - 2][i - 2];
                    if (i + 2 <= j)
                        b = b + a[j - 2][i];
                    a[j][i] = factor * (I(2 * (p + j - 1)) * s + I(j + 2 * (p - 1)) * b);
                }
            }
            I mass = a[0][0];
            for (int d = 0; d <= last; d += 2) {
                f.mass[d / 2] = f.mass[d / 2] + mass;
                mass = mass * g;
                for (int i = 0; i <= d; ++i)
                    for (int k = 0; k <= K; ++k) {
                        if (k && n == 0)
                            continue;
                        for (int b = 0; b <= k; ++b) {
                            auto &dest = f.c[d / 2][i][k][b];
                            const I factor = np[k] * bin(i + b, b) * bin(d - i + k - b, k - b);
                            dest = dest + factor * a[d + k][i + b];
                        }
                    }
            }
        }
    }
    struct Local {
        const Atlas &atlas;
        I u, v;
        I pu[K + 1], pv[K + 1];
        I ratio;
        Local(const Atlas &s, I t, I h) : atlas(s), u(t - s.t0), v(h - s.h0) {
            pu[0] = pv[0] = 1;
            for (int k = 1; k <= K; ++k) {
                pu[k] = power(u, k);
                pv[k] = power(v, k);
            }
            ratio = I(23. / 16) * I(std::max(absmax(u), absmax(v))) * reciprocal(s.h0);
        }
        // Spatial Taylor coefficient, optionally differentiated at,ah times
        // with respect to tau,H. Shape remainder from the complex product bound.
        I coeff(int z, int d, int i, int at = 0, int ah = 0) const {
            const auto &f = atlas.field[z];
            const auto &a = f.c[d / 2][i];
            I y(0);
            const int l = z ? 12 : 6, j = at + ah, m = K + 1 - j;
            for (int k = j; k <= K; ++k)
                for (int b = at; b <= k - ah; ++b) {
                    const I scale = rising(b - at + 1, at) * rising(k - b - ah + 1, ah);
                    y = y + a[k][b] * scale * pu[b - at] * pv[k - b - ah];
                }
            I first = f.mass[d / 2] * bin(l + d - 1, d) * bin(d, i) * rising(l + d, j) *
                      ipow(reciprocal(atlas.h0), j) * bin(l + d + j + m - 1, m) * power(ratio, m);
            I bound = first * reciprocal(I(1) - I(l + d + j + m) * ratio * reciprocal(m + 1));
            return y + sym(bound.hi);
        }
    };
};
} // namespace phase
