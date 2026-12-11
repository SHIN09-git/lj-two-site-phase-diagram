// Spatial series around either inversion center. All odd degrees vanish there.
#pragma once
#include "shear_lattice.hpp"

namespace shear {
constexpr int series_order = 16;
struct Coeffs {
    I c[series_order + 1][series_order + 1]{};
};

struct CenterSeries {
    Model base;
    Coeffs coef[2];
    I total_at_center[2];
    double length_bound, inverse_distance;
    CenterSeries(I g, int n, int basis = 2)
        : base(basis, n, g), length_bound(basis == 3 ? 1. : 2.25) {
        if (base.length2.hi > length_bound * length_bound)
            throw std::runtime_error("central series basis too long");
        // |Y|=1/2 gives |X+sY|>=(1-|s|)/2; all remote rows have |Y|>=3/2.
        double r2 = std::min(((base.h2 + squared(I(1) - I(absmax(base.t)))) * I(.25)).lo,
                             (I(2.25) * base.h2).lo);
        if (r2 < .25)
            throw std::runtime_error("center expansion too close to a site");
        inverse_distance = r2 >= 1 ? 1. : 2.;
        if (basis == strip_basis) {
            for (double bound : {1.5, 1.75, 2., 2.25})
                if (base.length2.hi <= bound * bound) {
                    length_bound = bound;
                    break;
                }
            for (double bound : {1., 1.25, 1.5, 2.})
                if ((I(r2) * squared(I(bound))).lo >= 1) {
                    inverse_distance = bound;
                    break;
                }
        }
        // Pair (m,n) with (-m-1,-n-1).
        for (int row = 0; row < n; row++)
            for (int col = -n; col < n; col++) {
                I y = row + .5, x = col + .5, qx = x + base.t * y,
                  qy = base.t * x + base.length2 * y;
                I inv = reciprocal(squared(qx) + base.h2 * squared(y));
                I f3 = power(inv, 3);
                for (int l = 0; l < 2; l++) {
                    int p = l == 0 ? 3 : 6;
                    Coeffs f;
                    f.c[0][0] = l == 0 ? f3 : squared(f3);
                    coef[l].c[0][0] = coef[l].c[0][0] + I(2) * f.c[0][0];
                    for (int d = 1; d <= series_order; d++)
                        for (int j = 0; j <= d; j++) {
                            int i = d - j;
                            I first(0), second(0);
                            if (i)
                                first = qx * f.c[i - 1][j];
                            if (j)
                                first = first + qy * f.c[i][j - 1];
                            if (i >= 2)
                                second = f.c[i - 2][j];
                            if (i && j)
                                second = second + I(2) * base.t * f.c[i - 1][j - 1];
                            if (j >= 2)
                                second = second + base.length2 * f.c[i][j - 2];
                            f.c[i][j] = negate(inv) * reciprocal(d) *
                                        (I(2 * (d + p - 1)) * first + I(d + 2 * (p - 1)) * second);
                            if (d % 2 == 0)
                                coef[l].c[i][j] = coef[l].c[i][j] + I(2) * f.c[i][j];
                        }
                }
            }
        for (int l = 0; l < 2; l++) {
            int p = l == 0 ? 3 : 6;
            for (int d = 0; d <= series_order; d += 2) {
                int s = 2 * p + d;
                I ring = base.ring(s);
                for (int j = 0; j <= d; j++) {
                    int i = d - j;
                    I bound = ring * I(double(choose(2 * p + d - 1, d) * choose(d, j))) *
                              power(length_bound, j);
                    coef[l].c[i][j] = coef[l].c[i][j] + (d ? sym(bound.hi) : I(0, bound.hi));
                }
            }
            total_at_center[l] = coef[l].c[0][0]; // only the translated sublattice
        }
    }

    Pair derivatives(I x, I y, int order) const {
        // Relative translation, uniformly over all sources of the shifted sublattice.
        const I radius = (I(absmax(x)) + I(length_bound) * I(absmax(y))) * I(inverse_distance);
        Pair sums{};
        for (int l = 0; l < 2; l++) {
            int p = l == 0 ? 3 : 6;
            for (int d = 0; d <= order; d++) {
                int first = series_order - d + 1;
                I tailratio = I(2 * p + d + first) * reciprocal(first + 1) * radius;
                I rem = total_at_center[l] * power(I(inverse_distance), d) *
                        I(double(choose(2 * p + d - 1, d))) *
                        I(double(choose(2 * p + d + first - 1, first))) * power(radius, first) *
                        reciprocal(I(1) - tailratio);
                for (int j = 0; j <= d; j++) {
                    int i = d - j;
                    I value(0);
                    // Evaluate the translated derivative polynomial by Horner's rule.
                    for (int b = series_order - i; b >= j; b--) {
                        I row(0);
                        for (int a = series_order - b; a >= i; a--) {
                            I c = coef[l].c[a][b] * I(double(choose(a, i) * choose(b, j)));
                            row = row * x + c;
                        }
                        value = value * y + row;
                    }
                    double bound = (rem * I(double(choose(d, j))) * power(length_bound, j)).hi;
                    sums[l].at(i, j) = value + sym(bound);
                }
            }
            sums[l].at(0, 0) = sums[l].at(0, 0) + base.bg[l].at(0, 0);
        }
        return sums;
    }

    Poly energy(I x, I y, int order) const {
        auto f = derivatives(x, y, order);
        I inv = reciprocal(f[1].at(0, 0)), alpha(mid(f[0].at(0, 0) * inv));
        Poly delta, correction, e;
        for (int d = 0; d <= order; d++)
            for (int j = 0; j <= d; j++) {
                int i = d - j;
                delta.at(i, j) = f[0].at(i, j) - alpha * f[1].at(i, j);
                I s(0);
                for (int a = 0; a <= i; a++)
                    for (int b = 0; b <= j; b++) {
                        s = s + delta.at(a, b) * delta.at(i - a, j - b);
                        if (a + b)
                            s = s - f[1].at(a, b) * correction.at(i - a, j - b);
                    }
                correction.at(i, j) = s * inv;
                e.at(i, j) =
                    alpha * (alpha * f[1].at(i, j) - I(2) * f[0].at(i, j)) - correction.at(i, j);
            }
        return e;
    }
};
} // namespace shear
