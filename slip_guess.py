"""Optional, nonrigorous starting points for slip_values.py. NumPy and SciPy."""

import argparse
from math import comb, pi

import numpy as np
from scipy.optimize import root
from scipy.special import zeta


def polynomial(p):
    x = np.polynomial.Polynomial([0, 1])
    P = np.polynomial.Polynomial([1])
    for j in range(1, p):
        P = P + x * (P - P.deriv()) / (2 * j - 1)
    return P


pieces = [
    (2 * p - 1, m * pi * comb(2 * p - 2, p - 1) / 4 ** (p - 1), polynomial(p))
    for p, m in [(3, -2), (6, 1)]
]
modes = [(k, l) for k in range(1, 12) for l in range(1, 12 // k + 1)]


def guess(n, clamp=False):
    # Sum DC over all complete turns. Higher harmonics are short ranged.
    K, L = [np.array(v)[:, None] for v in zip(*modes, strict=True)]
    i = np.arange(n)[None, :]

    def arcs(k):
        q, r = divmod(k - 1, n)
        r = r + 1
        end = (i + r) % n
        wraps = q + (i + r >= n)

        def scatter(values):
            changes = values.sum(axis=0) - np.bincount(
                end.ravel(), weights=values.ravel(), minlength=n
            )
            return np.cumsum(changes) + (values * wraps).sum()

        def heights(w):
            return w[end] - w[i] + wraps * w[n]

        crosses = q + ((i == 0) | (i + r > n))
        return heights, scatter, crosses

    base, project, _ = arcs(np.arange(1, n + 1)[:, None])
    rows, distribute, pin = arcs(K)
    signs = 2 * (-1) ** ((K - pin) * L % 2)

    def forces(z):
        a = z[0]
        w = np.cumsum(np.r_[0, z[1:]])
        period = w[n]
        t = base(w) / period
        y = rows(w)
        Z = 2 * pi * L * y / a
        factor = signs * np.exp(-Z)
        da = n * (-12 * zeta(12) * a**-13 + 12 * zeta(6) * a**-7)
        dy = np.zeros(n)
        for s, c, P in pieces:
            dc = c / a * period**-s * zeta(s, t)
            ddy = -s * c / a * period ** (-s - 1) * zeta(s + 1, t)
            da -= dc.sum() / a
            dy += project(ddy) + (-s * dc / period - t * ddy).sum()
            wgt = c / a * factor * y ** (-s)
            p = P(Z)
            extra = Z * (P.deriv()(Z) - p)
            da -= np.sum(wgt * (p + extra)) / a
            dy += distribute(wgt * (-s * p + extra) / y)
        return np.r_[da / n, dy]

    a0 = 0.9901936362873552
    a = a0 - 0.015 / (n + 0.15)
    if clamp:
        a = a0
    ys = np.full(n, 0.8575328436905384 + 0.29 * (a0 - a))
    ys[0] = 0.976

    def solve(z):
        return forces(np.r_[a, z])[1:] if clamp else forces(z)

    sol = root(solve, ys if clamp else np.r_[a, ys], tol=1e-12)
    if not (np.abs(solve(sol.x)).max() < 1e-9):
        raise ArithmeticError("starting point")
    v = np.r_[a, sol.x] if clamp else sol.x
    y = (v[1:] + np.roll(v[:0:-1], 1)) / 2
    return np.r_[v[0], y[: n // 2 + 1]]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("periods", type=int, nargs="*", default=[*range(2, 33), 48, 64])
    args = parser.parse_args()
    print("period,a,y0_to_yfloorNover2")
    for n in args.periods:
        a, *d = guess(n)
        print(n, format(a, ".16f"), " ".join(format(u, ".16f") for u in d), sep=",")
