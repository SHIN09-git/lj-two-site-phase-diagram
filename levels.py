"""Exact geometric classification and Arb bounds on the minimax energy.

Arguments: tau H u v at the start, then tau H u v at the end. Enter
decimals or fractions. Use -- before the eight numbers for negative fractions.
Both scales and all intermediate positions are free. Cell and atom lifts
are marked. See LEVELS.md for the scope and the proof.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache

from flint import arb, ctx

from gap_points import energy as center_energy
from height_points import evaluate
from marked_paths import I, Mark
from phase_points import constants
from shape_points import middle


@dataclass(frozen=True)
class Point:
    tau: Q
    h: Q
    u: Q
    v: Q

    def __post_init__(self):
        if self.h <= 0 or any(
            not isinstance(x, Q) for x in (self.tau, self.h, self.u, self.v)
        ):
            raise ValueError("use rational coordinates, H>0")
        if self.u.denominator == 1 and self.v.denominator == 1:
            raise ValueError("collision")


def point(tau, h, u, v):
    return Point(*(Q(c) for c in (tau, h, u, v)))


def nearest(x):
    return int((x + Q(1, 2)) // 1)


def reduce_shape(p):
    """Return normalized coordinates and SL2 matrix; no floating-point comparisons."""
    x, h = p.tau, p.h
    g = I
    while True:
        k = nearest(x)
        x -= k
        g = Mark(b=-k) @ g
        r2 = x * x + h * h
        if r2 >= 1:
            break
        x, h = -x / r2, h / r2
        g = Mark(0, -1, 1, 0) @ g
    if (g.d, g.c) < (0, 0):
        g = Mark(-1, 0, 0, -1) @ g
    return Point(x, h, g.a * p.u - g.b * p.v, -g.c * p.u + g.d * p.v), g


def labels(p):
    r, g = reduce_shape(p)
    if r.h <= 1 or r.v.denominator == 1:
        return None, None
    high = (g.d, g.c, r.v // 1)
    if abs(r.tau) == Q(1, 2) or r.u.denominator == 1:
        return high, None
    return high, (*high, g.a, g.b, r.u // 1)


def gate(p, q):
    """0: same low label. 1: same high label. 2: otherwise."""
    h, l = labels(p)
    k, m = labels(q)
    if h is None or h != k:
        return 2
    if l is None or l != m:
        return 1
    return 0


def ball(x):
    return arb(x.numerator) / x.denominator


def shifted_row(x, d):
    """Nearest complete shifted row, including d=0, with a direct tail."""
    n = 4096
    t = u = arb(0)
    y2 = d * d
    for k in range(-n, n + 1):
        s = (x + k) * (x + k) + y2
        a = 1 / (s * s * s)
        t = t + a
        u = u + a * a
    for p, v in [(3, t), (6, u)]:
        tail = arb(2) / (2 * p - 1) / (arb(n) - arb(1) / 2) ** (2 * p - 1)
        yield v + arb(0).union(tail)


def distant(h, tau, x, v, p):
    """Background and all shifted rows with nonzero vertical index."""
    nmax = 42
    s = 2 * p - 1
    c, poly, same, _, _ = constants(p, ctx.prec)
    a = arb(s)
    mass = 2 * a.zeta() + a.zeta(1 + v) + a.zeta(1 - v)
    total = same + c * h ** (-s) * mass
    for n in range(1, nmax + 1):
        for shift, y, mult in (
            (n * tau, n * h, 2),
            (x + n * tau, (n + v) * h, 1),
            (x - n * tau, (n - v) * h, 1),
        ):
            coeff = 2 * mult * c * y ** (-s)
            for k in range(1, nmax // n + 1):
                z = 2 * k * arb.pi() * y
                phase = (2 * k * shift).cos_pi()
                total += coeff * evaluate(poly[0], z) * (-z).exp() * phase
    b = nmax + 1
    tail = arb(16 * 3**11 * 6 * 3**5 * b**6) / 14**b
    return total + arb(0, tail / (1 - (arb(b + 1) / b) ** 6 / 14))


def energy(p):
    r, _ = reduce_shape(p)
    v = r.v - nearest(r.v)
    x = r.u + r.tau * v
    if v < 0:
        x, v = -x, -v
    x -= nearest(x)
    h, tau, x, v = map(ball, (r.h, r.tau, x, v))
    t0, u0 = shifted_row(x, h * v)
    t = t0 + distant(h, tau, x, v, 3)
    u = u0 + distant(h, tau, x, v, 6)
    if not (u > 0 and t > 0 and u.is_finite() and t.is_finite()):
        raise ArithmeticError("unresolved sum")
    return -t * t / (2 * u)


@lru_cache
def critical(level, prec):
    if prec < 160:
        raise ValueError("use at least 160 bits")
    if level == 0:
        return center_energy(arb(3).sqrt(), arb(0))
    if level == 2:
        return center_energy(arb(1), arb(0))
    if level != 1:
        raise ValueError("unknown level")
    lo, hi = arb("1.870005723490881785"), arb("1.870005723490881786")
    if not middle(lo)[5] < 0 < middle(hi)[5]:
        raise ArithmeticError("saddle bracket")
    return middle(lo.union(hi))[0]


def minimax(p, q):
    level = gate(p, q)
    ep, eq = energy(p), energy(q)
    saddle = critical(level, ctx.prec)
    peak = ep.max(eq).max(saddle)
    return {
        "start": ep,
        "end": eq,
        "geometric_floor": saddle,
        "peak": peak,
        "above_start": (eq.max(saddle) - ep).max(arb(0)),
        "above_higher_endpoint": (saddle - ep.max(eq)).max(arb(0)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates", nargs=8)
    args = parser.parse_args()
    p, q = point(*args.coordinates[:4]), point(*args.coordinates[4:])
    ctx.prec = 224
    print("gate", gate(p, q))
    for name, val in minimax(p, q).items():
        print(name, val.str(17))


if __name__ == "__main__":
    main()
