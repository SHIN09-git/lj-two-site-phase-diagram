"""Prove strict upper bounds on the continuous peak of a rational polygon.

Each subsegment uses its own trial scale. No lattice tail is set to zero
without checking that every omitted interaction is attractive at that scale.
This file has no dependencies outside the standard library.
"""

import argparse
import csv
from fractions import Fraction as Q
from itertools import pairwise
from math import lcm
from pathlib import Path

UNIT = 1 << 40


def ceil_ratio(a, b):
    return -((-a) // b)


def square_bounds(a, b, c):
    lo, hi = min(a, b, c), max(a, b, c)
    return (0 if lo <= 0 <= hi else min(lo * lo, hi * hi)), max(lo * lo, hi * hi)


def enclose(p, q, radius):
    """Return a strict upper bound or None, and the finite interaction count."""
    D = lcm(*(x.denominator for x in p + q))
    B = 2 * D * D
    t, h, u, v = (int(x * D) for x in p)
    T, H, U, V = (int(x * D) for x in q)
    h0 = min(h, H)
    terms = []
    for shifted in (0, 1):
        y, Y = v * shifted, V * shifted
        # Every potentially close row has |n + v(s)| <= radius / min H.
        first = ceil_ratio(-radius * D * D - max(y, Y) * h0, D * h0)
        last = (radius * D * D - min(y, Y) * h0) // (D * h0)
        for n in range(first, last + 1):
            b = n * D + y
            c = n * D + Y
            yl, yh = square_bounds(2 * b * h, b * H + c * h, 2 * c * H)
            x0 = 2 * (u * shifted * D + t * b)
            x1 = (u + U) * shifted * D + t * c + T * b
            x2 = 2 * (U * shifted * D + T * c)
            first_m = ceil_ratio(-radius * B - max(x0, x1, x2), B)
            last_m = (radius * B - min(x0, x1, x2)) // B
            for m in range(first_m, last_m + 1):
                if not shifted and m == 0 and n == 0:
                    continue
                xl, xh = square_bounds(m * B + x0, m * B + x1, m * B + x2)
                if xl + yl == 0:
                    return None, len(terms)
                terms.append((xl + yl, xh + yh))
    # Choose any positive alpha=a^(-6) by a fixed-point approximation.
    # The only assumptions on this choice are verified just below.
    g = B**6
    weights = [(8 * UNIT * g) // (lo + hi) ** 3 for lo, hi in terms]
    den = sum(w * w for w in weights)
    num = UNIT * sum(weights)
    if not (0 < num < 2 * radius**6 * den):
        return None, len(terms)

    # On each retained pair alpha*r^(-6) ranges between rational endpoints.
    # The pair potential is convex in that variable. Round its upper bound up.
    energy = 0
    for lo, hi in terms:
        a = den * lo**3
        b = den * hi**3
        w = num * g
        energy += (
            max(
                ceil_ratio(UNIT * (w - a) ** 2, a * a),
                ceil_ratio(UNIT * (w - b) ** 2, b * b),
            )
            - UNIT
        )
    return Q(energy, 2 * UNIT), len(terms)


def prove(points, threshold, radius=3, max_depth=16):
    """If successful, E < returned bound <= threshold on the whole loop."""
    points = [tuple(map(Q, p)) for p in points]
    threshold = Q(threshold)
    if (
        len(points) < 2
        or points[0] != points[-1]
        or any(len(p) != 4 or p[1] <= 0 for p in points)
    ):
        raise ValueError("expected a closed polygon with positive heights")
    if not isinstance(radius, int) or radius < 1 or max_depth < 0:
        raise ValueError(
            "a positive integer radius and a nonnegative depth are required"
        )
    result = []
    for j, (p, q) in enumerate(pairwise(points)):
        stack = [(p, q, 0)]
        while stack:
            a, b, depth = stack.pop()
            upper, n = enclose(a, b, radius)
            if upper is not None and upper <= threshold:
                result.append((upper, n, depth))
                continue
            if depth >= max_depth:
                raise ArithmeticError(f"inconclusive on edge {j} at depth {depth}")
            mid = tuple((x + y) / 2 for x, y in zip(a, b))
            stack.extend([(a, mid, depth + 1), (mid, b, depth + 1)])
    best = max(x[0] for x in result)
    return best, len(result), sum(x[1] for x in result), max(x[2] for x in result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv")
    p.add_argument(
        "--below", type=Q, required=True, help="requested strict upper bound"
    )
    p.add_argument("--radius", type=int, default=3)
    p.add_argument("--max-depth", type=int, default=16)
    args = p.parse_args()
    with Path(args.csv).open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f))
    if rows and rows[0] == ["tau", "H", "u", "v"]:
        rows = rows[1:]
    bound, count, terms, depth = prove(rows, args.below, args.radius, args.max_depth)
    print("L <", bound, "<=", args.below)
    print("pieces", count, "pairs", terms, "maximum depth", depth)


if __name__ == "__main__":
    main()
