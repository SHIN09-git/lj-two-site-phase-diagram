"""Exact geometric part of the filling theorem for rational polygonal loops.

Input CSV columns: tau,H,u,v in the original marked chart. Interpolate
these four numbers linearly, without wrapping. Repeat the first vertex at
the end. The output is a formula involving L, the peak on the input curve.
No energy sampling is used. See FILLINGS.md and LOOP-CALCULATOR.md.
"""

import argparse
import csv
from dataclasses import dataclass
from itertools import combinations, pairwise
from math import comb, gcd
from pathlib import Path

from sympy import Poly, intervals, symbols
from sympy import Rational as Q

s = symbols("s")
S = Poly(s, s, domain="QQ")
ONE = Poly(1, s, domain="QQ")
HALF = Q(1, 2)


class Collision(ValueError):
    """The given polygon passes through a lattice point of the position plane."""


@dataclass(frozen=True)
class Verdict:
    gate: str
    graph: str
    reduced: tuple

    def formula(self):
        return {
            "none": "L",
            "square": "max(L, E_square)",
            "honeycomb": "max(L, E_honeycomb)",
            "impossible": "infinity (a collision would be necessary)",
        }[self.gate]


def rational(v):
    if isinstance(v, float):
        raise TypeError("use an integer, a fraction or a decimal string")
    return Q(v)


def vertices(points):
    p = tuple(tuple(map(rational, row)) for row in points)
    if len(p) < 2 or any(len(row) != 4 for row in p):
        raise ValueError("at least two rows with four coordinates are required")
    if p[0] != p[-1]:
        raise ValueError("repeat the initial vertex to close the loop")
    if any(row[1] <= 0 for row in p):
        raise ValueError("height must be positive")
    return p


def affine(p, q):
    return tuple(ONE * x + S * (y - x) for x, y in zip(p, q))


def sign(x):
    return 1 if x > 0 else -1 if x < 0 else 0


def events(polys):
    """Signs on every zero and intervening open interval of [0,1]."""
    seq = [*polys, S, S - 1]
    roots = intervals(seq, inf=0, sup=1, strict=True)
    if roots[0][0] != (0, 0) or roots[-1][0] != (1, 1):
        raise ArithmeticError("endpoints were not isolated")
    prev = None
    for (lo, hi), zero in roots:
        if prev is not None:
            if lo <= prev:
                raise ArithmeticError("overlapping isolators")
            x = (prev + lo) / 2
            yield [sign(p.eval(x)) for p in polys]
        x = (lo + hi) / 2
        yield [0 if i in zero else sign(p.eval(x)) for i, p in enumerate(polys)]
        prev = hi


def controls(p):
    """Degree-three Bernstein coefficients of a polynomial of degree <= 3."""
    if p.degree() > 3:
        raise ArithmeticError("degree")
    return tuple(
        sum(p.nth(j) * comb(i, j) / comb(3, j) for j in range(i + 1)) for i in range(4)
    )


def halve(b):
    a, f, g, d = b
    e, h, j = (a + f) / 2, (f + g) / 2, (g + d) / 2
    x, y = (e + h) / 2, (h + j) / 2
    mid = (x + y) / 2
    return (a, e, x, mid), (mid, y, j, d)


def coordinate(num, den, polys):
    """Insert every integer crossing of num/den; den is strictly positive."""
    stack = [(controls(num), controls(den))]
    bounds = []
    while stack:
        a, b = stack.pop()
        if min(b) <= 0:
            stack.extend(zip(halve(a), halve(b)))
        else:
            bounds.extend(v / w for v, w in zip(a, b))
    lo, hi = int(min(bounds) // 1), int(max(bounds) // 1)
    start = len(polys)
    polys.extend(num - den * j for j in range(lo, hi + 1))
    return lo, slice(start, len(polys))


def read(spec, signs):
    lo, pos = spec
    data = signs[pos]
    if data[0] < 0:
        raise ArithmeticError("invalid crossing range")
    return lo - 1 + sum(x >= 0 for x in data), 0 in data


def compress(walk, *, grid):
    """Free reduction in a graph, keeping the initial vertex."""
    chain = []
    for v in walk:
        if chain and v == chain[-1]:
            continue
        if chain:
            a, b = chain[-1], v
            legal = (
                abs(a[0] - b[0]) + abs(a[1] - b[1]) == 1
                if grid
                else abs(a[0] * b[1] - a[1] * b[0]) == 1
            )
            if not legal:
                raise ArithmeticError("nonadjacent graph states")
        if len(chain) > 1 and chain[-2] == v:
            chain.pop()
        else:
            chain.append(v)
    if not chain or chain[0] != chain[-1]:
        raise ArithmeticError("unclosed graph walk")
    return tuple(chain)


def grid_walk(segments):
    path = []
    for x, z, d in segments:
        polys = []
        cx = coordinate(x, d, polys)
        cz = coordinate(z, d, polys)
        for signs in events(polys):
            i, xi = read(cx, signs)
            j, zj = read(cz, signs)
            if xi and zj:
                return None
            path.append((i, j))
    return compress(path, grid=True)


def basis(point):
    """Reduce at one point; return (a,b,c,d), fixing the sign by (d,c)."""
    t, h = point[:2]
    a, b, c, d = 1, 0, 0, 1
    while True:
        n = int((t + HALF) // 1)
        t -= n
        a, b = a - n * c, b - n * d
        norm = t * t + h * h
        if norm >= 1:
            if (d, c) < (0, 0):
                return -a, -b, -c, -d
            return a, b, c, d
        t, h = -t / norm, h / norm
        a, b, c, d = -c, -d, a, b


def phase_walk(points):
    a, b, c, d = basis(points[0])
    k = int((d * points[0][3] - c * points[0][2]) // 1)
    for t, h, u, v in points:
        if (c * t + d) ** 2 + (c * h) ** 2 >= h or not k < d * v - c * u < k + 1:
            return None

    def segments():
        for p, q in pairwise(points):
            t, h, u, v = affine(p, q)
            den = (t * c + d) ** 2 + (h * c) ** 2
            numer = (t * a + b) * (t * c + d) + h * h * (a * c)
            x = den * (u * a - v * b) + numer * (v * d - u * c - k)
            yield x, x - numer, den

    return grid_walk(segments())


def primitive(d, c):
    return (d, c) if (d, c) > (0, 0) else (-d, -c)


def maximum_ratio(p, q, d, c):
    # The quadratic divided by height is convex (perspective of a square).
    return max(((c * t + d) ** 2 + (c * h) ** 2) / h for t, h, _, _ in (p, q))


def possible(p, q):
    """Find a short list containing every shortest direction on the segment."""
    mid = tuple((x + y) / 2 for x, y in zip(p, q))
    a, b, c, d = basis(mid)
    R = maximum_ratio(p, q, d, c)
    if R < 1:
        return [(d, c)]
    if R > 2 or R * maximum_ratio(p, q, b, a) > 4:
        return None
    t, h, _, _ = affine(p, q)
    ref = (t * c + d) ** 2 + (h * c) ** 2
    choices = set()
    for i in range(-2, 3):
        for j in range(-2, 3):
            if gcd(i, j) != 1:
                continue
            D, C = primitive(i * d + j * b, i * c + j * a)
            diff = (t * C + D) ** 2 + (h * C) ** 2 - ref
            if min(controls(diff)) <= 0:
                choices.add((D, C))
    return sorted(choices)


def shape_walk(points):
    path = []
    stack = list(reversed(list(pairwise(points))))
    while stack:
        p, q = stack.pop()
        candidates = possible(p, q)
        if candidates is None:
            mid = tuple((x + y) / 2 for x, y in zip(p, q))
            stack.extend([(mid, q), (p, mid)])
            continue
        t, h, u, v = affine(p, q)
        lengths = {(d, c): (t * c + d) ** 2 + (h * c) ** 2 for d, c in candidates}
        pairs = list(combinations(candidates, 2))
        polys = [lengths[r] - lengths[b] for r, b in pairs]
        bands = {(d, c): coordinate(v * d - u * c, ONE, polys) for d, c in candidates}
        for signs in events(polys):
            nearest = set(candidates)
            for (r, b), cmp in zip(pairs, signs):
                if cmp > 0:
                    nearest.discard(r)
                elif cmp < 0:
                    nearest.discard(b)
            if not nearest:
                raise ArithmeticError("no shortest period")
            if len(nearest) > 2:
                return None
            labels = []
            for r in nearest:
                k, integer = read(bands[r], signs)
                if integer:
                    return None
                labels.append((*r, k))
            path.append(min(labels))
    return compress(path, grid=False)


def classify(points):
    p = vertices(points)
    w = grid_walk((u, v, ONE) for _, _, u, v in (affine(x, y) for x, y in pairwise(p)))
    if w is None:
        raise Collision("atom collision at a vertex or inside a segment")
    if len(w) > 1:
        return Verdict("impossible", "position", w)
    phase = phase_walk(p)
    if phase is not None:
        return Verdict("square" if len(phase) > 1 else "none", "row phases", phase)
    graph = shape_walk(p)
    if graph is None:
        return Verdict("honeycomb", "shape test unavailable", ())
    return Verdict(
        "honeycomb" if len(graph) > 1 else "square", "shortest directions", graph
    )


def load(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f))
    if rows and rows[0] == ["tau", "H", "u", "v"]:
        rows = rows[1:]
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv")
    parser.add_argument(
        "--certify",
        action="store_true",
        help="also try to prove L is below the geometric gate",
    )
    args = parser.parse_args()
    points = load(args.csv)
    result = classify(points)
    print("geometric gate =", result.gate)
    print("tested projection =", result.graph)
    print("reduced walk =", result.reduced)
    if args.certify and result.gate in ("square", "honeycomb"):
        from loop_upper import prove

        target = "-2.6705" if result.gate == "square" else "-1.82"
        try:
            bound, count, _, _ = prove(points, target)
        except ArithmeticError:
            print("peak comparison inconclusive. The formula still applies.")
        else:
            print("L <", bound, "<=", target, "using", count, "pieces")
            print("minimum filling energy = E_" + result.gate)
            return
    print("minimum filling energy =", result.formula())


if __name__ == "__main__":
    main()
