"""Finite continued-fraction comparison for the extremely small angle regime.
Requires the verified polynomial table phase_model.csv (run phase_model.py).
"""

from fractions import Fraction as Q
from functools import cache
from pathlib import Path

from flint import arb, arb_poly, ctx

from phase_measure import abscissa, endpoints
from phase_model import norm, panel, panels, seed, span, widen

ROOT = Path(__file__).resolve().parent
RULES = ROOT / "angle_rules.csv"


def ball(q):
    return arb(q.numerator) / q.denominator


@cache
def arcs():
    pieces = list(panels())
    hs, _, g2 = endpoints(pieces)
    out = []
    for idx, p in enumerate(pieces):
        a = abscissa(p)
        h, t = (p.y, a) if p.upper else (a, p.y)
        r = h * h + t * t
        # We can check positivity on the slightly larger panels.
        # A negative witness must lie on the actual boundary.
        low = (hs - a[0]) / a[1] if idx == 0 else arb(-1)
        high = (g2 - a[0]) / a[1] if idx == len(pieces) - 1 else arb(1)
        if not (abs(span(t)) < 1 and abs(span(h)) < 3):
            raise ArithmeticError("outside")
        out.append((r, t, span(r), span(t), p.error, low, high))
    return out


class NeedZoom(ArithmeticError):
    pass


@cache
def zoom(idx, j):
    p = list(panels())[idx]
    if idx == 0 or idx == len(arcs()) - 1:
        raise ArithmeticError("zoom at endpoint")
    scale = 4096
    lo, hi = arb(j) / scale, arb(j + 1) / scale
    if not -1 <= lo < hi <= 1:
        raise ArithmeticError("zoom range")
    X = abscissa(p)
    a, b = X(lo), X(hi)
    x = arb_poly([(a + b) / 2, (b - a) / 2])
    y = seed(p.upper, x, 26, 130)
    q = panel(p.upper, a, b, y, (130, 38, 4096, 68))
    h, t = (q.y, x) if p.upper else (x, q.y)
    if not (abs(span(t)) < 1 and abs(span(h)) < 3):
        raise ArithmeticError("zoom")
    print("zoom", idx, j, flush=True)
    return lo, hi, h * h + t * t, t, q.error


def positive(p, lo, hi, left=-1, right=1, *, base=False):
    """p includes uniform error as a constant ball. Taylor bounds on [-1,1]."""
    left, right = arb(left), arb(right)
    first = p.derivative()
    second = norm(first.derivative())
    queue = [((left + right) / 2, (right - left) / 2, 0)]
    while queue:
        x, h, depth = queue.pop()
        y = p(x)
        if y < 0 and lo <= x <= hi:
            return False
        s = first(x)
        if y > h * (abs(s) + h * second / 2):
            continue
        if s > h * second and p(x - h) > 0:
            continue
        if -s > h * second and p(x + h) > 0:
            continue
        if base and depth >= 52:
            raise NeedZoom(int((4096 * x).floor().unique_fmpz()))
        if depth >= 150:
            raise ArithmeticError("unresolved sign", x, y, h, lo, hi)
        left, right = (x - h / 2, h / 2, depth + 1), (x + h / 2, h / 2, depth + 1)
        queue.extend([right, left] if s > 0 else [left, right])
    return True


def safe(b, d, s):
    """b + d*(H^2+t^2) - s*t > 0 over the entire boundary?"""
    b, s = ball(b), ball(s)
    if not (s > 0 and d in (-1, 1)):
        raise ValueError("sign")
    pending = []
    for idx, (r, t, rs, ts, eps, lo, hi) in enumerate(arcs()):
        error = (7 + s) * eps
        if b + d * rs - s * ts > error:
            continue
        p = r * d - t * s + b + widen(error)
        if span(p) > 0:
            continue
        pending.append((float(p[0].mid()), p, lo, hi, idx))
    for _, p, lo, hi, idx in sorted(pending, key=lambda x: x[0]):
        try:
            if not positive(p, lo, hi, base=True):
                return False
        except NeedZoom as exc:
            u, v, r, t, eps = zoom(idx, exc.args[0])
            q = r * d - t * s + b + widen((7 + s) * eps)
            if not positive(q, arb(-1), arb(1)):
                return False
            if not (positive(p, lo, hi, right=u) and positive(p, lo, hi, left=v)):
                return False
    return True


def frac(a):
    return a / (a + 1)


@cache
def edge(L, R):
    L, R = sorted((L, R))
    return safe(L * frac(R), -1, L - frac(R))


@cache
def third(L, R):
    P, R = sorted((L + 1, R + 1))
    return safe(R / P, 1, R + 1 / P)


def check_initial():
    if safe(Q(5), -1, Q(4)) or third(5 + Q(5, 6), 28 + Q(5, 6)):
        raise ArithmeticError("alphabet bound")


LOW = Q(35, 41)
HIGH = Q(28, 29)
LETTERS = range(5, 28)


def endpoints_of(word):
    k = len(word) // 2
    a, b = word[k - 1 : k + 1]
    l, r = LOW, HIGH
    L, R = LOW, HIGH
    for x, y in zip(word[: k - 1], word[:k:-1]):
        l, r = frac(x + l), frac(x + r)
        L, R = frac(y + L), frac(y + R)
    return (a + l, b + L), (a + r, b + R)


def decide(word):
    low, high = endpoints_of(word)
    front = edge(*low)
    if not front and not edge(*high):
        return "edge"
    back = third(*high)
    if not back and not third(*low):
        return "third"
    if front and back:
        return "pass"
    return "extend"


def build():
    ctx.prec = 500
    check_initial()
    pending = [(a, b) for a in LETTERS for b in LETTERS if a <= b]
    result = {}
    banned = set()
    nbr = {a: [] for a in LETTERS}
    while pending:
        more = []
        totals = dict.fromkeys(("edge", "third", "pass", "extend", "excluded"), 0)
        for w in pending:
            if any(
                w[j : j + k] in banned
                for k in range(4, len(w), 2)
                for j in range(len(w) - k + 1)
            ):
                totals["excluded"] += 1
                continue
            try:
                tag = decide(w)
            except ArithmeticError:
                print("failed", w, flush=True)
                raise
            if tag in ("edge", "third"):
                banned.update((w, w[::-1]))
            if w in result:
                raise ArithmeticError("duplicate word")
            result[w] = tag
            totals[tag] += 1
            if len(w) == 2 and tag in ("pass", "extend"):
                a, b = w
                nbr[a].append(b)
                if b != a:
                    nbr[b].append(a)
            if tag == "extend":
                more.append(w)
        print(len(pending[0]), len(pending), totals, flush=True)
        pending = [(x, *w, y) for w in more for x in nbr[w[0]] for y in nbr[w[-1]]]
        if pending and len(pending[0]) > 44:
            raise ArithmeticError("depth")
    if len(result) != 12844 or max(map(len, result)) != 44:
        raise ArithmeticError("rule count")
    return result


def main():
    import argparse
    from collections import Counter

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true")
    args = parser.parse_args()
    result = build()
    lines = ["test,large_digits"]
    for w, tag in sorted(result.items(), key=lambda p: (len(p[0]), p[0])):
        if tag in ("edge", "third"):
            lines.append(tag + "," + " ".join(map(str, w)))
    table = "\n".join(lines) + "\n"
    if args.rebuild:
        RULES.write_bytes(table.encode("ascii"))
    if RULES.read_text(encoding="ascii") != table:
        raise ArithmeticError("saved rule set differs")
    print("resolved", len(result), Counter(result.values()), "stored", len(lines) - 1)


if __name__ == "__main__":
    main()
