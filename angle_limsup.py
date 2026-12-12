"""Sharp nonzero limsup for the durations of recurring centered intervals.
Requires the verified phase geometry and the forbidden table.
"""

from collections import Counter
from functools import cache

from flint import arb, ctx

from angle_periods import COMMON, bans, windows
from angle_rare import cf, detail
from angle_rules import ball, endpoints_of, zoom
from phase_geometry import info
from phase_measure import abscissa, eval_at
from phase_model import panels, widen

T = (13, *COMMON, 6)
MARGIN = "2e-23"


@cache
def parts():
    return list(panels())


@cache
def graphs():
    result = []
    for j, p in enumerate(parts()):
        a = abscissa(p)
        h, t = (p.y, a) if p.upper else (a, p.y)
        if h[0] < arb("1.20"):
            continue
        r = h * h + t * t
        result.append((j, r, t, arb("1e-36"), a[1], float(r[0]), float(t[0])))
    lo, hi, r, t, e = zoom(38, -400)
    step = abscissa(parts()[38])[1] * (hi - lo) / 2
    result.append((-1, r, t, e, step, float(r[0]), float(t[0])))
    return result


def sample(p, u):
    j, r, t, e, *_ = p
    if not -1 <= u <= 1:
        return None
    if j == 97 and not t(u) < arb(".23442"):
        return None
    rs = r(u) + widen(7 * e)
    z = t(u) + widen(e) if j < 65 else t(u)
    return rs, z, (rs - 1) / (rs + 1)


def proof(p, u, delta, b, d, s):
    vals = []
    for y in (u - delta, u + delta):
        point = sample(p, y)
        if point is None:
            return False
        rs, z, v = point
        if not (v > arb(".17") and z > 0 and b + d * rs - s * z < 0):
            return False
        if d == -1 and not rs < arb("4.7"):
            return False
        vals.append(v)
    return abs(vals[0] - vals[1]) > arb(MARGIN)


def witness(b, d, s):
    # Sorting and Newton iteration are for finding a witness only.
    c = float(s)
    order = sorted(graphs(), key=lambda p: d * p[-2] - c * p[-1])
    for p in order[:5]:
        j, r, t, _, step, *_ = p
        size = arb("2.1e-23" if j == -1 else "2e-20") / step
        if proof(p, arb(0), size, b, d, s):
            return j
        v = d * r - s * t
        dp = v.derivative()
        dd = dp.derivative()
        x = arb(0)
        for _ in range(6):
            if not dd(x) > 0:
                break
            x = (x - dp(x) / dd(x)).mid()
            if not abs(x) < 4:
                break
        if proof(p, x, size, b, d, s):
            return j
    raise ArithmeticError("no separated witnesses", b, d, s)


def all_but_one():
    seen = Counter()
    for w, tag in bans().items():
        if w > w[::-1] or w == T or w == T[::-1]:
            continue
        low, high = endpoints_of(w)
        if tag == "edge":
            L, R = map(ball, sorted(high))
            f = R / (1 + R)
            b, d, s = L * f, -1, L - f
        else:
            L, R = map(ball, sorted(low))
            P, Q = L + 1, R + 1
            b, d, s = Q / P, 1, Q + 1 / P
        try:
            j = witness(b, d, s)
        except ArithmeticError:
            print(w, tag, flush=True)
            raise
        seen[(tag, j)] += 1
    if sum(seen.values()) != 7731:
        raise ArithmeticError("count")
    print("all other words", sum(seen.values()), seen)


def at(x, upper=False):
    p = next(p for p in parts() if p.upper == upper and p.left <= x <= p.right)
    y = eval_at(p, x)
    t, h = (x, y) if upper else (y, x)
    r = t * t + h * h
    return t, r, (r - 1) / (r + 1)


def simple():
    t, r, v = at(arb(1) / 32, True)
    if not (v > arb(".64") and 2 * t / (1 + r) > arb(".01")):
        raise ArithmeticError("central rectangle")
    for key, j, upper in [(0, 185, False), (1, 18, True), (2, 170, False)]:
        a = []
        for k in range(j, j + 2):
            t, r, v = at(arb(k) / 100, upper)
            a.append(v)
            if not v > arb(".17"):
                raise ArithmeticError("concavity")
            if key == 0 and not (t > arb(1) / 4 and 1 < r < arb("3.6")):
                raise ArithmeticError("low entrance")
            if key == 1 and not (r < arb("4.5") and r + 4 * t > 5):
                raise ArithmeticError("four")
            P, Q = arb(41) / 6, arb(179) / 6
            if key == 2 and not Q / P + r - (Q + 1 / P) * t < 0:
                raise ArithmeticError("large letter")
        if not abs(a[0] - a[1]) > arb(".001"):
            raise ArithmeticError("spacings")
    for j in [158, 159]:
        x = arb(j) / 100
        p = next(p for p in parts() if not p.upper and p.left <= x <= p.right)
        a = abscissa(p)
        _, _, v, _, s, *_ = info(p, (x - a[0]) / a[1])
        if not (
            abs(s) < arb(".1") and (v < arb(".437") if j == 158 else v > arb(".441"))
        ):
            raise ArithmeticError("local derivative")
    print("short patterns, unbounded letters and local derivative checked")


def joins():
    f = bans()
    if f[T] != "third":
        raise ArithmeticError("exception")
    if not all(x in f for x in [(6, 5), (5, 5), (5, 6)]):
        raise ArithmeticError("consecutive digits")
    for a in (8, 13):
        for j in range(5, 28):
            if (a, 5, 7, j) not in f and (7, j) not in f:
                raise ArithmeticError("five seven")
    pad = 44
    g = (8, 5) * pad + T + (6,) * pad
    hits = [
        (i, j) for j in range(2, 45, 2) for i, v in enumerate(windows(g, j)) if v in f
    ]
    if hits != [(2 * pad, 44)]:
        raise ArithmeticError("splice", hits)
    print("minimal tails and all splice windows checked", hits)


def extremal():
    x = cf((5, 8), 0, 1)
    y = cf((6,), 0, 1)
    if T[21:23] != (8, 18) or len(T) != 44:
        raise ArithmeticError("central pair")
    for a, b in zip(T[:21], T[:22:-1], strict=True):
        x = (x + a) / (1 + x + a)
        y = (y + b) / (1 + y + b)
    P, Q = 9 + x, 19 + y
    v, data = detail(P, Q)
    h1, h2, dh, w = data
    if not (arb("1.83496133046604495e-23") < w < arb("1.83496133046604496e-23")):
        raise ArithmeticError("duration")
    for h in [h1, h2]:
        _, _, z = at(h)
        if not arb(".439") < z < arb(".440"):
            raise ArithmeticError("endpoints")
    print("minimum limiting passage", w.str(21))
    print("limiting residual", v.str(21), "H width", dh.str(21))


def main():
    ctx.prec = 500
    simple()
    joins()
    all_but_one()
    extremal()


if __name__ == "__main__":
    main()
