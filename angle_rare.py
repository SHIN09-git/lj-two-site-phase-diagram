"""Enclose the two 264-digit limiting geodesics directly from the periods.

Use phase_model.py and phase_geometry.py first. The forbidden table is not
read. Both orders of both edge inequalities are checked for every triangle.
"""

from flint import arb, arb_poly, ctx

from angle_periods import RETURNS, STAYS, expand, same
from angle_rules import arcs, positive, zoom
from phase_measure import abscissa
from phase_model import panels, span, widen
from phase_points import central


def cf(w, i, stride):
    """Solve the fixed point of a cyclic product of x -> (v+x)/(1+v+x)."""
    a, b, c, d = 1, 0, 0, 1
    n = len(w)
    for j in range(n):
        v = w[(i + j * stride) % n]
        a, b, c, d = a + b, v * a + (1 + v) * b, c + d, v * c + (1 + v) * d
    if a * d - b * c != 1:
        raise ArithmeticError("determinant")
    t = (a - d + arb((d - a) ** 2 + 4 * b * c).sqrt()) / (2 * c)
    if not arb(5) / 6 < t < 1:
        raise ArithmeticError("tail")
    return t


def period(w):
    a, b, c, d = 1, 0, 0, 1
    for v in expand(w):
        a, b, c, d = a * v + b, a, c * v + d, c
    if a * d - b * c != 1 or a + d <= 2:
        raise ArithmeticError("period")
    return 2 * (arb(a + d) / 2).acosh()


def cover(b, d, s, small):
    """Exclude residuals <= 1e-38 outside a possibly omitted short segment."""
    b = b - arb("1e-38")
    for j, (r, t, rs, ts, eps, lo, hi) in enumerate(arcs()):
        err = (7 + s) * eps
        if b + d * rs - s * ts > err:
            continue
        p = b + d * r - s * t + widen(err)
        if span(p) > 0:
            continue
        if small and j == 38:
            a, z, *_ = zoom(38, -400)
            if positive(p, lo, hi, right=a) and positive(p, lo, hi, left=z):
                continue
        elif positive(p, lo, hi):
            continue
        raise ArithmeticError("not excluded", b, d, s, j, small)


def direct(H, P, Q, sgn):
    """Pointwise check on the actual geodesic, without any phase polynomial."""
    q = Q + 1 / P
    d = H * H + Q / P
    x = 2 * d / (q + (q * q - 4 * d).sqrt())
    if not (0 < x < arb(1) / 2 and 1 < H < 2):
        raise ArithmeticError("cell")
    t, u = [central(H, x, k, cutoff=140)[0] for k in (3, 6)]
    a, b, c = (t[0] * u[i] - 2 * u[0] * t[i] for i in (1, 2, 3))
    D = a * c - b * b
    if not sgn * D > 0:
        raise ArithmeticError("direct lattice sum", D)
    return D


def zero(p, a, b, h, P, Q):
    # Start at a positive value and move toward a negative one.
    if not p(a) > 0 > p(b):
        raise ArithmeticError("bracket")
    for _ in range(118):
        m = (a + b) / 2
        if p(m) > 0:
            a = m
        elif p(m) < 0:
            b = m
        else:
            raise ArithmeticError("insufficient precision")
    direct(h(a), P, Q, -1)
    direct(h(b), P, Q, 1)
    return a.union(b)


def detail(P, Q):
    lo, hi, r, t, eps = zoom(38, -400)
    a = abscissa(list(panels())[38])
    h = arb_poly([a((lo + hi) / 2), a[1] * (hi - lo) / 2])
    sg = Q + 1 / P
    p = Q / P + r - sg * t + widen((7 + sg) * eps)
    dp = p.derivative()
    dd = dp.derivative()
    if not (span(dd) > 0 and (Q - P) / (P * Q + 1) > arb(1) / 250):
        raise ArithmeticError("convex comparison or line slope")
    z = arb(0)
    for _ in range(5):
        z = (z - dp(z) / dd(z)).mid()
    if not -1 < z < 1:
        raise ArithmeticError("witness")
    residual = p(z) + widen(2 * abs(dp(z)))
    if not abs(residual) < arb("1e-38"):
        raise ArithmeticError("range")
    if residual > 0:
        direct(h(z), P, Q, -1)
        return residual, None
    if not residual < 0:
        raise ArithmeticError("sign")
    print("direct D at witness", direct(h(z), P, Q, 1).str(20))
    x = zero(p, arb(-1), z, h, P, Q)
    y = zero(p, arb(1), z, h, P, Q)
    if not x < y:
        raise ArithmeticError("distinct roots")
    dh = h(y) - h(x)
    dt = t(y) - t(x) + widen(2 * eps)
    duration = 2 * (((dh * dh + dt * dt) / (4 * h(x) * h(y))).sqrt()).asinh()
    return residual, (h(x), h(y), dh, duration)


def check(w):
    m = len(w)
    if m != 132 or min(w) < 5 or max(w) > 27:
        raise ArithmeticError("period length or alphabet")
    length = period(w)
    if (
        not arb("632.5768389811863330268793")
        < length
        < arb("632.5768389811863330268794")
    ):
        raise ArithmeticError("length")
    print("period", length.str(26))
    events = []
    checks = 0
    for i in range(m):
        a, b = w[i], w[(i + 1) % m]
        x = a + cf(w, i - 1, -1)
        y = b + cf(w, i + 2, 1)
        for L, R, u, v in [(x, y, a, b), (y, x, b, a)]:
            f = R / (1 + R)
            cover(L * f, -1, L - f, False)
            P, Q = L + 1, R + 1
            short = (u, v) == (8, 18)
            cover(Q / P, 1, Q + 1 / P, short)
            checks += 2
            if short:
                bmin, crossing = detail(P, Q)
                print("index", i, "minimum residual", bmin.str(23))
                if crossing:
                    events.append(i)
                    h1, h2, width, time = crossing
                    if not (
                        arb("1.84148550646216570e-23")
                        < time
                        < arb("1.84148550646216571e-23")
                        and arb("2.91108588393470078e-26")
                        < time / length
                        < arb("2.91108588393470079e-26")
                    ):
                        raise ArithmeticError("time")
                    print("H1", h1.str(43))
                    print("H2", h2.str(43))
                    print("height width", width.str(20))
                    print("time", time.str(20))
                    print("time share", (time / length).str(20))
                    print("switches per unit", (2 / length).str(24))
    print(checks, "full edge tests", events)
    return events


def main():
    ctx.prec = 500
    same(expand(STAYS), expand(RETURNS), 86)
    if check(STAYS) != [] or check(RETURNS) != [64]:
        raise ArithmeticError("different events")
    print("difference in periods", (period(STAYS) - period(RETURNS)).str(23))


if __name__ == "__main__":
    main()
