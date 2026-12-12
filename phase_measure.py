"""Deduce invariant phase area and geodesic crossing rate from phase_model.csv.
Run phase_model.py on the same file to verify the hypotheses.
"""

from flint import arb, arb_poly, arb_series, ctx

from phase_model import BITS, norm, panels, span, widen


def abscissa(p):
    return arb_poly([(p.left + p.right) / 2, (p.right - p.left) / 2])


def eval_at(p, x):
    a = abscissa(p)
    if not (p.left <= x <= p.right):
        raise ArithmeticError("outside panel")
    return p.y((x - a[0]) / a[1]) + widen(p.error)


def endpoints(parts):
    bottom = [p for p in parts if not p.upper]
    roof = [p for p in parts if p.upper]
    p = bottom[0]
    a, b = p.left, p.right

    def eq(x):
        return x * x + eval_at(p, x) ** 2 - 1

    if not (eq(a) < 0 < eq(b)):
        raise ArithmeticError("arc endpoints")
    for _ in range(68):
        m = (a + b) / 2
        v = eq(m)
        if v < 0:
            a = m
        elif v > 0:
            b = m
        else:
            raise ArithmeticError("arc bisection")
    hs = a.union(b)
    ts = eval_at(p, hs)
    g2 = eval_at(bottom[-1], arb(2))
    if not (roof[-1].left < g2 < roof[-1].right):
        raise ArithmeticError("join")
    return hs, ts, g2


def step(p, lo, hi):
    X = abscissa(p)
    a, b = (lo - X[0]) / X[1], (hi - X[0]) / X[1]
    if not (p.left <= lo < hi <= p.right):
        raise ArithmeticError("step endpoints")
    H = p.y if p.upper else X
    if not span(H) - p.error > arb("0.9"):
        raise ArithmeticError("height")
    V = p.y.derivative() * (1 / X[1])

    def ser(q):
        return arb_series(q.coeffs())

    def pol(q):
        return arb_poly(q.coeffs())

    def integral(q, err):
        Q = q.integral()
        return (Q(b) - Q(a)) * X[1] + (hi - lo) * widen(err)

    ctx.cap = 46
    if p.upper:
        f = pol(1 / ser(H))
        delta = norm(f * H - 1) / arb(".9") + p.error / arb(".81")
    else:
        f = pol(ser(p.y) / ser(H) ** 2)
        delta = (norm(f * H * H - p.y) + p.error) / arb(".81")
    area = integral(f, delta)
    g = pol((1 + ser(V) ** 2).sqrt() / ser(H))
    if not span(g) > 0:
        raise ArithmeticError("negative arc speed")
    rem = norm((g * H) ** 2 - 1 - V**2)
    err = (rem + p.slope_error) / arb(".9") + (
        1 + norm(V) + p.slope_error
    ) * p.error / arb(".81")
    return area, integral(g, err)


def measure():
    ctx.prec = BITS
    parts = list(panels())
    hs, ts, g2 = endpoints(parts)
    area = ts.asin() - ts / hs + g2 / 2
    length = arb(0)
    for i, p in enumerate(parts):
        a, b = step(p, hs if i == 0 else p.left, g2 if i == len(parts) - 1 else p.right)
        area += -a if p.upper else a
        length += b
    prob = 6 * area / arb.pi()
    rate = 12 * length / arb.pi() ** 2
    return {
        "H_s": hs,
        "t_s": ts,
        "g(2)": g2,
        "area": area,
        "length": length,
        "center frequency": prob,
        "split frequency": 1 - prob,
        "switches per unit time": rate,
        "switches per decade": rate * arb(10).log(),
    }


if __name__ == "__main__":
    for name, val in measure().items():
        print(name, val.str(25))
        if not val.rad() < arb("1e-15"):
            raise ArithmeticError("precision")
