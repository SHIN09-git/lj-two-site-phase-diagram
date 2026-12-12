"""Enclose the distinguished points on the center-stability boundary by Poisson summation."""

from fractions import Fraction
from functools import cache
from math import comb

from flint import arb, ctx

from height_points import evaluate, polynomials


@cache
def constants(p, prec):
    s = 2 * p - 1
    c = arb.pi() * comb(s - 1, p - 1) / 4 ** (p - 1)
    return (
        c,
        polynomials(p),
        2 * arb(2 * p).zeta(),
        2 * c * arb(s).zeta(),
        (2 * c * s * (s + 1) * (1 - arb(2) ** (-s - 2)) * arb(s + 2).zeta()),
    )


def central(h, t, p, cutoff=52, *, shear=False):
    if not (arb("0.858") < h < arb("2.20") and cutoff >= 36):
        raise ValueError("outside the certified Fourier range")
    s, y = 2 * p - 1, h / 2
    c, poly, row0, mass, curv = constants(p, ctx.prec)
    dc = mass * y ** (-s)
    yy = curv * y ** (-s - 2)
    a = [row0 + dc, arb(0), arb(0), yy]
    b = [-s * dc / h, arb(0), arb(0), -(s + 2) * yy / h]
    dt = [arb(0) for _ in a]
    pi = arb.pi()
    # Terms with the same n=j*k share their exponential and trig factors.
    for n in range(1, cutoff + 1):
        z = pi * h * n
        angle = pi * t * n
        scale = 4 * (-1) ** n * c * (-z).exp()
        v = [scale * evaluate(g, z) * y ** (-s - i) for i, g in enumerate(poly)]
        cs, sn = angle.cos(), angle.sin()
        q = 2 * pi * n
        all_rows = arb(0)
        odd_rows = arb(0)
        for j in range(1, n + 1):
            if n % j == 0:
                u = arb(j) ** (-s)
                all_rows += u
                if j % 2:
                    odd_rows += u / (j * j)
        a[0] += all_rows * cs * v[0]
        b[0] += all_rows * cs * v[1] / 2
        for i, signal in enumerate((-q * q * cs, -q * sn, cs)):
            a[i + 1] += odd_rows * signal * v[i]
            b[i + 1] += odd_rows * signal * v[i + 1] / 2
        if shear:
            omega = pi * n
            dt[0] -= omega * all_rows * sn * v[0]
            for i, signal_t in enumerate((q * q * sn, -q * cs, -sn)):
                dt[i + 1] += omega * odd_rows * signal_t * v[i]
    # y>0.429, z<7n, exp(-z)<14^(-n); at most n factorizations.
    # Up to three derivative factors, each bounded by 40n.
    n = cutoff + 1
    first = arb(4 * 2 * 3**11 * 6 * 7**5 * 40**3 * n**9) / 14**n
    ratio = (arb(n + 1) / n) ** 9 / 14
    err = arb(0, first / (1 - ratio))
    primary = [x + err for x in a], [x + err for x in b]
    return (*primary, [x + err for x in dt]) if shear else primary


def test(h, t):
    v, dv = central(h, t, 3)
    w, dw = central(h, t, 6)
    a, b, c = (v[0] * w[i] - 2 * w[0] * v[i] for i in (1, 2, 3))
    ah, bh, ch = (
        dv[0] * w[i] + v[0] * dw[i] - 2 * dw[0] * v[i] - 2 * w[0] * dv[i]
        for i in (1, 2, 3)
    )
    return a * c - b * b, ah * c + a * ch - 2 * b * bh


def certify(value, digits, f, sgn=1):
    # The candidate is only a search hint. Both rational endpoint signs are required.
    scale = 10**digits
    middle = int(Fraction(str(value)) * scale)
    lo = hi = middle
    gap = 1
    while not sgn * f(arb(lo) / scale) > 0:
        lo -= gap
        gap *= 2
        if gap > scale // 8:
            raise ArithmeticError("left endpoint")
    gap = 1
    while not sgn * f(arb(hi) / scale) < 0:
        hi += gap
        gap *= 2
        if gap > scale // 8:
            raise ArithmeticError("right endpoint")
    while hi - lo > 1:
        m = (lo + hi) // 2
        val = sgn * f(arb(m) / scale)
        if val > 0:
            lo = m
        elif val < 0:
            hi = m
        else:
            raise ArithmeticError("sign unresolved")
    return lo, hi


def show(pair, digits):
    return "  ".join(f"{v // 10**digits}.{v % 10**digits:0{digits}d}" for v in pair)


def interval(pair, digits):
    return (arb(pair[0]) / 10**digits).union(arb(pair[1]) / 10**digits)


def run():
    ctx.prec = 192

    # Bounds on the maximum of the shear as a function of height.
    def slope(h):
        digits = 22
        pair = certify("0.2564952197679470384", digits, lambda t: test(h, t)[0])
        return test(h, interval(pair, digits))[1]

    heights = certify("1.8523468637271", 13, slope)
    print("turn H", show(heights, 13), flush=True)
    h = interval(heights, 13)
    ts = certify("0.256495219767947038", 18, lambda t: test(h.mid(), t)[0])
    lo, hi = (arb(i) / 10**18 for i in ts)
    if (
        not test(h.mid(), lo)[0]
        > 0
        > test(h.mid(), hi)[0] + (h - h.mid()) * test(h, hi)[1]
    ):
        raise ArithmeticError("upper support of turn")
    print("turn tau", show(ts, 18), flush=True)
    edge = certify("0.1308734784969292", 16, lambda t: test((1 - t * t).sqrt(), t)[0])
    print("unit circle tau", show(edge, 16), flush=True)
    e = interval(edge, 16)
    print("unit circle H", (1 - e * e).sqrt().str(18), flush=True)
    for j, low, high in [
        (150, 1.125336129110, 2.100429172312),
        (200, 1.418837519957, 2.058744066181),
        (250, 1.738812179670, 1.941198401856),
        (255, 1.801236904236, 1.897792387714),
    ]:
        for v, sign in [(low, -1), (high, 1)]:
            bounds = certify(v, 12, lambda h, j=j: test(h, arb(j) / 1000)[0], sign)
            print(f"tau={j}/1000 H", show(bounds, 12), flush=True)


if __name__ == "__main__":
    run()
