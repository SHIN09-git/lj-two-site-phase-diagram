"""Enclose the optimal isolated double row and the sharp shape constant."""

from math import comb

from flint import arb, ctx

from gap_points import energy
from height_points import evaluate, polynomials
from phase_points import certify, interval, show


def rows(d, p, cutoff=28):
    """T or U with its vertical first/second and horizontal second derivatives."""
    if not (arb(".87") < d < arb(".88") and cutoff >= 24):
        raise ValueError("outside row tail assumptions")
    s = 2 * p - 1
    pi = arb.pi()
    c = pi * comb(s - 1, p - 1) / 4 ** (p - 1)
    mean = c * d ** (-s)
    a = [mean + 2 * arb(2 * p).zeta(), -s * mean / d, s * (s + 1) * mean / d**2, arb(0)]
    poly = polynomials(p)
    for k in range(1, cutoff + 1):
        freq = 2 * pi * k
        z = freq * d
        factor = 2 * (-1) ** k * mean * (-z).exp()
        vals = [factor * evaluate(poly[i], z) / d**i for i in range(3)]
        for i in range(3):
            a[i] += vals[i]
        a[3] -= freq * freq * vals[0]
    k = cutoff + 1
    # z<6k, exp(-z)<200^(-k), derivatives bounded by (25k)^2.
    first = arb(4 * 2**11 * 6 * 6**5 * 25**2 * k**7) / 200**k
    ratio = (arb(k + 1) / k) ** 7 / 200
    err = arb(0, first / (1 - ratio))
    return [v + err for v in a]


def vertical(d):
    t, u = [rows(d, p) for p in (3, 6)]
    return t[0] * u[1] - 2 * u[0] * t[1]


def isolated():
    n = 24
    pair = certify("0.87182026135144", n, vertical, -1)
    d = interval(pair, n)
    if not (arb(".87182026135143") < d < arb(".87182026135145")):
        raise ArithmeticError("isolated minimum not identified")
    t, u = [rows(d, p) for p in (3, 6)]
    alpha = t[0] / u[0]
    e = -alpha * t[0] / 2
    xx = alpha * alpha * u[3] / 2 - alpha * t[3]
    yy = alpha * alpha * u[2] / 2 - alpha * t[2] - t[1] * t[1] / u[0]
    if not (xx > 0 and yy > 0):
        raise ArithmeticError("singular double-row response")
    return d, e, t, u, xx, yy, pair


def run():
    ctx.prec = 192
    _d, e, _t, _u, xx, yy, pair = isolated()
    tri = energy(arb(3).sqrt(), arb(0))
    c = e - tri
    if not (arb("1.25") < c < arb("1.27") and arb("-2.12") < e < arb("-2.11")):
        raise ArithmeticError("shape constants")
    print("isolated spacing", show(pair, 24))
    for name, x in (
        ("double-row energy", e),
        ("triangle", tri),
        ("optimal coefficient", c),
        ("xx", xx),
        ("yy", yy),
    ):
        print(name, x.str(20))


if __name__ == "__main__":
    run()
