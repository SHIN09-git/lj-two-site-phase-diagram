"""Independent Fourier/Arb enclosures of the worst height and its shear response."""

from dataclasses import dataclass
from fractions import Fraction
from math import comb

from flint import arb, ctx


@dataclass
class Values:
    total: arb
    dh: arb
    dtt: arb
    xx: arb
    xy: arb
    yy: arb
    xy_t: arb
    yy_tt: arb
    yy_h: arb


def shift_polynomial(coefficients, exponent):
    """Coefficients of z Q'(z) - (exponent+z) Q(z), in ascending order."""
    result = [0] * (len(coefficients) + 1)
    for i, c in enumerate(coefficients):
        result[i] += (i - exponent) * c
        result[i + 1] -= c
    return result


def polynomials(p):
    # Start at the transform of (x^2 + d^2)^(-1) and differentiate in d.
    coeff = [Fraction(1)]
    for i in range(1, p):
        coeff = [-v / (2 * i - 1) for v in shift_polynomial(coeff, 2 * i - 1)]
    derivatives = [coeff]
    for order in range(3):
        derivatives.append(shift_polynomial(derivatives[-1], 2 * p - 1 + order))
    return [[arb(v.numerator) / v.denominator for v in row] for row in derivatives]


def evaluate(coefficients, z):
    result = arb(0)
    for c in reversed(coefficients):
        result = result * z + c
    return result


def enclosure(h, p, tau, cutoff=22):
    """Odd j are displaced rows. Even j contribute to the background only."""
    if not (2 < h < arb("2.2") and p in (3, 6) and cutoff >= 20):
        raise ValueError("outside Fourier tail assumptions")
    s, half = 2 * p - 1, h / 2
    pi = arb.pi()
    c = pi * comb(2 * p - 2, p - 1) / 4 ** (p - 1)
    dc = 2 * c * half ** (-s) * arb(s).zeta()
    yy0 = (
        2
        * c
        * s
        * (s + 1)
        * half ** (-s - 2)
        * (1 - arb(2) ** (-s - 2))
        * arb(s + 2).zeta()
    )
    out = Values(
        2 * arb(2 * p).zeta() + dc,
        -s * dc / h,
        arb(0),
        arb(0),
        arb(0),
        yy0,
        arb(0),
        arb(0),
        -(s + 2) * yy0 / h,
    )
    poly = polynomials(p)
    for j in range(1, cutoff + 1):
        d = half * j
        weight = arb(j) / 2
        for k in range(1, cutoff // j + 1):
            freq = 2 * pi * k
            z = freq * d
            scale = 4 * (-1) ** (j * k) * c * d ** (-s) * (-z).exp()
            g, gy, gyy, gyyy = [
                scale * evaluate(row, z) / d**i for i, row in enumerate(poly)
            ]
            angle = pi * j * k * tau
            cos = angle.cos()
            out.total += cos * g
            out.dh += weight * cos * gy
            out.dtt -= (weight * freq) ** 2 * cos * g
            if j % 2:
                out.xx -= freq**2 * cos * g
                out.xy -= freq * angle.sin() * gy
                out.yy += cos * gyy
                out.xy_t -= weight * freq**2 * cos * gy
                out.yy_tt -= (weight * freq) ** 2 * cos * gyy
                out.yy_h += weight * cos * gyyy
    # For n=j*k, use z<=7n, exp(-z)<400^(-n), at most n factorizations
    # and a common (20n)^4 majorant for all derivative multipliers.
    n = cutoff + 1
    first = arb(4 * 2 * 6 * 7**5 * 20**4 * n**10) / 400**n
    ratio = (arb(n + 1) / n) ** 10 / 400
    error = arb(0, first / (1 - ratio))
    return Values(*(value + error for value in vars(out).values()))


def responses(h):
    t, u = (enclosure(h, p, arb(0)) for p in (3, 6))
    yy = t.total * u.yy - 2 * u.total * t.yy
    a = t.total * u.xx - 2 * u.total * t.xx
    bt = t.total * u.xy_t - 2 * u.total * t.xy_t
    ctt = t.dtt * u.yy + t.total * u.yy_tt - 2 * (u.dtt * t.yy + u.total * t.yy_tt)
    ch = t.dh * u.yy + t.total * u.yy_h - 2 * (u.dh * t.yy + u.total * t.yy_h)
    return yy, (bt**2 / a - ctt / 2) / ch


def determinant(h, tau):
    t, u = (enclosure(h, p, tau) for p in (3, 6))
    a = t.total * u.xx - 2 * u.total * t.xx
    b = t.total * u.xy - 2 * u.total * t.xy
    c = t.total * u.yy - 2 * u.total * t.yy
    # General Arb powers can be indeterminate on a ball containing zero (tau=0).
    return a * c - b * b


def bracket(function, left, right, scale):
    """Two adjacent rational grid points with certified opposite signs."""
    while right - left > 1:
        middle = (left + right) // 2
        value = function(arb(middle) / scale)
        if value > 0:
            left = middle
        elif value < 0:
            right = middle
        else:
            raise ArithmeticError("indeterminate midpoint")
    lo, hi = arb(left) / scale, arb(right) / scale
    if not function(lo) > 0 > function(hi):
        raise ArithmeticError("invalid critical bracket")
    return left, right


def shear_endpoint(scale):
    return bracket(lambda t: determinant(arb(547) / 256, t), 0, scale // 16, scale)


def height_at(tau, scale):
    # Round the lower endpoint upwards, keeping the root search inside the strip.
    return bracket(
        lambda h: determinant(h, tau),
        (547 * scale + 255) // 256,
        1095 * scale // 512,
        scale,
    )


def main():
    ctx.prec = 192
    scale = 10**20
    left, right = bracket(
        lambda h: responses(h)[0], 21384052141 * 10**10, 21384052143 * 10**10, scale
    )
    lo, hi = arb(left) / scale, arb(right) / scale
    low_value, high_value = responses(lo)[0], responses(hi)[0]
    if not low_value > 0 > high_value:
        raise ArithmeticError("invalid critical bracket")
    print(f"height bracket: [{left}/{scale}, {right}/{scale}]")
    print("vertical curvature numerators:", low_value.str(12), high_value.str(12))
    print("signed quadratic coefficient:", responses(lo.union(hi))[1].str(17))
    scale = 10**13
    print("shear endpoint at H=547/256, units 1e-13:", shear_endpoint(scale))
    for i in (1, 2, 3):
        print(
            f"transition at tau={i}/100, units 1e-13:", height_at(arb(i) / 100, scale)
        )


if __name__ == "__main__":
    main()
