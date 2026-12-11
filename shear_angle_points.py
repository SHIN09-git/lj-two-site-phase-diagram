"""Independent rational endpoint tests for the h=3 shear transitions."""

import argparse
from fractions import Fraction as F
from math import lcm

from aspect_points import UNIT, product
from verify import decimal_endpoint


def subtract(a, b):
    return a[0] - b[1], a[1] - b[0]


def ring(power, n, stretch):
    return stretch**power * (8 + F(4, n)) / ((power - 2) * (n - 1) ** (power - 2))


def determinant(g, n, basis=2):
    """Bound det(T Hess U - 2 U Hess T) at the inversion center."""
    if basis == 2 and F(17, 8) <= g <= F(289, 128):
        stretch, length = F(16, 15), F(9, 4)
    elif basis == 3 and F(369, 128) <= g <= F(741, 256):
        stretch, length = F(4, 3), F(1)
    elif basis == 4 and F(1589, 1024) <= g <= F(35, 8):
        stretch, length = F(16, 15), F(9, 4)
    else:
        raise ValueError("parameter outside the validated center chart")
    if n < 3:
        raise ValueError("cutoff must be at least 3")
    s, h2 = (F(1, 6), g) if basis == 4 else (g - basis, 9 - g**2)
    b = s**2 + h2
    den = lcm(s.denominator, b.denominator)
    shear, metric_vv = int(s * den), int(b * den)
    assert b <= length**2 and h2 >= 1 / stretch**2
    assert 31 * h2 >= 225 * s**2
    values = [0, 0]
    hess = [[0, 0, 0], [0, 0, 0]]
    count = shifted_count = 0
    powers = (3, 6)
    value_factor = [2 * UNIT * (4 * den) ** p for p in powers]
    deriv_factor = [2 * p * 4 * f for p, f in zip(powers, value_factor)]
    for shifted in (False, True):
        # Invert through the reference atom for the background, or about the
        # center of the half-integer index square for the translated sites.
        for row in range(n if shifted else n + 1):
            y = 2 * row + int(shifted)
            first_col = 1 if not shifted and row == 0 else -n
            for col in range(first_col, n if shifted else n + 1):
                x = 2 * col + int(shifted)
                q = den * x * x + 2 * shear * x * y + metric_vv * y * y
                q3 = q**3
                if shifted:
                    a = den * x + shear * y
                    b = shear * x + metric_vv * y
                    pairs = (a * a, a * b, b * b)
                    metrics = (den, shear, metric_vv)
                    shifted_count += 1
                count += 1
                for j, qp in enumerate((q3, q3 * q3)):
                    values[j] += value_factor[j] // qp
                    if shifted:
                        hden = qp * q * q
                        for k, (zz, metric) in enumerate(zip(pairs, metrics)):
                            numerator = deriv_factor[j] * (2 * (powers[j] + 1) * zz - metric * q)
                            hess[j][k] += numerator // hden
    t, h = [], []
    for j, p in enumerate(powers):
        t.append((F(values[j], UNIT), F(values[j] + count, UNIT) + 2 * ring(2 * p, n, stretch)))
        row = []
        for k, value in enumerate(hess[j]):
            error = (4 * p * (p + 1) + 2 * p) * length**k * ring(2 * p + 2, n, stretch)
            row.append((F(value, UNIT) - error, F(value + shifted_count, UNIT) + error))
        h.append(row)
    w = []
    for k in range(3):
        left = product(t[0], h[1][k])
        right = product(t[1], h[0][k])
        w.append(subtract(left, (2 * right[0], 2 * right[1])))
    assert w[0 if basis == 3 else 2][0] > 0
    return subtract(product(w[0], w[2]), product(w[1], w[1]))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--acute", action="store_true", help="check the second transition")
    modes.add_argument("--edge", action="store_true", help="check the long-edge midpoint merger")
    modes.add_argument("--strip", action="store_true", help="check the long-edge midpoint split")
    args = parser.parse_args()
    if args.strip:
        endpoints = ((F("4.3659298990"), 1), (F("4.3659298996"), -1))
    elif args.edge:
        endpoints = ((F("2.89166129814"), -1), (F("2.89166129819"), 1))
    elif args.acute:
        endpoints = ((F("2.233124084"), 1), (F("2.233124086"), -1))
    else:
        endpoints = ((F("2.133018984"), -1), (F("2.133018986"), 1))
    for g, sign in endpoints:
        basis = 4 if args.strip else (3 if args.edge else 2)
        bounds = determinant(g, 512 if args.edge or args.strip else 256, basis)
        assert all(sign * x > 0 for x in bounds)
        print(
            decimal_endpoint(g, 11 if args.edge or args.strip else 9),
            decimal_endpoint(bounds[0], 12),
            decimal_endpoint(bounds[1], 12, True),
        )


if __name__ == "__main__":
    main()
