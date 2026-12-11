"""Integer enclosures for the transition and a displaced minimizer at aspect 2.14."""

from fractions import Fraction as F
from functools import cache
from math import lcm

from verify import decimal_endpoint, ring_tail

UNIT = 2**100
HALF = F(1, 2)
CENTER = (HALF, HALF)


def axis_terms(shift, denominator, limit):
    """Fold an integer or half-integer axis for functions even in that coordinate."""
    if shift == 0:
        return [(j * denominator, 1 if j == 0 else 2) for j in range(limit)]
    offset = int(shift * denominator)
    if shift == HALF:
        return [(j * denominator + offset, 2) for j in range(limit)]
    return [(j * denominator + offset, 1) for j in range(-limit, limit)]


@cache
def finite_part(b, x, y, limit, order, background):
    """Bound values and (if requested) y derivatives of one sublattice."""
    d = lcm(x.denominator, y.denominator)
    a, den = b.numerator, b.denominator
    scale = den * d * d
    factors = [UNIT * scale**p for p in (3, 6)]
    xs = [(den * z * z, weight) for z, weight in axis_terms(x, d, limit)]
    values, derivs = [0, 0], [0, 0]
    count = 0
    for v, wy in axis_terms(y, d, limit):
        av2 = a * v * v
        for xu2, wx in xs:
            q = xu2 + av2
            if q == 0 and background:
                continue
            weight = wx * wy
            count += 1
            q2 = q * q
            q3 = q2 * q
            for j, (p, qp) in enumerate(((3, q3), (6, q3 * q3))):
                f = weight * factors[j]
                values[j] += f // qp
                if order == 2:
                    num = f * 2 * p * a * d * d * ((2 * p + 1) * av2 - xu2)
                    derivs[j] += num // (qp * q2)
                elif order == 1 and y not in (0, HALF):
                    derivs[j] += (-f * 2 * p * a * d * v) // (qp * q)
    value_bounds, derivative_bounds = [], []
    for j, p in enumerate((3, 6)):
        # The included indices contain the square |m|,|n| <= limit-1.
        tail = ring_tail(2 * p, limit - 1)
        value_bounds.append((F(values[j], UNIT), F(values[j] + count, UNIT) + tail))
        if order == 0 or (order == 1 and y in (0, HALF)):
            derivative_bounds.append((F(0), F(0)))
        else:
            # b>=1 implies sqrt(b)<=b. The derivative is only for the shifted sum.
            coeff = 2 * p * b if order == 1 else 2 * p * (2 * p + 1) * b
            error = coeff * ring_tail(2 * p + order, limit - 1)
            derivative_bounds.append(
                (F(derivs[j], UNIT) - error, F(derivs[j] + count, UNIT) + error)
            )
    return value_bounds, derivative_bounds


def sums(b, x, y, limit, order=0):
    if b < 1 or limit < 2 or order not in (0, 1, 2):
        raise ValueError("Expected squared aspect >=1, cutoff >=2, derivative order 0, 1 or 2")
    if not (0 <= x <= HALF and 0 <= y <= HALF) or (x == y == 0):
        raise ValueError("Expected a non-colliding shift in [0,1/2]^2")
    bg, _ = finite_part(b, F(0), F(0), limit, 0, True)
    v, derivatives = finite_part(b, x, y, limit, order, False)
    totals = [tuple(m + n for m, n in zip(base, shift)) for base, shift in zip(bg, v)]
    return totals, derivatives


def product(a, b):
    ends = [i * j for i in a for j in b]
    return min(ends), max(ends)


def signed_test(b, x, y, limit, order):
    (t, u), (dt, du) = sums(b, x, y, limit, order)
    left, right = product(du, t), product(dt, u)
    return left[0] - 2 * right[1], left[1] - 2 * right[0]


def energy(b, x, y, limit):
    (t, u), _ = sums(b, x, y, limit)
    return -(t[1] ** 2) / (2 * u[0]), -(t[0] ** 2) / (2 * u[1])


def show(label, interval, digits):
    print(label, decimal_endpoint(interval[0], digits), decimal_endpoint(interval[1], digits, True))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    left, right = F("2.1384052141"), F("2.1384052143")
    for h, sign in ((left, 1), (right, -1)):
        k = signed_test(h * h, *CENTER, 384, 2)
        assert all(sign * endpoint > 0 for endpoint in k)
        show(f"K at aspect {decimal_endpoint(h, 10)}:", k, 12)

    b = F("2.14") ** 2
    for y, sign in ((F("0.4899898"), -1), (F("0.4899900"), 1)):
        w = signed_test(b, HALF, y, 160, 1)
        assert all(sign * endpoint > 0 for endpoint in w)
        show(f"Y slope numerator at {decimal_endpoint(y, 7)}:", w, 12)
    c, shifted = energy(b, *CENTER, 384), energy(b, HALF, F("0.49"), 384)
    gap = c[0] - shifted[1], c[1] - shifted[0]
    assert F("0.0000219") < gap[0] <= gap[1] < F("0.0000221")
    show("Lowering at (1/2,0.49) for aspect 2.14:", gap, 12)

    # Compare the independent evaluator at b=3 with the previous triangular-shell result.
    triangle = energy(F(3), *CENTER, 96)
    assert triangle[0] < F("-3.382123478608") and triangle[1] > F("-3.382123478612")


if __name__ == "__main__":
    main()
