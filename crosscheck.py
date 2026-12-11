"""Independent checks with triangular shells and pointwise rational differentiation."""

from fractions import Fraction as F
from itertools import product

import verify


def triangular_shells(p, limit):
    """Six rotated sides of radius k; one half-open side has squared distances k²-kj+j²."""
    unit = 2**96
    lower = 0
    for k in range(1, limit + 1):
        for j in range(k):
            distance2 = k * k - k * j + j * j
            lower += unit // distance2**p
    count = limit * (limit + 1) // 2
    tail = F(6, 2 * p - 2) * F(4, 3) ** p / F(limit ** (2 * p - 2))
    return F(6 * lower, unit), F(6 * (lower + count), unit) + tail


def direct_jet(x, y, p, axis, limit):
    """Finite shifted sum and its first two derivatives from q*f'=-p*q'*f."""
    values = [F(0), F(0), F(0)]
    for m, n in product(range(-limit, limit + 1), repeat=2):
        u, v = m + x, n + y
        q = u * u + 3 * v * v
        dq, ddq = (2 * u, 2) if axis == 0 else (6 * v, 6)
        f = q ** (-p)
        df = -p * dq * f / q
        ddf = -((p + 1) * dq * df + p * ddq * f) / q
        for i, z in enumerate((f, df, ddf)):
            values[i] += z
    return values


def audit_jets():
    step = verify.GRID // 16
    cases = ((1, 2, 4, 6), (5, 6, 3, 5), (7, 8, 7, 8), (8, 8, 8, 8))
    count = 0
    for edges in cases:
        box = verify.Box(*(j * step for j in edges))
        samples = [
            (box.x0, box.y0),
            (box.x1, box.y0),
            (box.x0, box.y1),
            (box.x1, box.y1),
            ((box.x0 + box.x1) // 2, (box.y0 + box.y1) // 2),
        ]
        for p, axis in product((3, 6), (0, 1)):
            intervals = [verify.finite_sum(box, p, 3, order, axis) for order in range(3)]
            for i, j in dict.fromkeys(samples):
                exact = direct_jet(F(i, verify.GRID), F(j, verify.GRID), p, axis, 3)
                for value, (lo, hi) in zip(exact, intervals):
                    assert lo <= value <= hi
                    count += 1
    return count


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    print("Pointwise exact derivative/value checks:", audit_jets())
    center = verify.Box(*(verify.GRID // 2 for _ in range(4)))
    a, b = triangular_shells(3, 1024)
    c, d = triangular_shells(6, 1024)
    for p, (lo, hi) in ((3, (a, b)), (6, (c, d))):
        rect_lo, rect_hi = verify.total_sum(center, p, verify.CENTER_CUTOFF)
        assert max(rect_lo, lo) <= min(rect_hi, hi)
    elo, ehi = -b * b / (2 * c), -a * a / (2 * d)
    length_lo = verify.root_floor(c / b, 6, 12)
    length_hi = verify.root_floor(d / a, 6, 12) + F(1, 10**12)
    print(
        "Triangular shell energy per atom:",
        verify.decimal_endpoint(elo, 12),
        verify.decimal_endpoint(ehi, 12, True),
    )
    print(
        "Triangular shell nearest distance:",
        verify.decimal_endpoint(length_lo, 12),
        verify.decimal_endpoint(length_hi, 12, True),
    )


if __name__ == "__main__":
    main()
