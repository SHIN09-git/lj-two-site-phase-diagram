"""Exact first-order response of the h=3 two-site cell to an increase in its angle."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import lcm

from aspect_points import HALF, UNIT, finite_part, product, signed_test
from verify import decimal_endpoint, ring_tail, root_floor


@dataclass(frozen=True)
class Jet:
    value: tuple
    xx: tuple
    row_xx: tuple
    dy: tuple
    yy: tuple


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def subtract(a, b):
    return a[0] - b[1], a[1] - b[0]


def times(c, a):
    return (c * a[0], c * a[1]) if c >= 0 else (c * a[1], c * a[0])


def divide(a, b):
    if b[0] <= 0:
        raise ValueError("The denominator must be positive")
    return product(a, (1 / b[1], 1 / b[0]))


def outward(nlo, nhi, dlo, dhi):
    """Enclose signed numerators divided by a positive denominator in integer units."""
    lower = nlo // (dlo if nlo < 0 else dhi)
    upper = -((-nhi) // (dhi if nhi < 0 else dlo))
    return lower, upper


def enclose_jet(p, yrange, cutoff, background):
    """One rectangular sum and its derivatives at x=1/2, uniformly in yrange."""
    yl, yh = yrange
    if not (0 < yl <= yh < HALF) or p not in (3, 6) or cutoff < 2:
        raise ValueError("Expected 0<y<1/2, p=3 or 6, cutoff>=2")
    grid = lcm(2, yl.denominator, yh.denominator)
    y0, y1 = int(yl * grid), int(yh * grid)
    xsq = [(m * grid + grid // 2) ** 2 for m in range(cutoff)]
    # Fold m=-N,...,N-1 about -1/2. All quantities used here are even in m+1/2.
    unit_value = 2 * UNIT * grid ** (2 * p)
    unit_xx = 2 * p * grid**2 * unit_value
    unit_dy = -18 * p * grid * unit_value
    val_lo = val_hi = xx_lo = xx_hi = row_lo = row_hi = 0
    dy_lo = dy_hi = yy_lo = yy_hi = 0
    for n in range(-cutoff, cutoff):
        v0, v1 = n * grid + y0, n * grid + y1
        # Both v endpoints have the same sign in this half-cell.
        z0, z1 = sorted((9 * v0 * v0, 9 * v1 * v1))
        for u2 in xsq:
            q0, q1 = u2 + z0, u2 + z1
            q0p, q1p = q0**p, q1**p
            val_lo += unit_value // q1p
            val_hi += -(-unit_value // q0p)
            d0, d1 = q0p * q0, q1p * q1
            lo, hi = outward(unit_dy * v1, unit_dy * v0, d0, d1)
            dy_lo += lo
            dy_hi += hi
            d0, d1 = d0 * q0, d1 * q1
            h = (2 * p + 1) * u2
            lo, hi = outward(unit_xx * (h - z1), unit_xx * (h - z0), d0, d1)
            xx_lo += lo
            xx_hi += hi
            row_lo += n * (lo if n >= 0 else hi)
            row_hi += n * (hi if n >= 0 else lo)
            lo, hi = outward(
                9 * unit_xx * ((2 * p + 1) * z0 - u2),
                9 * unit_xx * ((2 * p + 1) * z1 - u2),
                d0,
                d1,
            )
            yy_lo += lo
            yy_hi += hi

    tail = ring_tail(2 * p, cutoff - 1)
    tail1 = ring_tail(2 * p + 1, cutoff - 1)
    tail2 = ring_tail(2 * p + 2, cutoff - 1)
    factor = 2 * p * (2 * p + 1)

    def signed(lo, hi, error):
        return F(lo, UNIT) - error, F(hi, UNIT) + error

    return Jet(
        add(background, (F(val_lo, UNIT), F(val_hi, UNIT) + tail)),
        signed(xx_lo, xx_hi, factor * tail2),
        signed(row_lo, row_hi, factor * (tail1 / 3 + tail2 / 2)),
        signed(dy_lo, dy_hi, 6 * p * tail1),
        signed(yy_lo, yy_hi, 9 * factor * tail2),
    )


def certificate(yrange, cutoff):
    bg, _ = finite_part(F(9), F(0), F(0), cutoff, 0, True)
    t, u = (enclose_jet(p, yrange, cutoff, b) for p, b in zip((3, 6), bg))

    def weighted(t_derivative, u_derivative):
        return subtract(product(t.value, u_derivative), times(2, product(u.value, t_derivative)))

    d = weighted(t.xx, u.xx)
    m = weighted(t.row_xx, u.row_xx)
    longitudinal = subtract(weighted(t.yy, u.yy), product(u.dy, t.dy))
    assert d[0] > 0 and longitudinal[0] > 0
    projection = times(3, divide(m, d))  # d(x+3*y*cos(theta))/dtheta
    fractional = add(times(3, yrange), projection)
    ratio = divide(u.value, t.value)
    a = root_floor(ratio[0], 6, 12), root_floor(ratio[1], 6, 12) + F(1, 10**12)
    curv_scale = divide(t.value, times(2, product(u.value, u.value)))
    return {
        "D": d,
        "M": m,
        "E_xx": product(curv_scale, d),
        "E_yy": product(curv_scale, longitudinal),
        "fractional per radian": fractional,
        "projection per radian (short-edge units)": projection,
        "physical projection per radian (pair-distance units)": product(a, projection),
    }


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    yrange = F("0.29253354831"), F("0.29253354834")
    assert signed_test(F(9), HALF, yrange[0], 384, 1)[1] < 0
    assert signed_test(F(9), HALF, yrange[1], 384, 1)[0] > 0
    for n in (96, 240):
        bounds = certificate(yrange, n)
        assert bounds["projection per radian (short-edge units)"][0] > 0
        assert bounds["fractional per radian"][0] > 0
        print(f"Cutoff {n}")
        for name, (lo, hi) in bounds.items():
            print(name, decimal_endpoint(lo, 12), decimal_endpoint(hi, 12, True))


if __name__ == "__main__":
    main()
