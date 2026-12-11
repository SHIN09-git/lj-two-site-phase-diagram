"""Rational enclosures of the minimizing shift and the isolated double-row limit."""

from fractions import Fraction as F

from aspect_points import HALF, UNIT, signed_test
from verify import decimal_endpoint, root_floor


def shifted_line(d, p, cutoff):
    """Two copies of j+1/2, j>=0, at row spacing d. Each term is rounded down."""
    den = d.denominator
    vertical2 = (2 * d.numerator) ** 2
    numerator = 2 * UNIT * (2 * den) ** (2 * p)
    lower = 0
    for j in range(cutoff):
        q = ((2 * j + 1) * den) ** 2 + vertical2
        lower += numerator // q**p
    tail = F(2, (2 * p - 1) * (cutoff - 1) ** (2 * p - 1))
    return F(lower, UNIT), F(lower + cutoff, UNIT) + tail


def same_line(p, cutoff):
    lower = sum(2 * UNIT // j ** (2 * p) for j in range(1, cutoff + 1))
    tail = F(2, (2 * p - 1) * cutoff ** (2 * p - 1))
    return F(lower, UNIT), F(lower + cutoff, UNIT) + tail


def limit_values(d, cutoff):
    t, u = (
        tuple(a + b for a, b in zip(same_line(p, cutoff), shifted_line(d, p, cutoff)))
        for p in (3, 6)
    )
    s4, s7 = (shifted_line(d, p, cutoff) for p in (4, 7))
    # W_d/(12*d) = U*S4 - T*S7 in the isolated two-row system.
    w = u[0] * s4[0] - t[1] * s7[1], u[1] * s4[1] - t[0] * s7[0]
    return t, u, w


def show(label, interval, digits):
    print(label, decimal_endpoint(interval[0], digits), decimal_endpoint(interval[1], digits, True))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    cases = (
        ("2.15", "0.47307332", "0.47307334"),
        ("2.2", "0.43863125", "0.43863126"),
        ("3", "0.29253354", "0.29253356"),
        ("4", "0.21816293", "0.21816294"),
        ("8", "0.10897952", "0.10897953"),
        ("16", "0.05448879", "0.05448880"),
    )
    for value, y0, y1 in cases:
        h = F(value)
        lo, hi = F(y0), F(y1)
        assert F(3, 4) < h * lo < h * hi < F(17, 16)
        assert signed_test(h * h, HALF, lo, 176, 1)[1] < 0
        assert signed_test(h * h, HALF, hi, 176, 1)[0] > 0
        show(f"Aspect {value}, fractional y:", (lo, hi), 8)
        show("  row spacing / short edge:", (h * lo, h * hi), 8)

    d0, d1 = F("0.87182026135143"), F("0.87182026135145")
    t0, u0, w0 = limit_values(d0, 2048)
    t1, u1, w1 = limit_values(d1, 2048)
    assert w0[1] < 0 < w1[0]
    # Each inverse-power sum decreases with the positive separation d.
    t = t1[0], t0[1]
    u = u1[0], u0[1]
    energy = -(t[1] ** 2) / (2 * u[0]), -(t[0] ** 2) / (2 * u[1])
    a0 = root_floor(u[0] / t[1], 6, 14)
    a1 = root_floor(u[1] / t[0], 6, 14) + F(1, 10**14)
    show("Infinite-height row spacing / short edge:", (d0, d1), 14)
    show("Infinite-height optimized short edge:", (a0, a1), 13)
    show("Infinite-height physical row spacing:", (a0 * d0, a1 * d1), 13)
    show("Infinite-height energy per atom:", energy, 13)
    show("A times psi in the notation of Eq. (24):", (a0 * a0 / 2, a1 * a1 / 2), 13)


if __name__ == "__main__":
    main()
