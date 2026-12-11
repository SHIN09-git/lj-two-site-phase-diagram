"""Exact certificate for a sliding second atom in a rectangular 1:sqrt(3) LJ cell.

All coordinates refer to fractions of the two cell edges.  Energies are per
atom for V(r) = r^-12 - 2 r^-6.  Only the Python standard library is needed.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache

GRID = 2**14
UNIT = 2**72
NEIGHBORS = 6
CENTER_CUTOFF = 192
C_RANGE = F(27, 4), F(7)
OUTER_MAX = F(13, 2)
CURVATURE_FLOORS = 100, 1000


@dataclass(frozen=True)
class Box:
    x0: int
    x1: int
    y0: int
    y1: int

    def quarters(self):
        if (self.x1 - self.x0) % 2 or (self.y1 - self.y0) % 2:
            raise ArithmeticError(f"Uncertified box at maximal depth: {self}")
        xm = (self.x0 + self.x1) // 2
        ym = (self.y0 + self.y1) // 2
        for x0, x1 in ((self.x0, xm), (xm, self.x1)):
            for y0, y1 in ((self.y0, ym), (ym, self.y1)):
                yield Box(x0, x1, y0, y1)

    @property
    def area(self):
        return F((self.x1 - self.x0) * (self.y1 - self.y0), GRID**2)


@cache
def axis_ranges(start, stop, cutoff):
    rows = []
    for index in range(-cutoff, cutoff + 1):
        low = index * GRID + start
        high = index * GRID + stop
        near = 0 if low <= 0 <= high else min(low * low, high * high)
        rows.append((low, high, near, max(low * low, high * high)))
    return rows


def finite_sum(box, p, cutoff, order=0, axis=0, omit_origin=False):
    """Outward bounds in units 1/UNIT; optionally differentiate the shifted sum."""
    factor = UNIT * GRID ** (2 * p + order)
    low_total = high_total = 0
    xrows = axis_ranges(box.x0, box.x1, cutoff)
    yrows = axis_ranges(box.y0, box.y1, cutoff)
    for j, (yl, yh, y2l, y2h) in enumerate(yrows):
        for i, (xl, xh, x2l, x2h) in enumerate(xrows):
            if omit_origin and i == j == cutoff:
                continue
            qlo = x2l + 3 * y2l
            qhi = x2h + 3 * y2h
            if qlo == 0:
                raise ZeroDivisionError("The shifted origin needs its separate collision bound")
            if order == 0:
                low_total += factor // qhi**p
                high_total += -(-factor // qlo**p)
                continue
            if axis == 0:
                a, b, zl, zh, z2l, z2h, w2l, w2h = 1, 3, xl, xh, x2l, x2h, y2l, y2h
            else:
                a, b, zl, zh, z2l, z2h, w2l, w2h = 3, 1, yl, yh, y2l, y2h, x2l, x2h
            if order == 1:
                nlo, nhi = -2 * p * a * zh, -2 * p * a * zl
            elif order == 2:
                nlo = 2 * p * a * ((2 * p + 1) * a * z2l - b * w2h)
                nhi = 2 * p * a * ((2 * p + 1) * a * z2h - b * w2l)
            else:
                raise ValueError(order)
            # q is positive. A negative numerator uses the opposite denominator.
            lower_den = qlo if nlo < 0 else qhi
            upper_den = qhi if nhi < 0 else qlo
            low_total += nlo * factor // lower_den ** (p + order)
            high_total += -((-nhi * factor) // upper_den ** (p + order))
    return F(low_total, UNIT), F(high_total, UNIT)


@cache
def ring_tail(power, cutoff):
    """Uniform upper bound on the sum of r^-power outside the index square."""
    dilation = F(2 * (cutoff + 1), 2 * cutoff + 1)
    return F(8, (power - 2) * cutoff ** (power - 2)) * dilation**power


@cache
def background(p, cutoff):
    lo, hi = finite_sum(Box(0, 0, 0, 0), p, cutoff, omit_origin=True)
    return lo, hi + ring_tail(2 * p, cutoff)


def total_sum(box, p, cutoff):
    lo, hi = finite_sum(box, p, cutoff)
    a, b = background(p, cutoff)
    return a + lo, b + hi + ring_tail(2 * p, cutoff)


def derivative(box, p, order, axis):
    lo, hi = finite_sum(box, p, NEIGHBORS, order, axis)
    a = (1, 3)[axis]
    coeff = 2 * p * (1, 2)[axis] if order == 1 else 2 * p * (2 * p + 1) * a
    error = coeff * ring_tail(2 * p + order, NEIGHBORS)
    return lo - error, hi + error


def ratio_bounds(box, cutoff):
    a, b = total_sum(box, 3, cutoff)
    c, d = total_sum(box, 6, cutoff)
    return a * a / d, b * b / c


def curvature_lower(box):
    """Diagonal second derivatives of F=C*T6-T3^2 for the actual center constant C."""
    t3 = total_sum(box, 3, NEIGHBORS)
    bounds = []
    for axis in (0, 1):
        gradient = derivative(box, 3, 1, axis)
        h3 = derivative(box, 3, 2, axis)
        h6 = derivative(box, 6, 2, axis)
        first_lower = min(c * h6[0] for c in C_RANGE)
        product_upper = max(u * v for u in t3 for v in h3)
        gradient_abs = max(abs(v) for v in gradient)
        bounds.append(first_lower - 2 * (gradient_abs**2 + product_upper))
    return bounds


def certify():
    center = Box(GRID // 2, GRID // 2, GRID // 2, GRID // 2)
    c_lo, c_hi = ratio_bounds(center, NEIGHBORS)
    assert C_RANGE[0] < c_lo <= c_hi < C_RANGE[1]
    # On [0,1/4]^2 isolate the nearest shifted atom exactly.
    b3 = 8 * (1 + F(4, 3) ** 6) * F(5, 4)
    collision_upper = (1 + b3 / 64) ** 2
    assert collision_upper < OUTER_MAX < C_RANGE[0]

    step = GRID // 8
    outer = []
    center_square = []
    for i in range(4):
        for j in range(4):
            if i < 2 and j < 2:
                continue
            box = Box(i * step, (i + 1) * step, j * step, (j + 1) * step)
            (center_square if i == j == 3 else outer).append((box, 0))

    counts = [0, 0]
    areas = [F(0), F(0)]
    depths = [0, 0]
    worst_outer = F(0)
    weakest_curvature = [None, None]
    for region, stack in enumerate((outer, center_square)):
        while stack:
            box, level = stack.pop()
            if region == 0:
                upper = ratio_bounds(box, NEIGHBORS)[1]
                passed = upper < OUTER_MAX
            else:
                curv = curvature_lower(box)
                passed = all(lo > floor for lo, floor in zip(curv, CURVATURE_FLOORS))
            if not passed:
                stack.extend((child, level + 1) for child in box.quarters())
                continue
            if region == 0:
                worst_outer = max(worst_outer, upper)
            else:
                for axis, lo in enumerate(curv):
                    if weakest_curvature[axis] is None or weakest_curvature[axis] > lo:
                        weakest_curvature[axis] = lo
            counts[region] += 1
            areas[region] += box.area
            depths[region] = max(depths[region], level)
    center_patch = Box(3 * GRID // 8, GRID // 2, 3 * GRID // 8, GRID // 2)
    assert total_sum(center_patch, 6, NEIGHBORS)[1] < 48
    assert areas == [F(11, 64), F(1, 64)]
    assert sum(areas) + F(1, 16) == F(1, 4)
    return counts, depths, worst_outer, weakest_curvature


def decimal_endpoint(x, digits, upper=False):
    factor = 10**digits
    v = x * factor
    k = -(-v.numerator // v.denominator) if upper else v.numerator // v.denominator
    return f"{'-' if k < 0 else ''}{abs(k) // factor}.{abs(k) % factor:0{digits}d}"


def root_floor(x, order, digits):
    scale = 10**digits
    lo, hi = 0, scale
    bound = x.numerator * scale**order
    while hi**order * x.denominator <= bound:
        hi *= 2
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if mid**order * x.denominator <= bound:
            lo = mid
        else:
            hi = mid
    return F(lo, scale)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so certification assertions are enabled.")
    counts, depths, out, local = certify()
    print("Accepted outer / center boxes:", *counts)
    print("Maximum subdivision levels:", *depths)
    print("Upper R outside the two corner squares:", decimal_endpoint(out, 6, True))
    print("Lower F_xx and F_yy on the center square:", *(decimal_endpoint(x, 3) for x in local))
    center = Box(GRID // 2, GRID // 2, GRID // 2, GRID // 2)
    a, b = total_sum(center, 3, CENTER_CUTOFF)
    c, d = total_sum(center, 6, CENTER_CUTOFF)
    lo, hi = -b * b / (2 * c), -a * a / (2 * d)
    print("Center energy per atom:", decimal_endpoint(lo, 9), decimal_endpoint(hi, 9, True))
    s0 = root_floor(c / b, 6, 9)
    s1 = root_floor(d / a, 6, 9) + F(1, 10**9)
    print("Best short cell edge:", decimal_endpoint(s0, 9), decimal_endpoint(s1, 9, True))


if __name__ == "__main__":
    main()
