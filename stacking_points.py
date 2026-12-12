"""Resolve the endpoint competition at fixed height by Fourier sums and Arb."""

from functools import cache
from math import comb

from flint import arb, ctx

from height_points import evaluate
from phase_points import certify, constants, interval, show

N = 32
J = 42


@cache
def power_coefficients(p, prec):
    """Taylor coefficients of sum_{n>=2} ((n-x)^(-s)+(n+x)^(-s))."""

    s = 2 * p - 1
    return [
        2 * comb(s + 2 * j - 1, 2 * j) * (arb(s + 2 * j).zeta() - 1)
        for j in range(J + 1)
    ]


def sums(h, d, half, p):
    """S, S_d, S_dd, S_PP, S_Pt, S_tt, S_H. Horizontal gradients vanish."""
    if not (
        arb("1.78") < h < arb("2.18")
        and arb(".80") < d < h / 2
        and half in (0, 1)
        and p in (3, 6)
    ):
        raise ValueError("outside tail estimates")
    pi = arb.pi()
    s = 2 * p - 1
    c, poly, row, background, _ = constants(p, ctx.prec)
    v = row + background / h**s
    vd, dd, xx, xt, tt = [arb(0) for _ in range(5)]
    vh = -s * background / h ** (s + 1)
    for y, dy, hy in ((d, 1, 0), (h - d, -1, 1), (h + d, 1, 1)):
        a = c / y**s
        v += a
        vd -= dy * s * a / y
        dd += s * (s + 1) * a / (y * y)
        vh -= hy * s * a / y
    # n>=2, even powers of d/h, through 2J. Includes derivatives.
    g = c / h**s
    x2 = (d / h) ** 2
    for j, coeff in enumerate(power_coefficients(p, ctx.prec)):
        a = g * coeff
        v += a
        vd += (2 * j) * a / d
        dd += (2 * j) * (2 * j - 1) * a / (d * d)
        vh -= (s + 2 * j) * a / h
        g *= x2
    # Enclose the first omitted term times a common derivative bound.
    m = 2 * (J + 1)
    a = 2 * c / h**s * comb(s + m - 1, m) * (d / h) ** m * (arb(s + m).zeta() - 1)
    te = a * (2 * (s + m)) ** 2 * 2
    # The shifted rows have odd labels j=2r+1 for n=r and n=-r-1 (r>=0).
    # The two background rows n=+/-r have even label j=2r, r>=1.
    for j in range(1, N + 1):
        if j % 2:
            n = (j - 1) // 2
            terms = [(n * h + d, n, 1, n, 1), ((n + 1) * h - d, -n - 1, -1, n + 1, 1)]
        else:
            n = j // 2
            terms = [(n * h, n, 0, n, 2)]
        for y, n, dy, hy, mult in terms:
            xp = abs(dy)
            mean = 2 * c * mult / y**s
            for k in range(1, N // j + 1):
                w = 2 * pi * k
                z = w * y
                a = mean * (-z).exp() * (-1) ** (k * (xp + half * n))
                a0 = a * evaluate(poly[0], z)
                a1 = a * evaluate(poly[1], z) / y
                v += a0
                vh += hy * a1
                tt -= (n * w) ** 2 * a0
                if xp:
                    vd += dy * a1
                    dd += a * evaluate(poly[2], z) / (y * y)
                    xx -= w * w * a0
                    xt -= n * w * w * a0
    b = N + 1
    fe = arb(16 * 2 * 12 * 6 * 9**5 * 30**2 * b**8) / 150**b
    err = arb(0, te + fe / (1 - (arb(b + 1) / b) ** 8 / 150))
    return [x + err for x in (v, vd, dd, xx, xt, tt, vh)]


def evaluate_end(h, d, half):
    t, u = [sums(h, d, half, p) for p in (3, 6)]
    alpha = t[0] / u[0]

    def w(i):
        return alpha * alpha * u[i] / 2 - alpha * t[i]

    energy = -alpha * t[0] / 2
    dd = w(2) - (t[1] - alpha * u[1]) ** 2 / u[0]
    xx = w(3)
    return energy, w(1), dd, xx, w(5) - w(4) ** 2 / xx, w(6), alpha ** (-arb(1) / 6)


def endpoint(h, half, initial=None):
    d = arb(initial) if initial is not None else (arb(".978") if half else arb("1.006"))
    for _ in range(12):
        r = evaluate_end(h.mid(), d, half)
        if abs(r[1]).upper() < arb("1e-29"):
            break
        d = (d - r[1] / r[2]).mid()
    # Strict existence and uniqueness in the narrow interval by interval Newton.
    point = evaluate_end(h, d, half)
    for radius in ("1e-28", "1e-20", "1e-14", "1e-10", "1e-7"):
        box = d + arb(0, radius)
        ev = evaluate_end(h, box, half)
        if not (ev[0] < -2 and ev[2] > 0 and ev[3] > 0):
            continue
        corrected = d - point[1] / ev[2]
        if box.contains_interior(corrected):
            return (*evaluate_end(h, corrected, half), corrected)
    raise ArithmeticError("cannot validate endpoint")


def difference(h):
    return endpoint(h, 1)[0] - endpoint(h, 0)[0]


def main():
    ctx.prec = 224
    digits = 18
    for label, guess, f, direction in [
        ("half", "2.1484708379742327", lambda h: endpoint(h, 1)[4], -1),
        ("crossing", "2.1548611607127883", difference, 1),
        ("aligned", "2.1606776383182954", lambda h: endpoint(h, 0)[4], 1),
    ]:
        win = certify(guess, digits, f, direction)
        print(label, show(win, digits), flush=True)
        if label == "crossing":
            h = interval(win, digits)
            a, b = endpoint(h, 0), endpoint(h, 1)
            if not (
                a[4] > 0
                and b[4] > 0
                and b[5] - a[5] < 0
                and a[-1] > b[-1]
                and a[6] < b[6]
            ):
                raise ArithmeticError("endpoint competition")
            for i, name in (
                (0, "energy"),
                (7, "d"),
                (6, "a"),
                (5, "df/dH"),
                (4, "d2f/dt2"),
            ):
                print(name, a[i].str(14), b[i].str(14))
            print("slope jump", (b[5] - a[5]).str(14), flush=True)


if __name__ == "__main__":
    main()
