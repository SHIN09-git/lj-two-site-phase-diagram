"""Certified polynomial enclosures of the entire centered/split boundary.

The only external dependency is python-flint.  Work with coefficients in
real balls.  A nonrigorous seed is always checked by a separate residual
and derivative test.  See PHASE-MEASURE.md for the tail estimates.
"""

import csv
from functools import cache
from pathlib import Path
from typing import NamedTuple

from flint import arb, arb_poly, arb_series, ctx

from phase_points import constants

ROOT = Path(__file__).resolve().parent


def widen(r):
    return arb(0, abs(r).upper())


def norm(p, radius=1, start=0):
    value = arb(0)
    for c in p.coeffs()[start:][::-1]:
        value = value * radius + abs(c)
    return value * radius**start


def span(p):
    return p[0] + widen(norm(p, start=1))


@cache
def rows(p, n, prec):
    s = 2 * p - 1
    c = constants(p, prec)[0]
    ds = [j for j in range(1, n + 1) if n % j == 0]
    f = 4 * c * (-1) ** n
    return f * sum(arb(j) ** (-s) for j in ds), f * sum(
        arb(j) ** (-s - 2) for j in ds if j % 2
    )


def finite(h, t, p, N):
    """Fourier polynomial for one inverse power, including shape derivatives.
    No Fourier or power-series remainder is included here.
    """
    s = 2 * p - 1
    _, poly, row0, mass, curv = constants(p, ctx.prec)
    invy = 2 / h
    coeff = [invy ** (s + i) for i in range(4)]
    a = [mass, arb(0), arb(0), curv]
    b = [-s * mass, arb(0), arb(0), -(s + 2) * curv]
    dt = [arb(0) for _ in range(4)]
    pi = arb.pi()
    H = pi * h
    for n in range(1, N + 1):
        w, o = rows(p, n, ctx.prec)
        omega = pi * n
        z = H * n
        signal = (-z).exp()
        sn, cs = (omega * t).sin_cos()
        v = []
        for terms in poly:
            u = terms[-1]
            for c in terms[-2::-1]:
                u = u * z + c
            v.append(u * signal)
        q = 2 * omega
        a[0] += cs * v[0] * w
        b[0] += cs * v[1] * w
        dt[0] -= sn * v[0] * (omega * w)
        for i, (tr, f, g) in enumerate(
            ((cs, -q * q, sn * q * q), (sn, -q, -cs * q), (cs, arb(1), -sn))
        ):
            m = tr * (o * f)
            a[i + 1] += v[i] * m
            b[i + 1] += v[i + 1] * m
            dt[i + 1] += g * v[i] * (omega * o)
    scale = [coeff[0], coeff[0], coeff[1], coeff[2]]
    a = [v * k for v, k in zip(a, scale)]
    a[0] += row0
    b = [v * (k / h) for v, k in zip(b, scale)]
    dt = [v * k for v, k in zip(dt, scale)]
    return a, b, dt


def combine(pair):
    (a, ah, at), (b, bh, bt) = pair
    A, B, C = (a[0] * b[i] - 2 * b[0] * a[i] for i in (1, 2, 3))

    def der(g, k):
        u, v, w = (
            g[0] * b[i] + a[0] * k[i] - 2 * (k[0] * a[i] + b[0] * g[i])
            for i in (1, 2, 3)
        )
        return u * C + A * w - 2 * B * v

    return A * C - B * B, der(ah, bh), der(at, bt)


def determinant(h, t, N):
    return combine([finite(h, t, p, N) for p in (3, 6)])


@cache
def grid():
    with (ROOT / "phase_boundary.csv").open(encoding="ascii") as f:
        return [(float(r["H"]), float(r["t_lo"])) for r in csv.DictReader(f)]


def guess(upper, x):
    if upper:
        return min((abs(float(x) - t), h) for h, t in grid() if h > 1.93)[1]
    return min((abs(float(x) - h), t) for h, t in grid())[1]


def seed(upper, x, degree, N):
    # No assumption of convergence, accuracy or even of correct rounding
    # in any part of the predictor.
    yc = arb(guess(upper, x[0]))
    for n in (7, 12, 21, 39, N, N):
        h, t = (yc, x[0]) if upper else (x[0], yc)
        d, dh, dt = determinant(h, t, n)
        yc = (yc - d / (dh if upper else dt)).mid()
    y = [yc]
    k = 1
    while k < degree:
        k = min(2 * k, degree)
        ctx.cap = k
        v = arb_series(y)
        u = arb_series(x.coeffs())
        d, dh, dt = determinant(v, u, N) if upper else determinant(u, v, N)
        tmp = v - d / (dh if upper else dt)
        y = [a.mid() for a in tmp.coeffs()]
    return arb_poly(y)


def covered(h, t, K, N, C):
    # Cauchy bound on the finite sum and real Fourier tail.
    dh, dt = norm(h, C, 1), norm(t, C, 1)
    if not (h[0] - dh - dt > arb(".64") and abs(h[0]) + dh < arb("2.5")):
        raise ArithmeticError("Cauchy disk")
    if not (arb(".858") < span(h) < arb("2.20")):
        raise ArithmeticError("outside real tail domain")
    n = N + 1
    first = arb(4 * 2 * 3**11 * 6 * 7**5 * 40**3 * n**9) / 14**n
    ratio = (arb(n + 1) / n) ** 9 / 14
    err = widen(first / (1 - ratio) + arb(10**28) / C**K / (1 - arb(1) / C))
    ctx.cap = K
    H, T = arb_series(h.coeffs()), arb_series(t.coeffs())

    def poly(p):
        if p.prec < K:
            raise ArithmeticError("missing series coefficients")
        return arb_poly(p.coeffs()) + err

    return combine(
        [[[poly(p) for p in part] for part in finite(H, T, k, N)] for k in (3, 6)]
    )


class Panel(NamedTuple):
    upper: bool
    left: arb
    right: arb
    y: arb_poly
    error: arb
    slope_error: arb


def panel(upper, left, right, y, options=None):
    N, K, C, digits = options or (NMAX, KMAX, 12, DIGITS)
    if N < 36 or C <= 1 or K <= y.degree():
        raise ArithmeticError("tail conditions")
    mid, step = (left + right) / 2, (right - left) / 2
    if not step > 0:
        raise ArithmeticError("endpoints")
    x = arb_poly([mid, step])
    eps = arb(10) ** (-digits)
    h, t = (y, x) if upper else (x, y)
    d, _, _ = covered(h, t, K, N, C)
    yy = y + widen(eps)
    h, t = (yy, x) if upper else (x, yy)
    _, dh, dt = covered(h, t, K, N, C)
    fx, fy = (dt, dh) if upper else (dh, dt)
    m = -span(fy)
    if not (m > 0 and norm(d) < m * eps):
        raise ArithmeticError("tube", norm(d), m)
    if (upper and not (arb("1.9") < span(yy) < arb(1095) / 512)) or (
        not upper and not (0 < span(yy) < arb(".28"))
    ):
        raise ArithmeticError("wrong arc")
    if upper and not (right <= arb(1) / 16 or span(yy) < arb(547) / 256):
        raise ArithmeticError("above curve range")
    slope = y.derivative() * step**-1
    err = norm(fx + fy * slope) / m
    return Panel(upper, left, right, y, eps, err.upper())


def slabs():
    for j in range(63, 128):
        yield False, j, 64
    for den, lo, hi in [(64, 0, 8), (128, 16, 24), (256, 48, 56), (512, 112, 121)]:
        for j in range(lo, hi):
            yield True, j, den


SCALE = 2**144
TABLE = ROOT / "phase_model.csv"
BITS = 320
DEGREE = 32
NMAX = 80
KMAX = 70
DIGITS = 25


def make(spec):
    ctx.prec = BITS
    upper, j, den = spec
    mid = (arb(j) + arb(1) / 2) / den
    step = arb(1) / (2 * den)
    y = seed(upper, arb_poly([mid, step]), DEGREE, NMAX)
    return [str(int(upper)), str(j), str(den)] + [
        str(((y[i] * SCALE).mid() + arb(1) / 2).floor().unique_fmpz())
        for i in range(DEGREE)
    ]


def checkrow(row):
    ctx.prec = BITS
    up, j, den = map(int, row[:3])
    y = arb_poly([arb(int(v)) / SCALE for v in row[3:]])
    p = panel(bool(up), arb(j) / den, arb(j + 1) / den, y)
    if not p.slope_error < arb("1e-18"):
        raise ArithmeticError("slope", p.slope_error)
    return str(p.slope_error.upper())


def job(args):
    spec, row = args
    try:
        if row is None:
            row = make(spec)
        return row, checkrow(row)
    except Exception as exc:
        raise ArithmeticError(str(spec) + " " + str(exc)) from exc


def read():
    with TABLE.open(encoding="ascii") as f:
        reader = csv.reader(f)
        if next(reader) != header():
            raise ArithmeticError("header")
        rows = list(reader)
    if [tuple(map(int, row[:3])) for row in rows] != list(slabs()) or any(
        len(row) != 3 + DEGREE for row in rows
    ):
        raise ArithmeticError("missing slabs")
    return rows


def header():
    return ["upper", "j", "den"] + [f"c{k}" for k in range(DEGREE)]


def panels():
    # Requires the successful verification of this table by main().
    for row in read():
        up, j, den = map(int, row[:3])
        y = arb_poly([arb(int(v)) / SCALE for v in row[3:]])
        yield Panel(
            bool(up),
            arb(j) / den,
            arb(j + 1) / den,
            y,
            arb(10) ** -DIGITS,
            arb("1e-18"),
        )


def main():
    import argparse
    from concurrent.futures import ProcessPoolExecutor

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--rebuild", action="store_true")
    args = parser.parse_args()
    ctx.prec = BITS
    specs = list(slabs())
    rows = [None for _ in specs] if args.rebuild else read()
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(job, item) for item in zip(specs, rows)]
        good = []
        for f in futures:
            try:
                good.append(f.result())
            except ArithmeticError as exc:
                print("failed", exc, flush=True)
            if len(good) % 20 == 0:
                print("checked", len(good), flush=True)
    if len(good) != len(specs):
        raise RuntimeError("Incomplete cover")
    if args.rebuild:
        with TABLE.open("w", encoding="ascii", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header())
            writer.writerows(row for row, err in good)
    print(
        len(good),
        "panels checked at 1e-" + str(DIGITS),
        "with slope errors below 1e-18.",
    )


if __name__ == "__main__":
    main()
