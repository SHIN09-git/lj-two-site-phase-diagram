"""Validate finite slip energies and positions without trusting the input optimizer."""

import csv
from pathlib import Path

from flint import arb, ctx

from slip_bounds import require, triangle
from slip_series import Series, horizontal


def gradients(series, a, y):
    n = len(y)
    require(
        n >= 2
        and arb(15) / 16 < a < arb(65) / 64
        and arb(15) / 16 < y[0] < arb(65) / 64,
        "core",
    )
    require(all(arb(13) / 16 < v < arb(29) / 32 for v in y[1:]), "regular gaps")
    h = horizontal(a)
    value = n * (h.value - triangle()[2])
    da = n * h.a
    period = sum(y)
    dy = [arb(0) for _ in y]
    common = arb(0)
    symmetric = all((y[i] - y[-i]).contains(0) and y[i] is y[-i] for i in range(n))
    # For a cyclic segment with length r, group k=r+j*n over all j>=0.
    for r in range(1, n + 1):
        for i in range(n):
            reflected = (-i - r + 1) % n if symmetric else i
            if reflected < i:
                continue
            starts = (i, reflected) if reflected > i else (i,)
            arc = sum(y[(i + l) % n] for l in range(r))
            w = arc / period
            d = arb(0)
            for s, c, _ in series.terms:
                h = c / a * period**-s * arb(s).zeta(w)
                p = -s * c / a * period ** (-s - 1) * arb(s + 1).zeta(w)
                value += len(starts) * h
                da -= len(starts) * h / a
                common += len(starts) * (-s * h / period - w * p)
                d += p
            for start in starts:
                for l in range(r):
                    dy[(start + l) % n] += d
    for i in range(n):
        arc = arb(0)
        staggered = 0
        for k in range(1, series.cut + 1):
            j = (i + k - 1) % n
            staggered += int(j != 0)
            arc += y[j]
            w = series.mode(a, arc, staggered % 2, 1, series.cut // k, order=1)
            value += w.value
            da += w.a
            for l in range(k):
                dy[(i + l) % n] += w.y
    rem = arb(0, n * series.error)
    return value + rem, da + rem, [d + common + rem for d in dy]


def certified(series, a, y):
    n = len(y)
    value, da, dy = gradients(series, a, y)
    dual2 = da**2 / n + sum(d**2 for d in dy)
    correction = abs(dual2).upper() / 32
    energy = value.union(value - correction)
    radius = abs(dual2).upper().sqrt() / 16
    require(radius < arb("1e-11") and energy.rad() < arb("1e-21"), f"residual N={n}")
    return energy, radius


def seeds():
    with Path(__file__).with_name("slip_seeds.csv").open(encoding="ascii") as stream:
        table = csv.reader(stream)
        next(table)
        for row in table:
            n, a, gaps = row
            n = int(n)
            half = list(map(arb, gaps.split()))
            require(len(half) == n // 2 + 1, "seed size")
            yield n, arb(a), [half[min(i, n - i)] for i in range(n)]


def checked_output():
    ctx.prec = 192
    series = Series()
    previous = arb(45) / 64
    periods = []
    print("N,C_N,per_atom,width_a,aligned_height")
    for n, a, y in seeds():
        energy, radius = certified(series, a, y)
        require(previous < energy < arb(3) / 4, f"ordering at {n}")
        if n == 2:
            require(
                arb("0.365806149684306") < energy / 2 < arb("0.365806149684308"),
                "two-site barrier",
            )
            h = sum(y) / a + arb(0, 5 * radius)
            require(arb("1.87000572348") < h < arb("1.87000572350"), "two-site height")
        previous = energy
        periods.append(n)
        print(
            n,
            energy.str(22),
            (energy / n).str(22),
            (a + arb(0, radius)).str(14),
            (y[0] + arb(0, radius)).str(14),
            sep=",",
            flush=True,
        )
    require(periods == [*range(2, 33), 48, 64], "seed periods")


if __name__ == "__main__":
    checked_output()
