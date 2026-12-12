"""Analytic extension of the certified phase graph and its Klein curvature.

The complex norm estimates supplement phase_model.py.  They do not use the
signs or the tabulated values of any of the derivatives computed below.
"""

from math import factorial

from flint import acb, arb, arb_poly, arb_series, ctx

from phase_measure import abscissa, endpoints
from phase_model import BITS, combine, finite, norm, panels, widen


def maximum(seq):
    bounds = [v.upper() for v in seq]
    if not all(v.is_finite() for v in bounds):
        raise ArithmeticError("nonfinite complex bound")
    return max(bounds)


def cauchy(p):
    # z is the panel parameter divided by R. We use |z|<=1.
    R = arb(17) / 16
    N, K, C = 80, 70, 11
    delta = arb("1e-36")
    T = arb(1) / 256

    def scale(y):
        return arb_poly([v * R**j for j, v in enumerate(y.coeffs())])

    x, y = scale(abscissa(p)), scale(p.y)
    h, t = (y, x) if p.upper else (x, y)

    def domain(R, pad, d, e):
        H = norm(h, R, 1) + pad
        if not (h[0] - H - norm(t, R, 1) - pad > arb(d) and abs(h[0]) + H < arb(e)):
            raise ArithmeticError("complex domain")

    domain(C, 0, ".64", "2.5")
    domain(1, T, ".858", "2.20")
    n = N + 1
    tail = (
        arb(4 * 2 * 3**11 * 6 * 7**5 * 40**3 * n**9)
        / 14**n
        / (1 - (arb(n + 1) / n) ** 9 / 14)
    )
    err = tail + arb(10**28) / C**K / (1 - arb(1) / C)

    # Uniform complex bounds for the remainder of each basic quantity.
    ctx.cap = K

    def trunc(f):
        if f.prec < K:
            raise ArithmeticError("series order")
        return arb_poly(f.coeffs())

    pair = [
        [
            [trunc(v) for v in sub]
            for sub in finite(arb_series(h.coeffs()), arb_series(t.coeffs()), k, N)
        ]
        for k in (3, 6)
    ]
    A = maximum(norm(v) for g in pair for sub in g for v in sub) + err
    d, dh, dt = combine(pair)
    dy = dh if p.upper else dt
    lower = -dy[0] - norm(dy, 1, 1) - 288 * A**3 * err
    residual = norm(d) + 72 * A**3 * err

    # Cauchy estimate in the dependent coordinate on a disk of radius T.
    def disk(a):
        r = norm(a, 1, 1) + T
        return acb(a[0] + widen(r), widen(r))

    B = (
        maximum(abs(v) for k in (3, 6) for v in finite(disk(h), disk(t), k, N)[0])
        + tail
    )
    rem = 18 * B**4 * (delta / T) ** 2 / (1 - delta / T)
    if not (lower > 0 and residual + rem < delta * lower):
        raise ArithmeticError("Rouche", lower, residual, rem)
    return float(((residual + rem) / (delta * lower)).upper())


def jet(p, u):
    delta = arb("1e-36")
    a = abscissa(p)
    f = p.y
    out = [a(u)]
    for k in range(4):
        bound = delta * factorial(k) * (16 / a[1]) ** k
        out.append(f(u) / a[1] ** k + widen(bound))
        f = f.derivative()
    return out


def info(p, u):
    h, t, z, q, b = jet(p, u)
    s = 1 + t * t + h * h
    j = h + t * z
    angle = s * z - 2 * t * j
    curv = h * q - z * (1 + z * z)
    deriv = h * b - 3 * z * z * q
    return h, t, (s - 2) / s, 2 * t / s, angle / (2 * j), curv, deriv


def curvature(parts):
    # Entire panels, including their harmless extra ends.
    for i, p in enumerate(parts):
        w = arb(0, 1)
        x, y, z, q, _ = jet(p, w)
        if p.upper:
            if not (1 + z * z + y * q < 0):
                raise ArithmeticError("upper", i)
            continue
        *_, cur, der = info(p, w)
        if not x + y * z > 0:
            raise ArithmeticError("radius", i)
        if i < 11 and cur > 0 or i > 11 and cur < 0:
            continue
        if not (
            der < 0
            and (
                i == 11
                or (i < 11 and info(p, 1)[5] > 0)
                or (i > 11 and info(p, -1)[5] < 0)
            )
        ):
            raise ArithmeticError("curvature", i, cur, der)


def root(parts, i, which, steps=72, target=0, sign=1):
    p = parts[i]
    a, b = arb(-1), arb(1)
    if (
        not sign * (info(p, a)[which] - target)
        > 0
        > sign * (info(p, b)[which] - target)
    ):
        raise ArithmeticError("initial bracket", i, which)
    for _ in range(steps):
        m = (a + b) / 2
        f = sign * (info(p, m)[which] - target)
        if f > 0:
            a = m
        elif f < 0:
            b = m
        else:
            raise ArithmeticError("root isolation")
    return info(p, a.union(b))


def location(parts):
    curvature(parts)
    _, ts, _ = endpoints(parts)
    a = root(parts, 11, 5)
    b = root(parts, 20, 4)
    print("neck", ts.str(24))
    for k, r in [("inflection", a), ("widest", b)]:
        print(k, "H,t,V,k,dk/dV", *(v.str(24) for v in r[:5]))
    if not (a[4] < arb(1) / 250 and b[3] > arb(19) / 145 > ts > arb(".13")):
        raise ArithmeticError("shape")

    r = arb(19) / 145
    rows = []
    for i, p in enumerate(parts):
        if p.upper:
            continue
        for s in (-1, 1):
            if s * (info(p, -1)[3] - r) > 0 > s * (info(p, 1)[3] - r):
                rows.append(root(parts, i, 3, target=r, sign=s))
    if len(rows) != 2:
        raise ArithmeticError("double visit")
    v, w = (row[2] for row in rows)
    den = (1 - r * r).sqrt()
    print("four contacts at V = +/-", v.str(23), w.str(23))
    print("duration of each visit", ((w / den).atanh() - (v / den).atanh()).str(22))
    print("separating interval", (2 * (v / den).atanh()).str(22))


def frequency(parts):
    from phase_measure import measure, step

    h_m, _, v, k, *_ = root(parts, 20, 4)
    hs, _, _ = endpoints(parts)
    L = measure()["length"]
    chord = (v / (1 - k * k).sqrt()).atanh()
    arc = sum(
        step(p, hs if j == 0 else p.left, h_m if j == 20 else p.right)[1]
        for j, p in enumerate(parts[:21])
    )
    excess = arc - chord
    ratio = excess / (L - excess)
    if not (arb("7.4983167659e-7") < ratio < arb("7.4983167661e-7")):
        raise ArithmeticError("strict arc excess")
    print("arc", arc.str(23), "chord", chord.str(23))
    print("excess", excess.str(22))
    print("visited per unit", (6 * (L - excess) / arb.pi() ** 2).str(23))
    print("doubles per unit", (6 * excess / arb.pi() ** 2).str(23))
    print("doubles per visit", (excess / (L - excess)).str(23))


def job(row):
    ctx.prec = BITS
    return cauchy(list(panels())[row])


def main():
    import argparse
    from concurrent.futures import ProcessPoolExecutor

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=6)
    args = parser.parse_args()
    ctx.prec = BITS
    parts = list(panels())
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        values = list(pool.map(job, range(len(parts))))
    print(
        len(parts),
        "complex extensions checked, largest Rouche ratio about",
        max(values),
    )
    location(parts)
    frequency(parts)


if __name__ == "__main__":
    main()
