"""Uniform all-period row estimates in physical units. Requires python-flint."""

from math import comb

from flint import arb, ctx

from height_points import evaluate, polynomials


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check(value, bound, label):
    require(value < arb(bound), f"{label}: {value} >= {bound}")
    print(f"{label:30s} < {bound}   ({value.str(12)})")


def triangle():
    def lattice(p):
        t = arb(1) / 3
        return 6 * arb(p).zeta() * (arb(p).zeta(t) - arb(p).zeta(2 * t)) / 3**p

    t, u = lattice(3), lattice(6)
    a = (u / t).root(6)
    return a, a * arb(3).sqrt() / 2, -(t**2) / (2 * u)


def C(p):
    return arb.pi() * comb(2 * p - 2, p - 1) / 4 ** (p - 1)


def constants():
    _, _, e = triangle()
    print("triangular a,b,E:", *(v.str(24) for v in triangle()))
    # Check the decimal enclosures used in slip.cpp with spare room for parsing.
    for name, v, lo, hi in (
        ("E", e, "-3.38212347862", "-3.38212347860"),
        ("zeta6", arb(6).zeta(), "1.01734306198", "1.01734306199"),
        ("zeta12", arb(12).zeta(), "1.00024608655", "1.00024608656"),
        (
            "J3",
            C(3) * (arb(5).zeta() - 1 - arb(2) ** -5),
            "0.00668894769",
            "0.00668894770",
        ),
        (
            "J6",
            C(6) * (arb(11).zeta() - 1 - arb(2) ** -11),
            "0.00000456713",
            "0.00000456714",
        ),
    ):
        require(arb(lo) + arb("1e-15") < v < arb(hi) - arb("1e-15"), name)


def coeffs(p, op):
    """Positive majorants for a^i Y^j times differentiated row polynomials."""
    s = 2 * p - 1
    base = polynomials(p)[0]
    out = [arb(0)] * (len(base) + 2)
    for m, c in enumerate(base):
        d = s - m
        factors = {
            "value": (1,),
            "y": (d, 1),
            "aa": ((m + 1) * (m + 2), 2 * (m + 2), 1),
            "ay": ((m + 1) * d, m + d + 2, 1),
            "yy": (d * (d + 1), 2 * d, 1),
        }
        for i, t in enumerate(factors[op]):
            out[m + i] += t * c
    return out


def harmonics(p, z, op="value", start=1, weight=0):
    """Bound sum from l=start of l^weight exp(-l*z) Q(l*z)."""
    require(z * start > 7, "harmonic monotonicity")
    q = (arb(start + 1) / start) ** 7 * (-z).exp()
    require(q < 1, "geometric tail")
    return (
        start**weight
        * (-z * start).exp()
        * evaluate(coeffs(p, op), z * start)
        / (1 - q)
    )


def tail(k, A, B, b, op="value", dc=True, weight=0):
    """Sum over row distances j>=k. x derivatives are w.r.t. fractional shift.

    Y>=j*b, A<=a<=B. y derivatives have chain factor j. For op=xx,
    weight is the exponent of j (0,1,2). Leading k denotes the first row.
    """
    require(k >= 2 and 0 <= weight <= 2, "indices")
    z = 2 * arb.pi() * b / B
    i = op.count("a")
    h = op.count("y")
    result = arb(0)
    for p, mult in [(3, 2), (6, 1)]:
        s = 2 * p - 1
        xx = op == "xx"
        name = "value" if xx else op
        factor = mult * C(p) / (A ** (1 + i) * b ** (s + h))
        modes = 2 * harmonics(p, k * z, name, weight=2 if xx else 0)
        # The highest power of j multiplying exp(-j*l*z) is nonpositive.
        modes /= k ** (s - weight) * (1 - (-z).exp())
        if xx:
            modes *= (2 * arb.pi()) ** 2
        elif dc:
            require(weight == 0, "DC weight")
            modes += coeffs(p, name)[0] * (
                arb(s).zeta() - sum(arb(j) ** -s for j in range(1, k))
            )
        result += factor * modes
    return result


def distant_rows():
    A, B, b = arb(29) / 32, arb(37) / 32, arb(23) / 32
    Y = 2 * b
    z = 2 * arb.pi() * Y / B
    r = C(6) / (2 * C(3) * Y**6)

    def P(p, x):
        return evaluate(polynomials(p)[0], x)

    # Compare with the first attractive harmonic, allowing arbitrary Y>=2b.
    ratio = r * P(6, 2 * arb.pi() * Y / A) / P(3, z)
    q = (-z).exp()
    check(
        ratio + (1 + ratio) * 128 * q / (1 - 128 * q), "0.75", "loss vs first harmonic"
    )
    check(
        (132 * r + 2 * (harmonics(3, z, "yy") + r * harmonics(6, z, "yy"))) / 30,
        "0.5",
        "loss vs concave DC curvature",
    )
    check(tail(3, A, B, b, dc=False), "0.00008", "k>=3 value outside DC")
    check(tail(3, A, B, b, "xx", weight=2) / 2, "0.015625", "k>=3 phase penalty")

    A, B, b = arb(15) / 16, arb(65) / 64, arb(13) / 16
    check(tail(2, A, B, b, "xx", weight=2) / 2, "0.1", "local phase penalty")
    aa, ay, yy = [tail(2, A, B, b, op) for op in ("aa", "ay", "yy")]
    check(aa + ay, 16, "local tail aa+ay")
    check(yy + ay, 16, "local tail yy+ay")


def phase(pin):
    # x0=0 on the aligned gap, 1/2 on the others. Bound the first harmonic
    # below and charge all higher harmonics except the favorable l=2 at x0=0.
    a0, a1 = arb(15) / 16, arb(65) / 64
    b0, b1 = (arb(15) / 16, arb(65) / 64) if pin else (arb(13) / 16, arb(29) / 32)
    queue = [(a0, a1, b0, b1, 0)]
    count = 0
    p3, p6 = polynomials(3)[0], polynomials(6)[0]
    c3, c6 = C(3), C(6)
    while queue:
        left, right, low, high, depth = queue.pop()
        a, y = left.union(right), low.union(high)
        z = 2 * arb.pi() * y / a

        def amp(n, y=y, z=z):
            return (c6 * y**-6 * evaluate(p6, n * z) - 2 * c3 * evaluate(p3, n * z)) * (
                -n * z
            ).exp()

        start = 3 if pin else 2
        rem = c6 * low**-6 * harmonics(6, z.lower(), start=start, weight=2)
        rem += 2 * c3 * harmonics(3, z.lower(), start=start, weight=2)
        value = 16 * (amp(1) - rem) / (a * y**5)
        if (not pin or amp(2) > 0) and value > (arb(21) / 64 if pin else 1):
            count += 1
            continue
        require(depth < 32, "phase subdivision")
        if depth % 2 == 0:
            mid = (low + high) / 2
            queue.extend(
                [
                    (left, right, low, mid, depth + 1),
                    (left, right, mid, high, depth + 1),
                ]
            )
        else:
            mid = (left + right) / 2
            queue.extend(
                [(left, mid, low, high, depth + 1), (mid, right, low, high, depth + 1)]
            )
    print(f"nearest {'aligned' if pin else 'staggered'} phase: {count} boxes")


def W(a, y, half):
    total = arb(0)
    z = 2 * arb.pi() * y / a
    for p, m in ((3, -2), (6, 1)):
        P = polynomials(p)[0]
        value = arb(1)
        for l in range(1, 32):
            value += (
                2 * (-1 if half and l % 2 else 1) * evaluate(P, l * z) * (-l * z).exp()
            )
        value += arb(0, 2 * harmonics(p, z, "value", 32))
        total += m * C(p) / (a * y ** (2 * p - 1)) * value
    return total


def trial():
    a, b, _ = triangle()
    h = arb(49) / 50

    def pair(y):
        t = ((a / 2) ** 2 + y**2) ** -3
        return t * t - 2 * t

    require(b < h and pair(b) < pair(h), "first row path")
    require(
        arb(13) / 16 < b < arb(29) / 32 and arb(15) / 16 < a < arb(65) / 64,
        "triangle in box",
    )
    r3 = (h - b) * tail(3, a, a, b, "y") + tail(3, a, a, b, "xx", weight=1) / 8
    for aligned in (False, True):
        estimate = W(a, h, not aligned) - W(a, b, True)
        estimate += 2 * (W(a, b + h, aligned) - W(a, 2 * b, False))
        estimate += r3
        check(
            estimate,
            "0.742" if aligned else "0.505",
            "trial " + ("aligned" if aligned else "staggered"),
        )


if __name__ == "__main__":
    ctx.prec = 192
    constants()
    distant_rows()
    phase(False)
    phase(True)
    trial()
