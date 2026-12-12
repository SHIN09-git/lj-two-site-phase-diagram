"""Arb validation of the sharp energy separation of the two-shift region."""

from flint import arb, ctx

from phase_points import central, certify, interval, show, test


def energy(h, t):
    T, U = [central(h, t, p)[0][0] for p in (3, 6)]
    return -T * T / (2 * U)


def lagrange(h, t):
    a, ah, at = central(h, t, 3, shear=True)
    b, bh, bt = central(h, t, 6, shear=True)
    x, y, z = [a[0] * b[i] - 2 * b[0] * a[i] for i in (1, 2, 3)]

    def parts(da, db):
        dx, dy, dz = [
            da[0] * b[i] + a[0] * db[i] - 2 * db[0] * a[i] - 2 * b[0] * da[i]
            for i in (1, 2, 3)
        ]
        return dx * z + x * dz - 2 * y * dy, a[0] * db[0] - 2 * b[0] * da[0]

    dt, wt = parts(at, bt)
    dh, wh = parts(ah, bh)
    return wh * dt - wt * dh


def run():
    ctx.prec = 192
    zero = arb(0)
    root3 = arb(3).sqrt()
    tri = energy(root3, zero)
    square = energy(arb(1), zero)
    coeff = (square - tri) / (root3 - 1) ** 2
    for name, x in (
        ("triangle", tri),
        ("square", square),
        ("square coefficient", coeff),
    ):
        print(name, x.str(23))
    if not (tri < arb("-3.38212") and 1 < coeff < arb("1.32802")):
        raise ArithmeticError("coercivity constants")
    for height in (arb(11) / 8, arb(2)):
        if not test(height, arb(3) / 16)[0] > 0:
            raise ArithmeticError("coarse shear gate")
    digits = 24

    def shear(h):
        return interval(
            certify("0.255727242316249145690", digits, lambda t: test(h, t)[0]), digits
        )

    def slope(h):
        return lagrange(h, shear(h))

    n = 19
    heights = certify("1.8163212963774616498", n, slope)
    hh = interval(heights, n)
    ts = [shear(arb(k) / 10**n) for k in heights]
    # g increases on this interval by the unique-turn certificate.
    tt = ts[0].union(ts[1])
    boundary = energy(hh, tt)
    if not boundary < arb(-25) / 8:
        raise ArithmeticError("inactive energy cutoff")
    print("minimizing height", show(heights, n))
    print("limiting shear", tt.str(21))
    print("limiting energy", boundary.str(20))
    print("separation", (boundary - tri).str(20))


if __name__ == "__main__":
    run()
