"""Enclose the energies of all stationary shapes of the relaxed objective."""

from flint import arb, ctx

from gap_points import energy
from phase_points import certify, interval, show
from stacking_points import endpoint


def middle(h):
    return endpoint(h, 1, initial="0.8772421366")


def run():
    ctx.prec = 224
    digits = 18
    bounds = certify("1.8700057234", digits, lambda h: middle(h)[5], -1)
    h = interval(bounds, digits)
    v = middle(h)
    tri = energy(arb(3).sqrt(), arb(0))
    high = energy(arb(547) / 256, arb(0))
    square = energy(arb(1), arb(0))
    honey = 196 * tri / 365
    if not (tri < v[0] < -3 < square < -2 < honey and high > -3 and v[4] < 0):
        raise ArithmeticError("ordering or transverse derivative")
    print("saddle H", show(bounds, digits))
    for label, x in (
        ("triangle", tri),
        ("f(0,547/256)", high),
        ("square", square),
        ("honeycomb", honey),
        ("saddle energy", v[0]),
        ("saddle minus triangle", v[0] - tri),
        ("saddle P", arb(1) / 2),
        ("saddle d", v[7]),
        ("saddle u", (1 - v[7] / h) / 2),
        ("saddle v", v[7] / h),
        ("saddle scale", v[6]),
        ("saddle f_tt", v[4]),
        ("square minus triangle", square - tri),
        ("barrier saving", square - v[0]),
        ("percent", 100 * (square - v[0]) / (square - tri)),
    ):
        print(label, x.str(17))


if __name__ == "__main__":
    run()
