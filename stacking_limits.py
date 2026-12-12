"""Arb enclosures for the algebraic and exponentially small long-cell terms."""

from flint import arb, ctx

from shape_limits import isolated


def terms():
    d, e, t, u, kx, ky, _ = isolated()
    alpha, da = t[0] / u[0], -t[1] / u[0]
    pi = arb.pi()
    c = 3 * pi / 8
    a5 = 4 * c * arb(5).zeta()
    a7 = 30 * c * arb(7).zeta()
    a9 = 140 * c * arb(9).zeta()
    sh, ch = (2 * pi * d).sinh(), (2 * pi * d).cosh()
    b0 = 2 * pi**3 * alpha * (ch - 1)
    p0 = 4 * pi**4 * alpha * sh / kx
    return {
        "d_inf": d,
        "E_inf": e,
        "E5": alpha * a5,
        "E7": alpha * a7 * d**2,
        "E9": alpha * a9 * d**4,
        "E10": a5**2 / 2 * (1 / u[0] + da**2 / ky),
        "d5": da * a5 / ky,
        "d7": a7 * (da * d**2 + 2 * alpha * d) / ky,
        "B0": b0,
        "B1": b0 * (3 / (2 * pi) + 3 * d * sh / (ch - 1)),
        "P0": p0,
        "P1": p0 * (3 / (2 * pi) + 3 * d * ch / sh),
        "D0": 2 * pi**3 * (da * (ch - 1) + 2 * pi * alpha * sh) / ky,
    }


def main():
    ctx.prec = 192
    for name, x in terms().items():
        if not (x < 0 if name == "E_inf" else x > 0):
            raise ArithmeticError("unknown sign of " + name)
        print(name, x.str(20))


if __name__ == "__main__":
    main()
