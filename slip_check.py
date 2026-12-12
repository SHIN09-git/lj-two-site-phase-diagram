"""Two independent checks for the periodic row energy and its derivatives."""

from flint import arb, ctx

from shape_points import certify, energy, interval, middle
from slip_bounds import require
from slip_values import Series, certified, gradients, seeds


def crosscheck(series):
    h = interval(certify("1.8700057234", 19, lambda t: middle(t)[5], -1), 19)
    v = middle(h)
    n, a, y = next(seeds())
    e, r = certified(series, a, y)
    width = a + arb(0, r)
    y0, y1 = (t + arb(0, r) for t in y)
    require(n == 2 and width.overlaps(v[6]), "width")
    require(((y0 + y1) / width).overlaps(h), "height")
    require((y1 / width).overlaps(v[7]), "shift")
    require((e / 2).overlaps(v[0] - energy(arb(3).sqrt(), arb(0))), "barrier")
    print("Two-site comparison passed: width, height, shift, barrier.")


def differentiations(series):
    # Test the scatter of both full turns and partial arcs without reflection.
    eps = arb("1e-22")
    for n in (2, 3, 4, 7):
        point = [arb("0.982"), arb("0.974")] + [
            arb("0.846") + i * arb(".004") for i in range(n - 1)
        ]
        base, da, dy = gradients(series, point[0], point[1:])
        for i, exact in enumerate([da, *dy]):
            for sign in (-1, 1):
                p = point.copy()
                p[i] += sign * eps
                v = gradients(series, p[0], p[1:])[0]
                gap = (v - base) / eps - sign * exact
                require(0 < gap < arb("1e-18"), f"secant N={n}, i={i}")
        print(f"N={n}: all partials strictly between the two secant bounds.")
    for n, a, y in seeds():
        if n > 6:
            break
        u = gradients(series, a, y)
        v = gradients(series, a, [h + arb(0) for h in y])
        require(
            all(
                x.overlaps(z)
                for x, z in zip([u[0], u[1], *u[2]], [v[0], v[1], *v[2]], strict=True)
            ),
            "reflection",
        )
    print("With and without reflection: N=2 through 6 passed.")


if __name__ == "__main__":
    ctx.prec = 208
    f = Series()
    crosscheck(f)
    differentiations(f)
