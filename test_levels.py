"""Check the labels under common changes of coordinates and the Arb row sums."""

from fractions import Fraction as Q
from random import Random

from flint import arb, ctx

from gap_points import energy as centered
from levels import ball, critical, energy, gate, labels, minimax, point, reduce_shape
from marked_paths import I, Mark, R, T, X, Y
from stacking_points import evaluate_end


def require(condition):
    if not condition:
        raise AssertionError("level check")


def change(p, g):
    t, h, u, v = p.tau, p.h, p.u, p.v
    x, y = g.a * t + g.b, g.c * t + g.d
    den = y * y + g.c**2 * h * h
    return point(
        (x * y + g.a * g.c * h * h) / den,
        h / den,
        g.a * u - g.b * v + g.m,
        -g.c * u + g.d * v + g.n,
    )


def run():
    ctx.prec = 224
    base = point(0, "1.73", ".5", ".5")
    cases = [(I, 0), (T, 1), (R, 2), (X, 1), (Y, 2), (T @ T @ X, 1), (R @ R, 0)]
    for g, index in cases:
        q = change(base, g)
        require(gate(base, q) == index)
        m = minimax(base, q)
        require(m["start"].overlaps(m["end"]))
        expect = m["start"] if not index else critical(index, ctx.prec)
        require(m["peak"].overlaps(expect))
    require(labels(point(0, 1, ".5", ".5")) == (None, None))
    require(labels(point(".5", "1.87", ".26", ".47"))[1] is None)
    require(labels(point(0, "1.5", ".5", 0)) == (None, None))
    require(labels(point(0, "1.5", 0, ".5"))[1] is None)
    for h, t in [("1", 0), ("0.867", "0.5"), ("1.85", "0.25649"), ("2.15", ".49")]:
        p = point(t, h, ".5", ".5")
        require(energy(p).overlaps(centered(ball(p.h), ball(p.tau))))
    for h, d in [("1.87", ".87724"), ("2.155", ".98")]:
        for half in (0, 1):
            tau = Q(half, 2)
            v = Q(d) / Q(h)
            p = point(tau, h, Q(1, 2) - tau * v, v)
            require(energy(p).overlaps(evaluate_end(arb(h), arb(d), half)[0]))
    rng = Random(21)
    pts = [
        point("0.25", "0.01", ".1", 0),
        point(0, 1000, 0, ".5"),
        point("-.375", 1, "1e-25", "2e-25"),
    ]
    for _ in range(32):
        pts.append(
            point(
                Q(rng.randint(-32, 32), 7),
                Q(rng.randint(1, 37), 11),
                Q(rng.randint(1, 12), 13),
                Q(rng.randint(-24, 24), 17),
            )
        )
    for i, p in enumerate(pts):
        r, g = reduce_shape(p)
        require(change(p, g) == r)
        require(-Q(1, 2) <= r.tau < Q(1, 2) and r.tau**2 + r.h**2 >= 1)
        require(energy(p).is_finite())
        q = pts[(i + 1) % len(pts)]
        for m in [T, R, X, Y, Mark(5, 2, 7, 3, 1, -3)]:
            require(gate(p, q) == gate(change(p, m), change(q, m)))
        require(energy(p).overlaps(energy(change(p, R @ T @ X))))
    print(
        "checked",
        len(cases),
        "marked pairs, 4 boundary cases, 8 independent energies,",
        len(pts),
        "reductions",
    )


if __name__ == "__main__":
    run()
