"""Tests of the continuous polygon and integer trial-scale checks."""

from fractions import Fraction
from itertools import pairwise
from math import gcd
from pathlib import Path
from random import Random
from unittest import TestCase, main

from loop_upper import prove
from loop_words import (
    HALF,
    ONE,
    Collision,
    Q,
    S,
    classify,
    events,
    grid_walk,
    load,
    possible,
    shape_walk,
    vertices,
)

ROOT = Path(__file__).resolve().parent
SHAPE = vertices(load(ROOT / "loop_shape.csv"))
PHASE = vertices(load(ROOT / "loop_phase.csv"))
h = HALF


def path_variants(loop):
    yield loop[::-1]
    yield loop[2:] + loop[1:3]
    yield tuple((t + 7, H, u - 7 * v + 9, v - 4) for t, H, u, v in loop)
    yield tuple((-t, H, -u, v) for t, H, u, v in loop)
    yield tuple((t, H, -u, -v) for t, H, u, v in loop)
    out = []
    for a, b in pairwise(loop):
        out.extend([a, tuple((x + 2 * y) / 3 for x, y in zip(a, b))])
    yield out + [loop[-1]]


class TestWalks(TestCase):
    def test_examples(self):
        for p, gate, n in [(SHAPE, "honeycomb", 4), (PHASE, "square", 5)]:
            for curve in (p, *path_variants(p)):
                u = classify(curve)
                self.assertEqual(u.gate, gate)
                self.assertEqual(len(u.reduced), n)
            self.assertEqual(
                classify(p + p[-2::-1]).gate, "none" if p == PHASE else "square"
            )

    def test_collision(self):
        for w in [[(h, h), (-h, -h)], [(h, h), (0, 0)], [(0, h), (0, -h)]]:
            with self.assertRaises(Collision):
                classify([(0, 2, *v) for v in [*w, w[0]]])
        p = [(0, 2, h, h), (0, 2, -h, h), (0, 2, h, h)]
        # Crosses V, not an atom collision. The phase test is inapplicable.
        self.assertEqual(classify(p).graph, "shortest directions")
        self.assertEqual(classify(p).gate, "square")

    def test_singularity_inside(self):
        # Exact triple tie at the irrational height sqrt(3)/2.
        p = (h, Q(4, 5), Q(1, 3), Q(1, 3))
        q = (h, 1, Q(1, 3), Q(1, 3))
        self.assertEqual(classify([p, q, p]).graph, "shape test unavailable")
        # Here the whole segment lies on the two-way tie.
        a, b = (0, 1, h, h), (0, 1, Q(1, 5), Q(1, 5))
        self.assertEqual(classify([a, b, a]).gate, "square")
        # A tie at an isolated interior point, touched but not crossed.
        a, b = (-h / 2, 1, h, h), (h / 2, 1, h, h)
        self.assertEqual(classify([a, b, a]).gate, "square")

    def test_polynomials(self):
        p = (S * 2 - 1) ** 2
        q = S**2 * 2 - 1
        # Zero polynomial, repeated root, shared irrational root, endpoint root.
        result = list(events([S * 0, p, q, S * q, S - 1]))
        self.assertEqual(len(result), 7)
        self.assertEqual(result[2], [0, 0, -1, -1, -1])
        self.assertEqual(result[4], [0, 1, 0, 0, -1])
        self.assertIsNone(grid_walk([(q, S * q, ONE)]))
        self.assertEqual(len(grid_walk([(p * Q(1, 2), ONE * h, ONE)])), 1)
        # Positive denominator, negative Bernstein coefficients on the initial segment.
        d = (S * 2 - 1) ** 2 + Q(1, 20)
        self.assertEqual(len(grid_walk([(ONE * h, d * h, d)])), 1)

    def test_commutator(self):
        a = [(h, h), (-h, h), (-h, -h), (h, -h), (h, h)]
        b = [(h, h), (h, -h), (3 * h, -h), (3 * h, h), (h, h)]
        word = a + b[1:] + a[-2::-1] + b[-2::-1]
        self.assertEqual(classify([(0, 2, x, y) for x, y in word]).gate, "impossible")
        lift = [(x - z, 2, (x + z) / 2, h) for x, z in word]
        self.assertEqual(classify(lift).gate, "square")
        self.assertGreater(len(classify(lift).reduced), 1)
        self.assertEqual(classify(lift + lift[::-1]).gate, "none")

    def test_nearest(self):
        rng = Random(20261212)
        for _ in range(30):
            pts = [
                (Q(rng.randrange(-16, 17), 8), Q(rng.randrange(3, 20), 8), h, h)
                for j in range(2)
            ]
            stack = [tuple(pts)]
            while stack:
                p, q = stack.pop()
                out = possible(p, q)
                if out is None:
                    mid = tuple((x + y) / 2 for x, y in zip(p, q))
                    stack.extend([(p, mid), (mid, q)])
                    continue
                for j in (0, 1, 2, 3):
                    t, H = tuple(((3 - j) * x + j * y) / 3 for x, y in zip(p, q))[:2]
                    lengths = {
                        (d, c): (c * t + d) ** 2 + (c * H) ** 2
                        for d in range(8)
                        for c in range(-3, 4)
                        if (d, c) > (0, 0) and gcd(d, c) == 1
                    }
                    best = min(lengths.values())
                    self.assertTrue(
                        {k for k, v in lengths.items() if v == best} <= set(out)
                    )

    def test_long_relabeling(self):
        # Represent a tiny loop in a chart whose shortest direction has large coefficients.
        a = (Q(355, 113), Q(1, 100000), h, Q(1, 7))
        b = (a[0], a[1], h + Q(1, 100000), Q(1, 7))
        self.assertEqual(len(shape_walk([a, b, a])), 1)
        self.assertEqual(classify([a, b, a]).gate, "none")

    def test_validation(self):
        with self.assertRaises(TypeError):
            classify([(0, 1, 0.5, 1)] * 2)
        for curve in [PHASE[:-1], [(0, 0, h, h)] * 2, [(0, 1, h, h)]]:
            with self.assertRaises(ValueError):
                classify(curve)


class TestBounds(TestCase):
    def test_trial_scales(self):
        for pts, level, radius in [(PHASE, "-2.818", 8), (SHAPE, "-2.647", 5)]:
            result, n, pairs, depth = prove(pts, level, radius)
            self.assertLessEqual(result, Fraction(level))
            self.assertTrue(n > len(pts) and pairs > n and depth > 0)

    def test_inconclusive(self):
        with self.assertRaises(ArithmeticError):
            prove(PHASE, "-4", max_depth=2)
        with self.assertRaises(ArithmeticError):
            prove([(0, 2, h, h), (0, 2, -h, -h), (0, 2, h, h)], "-1", max_depth=3)


if __name__ == "__main__":
    main()
