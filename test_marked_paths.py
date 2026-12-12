"""Integer identities, endpoint lifts, path continuity, and numerical peak checks."""

from itertools import product
from math import isclose

from marked_paths import (
    ENERGY,
    STEPS,
    I,
    Mark,
    R,
    T,
    X,
    Y,
    classify,
    factor,
    generators,
    multiply,
    samples,
)


def require(check):
    if not check:
        raise AssertionError("marked path check")


def close(a, b):
    return abs(a - b) < 2.0e-9 * max(1.0, abs(a), abs(b))


def check_path(g, loop, expected, paths):
    level, word = classify(g, loop)
    require(level == expected)
    base = paths["T"][0]
    last = base
    peak = -10
    for point in samples(word, paths):
        z, u, v, a, en = point
        require(
            z.imag > 0 and a > 0 and 0.05 <= (abs(u - round(u)) + abs(v - round(v)))
        )
        require(max(abs(p - q) for p, q in zip(last[:3], point[:3])) < 0.11)
        peak = max(peak, en)
        last = point
    require(isclose(peak, ENERGY[expected], abs_tol=1.0e-10))
    require(all(close(x, y) for x, y in zip(last, g.act(base))))


def run():
    require(R.inverse() @ X @ R == Y)
    require((R @ R).key() == I.key())
    paths = generators()
    base = paths["T"][0]
    for letter, g in STEPS.items():
        points = paths[letter]
        for x, y in zip((points[0], points[-1]), (base, g.act(base))):
            require(all(close(p, q) for p, q in zip(x, y)))
        # Each X step stays in the horizontal strip; each Y step in the vertical one.
        if letter in ("X", "T"):
            require(all(0 < p[2] < 1 for p in points))
        if letter == "Y":
            require(all(0 < p[1] < 1 for p in points))
    cases = [
        (I, "", 0),
        (R @ R, "", 0),
        (I, "ENSW", 0),
        (T, "", 1),
        (X, "", 1),
        (T.inverse(), "", 1),
        (X.inverse(), "", 1),
        (X @ T @ T, "", 1),
        (R, "", 2),
        (R.inverse(), "", 2),
        (Y, "", 2),
        (Y.inverse(), "", 2),
        (I, "ENWS", 2),
        (T, "WSEN", 2),
        (T @ R, "", 2),
    ]
    for g, loop, level in cases:
        check_path(g, loop, level, paths)
    print("path cases", len(cases))
    counts = [0, 0, 0]
    for a, b, c, d in product(range(-5, 6), repeat=4):
        if a * d - b * c != 1:
            continue
        for m, n in product(range(-1, 2), repeat=2):
            g = Mark(a, b, c, d, m, n)
            require(g @ g.inverse() == I and g.inverse() @ g == I)
            require(multiply(factor(g)) == g)
            level, word = classify(g)
            require(multiply(word).key() == g.key())
            require(
                level
                == (
                    0 if g.key() == I.key() else (1 if c == 0 and d + 2 * n == 1 else 2)
                )
            )
            require(classify(g, "ENWS")[0] == 2)
            counts[level] += 1
    print("integer endpoint cases", sum(counts), counts)


if __name__ == "__main__":
    run()
