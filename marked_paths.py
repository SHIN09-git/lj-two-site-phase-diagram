"""Compute a minimum-barrier word for a marked triangular endpoint.

No numerical optimization. The classification uses exact integers. Optionally
sample a path by transporting the generators from barrier_paths.csv.
"""

import argparse
import csv
import math
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ENERGY = (-3.3821234786110663, -3.016317328926759, -2.6704427859508542)


@dataclass(frozen=True)
class Mark:
    a: int = 1
    b: int = 0
    c: int = 0
    d: int = 1
    m: int = 0
    n: int = 0

    def __post_init__(self):
        if not all(
            isinstance(k, int) for k in (self.a, self.b, self.c, self.d, self.m, self.n)
        ):
            raise ValueError("all mark entries must be integers")
        if self.a * self.d - self.b * self.c != 1:
            raise ValueError("expected ad-bc=1")

    def __matmul__(self, y):
        x = self
        return Mark(
            x.a * y.a + x.b * y.c,
            x.a * y.b + x.b * y.d,
            x.c * y.a + x.d * y.c,
            x.c * y.b + x.d * y.d,
            x.m + x.a * y.m - x.b * y.n,
            x.n - x.c * y.m + x.d * y.n,
        )

    def inverse(self):
        return Mark(
            self.d,
            -self.b,
            -self.c,
            self.a,
            -self.d * self.m - self.b * self.n,
            -self.c * self.m - self.a * self.n,
        )

    def key(self):
        # Re z and Im z / sqrt(3) share the positive denominator in slot 2.
        # The last two entries are twice the lifted u,v coordinates.
        return (
            3 * self.a * self.c + self.b * self.d,
            3 * self.c**2 + self.d**2,
            self.a - self.b + 2 * self.m,
            self.d - self.c + 2 * self.n,
        )

    def act(self, p):
        z, u, v, scale, energy = p
        w = self.c * z + self.d
        return (
            (self.a * z + self.b) / w,
            self.a * u - self.b * v + self.m,
            -self.c * u + self.d * v + self.n,
            scale * abs(w),
            energy,
        )


I = Mark()
T = Mark(b=1)
R = Mark(0, -1, 1, 0, 0, 1)
X = Mark(m=1)
Y = Mark(n=1)
STEPS = {"T": T, "R": R, "X": X, "Y": Y}


def power(g, k):
    if k < 0:
        g, k = g.inverse(), -k
    ans = I
    while k:
        if k & 1:
            ans = ans @ g
        g = g @ g
        k >>= 1
    return ans


def multiply(word):
    ans = I
    for letter, k in word:
        ans = ans @ power(STEPS[letter], k)
    return ans


def reduce_loop(directions):
    opposite = {"E": "W", "W": "E", "N": "S", "S": "N"}
    stack = []
    for letter in directions.upper():
        if letter not in opposite:
            raise ValueError("a grid loop uses E,W,N,S")
        if stack and stack[-1] == opposite[letter]:
            stack.pop()
        else:
            stack.append(letter)
    table = {"E": ("X", 1), "W": ("X", -1), "N": ("Y", 1), "S": ("Y", -1)}
    loop = [table[ch] for ch in stack]
    if multiply(loop) != I:
        raise ValueError("the grid loop must close")
    return loop


def factor(g):
    # Eliminate c by left Euclidean steps R T^(-q).
    a, b, c, d = g.a, g.b, g.c, g.d
    word = []
    while c:
        q = a // c
        if q:
            word.append(("T", q))
        word.append(("R", -1))
        a, b, c, d = -c, -d, a - q * c, b - q * d
    if a == -1:
        word.append(("R", 2))
    if b:
        word.append(("T", a * b))
    residual = g @ multiply(word).inverse()
    if (residual.a, residual.b, residual.c, residual.d) != (1, 0, 0, 1):
        raise ArithmeticError("basis reduction")
    return [(l, k) for l, k in (("X", residual.m), ("Y", residual.n)) if k] + word


def combine(word):
    result = []
    for letter, k in word:
        if result and result[-1][0] == letter:
            k += result.pop()[1]
        if k:
            result.append((letter, k))
    return result


def classify(g, loop=""):
    """Class specified by a grid loop preceding the canonical joining path."""
    k, den, u2, v2 = g.key()
    path = reduce_loop(loop)
    if den == 1 and v2 == 1:
        if (u2 - 1 + k) % 2:
            raise ArithmeticError("lift parity")
        m = (u2 - 1 + k) // 2
        tail = [(l, count) for l, count in (("X", m), ("T", k)) if count]
        level = 2 if path else int(bool(tail))
    else:
        tail = factor(g)
        level = 2
    word = combine(path + tail)
    if multiply(word).key() != g.key():
        raise ArithmeticError("endpoint reconstruction")
    return level, word


def generators():
    one = []
    turn = []
    with (ROOT / "barrier_paths.csv").open(encoding="ascii") as f:
        for entry in csv.DictReader(f):
            t, h, u, v, scale, energy = (
                float(entry[k]) for k in ("tau", "H", "u", "v", "a", "energy")
            )
            if entry["path"] == "bravais":
                # Diagonal basis of the rhombus, keeping the first diagonal
                # throughout (no switch of marked axes at the square).
                x = (t - 1) / 2
                new = math.sqrt((1 - x) / (1 + x))
                turn.append(
                    (1j * new, 0.5, 0.5, scale * math.sqrt(2 * (1 + x)), energy)
                )
            else:
                one.append((complex(t, h), u, v, scale, energy))
    one = one[: len(one) // 2 + 1]
    # Follow the reflected one-period path, return on X times the original.
    across = [(z, 1 - u, 1 - v, a, e) for z, u, v, a, e in one]
    across += [X.act(p) for p in reversed(one[:-1])]
    # R^(-1) X R translates v by +1.
    upward = [R.inverse().act(p) for p in reversed(turn)]
    upward += [R.inverse().act(p) for p in across[1:]]
    upward += [(R.inverse() @ X).act(p) for p in turn[1:]]
    return {"T": one, "R": turn, "X": across, "Y": upward}


def samples(word, paths):
    if not word:
        yield paths["T"][0]
        return
    g = I
    first = True
    for letter, k in word:
        step = STEPS[letter]
        pts = paths[letter]
        if k < 0:
            step = step.inverse()
            pts = [step.act(p) for p in reversed(pts)]
        for _ in range(abs(k)):
            for p in pts if first else pts[1:]:
                yield g.act(p)
            first = False
            g = g @ step


def write_path(path, word):
    with path.open("w", encoding="ascii", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["tau", "H", "u", "v", "a", "energy", "above_triangle"])
        for z, u, v, scale, en in samples(word, generators()):
            out.writerow([z.real, z.imag, u, v, scale, en, en - ENERGY[0]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in "abcdmn":
        parser.add_argument(name, type=int)
    parser.add_argument(
        "--loop", default="", help="additional closed grid walk, e.g. ENWS"
    )
    parser.add_argument(
        "--csv",
        type=Path,
        help="write an illustrative path, cost proportional to word length",
    )
    args = parser.parse_args()
    g = Mark(*(getattr(args, key) for key in "abcdmn"))
    level, word = classify(g, args.loop)
    print("peak", ENERGY[level], "barrier", ENERGY[level] - ENERGY[0])
    print("word", " ".join(f"{l}^{k}" for l, k in word) or "identity")
    if args.csv:
        write_path(args.csv, word)


if __name__ == "__main__":
    main()
