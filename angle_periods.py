"""Classify the small-angle behavior of an eventually periodic length ratio.
Input: the repeating part of the regular continued fraction, in order.
A finite nonperiodic prefix does not affect either alternative.
"""

import csv
from collections import Counter
from functools import cache
from pathlib import Path

RULES = Path(__file__).resolve().parent / "angle_rules.csv"


@cache
def bans():
    result = {}
    with RULES.open(encoding="ascii") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        w = tuple(map(int, r["large_digits"].split()))
        if not (2 <= len(w) <= 44 and len(w) % 2 == 0 and all(5 <= v <= 27 for v in w)):
            raise ValueError("rule alphabet")
        if w in result or r["test"] not in ("third", "edge"):
            raise ValueError("invalid rule")
        result[w] = result[w[::-1]] = r["test"]
    if len(rows) != 7732 or len(result) != 15449:
        raise ValueError("rule count")
    return result


def windows(period, width):
    n = len(period)
    buf = period * (2 + width // n)
    for i in range(n):
        yield buf[i : i + width]


def obstruction(big):
    for a in big:
        if a not in range(5, 28):
            return ("alphabet", (a,))
    table = bans()
    for k in range(2, 45, 2):
        for w in windows(big, k):
            if w in table:
                return (table[w], w)
    return None


def test_period(word):
    """Return None for eventual splitting. Otherwise give a reason for recurrence."""
    w = tuple(word)
    if not w or any(not isinstance(a, int) or a <= 0 for a in w):
        raise ValueError("expected a nonempty period of positive integers")
    if any((a == 1) == (b == 1) for a, b in windows(w, 2)):
        return ("alternation", ())
    return obstruction(tuple(x for x in w if x != 1))


def expand(big):
    return tuple(x for a in big for x in (a, 1))


COMMON = (
    6,
    17,
    8,
    9,
    8,
    8,
    16,
    7,
    7,
    10,
    8,
    13,
    13,
    5,
    8,
    5,
    8,
    11,
    9,
    7,
    8,
    18,
    7,
    8,
    12,
    7,
    6,
    19,
    6,
    8,
    17,
    6,
    12,
    10,
    8,
    14,
    5,
    8,
    11,
    14,
    9,
    12,
)
A = COMMON + (5, 13)
B = COMMON + (6, 6)
C = COMMON + (5, 8)
STAYS = A + C + B
RETURNS = A + B + C


def same(short, long, maxk):
    for k in range(1, maxk + 1):
        if Counter(windows(short, k)) != Counter(windows(long, k)):
            raise ArithmeticError("wrong cyclic statistics", k)


def self_test():
    if len(COMMON) != 42 or len(STAYS) != 132 or len(RETURNS) != 132:
        raise ArithmeticError("length")
    same(STAYS, RETURNS, 43)
    same(expand(STAYS), expand(RETURNS), 86)
    if obstruction(STAYS) or obstruction(RETURNS) != ("third", (13, *COMMON, 6)):
        raise ArithmeticError("witness")
    for period, recurs in [
        (expand(RETURNS), True),
        (expand(STAYS), False),
        ((1,), True),
        ((3, 1), True),
    ]:
        for w in [period, period[::-1], period[1:] + period[:1], period * 2]:
            if bool(test_period(w)) != recurs:
                raise ArithmeticError("period")
    if [k for k in range(1, 32) if not test_period((k, 1))] != list(range(6, 14)):
        raise ArithmeticError("constant digits")
    if any(all(6 <= v <= 13 for v in w) for w in bans()):
        raise ArithmeticError("safe alphabet")
    print("All mixtures of digits 6 to 13 pass when separated by ones.")
    print("The two 132-letter periods agree on every cyclic count through length 43.")
    print("Their full 264-digit periods agree on every cyclic count through length 86.")
    print("First obstruction in the returning period:", obstruction(RETURNS))


def main():
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("period", nargs="*", type=int)
    args = p.parse_args()
    if not args.period:
        self_test()
        return
    hit = test_period(args.period)
    if hit:
        print("Infinitely many open intervals of each phase.", hit)
    else:
        print("Exactly two optimal shifts at every sufficiently small positive angle.")


if __name__ == "__main__":
    main()
