"""Independent Arb brackets of the phase boundary at rational heights."""

import argparse
import csv
from pathlib import Path

from flint import arb, ctx

from height_points import bracket
from phase_points import show, test

ROOT = Path(__file__).resolve().parent
TABLE = ROOT / "phase_boundary.csv"


def grid():
    # Eight decimal places. Add samples near the rectangle, where dt/dH diverges.
    return sorted(
        set(range(99_200_000, 213_810_000, 400_000))
        | {99_150_000, 100_000_000, 141_880_000, 185_234_686, 205_870_000, 213_671_875}
        | {213_840_521 - j * j for j in range(0, 481, 20)}
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--rebuild", action="store_true", help="regenerate the brackets by bisection"
    )
    args = parser.parse_args()
    ctx.prec = 192
    scale = 10**12
    if args.rebuild:
        rows = []
        for k in grid():
            h = arb(k) / 10**8

            def det(t, h=h):
                return test(h, t)[0]

            roots = bracket(det, 0, scale // 2, scale)
            rows.append((show([k], 8), *show(roots, 12).split()))
        with TABLE.open("w", encoding="ascii", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["H", "t_lo", "t_hi"])
            writer.writerows(rows)
    with TABLE.open(encoding="ascii") as f:
        rows = list(csv.DictReader(f))
    if [r["H"] for r in rows] != [show([k], 8) for k in grid()]:
        raise ArithmeticError("sample grid changed")
    for row in rows:
        h, t1, t2 = (arb(row[key]) for key in ("H", "t_lo", "t_hi"))
        if not (
            0 < t1 < t2 < arb("0.5")
            and t2 - t1 < arb("1.01e-12")
            and test(h, t1)[0] > 0 > test(h, t2)[0]
        ):
            raise ArithmeticError(row)
    print(f"{len(rows)} brackets checked.")


if __name__ == "__main__":
    main()
