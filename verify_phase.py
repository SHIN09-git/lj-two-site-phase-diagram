"""Compile and run the global two-site phase-diagram interval checks."""

import argparse
import csv
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"
SOURCES = (
    "height_global",
    "height_center",
    "phase_curve",
    "phase_exterior",
    "phase_radial",
    "gap_global",
    "gap_curve",
    "inverse",
    "stacking",
    "stacking_low",
    "wells",
    "shape_axes",
    "barrier",
    "critical",
    "cycles",
    "sections",
    "distance",
)


def executable(name):
    return BUILD / (name + (".exe" if os.name == "nt" else ""))


def compile_one(cxx, name):
    src = ROOT / (name + ".cpp")
    if Path(cxx).name.lower() in ("cl", "cl.exe"):
        flags = [
            "/nologo",
            "/std:c++17",
            "/O2",
            "/EHsc",
            "/fp:strict",
            "/utf-8",
            "/Fe" + str(executable(name)),
            str(src),
        ]
    else:
        flags = [
            "-O2",
            "-std=c++17",
            "-fno-fast-math",
            "-ffp-contract=off",
            str(src),
            "-o",
            str(executable(name)),
        ]
    subprocess.run([cxx, *flags], cwd=BUILD, check=True)


def check_one(name, args):
    p = subprocess.run(
        [str(executable(name)), *map(str, args)],
        cwd=BUILD,
        stdout=subprocess.PIPE,
        encoding="ascii",
        check=True,
    )
    lines = p.stdout.strip().splitlines()
    if name == "height_global" and [s.split(",")[0] for s in lines[1:]] != [
        "anchor",
        "far",
        *map(str, range(16)),
    ]:
        raise RuntimeError("missing high-cell coverage")
    if name == "height_center" and (len(lines) != 9 or "tau=0.0625 " not in lines[-1]):
        raise RuntimeError("incomplete high-cell center check")
    if name in (
        "phase_exterior",
        "phase_radial",
        "stacking_low",
        "wells",
        "critical",
    ) and (len(lines) != 2 or lines[1].split(",")[:2] != [str(args[0]), str(args[2])]):
        raise RuntimeError(f"invalid result for {name} {args}")
    if name in ("stacking", "sections", "distance") and (
        len(lines) != 2 or lines[1].split(",")[0] != str(args[0])
    ):
        raise RuntimeError(f"incomplete {name} check {args}")
    return lines


def work(name):
    n = {"stacking": 11, "sections": 22, "distance": 8}.get(name)
    if n:
        return [(j, j + 1) for j in range(n)]
    shape = {
        "phase_exterior": (18, 8),
        "phase_radial": (21, 5),
        "stacking_low": (28, 8),
        "wells": (50, 8),
        "critical": (18, 8),
    }.get(name)
    if shape:
        return [(j, j + 1, i, i + 1) for j in range(shape[0]) for i in range(shape[1])]
    return [()]


def validate(name, output, saved):
    """Check input identifiers independently of subdivision counts."""
    if name == "height_center":
        return  # The last shear and length were checked in check_one.
    if name == "height_global" and not saved:
        raise RuntimeError("missing high-cell comparison data")
    keys = {
        "phase_curve": 2,
        "phase_exterior": 2,
        "phase_radial": 2,
        "gap_curve": 3,
        "stacking": 5,
        "stacking_low": 2,
        "wells": 2,
        "critical": 2,
    }.get(name, 1)
    rows = list(csv.reader(output))
    ref = list(csv.reader(saved))
    if len(rows) < 2 or len(rows) != len(ref) or rows[0] != ref[0]:
        raise RuntimeError("wrong header or row count in " + name)
    if any(len(r) != len(rows[0]) for r in rows):
        raise RuntimeError("malformed rows in " + name)
    ids = [tuple(r[:keys]) for r in rows[1:]]
    if len(set(ids)) != len(ids) or ids != [tuple(r[:keys]) for r in ref[1:]]:
        raise RuntimeError("missing or duplicated parameter boxes in " + name)
    for row in rows[1:]:
        counts = row[keys:11] if name == "stacking" else row[keys:]
        if not all(c.isascii() and c.isdigit() for c in counts) or not any(
            map(int, counts)
        ):
            raise RuntimeError("missing completion counts in " + name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=min(6, os.cpu_count() or 1))
    parser.add_argument("--cxx", default="cl" if os.name == "nt" else "c++")
    parser.add_argument(
        "--reuse", action="store_true", help="use existing binaries in build/"
    )
    parser.add_argument("--only", nargs="+", choices=SOURCES, default=SOURCES)
    args = parser.parse_args()
    if args.jobs < 1 or len(set(args.only)) != len(args.only):
        parser.error("jobs must be positive and each program selected at most once")
    BUILD.mkdir(exist_ok=True)
    if not args.reuse:
        cxx = shutil.which(args.cxx)
        if not cxx:
            parser.error(
                "compiler unavailable; on Windows use the VS x64 developer prompt"
            )
        for program in args.only:
            compile_one(cxx, program)
    results = {name: {} for name in args.only}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = {
            pool.submit(check_one, name, part): (name, part)
            for name in args.only
            for part in work(name)
        }
        for future in as_completed(tasks):
            name, part = tasks[future]
            results[name][part] = future.result()
            done = len(results[name])
            if done % 20 == 0 or done == len(work(name)):
                print(f"{name}  {done}/{len(work(name))}", flush=True)
    for name in args.only:
        parts = work(name)
        all_lines = results[name][parts[0]][:1]
        for part in parts:
            all_lines.extend(results[name][part][1:])
        suffix = ".txt" if name.startswith("height_") else ".csv"
        saved = (ROOT / (name + suffix)).read_text(encoding="ascii").splitlines()
        validate(name, all_lines, saved)
        print(
            name,
            "same subdivision counts"
            if saved == all_lines
            else "different output; inspect build/ (all subchecks completed)",
        )
        (BUILD / (name + suffix)).write_bytes(
            ("\n".join(all_lines) + "\n").encode("ascii")
        )
    print("All selected C++ interval checks completed.")


if __name__ == "__main__":
    main()
