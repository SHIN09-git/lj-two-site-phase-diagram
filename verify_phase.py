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
    if name in ("phase_exterior", "phase_radial", "stacking_low", "wells") and (
        len(lines) != 2 or lines[1].split(",")[:2] != [str(args[0]), str(args[2])]
    ):
        raise RuntimeError(f"invalid result for {name} {args}")
    if name == "stacking" and (
        len(lines) != 2 or lines[1].split(",")[0] != str(args[0])
    ):
        raise RuntimeError(f"incomplete stacking check {args}")
    return lines


def work(name):
    if name == "stacking":
        return [(j, j + 1) for j in range(11)]
    shape = {
        "phase_exterior": (18, 8),
        "phase_radial": (21, 5),
        "stacking_low": (28, 8),
        "wells": (50, 8),
    }.get(name)
    if shape:
        return [(j, j + 1, i, i + 1) for j in range(shape[0]) for i in range(shape[1])]
    return [()]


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
        if name.startswith(("phase_", "gap_")) or name in (
            "inverse",
            "stacking",
            "stacking_low",
            "wells",
            "shape_axes",
            "barrier",
        ):
            saved = (ROOT / (name + ".csv")).read_text(encoding="ascii").splitlines()
            records = list(csv.reader(all_lines))
            if len(records) != len(saved) or any(
                len(z) != len(records[0]) for z in records
            ):
                raise RuntimeError("missing or malformed rows in " + name)
            print(
                name,
                "same subdivision counts"
                if saved == all_lines
                else "different subdivision counts; inspect build/ (all subchecks completed)",
            )
            suffix = ".csv"
        else:
            suffix = ".txt"
        (BUILD / (name + suffix)).write_bytes(
            ("\n".join(all_lines) + "\n").encode("ascii")
        )
    print("All selected C++ interval checks completed.")


if __name__ == "__main__":
    main()
