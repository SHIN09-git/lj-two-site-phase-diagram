"""Repeat certified constants, phase-curve brackets and path calculator tests."""

import subprocess
import sys
from importlib.metadata import version
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = (
    "height_points",
    "phase_points",
    "phase_boundary",
    "phase_model",
    "phase_measure",
    "phase_geometry",
    "angle_rare",
    "angle_limsup",
    "angle_rules",
    "angle_periods",
    "angle_dimension",
    "angle_bridges",
    "gap_points",
    "shape_limits",
    "stacking_limits",
    "stacking_points",
    "shape_points",
    "test_marked_paths",
    "test_levels",
)


def run():
    print(
        "Python",
        sys.version.split()[0],
        "python-flint",
        version("python-flint"),
        flush=True,
    )
    for name in SCRIPTS:
        print("\nRunning", name, flush=True)
        subprocess.run(
            [sys.executable, "-B", str(ROOT / (name + ".py"))], cwd=ROOT, check=True
        )
    print("\nAll selected scalar checks and calculator tests completed.")


if __name__ == "__main__":
    run()
