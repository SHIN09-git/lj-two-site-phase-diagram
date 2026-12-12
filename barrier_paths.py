"""Sample the two attaining paths from BARRIER.md. Illustrations, not certificates."""

import csv
from pathlib import Path

import numpy as np
from scipy.special import zeta

ROOT = Path(__file__).resolve().parent
BASE = -3.3821234786110663
SQUARE = -2.6704427859508542
MIDDLE = -3.016317328926759
HZ = 1.870005723490881785
DZ = 0.87724213659464567
H0 = np.sqrt(3.0)
STEP = 120
PI = np.pi
K = np.arange(1, 11)[None, :]
N = np.arange(-4, 5)[:, None]


def coefficients(p):
    """Q, and the polynomials for two distance derivatives of the harmonic."""
    a = np.array(
        [1.0, 1.0, 1.0 / 3]
        if p == 3
        else [1.0, 1.0, 4.0 / 9, 1.0 / 9, 1.0 / 63, 1.0 / 945]
    )
    ans = [a]
    for i in range(2):
        s = 2 * p - 1 + i
        a = np.r_[(np.arange(len(a)) - s) * a, 0.0] - np.r_[0.0, a]
        ans.append(a)
    return ans


POLY = {p: coefficients(p) for p in (3, 6)}


def lattice_sum(p, t, h, x, d):
    """Return S_p and its Cartesian shift gradient and Hessian."""
    if not (0.8 < d < h - 0.8 and h > 1.7):
        raise ValueError("this fast sampler assumes two separated rows")
    s = 2 * p - 1
    c = PI * (3.0 / 8 if p == 3 else 63.0 / 256)
    f = d / h
    dc = 2 * zeta(2 * p, 1) + c / h**s * (2 * zeta(s, 1) + zeta(s, f) + zeta(s, 1 - f))
    dy = c * s / h ** (s + 1) * (zeta(s + 1, 1 - f) - zeta(s + 1, f))
    ddy = c * s * (s + 1) / h ** (s + 2) * (zeta(s + 2, 1 - f) + zeta(s + 2, f))
    omega = 2 * PI * K

    def row_terms(y):
        z = y * omega
        amp = 2 * c * y ** (-s) * np.exp(-z)
        return [
            amp * np.polynomial.polynomial.polyval(z, poly) / y**j
            for j, poly in enumerate(POLY[p])
        ]

    # Positive background labels count double. Each displaced row counts once.
    n = N[N[:, 0] > 0, :]
    v0 = 2 * (row_terms(n * h)[0] * np.cos(omega * n * t)).sum()
    y = N * h + d
    a, b, r = row_terms(abs(y))
    angle = omega * (x + N * t)
    co, si = np.cos(angle), np.sin(angle)
    value = dc + v0 + (a * co).sum()
    qx = -(omega * si * a).sum()
    qy = dy + (np.sign(y) * co * b).sum()
    xx = -(omega**2 * co * a).sum()
    xy = -(np.sign(y) * omega * si * b).sum()
    yy = ddy + (co * r).sum()
    return value, np.array([qx, qy]), np.array([[xx, xy], [xy, yy]])


def objective(t, h, x, d):
    a, ag, ah = lattice_sum(3, t, h, x, d)
    b, bg, bh = lattice_sum(6, t, h, x, d)
    r = a / b
    gradient = r * (r * bg / 2 - ag)
    w = ag - r * bg
    hessian = r * (r * bh / 2 - ah) - np.outer(w, w) / b
    return -a * r / 2, gradient, hessian, r ** (-1 / 6)


def quarter():
    # Start at the independently enclosed saddle and follow the lower well.
    x, d = 0.5, DZ
    out = []
    for i in range(STEP, -1, -1):
        t = i / (2 * STEP)
        center = np.array([(1 + t) / 2, HZ / 2])
        if np.linalg.eigvalsh(objective(t, HZ, *center)[2])[0] >= 0:
            x, d = center
        else:
            for _ in range(40):
                _, g, hess, _ = objective(t, HZ, x, d)
                if np.linalg.norm(g) < 3e-12:
                    break
                x, d = np.array([x, d]) - np.linalg.solve(hess, g)
            if not d < HZ / 2 - 1.0e-7:
                raise ArithmeticError("left lower branch")
        v = d / HZ
        out.append((t, HZ, x - t * v, v))
    return out[::-1]


def one_period():
    up = [(0.0, h, 0.5, 0.5) for h in np.linspace(H0, HZ, 16, endpoint=False)]
    part = quarter()
    back = [(1 - t, h, 1 - u - v, v) for t, h, u, v in part[-2::-1]]
    down = [(1.0, h, 0.0, 0.5) for _, h, _, _ in up[::-1]]
    return up + part + back + down


def full_paths():
    first = one_period()
    second = [(t + 1, h, v - u, 1 - v) for t, h, u, v in first]
    if not np.allclose(first[-1], second[0], atol=1.0e-14, rtol=0):
        raise ArithmeticError("inconsistent lift")
    free = first + second[1:]
    locked = [
        (t, np.sqrt(4 - (t - 1) ** 2), 0.5, 0.5)
        for t in np.linspace(0.0, 2.0, 4 * STEP + 1)
    ]
    return {"bravais": locked, "two_site": free}


def sample():
    for name, points in full_paths().items():
        if not np.allclose(
            [points[0], points[-1]],
            [[0, H0, 0.5, 0.5], [2, H0, 0.5, 0.5]],
            atol=2e-14,
            rtol=0,
        ):
            raise ArithmeticError("endpoints")
        if abs(np.diff(np.array(points), axis=0)).max() > 0.05:
            raise ArithmeticError("jump in lift")
        peak = -np.inf
        for j, (t, h, u, v) in enumerate(points):
            x, d = u + t * v, h * v
            value, g, hess, scale = objective(t, h, x, d)
            if np.linalg.norm(g) > 1.0e-9:
                raise ArithmeticError("shift stationarity")
            if name == "two_site" and np.linalg.eigvalsh(hess)[0] < -1e-9:
                raise ArithmeticError("negative curvature")
            peak = max(peak, value)
            yield name, j, t, h, u, v, x, d, scale, value, value - BASE
        expected = SQUARE if name == "bravais" else MIDDLE
        if abs(peak - expected) > 1.0e-10:
            raise ArithmeticError("peak")
        print(name, len(points), "samples; maximum", peak, "barrier", peak - BASE)


def main():
    numbers = list(sample())
    with (ROOT / "barrier_paths.csv").open("w", encoding="ascii", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["path", "index", "tau", "H", "u", "v", "P", "d", "a", "energy", "above_triangle"])
        for name, j, *vals in numbers:
            out.writerow((name, j, *(format(x, ".13g") for x in vals)))


if __name__ == "__main__":
    main()
