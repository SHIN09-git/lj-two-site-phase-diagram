"""Plot the two fractional positions and the isolated double-row limit."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager


def branch_point(k, point):
    n, m = (a.ravel() for a in np.mgrid[-32:33, -32:33])
    x0, y0 = m + n / 6, n / k
    q = x0**2 + y0**2
    bg = q[q > 0] ** -3
    tb, ub = bg.sum(), bg @ bg
    for _ in range(18):
        x, y = x0 + point[0], y0 + point[1]
        inv = 1 / (x**2 + y**2)
        f, z = inv**3, np.array([x, y])
        t, u = tb + f.sum(), ub + f @ f
        a = t / u
        ft, fu = f * inv, f**2 * inv
        tx, ux = -6 * (z @ ft), -12 * (z @ fu)
        ht = 48 * (z * (ft * inv)) @ z.T - 6 * ft.sum() * np.eye(2)
        hu = 168 * (z * (fu * inv)) @ z.T - 12 * fu.sum() * np.eye(2)
        hessian = a**2 * hu - 2 * a * ht - (2 / u) * np.outer(tx - a * ux, tx - a * ux)
        if np.linalg.eigvalsh(hessian)[0] <= 0:
            raise ValueError("continuation left the minimum")
        step = np.linalg.solve(hessian, a * (a * ux - 2 * tx))
        point = point - step
        if max(abs(step)) < 1e-11 and 0 < k * point[1] < 0.5:
            return point
    raise ValueError("unresolved plotting point")


def main():
    families = {f.name for f in font_manager.fontManager.ttflist}
    family = next((f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC") if f in families), None)
    if family:
        plt.rcParams.update({"font.family": family, "axes.unicode_minus": False})

    def label(zh, en):
        return zh if family else en

    # The square-root growth near the previous bifurcation needs finer angular steps.
    start = np.sqrt(8 / 35)
    k = np.r_[np.linspace(start, 0.46, 90, endpoint=False), np.linspace(0.46, 0, 210)]
    phase = np.array([0.5664046, 1.0362040])
    x = []
    for value in k[:-1]:
        phase = branch_point(value, phase)
        x.append((2 - 3 * phase[0] - value * phase[1] / 2) % 1)
    x = np.r_[x, 0.5]
    theta = np.degrees(2 * np.arctan(k / 6))
    color_a, color_b, ink = "#14675e", "#ae4d32", "#24363a"
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.2, 3.4), layout="constrained")
    a.plot(theta, 1 - x, color=color_b, lw=2.4, label=label("反演分支", "Inverted branch"))
    a.plot(theta, x, color=color_a, lw=2.4, label=label("近排在上方的一支", "Upper-row branch"))
    a.scatter([0], [0.5], s=47, facecolors="white", edgecolors=ink, zorder=5)
    a.axhline(0.5, color="#899692", linestyle=":", lw=0.9, zorder=0)
    a.set(xlim=(9.25, -0.25), ylim=(0, 1), xticks=[9, 7, 5, 3, 1, 0],
          xlabel=label("原晶胞夹角 θ（度）", "Original cell angle (degrees)"),
          ylabel=label("原短边方向的分数坐标 x", "Fractional coordinate along the original short side"))
    a.set_title(label("从 9.11162° 继续减小胞角", "Decreasing the angle from 9.11162°"), loc="left")
    a.legend(loc="upper right", frameon=False, fontsize=9)
    a.spines[["right", "top"]].set_visible(False)

    period, spacing = 0.99291715347575, 0.86564529224355
    j = np.arange(4)
    for offsets, y, color in ((j * period, 0, ink), ((j + 0.5) * period, spacing, color_a)):
        b.plot(offsets, np.zeros(4) + y, lw=0.9, color="#b4bfba", zorder=0)
        b.scatter(offsets, np.zeros(4) + y, s=56, color=color)
    arrow = dict(arrowstyle="<->", color=ink, lw=1, shrinkA=0, shrinkB=0)
    b.annotate("", (1.5 * period, -0.35), (0.5 * period, -0.35), arrowprops=arrow)
    b.text(period, -0.48, label("排内周期 0.99292", "Row period 0.99292"), ha="center", va="top")
    b.annotate("", (2.95 * period, spacing - 0.035), (2.95 * period, 0.035), arrowprops=arrow)
    b.text(2.8 * period, spacing / 2, label("排间距 0.86565", "Spacing 0.86565"), ha="right", va="center")
    b.set(xlim=(-0.2, 3.9), ylim=(-0.85, 1.37), aspect="equal")
    b.set_title(label("零度极限中的两排原子", "Two rows in the zero-angle limit"), loc="left")
    b.set_xlabel(label("长度单位为孤立原子对的平衡距离", "Lengths in isolated-pair equilibrium units"))
    b.set_xticks([])
    b.set_yticks([])
    b.spines[:].set_visible(False)
    fig.savefig(Path(__file__).with_name("SHEAR-STRIP-LIMIT.png"), dpi=180)


if __name__ == "__main__":
    main()
