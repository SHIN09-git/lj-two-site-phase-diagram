"""Draw transverse-minimized energy profiles near the long-edge midpoint split."""

from math import atan, degrees, sqrt
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager


def profile(lam, offsets):
    n, m = (z.ravel() for z in np.mgrid[-40:40, -40:40])
    s = 1 / 6
    q = (m + s * n) ** 2 + lam * n**2
    bg = q[q > 0] ** -3
    t0, u0 = bg.sum(), bg @ bg

    def energy(t, w):
        y = n + 0.5 + w
        x = m + 0.5 + t + s * y
        inv = 1 / (x**2 + lam * y**2)
        f = inv**3
        t_sum, u_sum = t0 + f.sum(), u0 + f @ f
        weight = (s * x + lam * y) * inv * f
        # The transverse derivative has the sign of T U_v - 2 U T_v.
        slope = u_sum * weight.sum() - t_sum * (weight @ f)
        return -0.5 * t_sum**2 / u_sum, slope

    center = energy(0, 0)[0]
    values = []
    for t in offsets:
        lo, hi = -1 / 32, 1 / 32
        if not energy(t, lo)[1] < 0 < energy(t, hi)[1]:
            raise ValueError("transverse minimum outside the plotting range")
        for _ in range(34):
            mid = (lo + hi) / 2
            if energy(t, mid)[1] < 0:
                lo = mid
            else:
                hi = mid
        values.append(1e6 * (energy(t, (lo + hi) / 2)[0] - center))
    return np.array(values)


def main():
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    family = next(
        (f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC") if f in fonts), None
    )
    if family:
        plt.rcParams["font.family"] = family
        plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(7.2, 3.7), layout="constrained")
    crit, end = 4.365929899273, 35 / 8
    offsets = np.linspace(0, 0.025, 121)
    t = np.r_[-offsets[:0:-1], offsets]
    for lam, color in zip((2 * crit - end, crit, end), ("#626e88", "#297a78", "#aa493a")):
        data = profile(lam, offsets)
        y = np.r_[data[:0:-1], data]
        theta = degrees(2 * atan(1 / (6 * sqrt(lam))))
        ax.plot(t, y, lw=2, color=color, label=f"{theta:.5f}°")
        if lam == end:
            idx = np.argmin(data)
            ax.scatter([-offsets[idx], offsets[idx]], [data[idx]] * 2, s=25, zorder=3, color=color)
    ax.axhline(0, lw=0.7, color="#7c898d", zorder=0)
    ax.set(
        xlabel="原晶胞长边分数坐标的偏移  y − 1/2"
        if family
        else "Long-edge fractional offset  y − 1/2",
        ylabel="相对中点的每原子能量差（百万分之一势阱深度）"
        if family
        else "Energy change per atom (millionths of well depth)",
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper center", ncol=3)
    ax.set_ylim(-10, max(6, ax.get_ylim()[1]) * 1.08)
    fig.savefig(Path(__file__).with_name("SHEAR-EDGE-SPLIT.png"), dpi=180)


if __name__ == "__main__":
    main()
