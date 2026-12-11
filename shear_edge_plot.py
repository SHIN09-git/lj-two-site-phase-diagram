"""Plot the separation of the two global minima. Finite sums are for illustration."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager

G_SPLIT = 2.233124085
G_MERGE = 2.89166129816315


def stationary_point(g, k, position, m, n):
    shear, height_sq = g - k, 9 - g * g
    metric = np.array([[1, shear], [shear, shear * shear + height_sq]])
    q = (m + shear * n) ** 2 + height_sq * n**2
    background = q[q > 0] ** -3
    bg_t, bg_u = background.sum(), background @ background
    for _ in range(25):
        x, y = m + position[0], n + position[1]
        z = np.array([x + shear * y, shear * x + metric[1, 1] * y])
        inv = 1 / (z[0] ** 2 + height_sq * y**2)
        f = inv**3
        t, u = bg_t + f.sum(), bg_u + f @ f
        a = t / u
        ft, fu = f * inv, f**2 * inv
        dt, du = -6 * (z @ ft), -12 * (z @ fu)
        ht = 48 * (z * (ft * inv)) @ z.T - 6 * ft.sum() * metric
        hu = 168 * (z * (fu * inv)) @ z.T - 12 * fu.sum() * metric
        grad = a * (a * du - 2 * dt)
        hess = a**2 * hu - 2 * a * ht - (2 / u) * np.outer(dt - a * du, dt - a * du)
        if np.max(np.abs(grad)) < 1e-10:
            if np.linalg.eigvalsh(hess)[0] <= 0 or not 0 < position[1] < 0.5:
                raise ValueError("illustration selected the wrong branch")
            return position
        position = position - np.linalg.solve(hess, grad)
    raise RuntimeError("illustration did not converge")


def main():
    n, m = (z.ravel() for z in np.mgrid[-30:30, -30:30])
    shifts_u, shifts_v = np.mgrid[-4:5, -4:5]
    params = G_SPLIT + (G_MERGE - G_SPLIT) * np.sin(np.linspace(0, np.pi / 2, 241)) ** 2
    distances = [0.0]
    old_k, position = 2, np.array([0.5, 0.5])
    for g in params[1:-1]:
        k = 2 if g <= 2.5 else 3
        position[0] += (k - old_k) * position[1]
        if g - G_SPLIT < 0.01:
            t = -np.sqrt(0.07712 * (g - G_SPLIT))
            position = np.array([0.5 + t, 0.5 + 0.21405 * t])
        if G_MERGE - g < 0.003:
            t = -np.sqrt(0.090302 * (G_MERGE - g))
            position = np.array([0.5 - 0.598408 * t, 0.5 + t])
        position = stationary_point(g, k, position, m, n)
        # Compare a point and its inversion, allowing every nearby periodic image.
        dx, dy = 2 * position[0] - shifts_u, 2 * position[1] - shifts_v
        distances.append(np.sqrt(np.min((dx + (g - k) * dy) ** 2 + (9 - g**2) * dy**2)))
        old_k = k
    distances.append(0.0)
    angles = np.degrees(np.arccos(params / 3))

    names = {f.name for f in font_manager.fontManager.ttflist}
    font = next(
        (f for f in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC") if f in names), None
    )
    if font:
        plt.rcParams["font.family"] = font
    fig, ax = plt.subplots(figsize=(7.6, 3.6), layout="constrained")
    ax.plot(angles, distances, color="#08665b", lw=2.5)
    ax.scatter(angles[[0, -1]], [0, 0], s=38, color="#193945", zorder=3)
    ax.annotate(
        ("原晶胞中心" if font else "Cell center") + "\n(1/2, 1/2)",
        (angles[0], 0),
        xytext=(22, 9),
        textcoords="offset points",
        ha="left",
        color="#193945",
    )
    ax.annotate(
        ("长边中点" if font else "Long-edge midpoint") + "\n(0, 1/2)",
        (angles[-1], 0),
        xytext=(-22, 9),
        textcoords="offset points",
        ha="right",
        color="#193945",
    )
    ax.set(
        xlim=(42.5, 14.8),
        ylim=(-0.012, 0.55),
        xlabel="胞角（度）" if font else "Cell angle (degrees)",
        ylabel="两支的最短距离 / 短边长度" if font else "Shortest separation / short-edge length",
    )
    ax.set_xticks([41.8946, 35, 30, 25, 20, 15.4449], ["41.89", "35", "30", "25", "20", "15.44"])
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#d8e1df", lw=0.7)
    ax.set_axisbelow(True)
    fig.savefig(Path(__file__).with_name("SHEAR-EDGE.png"), dpi=180)


if __name__ == "__main__":
    main()
