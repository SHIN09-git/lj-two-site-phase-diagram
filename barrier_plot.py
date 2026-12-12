"""Bilingual figure for the shear barriers, using the sampled coordinates only."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parent
INK = "#16343F"
TEXT = "#334F58"
COOL = "#046C62"
WARM = "#AA461C"


def load():
    data = {"two_site": [], "bravais": []}
    with (ROOT / "barrier_paths.csv").open(encoding="ascii") as f:
        for r in csv.DictReader(f):
            data[r["path"]].append(
                [
                    float(r[key])
                    for key in ["tau", "H", "u", "v", "P", "d", "a", "above_triangle"]
                ]
            )
    return {k: np.array(v).T for k, v in data.items()}


def lattice(ax, profile, color):
    # Same physical scale and magnification for the two saddles.
    t, h, _u, _v, p, d, a, _b = profile[:, np.argmax(profile[-1])]
    m, n = np.meshgrid(np.arange(-9, 10), np.arange(-5, 6))
    X = a * (m + n * t)
    Y = a * n * h
    for j in (0, 1):
        x = X + j * a * p
        y = Y + j * a * d
        within = (abs(x) < 3.55) & (abs(y) < 2.08)
        ax.scatter(
            x[within],
            y[within],
            s=29,
            edgecolors=color,
            facecolors=color,
            linewidths=0.9,
            zorder=3,
        )
    ax.set_aspect("equal")
    ax.set_xlim(-3.96, 3.96)
    ax.set_ylim(-2.54, 2.54)
    ax.set_facecolor("#F9F0EA" if color == WARM else "#E9F4F2")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])


def plot(en=False):
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    family = next(
        (
            f
            for f in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC")
            if f in fonts
        ),
        None,
    )
    if not family:
        en = True

    def tr(z, e):
        return e if en else z

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans" if en else family,
            "axes.unicode_minus": False,
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": TEXT,
            "ytick.color": TEXT,
            "font.size": 10,
        }
    )
    data = load()
    fig = plt.figure(figsize=(11, 6.3))
    fig.text(
        0.077,
        0.927,
        tr(
            "同一剪切变形的两条最小能垒路径",
            "Two minimax paths for the same marked shear",
        ),
        size=18,
        weight="bold",
    )
    fig.text(
        0.077,
        0.868,
        tr(
            "每个错位单独优化尺度。右图按相同的实际长度比例画出两条路径的最高点。",
            "The scale is optimized at every shift. The two saddles are drawn at the same physical scale.",
        ),
        color=TEXT,
        size=10.7,
    )
    main = fig.add_axes([0.08, 0.419, 0.56, 0.365])
    sub = fig.add_axes([0.08, 0.149, 0.56, 0.175])
    for ax in (main, sub):
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#97ACB2")
        ax.grid(axis="y", color="#DEE6E7", lw=0.75)
        ax.set_axisbelow(True)
        ax.set_xlim(-0.008, 2.008)
        ax.set_xticks([0, 0.5, 1, 1.5, 2])
        ax.tick_params(length=0, pad=6)
    main.set_ylim(-0.021, 0.85)
    main.set_yticks([0, 0.2, 0.4, 0.6])
    main.set_xticklabels([])
    main.set_ylabel(tr("每原子能量增量", "Excess energy per atom"), labelpad=12)
    sub.set_ylim(-0.035, 0.622)
    sub.set_yticks([0, 0.25, 0.5])
    sub.set_ylabel(tr("胞内分数坐标", "Fractional shift"), labelpad=9)
    sub.set_xlabel(
        tr(
            "第二基向量的水平分量  $\\tau$",
            "Horizontal component $\\tau$ of the second period",
        ),
        labelpad=7,
    )
    for typ, color, desc in [
        ("bravais", WARM, tr("全程布拉菲晶格", "Bravais only")),
        ("two_site", COOL, tr("允许胞内相对移动", "Two-site motion allowed")),
    ]:
        v = data[typ]
        main.plot(v[0], v[-1], color=color, lw=2.4, label=desc)
        y = v[-1].max()
        for x in [1] if typ == "bravais" else [0.5, 1.5]:
            main.scatter([x], [y], c=color, s=31, zorder=4)
        if typ == "two_site":
            main.plot([0.5, 1.5], [y, y], lw=1, color=COOL, ls=(0, (3, 4)), alpha=0.65)
        main.annotate(
            f"{y:.5f}",
            (1, y),
            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.6},
            xytext=(0, 8),
            textcoords="offset points",
            ha="center",
            va="bottom",
            color=color,
            weight="bold",
        )
    main.legend(
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.005),
        ncol=2,
        fontsize=9,
    )
    f = data["two_site"]
    sub.plot(f[0], f[2], color=COOL, lw=2, label="$u$")
    sub.plot(f[0], f[3], color=COOL, lw=1.8, ls="--", label="$v$")
    sub.text(
        0.5,
        0.45,
        tr("允许相对移动的路径", "Two-site path"),
        transform=sub.transAxes,
        ha="center",
        va="bottom",
        size=9,
        color=TEXT,
    )
    sub.legend(frameon=False, loc="lower left", ncol=2)
    for bottom, typ, color, label in [
        (0.495, "bravais", WARM, tr("正方晶格", "Square lattice")),
        (
            0.108,
            "two_site",
            COOL,
            tr("半格错开的非布拉菲结构", "Staggered non-Bravais saddle"),
        ),
    ]:
        ax = fig.add_axes([0.706, bottom, 0.27, 0.305])
        lattice(ax, data[typ], color)
        ax.set_title(label, size=10.5, pad=7, color=color)
    fig.text(
        0.077,
        0.028,
        tr(
            "零温二维周期模型  /  势阱深度为 1  /  两条路径的起点和终点相同",
            "Planar 12–6 potential at zero temperature   /   Unit well depth   /   Identical marked endpoints",
        ),
        size=9.3,
        color=TEXT,
    )
    fig.savefig(
        ROOT / ("BARRIER-en.png" if en else "BARRIER.png"), dpi=175, facecolor="white"
    )
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--english", action="store_true")
    plot(parser.parse_args().english)
