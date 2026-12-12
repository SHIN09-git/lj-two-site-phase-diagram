"""Reduced lattice phase diagram. Points on the boundary belong to the centered phase."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager, ticker

ROOT = Path(__file__).resolve().parent
EDGE = (13.08734784969292, 0.9913990783867583)
TIP = (25.6495219767947038, 1.85234686372715)
RECT = (0, 2.13840521416777064)
AT20 = (1.4188375199575, 2.0587440661815)
INK, DARK, WARM, COOL = "#193945", "#344b54", "#954620", "#09665c"


def plot(english=False):
    available = {e.name for e in font_manager.fontManager.ttflist}
    family = next(
        (
            f
            for f in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC")
            if f in available
        ),
        None,
    )
    if not family:
        english = True
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans" if english else family,
            "axes.unicode_minus": False,
        }
    )

    def text(zh, en):
        return en if english else zh

    with (ROOT / "phase_boundary.csv").open(encoding="ascii") as f:
        rows = [
            (50 * (float(r["t_lo"]) + float(r["t_hi"])), float(r["H"]))
            for r in csv.DictReader(f)
        ]
    data = [EDGE, *rows, RECT]
    t, h = np.array(data).T
    fig, ax = plt.subplots(figsize=(8.65, 5.55), layout="constrained")
    ax.set_facecolor("#e0f2ed")
    ax.fill_betweenx(h, 0, t, color="#f8e9dd", zorder=1)
    x = np.linspace(0, 50, 1001)
    edge = np.sqrt(1 - (x / 100) ** 2)
    ax.fill_between(x, 0.82, edge, color="#f0f1f1", zorder=2)
    ax.plot(x, edge, color="#839094", lw=1.1, zorder=3)
    ax.plot(t, h, color=INK, lw=2.25, zorder=4)
    ax.plot(
        [20, 20], [np.sqrt(0.96), 2.24], color=DARK, lw=0.95, ls=(0, (3, 3)), zorder=3
    )

    def mark(pt, xy, note, align="left", large=False):
        ax.scatter(
            *pt,
            s=43 if large else 30,
            zorder=6,
            fc="white",
            ec=INK,
            lw=1.45,
            clip_on=False,
        )
        ax.annotate(
            note,
            xy=pt,
            xytext=xy,
            zorder=5,
            ha=align,
            va="center",
            fontsize=9,
            color=INK,
            arrowprops={
                "arrowstyle": "-",
                "color": DARK,
                "lw": 0.9,
                "shrinkA": 1,
                "shrinkB": 3,
            },
        )

    mark(
        RECT,
        (2.8, 2.212),
        text("矩形胞上界  2.138405", "Rectangular endpoint  2.138405"),
        large=True,
    )
    mark(
        TIP,
        (30.3, 1.934),
        text("折返  25.64952%", "Turning point  25.64952%") + "\nH = 1.852347",
        large=True,
    )
    mark(
        EDGE,
        (10, 0.924),
        text("等长边   13.08735%", "Equal lengths  13.08735%"),
        "center",
        True,
    )
    mark((20, AT20[0]), (22.1, 1.345), "1.418838")
    mark((20, AT20[1]), (22.2, 2.132), "2.058744")
    ax.text(
        9.3,
        1.6,
        text("仅胞心最优", "Center only"),
        ha="center",
        color=WARM,
        fontsize=15,
        weight="bold",
    )
    ax.text(
        9.3,
        1.515,
        text("含深色分界线", "including the dark curve"),
        ha="center",
        color=WARM,
        fontsize=10,
    )
    ax.text(
        38,
        1.6,
        text("两个最优错位", "Two optimal shifts"),
        ha="center",
        color=COOL,
        fontsize=15,
        weight="bold",
    )
    ax.text(
        38,
        1.515,
        text("互为反演", "related by inversion"),
        ha="center",
        color=COOL,
        fontsize=10,
    )
    ax.text(
        33,
        0.858,
        text("约化区域之外", "Outside the reduced domain"),
        ha="center",
        fontsize=9,
        color="#5c6b71",
        zorder=4,
    )
    ax.set(
        xlim=(0, 50),
        ylim=(0.828, 2.265),
        xticks=range(0, 51, 5),
        yticks=np.arange(1.0, 2.25, 0.2),
        xlabel=text(
            "排间水平错开量（占排内周期的百分比）",
            "Horizontal row shift (% of the row period)",
        ),
        ylabel=text("晶胞高度 H（以排内周期为单位）", "Cell height H in row periods"),
    )
    ax.xaxis.set_major_formatter(ticker.PercentFormatter(xmax=100, decimals=0))
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#758389")
    ax.tick_params(axis="both", colors=INK, labelsize=9)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)
    fig.savefig(
        ROOT / ("PHASE-DIAGRAM-en.png" if english else "PHASE-DIAGRAM.png"), dpi=180
    )
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--english", action="store_true")
    plot(parser.parse_args().english)
