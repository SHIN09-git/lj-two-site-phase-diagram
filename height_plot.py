"""Near-rectangle phase boundary, drawn through certified Fourier brackets."""

from pathlib import Path

import matplotlib.pyplot as plt
from flint import arb, ctx
from matplotlib import font_manager, ticker

from height_points import height_at, shear_endpoint


def main():
    ctx.prec = 160
    fonts = {font.name for font in font_manager.fontManager.ttflist}
    family = next(
        (
            f
            for f in ("Microsoft YaHei", "Noto Sans CJK SC", "PingFang SC")
            if f in fonts
        ),
        None,
    )
    if family:
        plt.rcParams.update({"font.family": family, "axes.unicode_minus": False})

    def label(zh, en):
        return zh if family else en

    scale = 10**11
    x, boundary = [], []
    for j in range(68):
        lo, hi = height_at(arb(j) / 2000, scale)
        x.append(j / 20)
        boundary.append((lo + hi) / (2 * scale))
    end = sum(shear_endpoint(scale)) * 50 / scale
    bottom, top = 547 / 256, 2.13885
    x.append(end)
    boundary.append(bottom)

    ink, teal, rust = "#23353d", "#09665e", "#944629"
    fig, ax = plt.subplots(figsize=(7.55, 4.1), layout="constrained")
    ax.set_facecolor("#e4f3ef")
    ax.fill_between(x, bottom, boundary, color="#f8eae1")
    ax.plot(x, boundary, lw=2.2, color=ink, zorder=3)
    ax.axhline(boundary[0], color=teal, ls=(0, (4, 3)), lw=1)
    ax.text(
        4.33,
        boundary[0] + 0.000065,
        label("统一临界高度  2.138405214…", "Sharp uniform threshold  2.138405214…"),
        ha="right",
        color=teal,
        fontsize=10.5,
    )
    ax.text(
        3.28,
        2.13779,
        label("两个最优错位", "Two optimal shifts"),
        color=teal,
        ha="center",
        fontsize=13,
        weight="bold",
    )
    ax.text(
        1.08,
        2.13734,
        label("仅胞心最优", "Only the center"),
        color=rust,
        ha="center",
        fontsize=13,
        weight="bold",
    )
    for j in (0, 20, 40, 60, len(x) - 1):
        ax.scatter(
            x[j],
            boundary[j],
            s=24,
            facecolor="white",
            edgecolor=ink,
            linewidth=1.4,
            zorder=4,
            clip_on=False,
        )
    ax.annotate(
        f"{end:.4f}%",
        xy=(end, bottom),
        xytext=(3.64, bottom + 0.0002),
        arrowprops={"arrowstyle": "-", "color": ink},
        color=ink,
        fontsize=9,
    )
    ax.set(
        xlim=(0, 4.5),
        ylim=(bottom, top),
        xticks=[0, 1, 2, 3, 4],
        yticks=[bottom, 2.137, 2.1375, 2.138, 2.1385],
        xlabel=label(
            "相邻晶格排的水平错开量（占排内周期的百分比）",
            "Row shear (% of the row period)",
        ),
        ylabel=label("高度 H（以排内周期为单位）", "Height H in row periods"),
    )
    ax.yaxis.set_major_formatter(
        ticker.FuncFormatter(lambda v, _: f"{v:.8f}" if v == bottom else f"{v:.4f}")
    )
    ax.xaxis.set_major_formatter(ticker.PercentFormatter(100, decimals=0))
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#708078")
    ax.tick_params(colors=ink, labelsize=9)
    fig.savefig(Path(__file__).with_name("UNIFORM-HEIGHT.png"), dpi=200)


if __name__ == "__main__":
    main()
