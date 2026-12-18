#!/usr/bin/env python3
"""
Draw the figures of docs/radiation-field.md.

  python docs/figures/radiation_field_figures.py [--out docs/figures] [--suffix .png]

    field-grid.svg       the points of the transverse grid of a plane for an odd and for an
                         even number of points on a side, with the point at which the
                         on-axis intensity is reported
    field-rotation.svg   the planes of the field record over the slices before and after one
                         rotation of the record by the slippage

Both figures are schematics and hold no measurement. The grid has the points
-x_g + (i - 1) dx for i = 1 ... N with dx = 2 x_g/(N - 1), and the reported point has the
index floor(N/2) + 1 in each direction. The rotation follows fel_apply_slippage: the plane
that was coupled to the head is set to zero and becomes the plane of the tail.

The style and the colors are those of python/lucifer/plot.py, and every figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the images it writes are committed, so the two are kept together.
"""
import argparse
import pathlib

import numpy as np

# field-grid.svg: the two numbers of points on a side.
N_ODD, N_EVEN = 7, 8
# field-rotation.svg: the number of slices, and the 0-based index `first` of the record
# before the rotation.
N_SLICE = 8
FIRST = 2


def arrow(ax, x0, y0, x1, y1, color, style="-|>", lw=1.1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, shrinkA=0, shrinkB=0), annotation_clip=False)


def draw_grid(plt, lp, path):
    """field-grid.svg. The half width of the grid is the unit of length."""
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.75), layout="constrained")
    point, mark, ink = lp.COLORS[0], lp.COLORS[1], lp.INK2
    for ax, n in zip(axes, (N_ODD, N_EVEN)):
        x = -1 + 2 * np.arange(n) / (n - 1)
        dx = x[1] - x[0]
        for v in x:
            ax.plot([v, v], [-1, 1], color=lp.GRAY, lw=0.6, zorder=1)
            ax.plot([-1, 1], [v, v], color=lp.GRAY, lw=0.6, zorder=1)
        ax.plot([0, 0], [-1.14, 1.14], color=ink, lw=1.0, ls=(0, (4, 2)), zorder=2)
        ax.plot([-1.14, 1.14], [0, 0], color=ink, lw=1.0, ls=(0, (4, 2)), zorder=2)
        xx, yy = np.meshgrid(x, x)
        ax.plot(xx.ravel(), yy.ravel(), ls="none", marker="o", ms=3.6, color=point, zorder=3)
        c = x[n // 2]                              # the point of index floor(N/2) + 1
        ax.plot([c], [c], ls="none", marker="o", ms=10, mfc="none", mec=mark, mew=2.0, zorder=4)
        # The size of a cell, above the highest row of the grid.
        arrow(ax, x[0], 1.13, x[1], 1.13, ink, style="<|-|>", lw=0.9)
        ax.text(x[0] + 0.5 * dx, 1.19, r"$\Delta x$", ha="center", va="bottom", fontsize=10)
        ax.set_xlim(-1.2, 1.2)
        ax.set_ylim(-1.2, 1.42)
        ax.set_aspect("equal")
        ax.set_xticks([-1, 0, 1], ["$-x_g$", "0", "$x_g$"])
        ax.set_yticks([-1, 0, 1], ["$-x_g$", "0", "$x_g$"])
        ax.set_xlabel("$x$")
        ax.set_ylabel("$y$")
        ax.grid(False)
        ax.tick_params(length=0)
        for side in ("left", "bottom"):
            ax.spines[side].set_visible(False)
        ax.text(0.35, 1.19, f"$N = {n}$", ha="center", va="bottom", fontsize=11)
    lp.save(fig, path)
    plt.close(fig)


def draw_rotation(plt, lp, path):
    """field-rotation.svg."""
    fig, ax = plt.subplots(figsize=(6.8, 2.7), layout="constrained")
    plane, ink = lp.COLORS[0], lp.INK2
    rows = (("before", 0, FIRST, None), ("after", 1, FIRST - 1, FIRST))
    h = 0.56
    for name, y, first, zero in rows:
        for i in range(1, N_SLICE + 1):
            p = 1 + (i - 1 + first) % N_SLICE      # Eq. eq-fieldindex
            if p == zero:
                ax.add_patch(plt.Rectangle((i - 0.5, y - 0.5 * h), 1, h, facecolor="white", edgecolor=plane, lw=0.9,
                                           ls=(0, (4, 2))))
            else:
                ax.add_patch(plt.Rectangle((i - 0.5, y - 0.5 * h), 1, h, facecolor=plane, alpha=0.30,
                                           edgecolor="none"))
                ax.add_patch(plt.Rectangle((i - 0.5, y - 0.5 * h), 1, h, facecolor="none", edgecolor=plane, lw=0.9))
            ax.text(i, y, str(p), ha="center", va="center", fontsize=9.5, color=lp.INK)
    # The plane of the head leaves the window, and the same plane of the record, set to
    # zero, is coupled to the tail.
    arrow(ax, N_SLICE + 0.5, 0, N_SLICE + 1.25, 0, ink)
    ax.text(N_SLICE + 1.35, 0, "bank", ha="left", va="center", fontsize=9.5, color=ink)
    ax.text(0.38, 1, "$E = 0$", ha="right", va="center", fontsize=9.5, color=ink)
    arrow(ax, 4.0, -0.62, N_SLICE + 0.4, -0.62, ink)
    ax.text(3.85, -0.62, "slippage", ha="right", va="center", fontsize=9.5, color=ink)
    ax.set_xlim(-0.75, N_SLICE + 2.3)
    ax.set_ylim(1.5, -0.9)
    ax.set_xticks(range(1, N_SLICE + 1))
    ax.set_xticklabels(["1\ntail"] + [str(i) for i in range(2, N_SLICE)] + [f"{N_SLICE}\nhead"])
    ax.set_yticks([0, 1], ["before", "after"])
    ax.set_xlabel("slice $i$")
    ax.grid(False)
    ax.tick_params(length=0)
    for side in ("left", "bottom"):
        ax.spines[side].set_visible(False)
    lp.save(fig, path)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=str(pathlib.Path(__file__).parent))
    ap.add_argument("--suffix", default=".svg", help="the format of the images, .svg or .png")
    args = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import lucifer.plot as lp
    out = pathlib.Path(args.out)
    with lp._style():
        draw_grid(plt, lp, out / f"field-grid{args.suffix}")
        draw_rotation(plt, lp, out / f"field-rotation{args.suffix}")


if __name__ == "__main__":
    main()
