#!/usr/bin/env python3
"""
Draw the figure of docs/between-segments.md.

  python docs/figures/between_segments_figures.py [--out docs/figures] [--suffix .png]

    break-paths.svg   the path of the beam and that of the light between two undulator
                      segments, through a straight break and through a chicane

The figure is a schematic and holds no measurement. In the chicane the beam follows the
reference orbit through four bends, which is the arc, and the light follows the chord
between the faces of the two undulators.

The style and the colors are those of python/lucifer/plot.py, and the figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the image it writes is committed, so the two are kept together.
"""
import argparse
import pathlib

# The undulators, the bends of the chicane and the displacement of its orbit, in inches.
UND = ((0.95, 2.55), (5.75, 7.35))
BENDS = (3.00, 3.75, 4.55, 5.30)
BUMP = 0.42
N_POLE = 8


def arrow(ax, x0, y0, x1, y1, color, style="-|>", lw=1.1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), annotation_clip=False,
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, shrinkA=0, shrinkB=0))


def draw_break(plt, lp, path):
    """break-paths.svg. The coordinates of the drawing are inches."""
    width, height = 7.6, 3.3
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis("off")
    beam, light, ink = lp.COLORS[0], lp.COLORS[1], lp.INK2
    half = 0.20                                         # the half height of an undulator
    sep = 0.035                                         # the two paths, drawn apart on the axis
    x_in, x_out = UND[0][0] - 0.18, UND[1][1] + 0.12
    for y, chicane in ((2.45, False), (0.85, True)):
        for x0, x1 in UND:
            pole = (x1 - x0) / N_POLE
            for m in range(N_POLE):
                ax.add_patch(plt.Rectangle((x0 + m * pole, y - half), pole, 2 * half, edgecolor=lp.GRAY, lw=0.6,
                                           facecolor=lp.GRAY, alpha=0.30 if m % 2 == 0 else 0.10))
            ax.add_patch(plt.Rectangle((x0, y - half), x1 - x0, 2 * half, facecolor="none", edgecolor=ink, lw=1.0))
            ax.text(0.5 * (x0 + x1), y + half + 0.07, "undulator", ha="center", va="bottom", fontsize=9, color=ink)
        ax.plot([x_in, x_out], [y + sep, y + sep], color=light, lw=1.5, zorder=3)
        if chicane:
            b = BENDS
            ax.plot([x_in, b[0], b[1], b[2], b[3], x_out],
                    [y - sep, y - sep, y - sep - BUMP, y - sep - BUMP, y - sep, y - sep], color=beam, lw=1.5,
                    zorder=3)
            for x, yb in zip(b, (y, y - BUMP, y - BUMP, y)):
                ax.add_patch(plt.Rectangle((x - 0.10, yb - sep - 0.12), 0.20, 0.24, facecolor="white", edgecolor=ink,
                                           lw=1.0, zorder=2))
            for x in (b[0], b[3]):
                ax.text(x, y + 0.16, "bend", ha="center", va="bottom", fontsize=9, color=ink)
            ax.text(0.5 * (b[1] + b[2]), y - BUMP - 0.22, "arc of the reference orbit", ha="center", va="top",
                    fontsize=9, color=beam)
            ax.text(0.5 * (b[1] + b[2]), y + 0.12, "chord", ha="center", va="bottom", fontsize=9, color=light)
            ax.text(0.08, y, "chicane", ha="left", va="center", fontsize=9.5)
        else:
            ax.plot([x_in, x_out], [y - sep, y - sep], color=beam, lw=1.5, zorder=3)
            arrow(ax, UND[0][1], y - 0.42, UND[1][0], y - 0.42, ink, style="<|-|>", lw=0.9)
            ax.text(0.5 * (UND[0][1] + UND[1][0]), y - 0.48, "$L$", ha="center", va="top", fontsize=10)
            ax.text(0.08, y + 0.12, "straight", ha="left", va="center", fontsize=9.5)
            ax.text(0.08, y - 0.12, "break", ha="left", va="center", fontsize=9.5)
            ax.text(0.5 * (UND[0][1] + UND[1][0]) - 0.35, y + 0.10, "light", ha="center", va="bottom", fontsize=9,
                    color=light)
            ax.text(0.5 * (UND[0][1] + UND[1][0]) + 0.35, y - 0.10, "beam", ha="center", va="top", fontsize=9,
                    color=beam)
        arrow(ax, x_out - 0.02, y + sep, x_out + 0.12, y + sep, light, lw=1.5)
        arrow(ax, x_out - 0.02, y - sep, x_out + 0.12, y - sep, beam, lw=1.5)
    lp.save(fig, path)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=str(pathlib.Path(__file__).parent))
    ap.add_argument("--suffix", default=".svg", help="the format of the image, .svg or .png")
    args = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import lucifer.plot as lp
    out = pathlib.Path(args.out)
    with lp._style():
        draw_break(plt, lp, out / f"break-paths{args.suffix}")


if __name__ == "__main__":
    main()
