#!/usr/bin/env python3
"""
Draw the figures of docs/diagnostics.md.

  python docs/figures/diagnostics_figures.py [--out docs/figures] [--suffix .png]

    pulse-assembly.svg      the pulse at the exit of the line as the planes of the window
                            followed by the banked planes, with the three energies that the
                            stats file records
    pooled-covariance.svg   the covariance of the whole window in the plane (z, p_z) by
                            Eq. eq-pool of docs/diagnostics.md, with the covariances of the
                            slices and with their average

Both figures are schematics and hold no measurement. pooled-covariance.svg is computed: the
means, the covariances and the weights of N_SLICE slices are set by the constants below,
and the two ellipses of the window are evaluated from them, the first by Eq. eq-pool and
the second without its term between the groups.

The style and the colors are those of python/lucifer/plot.py, and every figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the images it writes are committed, so the two are kept together.
"""
import argparse
import pathlib

import numpy as np

# pulse-assembly.svg: the planes of the window and the banked planes drawn.
N_WINDOW = 8
N_BANKED = 5
# pooled-covariance.svg: the slices, the slope of the mean p_z along z in rms spreads of a
# slice for each slice spacing, and the rms length of the current in slice spacings.
N_SLICE = 7
CHIRP = 0.75
CURRENT_RMS = 1.6


def arrow(ax, x0, y0, x1, y1, color, style="-|>", lw=1.1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), annotation_clip=False,
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, shrinkA=0, shrinkB=0))


def brace(ax, x0, x1, y, text, color, drop=0.16):
    """A bracket under the interval from x0 to x1 with its text below."""
    ax.plot([x0, x0, x1, x1], [y + drop, y, y, y + drop], color=color, lw=1.0, solid_joinstyle="miter")
    ax.text(0.5 * (x0 + x1), y - 0.10, text, ha="center", va="top", fontsize=9.5, color=color)


def draw_pulse(plt, lp, path):
    """pulse-assembly.svg. The unit of the horizontal coordinate is one plane."""
    fig, ax = plt.subplots(figsize=(7.4, 2.7), layout="constrained")
    window, banked, ink = lp.COLORS[0], lp.COLORS[1], lp.INK2
    h = 0.62
    for m in range(N_WINDOW + N_BANKED):
        color = window if m < N_WINDOW else banked
        ax.add_patch(plt.Rectangle((m, 0), 1, h, facecolor=color, alpha=0.30, edgecolor="none"))
        ax.add_patch(plt.Rectangle((m, 0), 1, h, facecolor="none", edgecolor=color, lw=0.9))
        # A plane of the window has its slice, and a banked plane the order in which it left.
        number = m + 1 if m < N_WINDOW else N_WINDOW + N_BANKED - m
        ax.text(m + 0.5, 0.5 * h, str(number), ha="center", va="center", fontsize=9.5)
    ax.plot([N_WINDOW] * 2, [-0.14, h + 0.14], color=lp.INK, lw=1.5, zorder=4)
    ax.text(0.5 * N_WINDOW, h + 0.12, "the window, by slice", ha="center", va="bottom", fontsize=9.5, color=window)
    ax.text(N_WINDOW + 0.5 * N_BANKED, h + 0.12, "the banked planes, by order of leaving", ha="center", va="bottom",
            fontsize=9.5, color=banked)
    brace(ax, 0.04, N_WINDOW - 0.06, -0.38, "energy of the window", window)
    brace(ax, N_WINDOW + 0.06, N_WINDOW + N_BANKED - 0.04, -0.38, "escaped energy", banked)
    brace(ax, 0.04, N_WINDOW + N_BANKED - 0.04, -1.18, "energy of the pulse", ink)
    arrow(ax, 0.0, 1.45, 3.0, 1.45, ink)
    ax.text(3.15, 1.45, "toward the head", ha="left", va="center", fontsize=9.5, color=ink)
    ax.set_xlim(-0.3, N_WINDOW + N_BANKED + 0.3)
    ax.set_ylim(-1.65, 1.65)
    ax.axis("off")
    lp.save(fig, path)
    plt.close(fig)


def ellipse(mean, cov):
    """The curve on which the quadratic form of the covariance is one."""
    val, vec = np.linalg.eigh(cov)
    t = np.linspace(0, 2 * np.pi, 181)
    return mean[:, None] + vec @ (np.sqrt(val)[:, None] * np.array([np.cos(t), np.sin(t)]))


def pooled():
    """The means, the covariances and the weights of the slices in (z, p_z), with z in slice
    spacings and p_z in rms spreads of a slice, and the mean and the two covariances of
    the window: that of Eq. eq-pool and the average of the covariances of the slices."""
    i = np.arange(N_SLICE) - (N_SLICE - 1) / 2
    means = np.stack([i, CHIRP * i])
    # A slice is uniform along its length, with the chirp inside it and a spread of one.
    var_z = 1 / 12
    covs = np.array([[[var_z, CHIRP * var_z], [CHIRP * var_z, 1 + CHIRP ** 2 * var_z]]] * N_SLICE)
    w = np.exp(-0.5 * (i / CURRENT_RMS) ** 2)
    m = means @ w / w.sum()
    dev = means - m[:, None]
    between = np.einsum("s,as,bs->ab", w, dev, dev) / w.sum()
    average = np.einsum("s,sab->ab", w, covs) / w.sum()
    return means, covs, w, m, average + between, average


def draw_pool(plt, lp, path):
    """pooled-covariance.svg."""
    means, covs, w, m, whole, average = pooled()
    fig, ax = plt.subplots(figsize=(6.0, 3.9), layout="constrained")
    for s in range(N_SLICE):
        x, y = ellipse(means[:, s], covs[s])
        ax.fill(x, y, color=lp.GRAY, alpha=0.15 + 0.45 * w[s] / w.max(), lw=0)
        ax.plot(x, y, color=lp.INK2, lw=0.8)
    x, y = ellipse(m, whole)
    ax.plot(x, y, color=lp.COLORS[0], lw=1.9, label="pooled")
    x, y = ellipse(m, average)
    ax.plot(x, y, color=lp.COLORS[1], lw=1.9, ls="--", label="average of the covariances")
    ax.plot([m[0]], [m[1]], ls="none", marker="+", ms=9, mew=1.6, color=lp.INK)
    ax.set_xlabel(r"$z/\Delta$")
    ax.set_ylabel(r"$p_z$ (rms spread of a slice)")
    ax.set_xlim(-4.2, 4.2)
    ax.set_ylim(-3.6, 3.6)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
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
        draw_pulse(plt, lp, out / f"pulse-assembly{args.suffix}")
        draw_pool(plt, lp, out / f"pooled-covariance{args.suffix}")


if __name__ == "__main__":
    main()
