#!/usr/bin/env python3
"""
Draw the figures of docs/source-filter.md.

  python docs/figures/source_filter_figures.py [--out docs/figures] [--suffix .png]

    source-angles.svg     the angles that a grid represents, for a cell and for half that
                          cell, and the protected angle of the source filter
    filter-sigmoid.svg    the sigmoid of the source filter against the angle in units of the
                          protected angle, for three tolerances at the default width
    coherent-deposit.svg  the magnitude of the source of one slice on the grid as the
                          particles deposit it and as the coherent source deposits it

No figure holds a measurement. source-angles.svg is a schematic. filter-sigmoid.svg draws
Eqs. eq-sigmoid and eq-filter-tolerance of docs/source-filter.md with equal cuts in the two
planes. coherent-deposit.svg is a schematic that is computed: N_PART particles are drawn
from a round Gaussian of rms size SIGMA with the seed SEED, with phases of rms spread
PHASE_RMS about one value, and both deposits are formed from them as fel_field_step and
coherent_gaussian_source form them, with equal weights, equal energies and no transverse
dependence of the undulator field.

The style and the colors are those of python/lucifer/plot.py, and every figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the images it writes are committed, so the two are kept together.
"""
import argparse
import math
import pathlib

import numpy as np

# source-angles.svg, in units of the protected angle: the largest angle of the coarser grid.
GRID_ANGLE = 1.9
# filter-sigmoid.svg: the width of the sigmoid, which is the default of
# run.source_filter_width, and the tolerances drawn, of which the first is the default.
WIDTH = 0.05
TOLERANCES = (0.75, 0.2, 0.01)
# coherent-deposit.svg: the particles of the slice and the grid, in units of SIGMA.
SEED = 20261218
N_PART = 4096
SIGMA = 1.0
PHASE_RMS = 1.5
CELL = SIGMA / 7
HALF_WIDTH = 4 * SIGMA


def arrow(ax, x0, y0, x1, y1, color, style="-|>", lw=1.1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, shrinkA=0, shrinkB=0), annotation_clip=False)


def draw_angles(plt, lp, path):
    """source-angles.svg."""
    fig, ax = plt.subplots(figsize=(4.9, 4.6), layout="constrained")
    kept, grid, ink = lp.COLORS[0], lp.COLORS[1], lp.INK2
    for g, ls, label in ((GRID_ANGLE, "-", r"cell $\Delta x$"), (2 * GRID_ANGLE, (0, (5, 2)), r"cell $\Delta x/2$")):
        ax.add_patch(plt.Rectangle((-g, -g), 2 * g, 2 * g, facecolor=grid, alpha=0.10, edgecolor="none"))
        ax.add_patch(plt.Rectangle((-g, -g), 2 * g, 2 * g, facecolor="none", edgecolor=grid, lw=1.3, ls=ls))
        ax.text(-g + 0.12, g - 0.12, label, ha="left", va="top", fontsize=9.5, color=grid)
    ax.add_patch(plt.Circle((0, 0), 1, facecolor="white", edgecolor="none"))
    ax.add_patch(plt.Circle((0, 0), 1, facecolor=kept, alpha=0.30, edgecolor="none"))
    ax.add_patch(plt.Circle((0, 0), 1, facecolor="none", edgecolor=kept, lw=1.3))
    c = math.cos(math.radians(35))
    s = math.sin(math.radians(35))
    arrow(ax, 0, 0, c, s, ink, lw=0.9)
    ax.text(0.42 * c - 0.05, 0.42 * s + 0.12, r"$\theta_p$", ha="center", va="bottom", fontsize=10.5)
    g = GRID_ANGLE
    arrow(ax, 0, -1.45, g, -1.45, ink, style="<|-|>", lw=0.9)
    ax.text(0.5 * g, -1.38, r"$\lambda/2\Delta x$", ha="center", va="bottom", fontsize=10)
    ax.set_xlim(-4.15, 4.15)
    ax.set_ylim(-4.15, 4.15)
    ax.set_aspect("equal")
    ax.set_xticks([-2, 0, 2])
    ax.set_yticks([-2, 0, 2])
    ax.set_xlabel(r"$\theta_x/\theta_p$")
    ax.set_ylabel(r"$\theta_y/\theta_p$")
    ax.grid(False)
    lp.save(fig, path)
    plt.close(fig)


def edge_over_protected(tolerance, width):
    """theta_edge/theta_p of Eq. eq-filter-tolerance, with the logarithm in the form of
    the page."""
    t = math.sqrt(1 - tolerance)
    return 1 / (1 - width * (math.log(t) + math.log(1 + t) - math.log(tolerance)))


def draw_sigmoid(plt, lp, path):
    """filter-sigmoid.svg."""
    x = np.linspace(0, 1.8, 721)
    fig, ax = plt.subplots(figsize=(6.0, 3.6), layout="constrained")
    ax.axvline(1, color=lp.INK2, lw=1.0, ls=(0, (4, 2)))
    ax.text(0.985, 0.03, r"$\theta_p$", ha="right", va="bottom", fontsize=10.5)
    for tol, color, ls in zip(TOLERANCES, lp.COLORS, ("-", "--", "-.")):
        e = edge_over_protected(tol, WIDTH)
        ax.plot(x, 1 / (1 + np.exp((x / e - 1) / WIDTH)), color=color, ls=ls, lw=1.8, label=f"{tol:g}")
        ax.plot([e], [0.5], ls="none", marker="o", ms=6, color=color)
    ax.set_xlabel(r"$\theta/\theta_p$")
    ax.set_ylabel(r"$\sigma$")
    ax.set_xlim(0, 1.8)
    ax.set_ylim(0, 1.05)
    ax.legend(frameon=False, prop=dict(family="monospace", size=9), title="run.source_filter_tolerance",
              title_fontproperties=dict(family="monospace", size=9), loc="center left")
    lp.save(fig, path)
    plt.close(fig)


def deposits():
    """The magnitude of the two deposits of one slice on the grid, in units of the deposit
    of one particle, and the points of the grid."""
    rng = np.random.default_rng(SEED)
    x = rng.normal(0, SIGMA, N_PART)
    y = rng.normal(0, SIGMA, N_PART)
    theta = rng.normal(0, PHASE_RMS, N_PART)
    n = 2 * int(round(HALF_WIDTH / CELL)) + 1
    grid = (np.arange(n) - n // 2) * CELL
    phasor = np.sin(theta) + 1j * np.cos(theta)
    # The deposit of the particles: bilinear weights on the four points of the cell, and
    # nothing from a particle outside the grid.
    part = np.zeros((n, n), dtype=complex)
    fx = (x - grid[0]) / CELL
    fy = (y - grid[0]) / CELL
    ix = np.floor(fx).astype(int)
    iy = np.floor(fy).astype(int)
    keep = (ix >= 0) & (ix < n - 1) & (iy >= 0) & (iy < n - 1)
    ix, iy, wx, wy, ph = ix[keep], iy[keep], (fx - ix)[keep], (fy - iy)[keep], phasor[keep]
    np.add.at(part, (iy, ix), ph * (1 - wx) * (1 - wy))
    np.add.at(part, (iy, ix + 1), ph * wx * (1 - wy))
    np.add.at(part, (iy + 1, ix), ph * (1 - wx) * wy)
    np.add.at(part, (iy + 1, ix + 1), ph * wx * wy)
    # The coherent source: the sums of fel_coherent_prep, the width ratio from them, and
    # the Gaussian of coherent_gaussian_source with the sum of the deposit of the particles.
    x0, y0 = x.mean(), y.mean()
    sxx, sxy, syy = np.mean((x - x0) ** 2), np.mean((x - x0) * (y - y0)), np.mean((y - y0) ** 2)
    u = (x - x0) / math.sqrt(sxx)
    v = (y - y0) / math.sqrt(syy)
    r2 = u * u + v * v
    e = np.exp(-1j * theta) / N_PART
    psi0 = np.exp(-r2 / 2) / math.sqrt(math.pi)
    g0 = np.sum(psi0 * e)
    g1 = np.sum((1 - r2) * psi0 * e)
    kappa = math.sqrt(abs(np.sum(e)) ** 2 / (4 * math.pi * (abs(g0) ** 2 + abs(g1) ** 2)))
    det = kappa ** 4 * (sxx * syy - sxy ** 2)
    gx, gy = np.meshgrid(grid - x0, grid - y0)
    q = 0.5 * kappa ** 2 * (syy * gx * gx - 2 * sxy * gx * gy + sxx * gy * gy) / det
    gauss = np.where(q < 60, np.exp(-q), 0.0)
    coh = np.sum(phasor) / gauss.sum() * gauss
    return np.abs(part), np.abs(coh), grid


def draw_deposits(plt, lp, path):
    """coherent-deposit.svg."""
    from matplotlib.colors import LinearSegmentedColormap
    part, coh, grid = deposits()
    cmap = LinearSegmentedColormap.from_list("source", ["white", lp.COLORS[0], "#0d2f5e"])
    vmax = float(part.max())
    half = grid[-1] + 0.5 * CELL
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.5), sharey=True, layout="constrained")
    for ax, image, name in zip(axes, (part, coh), ('"deposit"', '"coherent"')):
        im = ax.imshow(image, origin="lower", extent=(-half, half, -half, half), cmap=cmap, vmin=0, vmax=vmax,
                       interpolation="nearest")
        ax.text(0.04, 0.96, name, transform=ax.transAxes, ha="left", va="top", fontsize=9.5, family="monospace")
        ax.set_xlabel(r"$x/\sigma$")
        ax.set_xticks([-4, -2, 0, 2, 4])
        ax.set_yticks([-4, -2, 0, 2, 4])
        ax.grid(False)
    axes[0].set_ylabel(r"$y/\sigma$")
    bar = fig.colorbar(im, ax=axes, shrink=0.9, pad=0.02)
    bar.set_label("source at a point (deposits of one particle)")
    bar.outline.set_visible(False)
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
        draw_angles(plt, lp, out / f"source-angles{args.suffix}")
        draw_sigmoid(plt, lp, out / f"filter-sigmoid{args.suffix}")
        draw_deposits(plt, lp, out / f"coherent-deposit{args.suffix}")


if __name__ == "__main__":
    main()
