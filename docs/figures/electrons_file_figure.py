#!/usr/bin/env python3
"""
Draw docs/figures/electrons-file.svg, the schematic of the draw of the electrons of one slice
from the particles of a bunch file, which docs/electrons-mode.md shows.

  python docs/figures/electrons_file_figure.py [--out <image>]

The figure holds no measurement. The particles of a file are drawn in the plane of the
arrival coordinate and the relative momentum deviation, with a correlation between the two.
Those within the sampling window of one slice are its candidates. The line is the weighted
linear fit of the momentum deviation of the candidates against the arrival coordinate. The
electrons of the slice are drawn as load_electrons_from_bunch of src/fel_init_mod.f90 draws
them: an electron takes the residual of a candidate from the line, is displaced by the
kernel, and is placed about the line at a uniform position within the slice. The residual
and the kernel carry the factor sqrt((n - q) / (n - 2)) for the two parameters of the
line, where q is the square of the length of the slice over 12 times the variance of the
arrival coordinates of the candidates. Every count is for the picture, and the positions
come from a generator with a fixed seed.

The style and the colors are those of python/lucifer/plot.py, and the figure is written
through lucifer.plot.save. The script is run by hand and the image is committed with its
line of docs/figures/sources.tsv.
"""
import argparse
import pathlib

import numpy as np

N_FILE = 150          # particles of the file drawn
N_ELECTRONS = 260     # electrons of the slice drawn
WINDOW = 1.0          # the sampling window, the unit of the horizontal axis
SLICE = 0.22          # the slice
CHIRP = 2.4           # momentum deviation per window, in units of the rms of the residuals
SEED = 20261206
SIZE = (6.6, 3.6)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=str(pathlib.Path(__file__).parent / "electrons-file.svg"))
    args = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import lucifer.plot as lp

    rng = np.random.default_rng(SEED)
    tau = rng.uniform(-1.25, 1.25, N_FILE)
    delta = CHIRP * tau + rng.standard_normal(N_FILE)
    inside = np.abs(tau) < 0.5 * WINDOW
    n = int(inside.sum())
    slope, mean = np.polyfit(tau[inside], delta[inside], 1)
    resid = delta[inside] - mean - slope * tau[inside]
    h = (4 / (3 * n)) ** 0.2
    pick = rng.integers(0, n, N_ELECTRONS)
    grow = np.sqrt((n - SLICE ** 2 / (12 * tau[inside].var())) / (n - 2))
    kick = h * resid.std() * rng.standard_normal(N_ELECTRONS)
    e_tau = rng.uniform(-0.5 * SLICE, 0.5 * SLICE, N_ELECTRONS)
    e_delta = mean + slope * e_tau + grow * (resid[pick] + kick) / np.sqrt(1 + h * h)

    with lp._style():
        fig, ax = plt.subplots(figsize=SIZE, layout="constrained")
        ax.axvspan(-0.5 * WINDOW, 0.5 * WINDOW, color=lp.COLORS[0], alpha=0.08, lw=0)
        ax.axvspan(-0.5 * SLICE, 0.5 * SLICE, color=lp.COLORS[2], alpha=0.16, lw=0)
        ax.scatter(tau[~inside], delta[~inside], s=16, color=lp.GRAY, linewidths=0, zorder=2, label="particles of the file")
        ax.scatter(tau[inside], delta[inside], s=16, color=lp.COLORS[0], linewidths=0, zorder=3,
                   label="candidates of the slice")
        edge = np.array([-0.5 * WINDOW, 0.5 * WINDOW])
        ax.plot(edge, mean + slope * edge, color=lp.COLORS[1], lw=1.8, zorder=4, label="linear fit")
        ax.scatter(e_tau, e_delta, s=3.5, color=lp.COLORS[2], linewidths=0, zorder=5, label="electrons of the slice")
        ax.set_xlim(-1.3, 1.3)
        ax.set_xticks([-0.5 * WINDOW, -0.5 * SLICE, 0.5 * SLICE, 0.5 * WINDOW],
                      [r"$s_i - W/2$", "", "", r"$s_i + W/2$"])
        ax.text(0.0, -0.035, r"$\Delta s$", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=9.5)
        ax.set_yticks([])
        ax.set_xlabel(r"$\tau$")
        ax.set_ylabel(r"$\delta$")
        ax.grid(False)
        ax.legend(frameon=False, fontsize=8.5, loc="upper left", markerscale=1.6)
        lp.save(fig, args.out)
        plt.close(fig)


if __name__ == "__main__":
    main()
