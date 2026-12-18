#!/usr/bin/env python3
"""
Draw the figures of docs/window-and-step.md.

  python docs/figures/window_step_figures.py [--out docs/figures] [--suffix .png]

    chart-phase.svg   the phase of a particle as the sum of the reference phase of the beam
                      and of the lag that the coordinate z of the particle contains, before
                      and after one integration step
    step-slip.svg     the planes of the field over the slices of the beam in successive
                      steps, for a slippage of one plane and of two planes in a step

Both figures are schematics and hold no measurement. Every count and every length drawn
is for the picture. The window of the page is docs/figures/window.svg, which
docs/figures/window_figure.py draws.

The style and the colors are those of python/lucifer/plot.py, and every figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the images it writes are committed, so the two are kept together.
"""
import argparse
import pathlib

import numpy as np

# chart-phase.svg: lengths in wavelengths. The reference phase before the step and its
# advance over the step, in turns, and the z of the particle before and after.
PHI0 = 0.15
DPHI0 = 0.30
Z_J = (2.40, 2.15)

# step-slip.svg: slices drawn, steps drawn, and the slice whose planes are marked.
N_SLICE = 10
N_STEP = 4
MARKED = 7


def arrow(ax, x0, y0, x1, y1, color, style="-|>", lw=1.1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, shrinkA=0, shrinkB=0))


def draw_chart(plt, lp, path):
    """chart-phase.svg."""
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    ax.set_position([0.02, 0.02, 0.96, 0.96])
    ax.axis("off")
    ax.set_xlim(-1.45, 4.3)
    ax.set_ylim(-4.75, 1.75)
    wave, beam, ink = lp.COLORS[1], lp.COLORS[0], lp.INK2
    z = np.linspace(-0.6, 3.6, 600)
    for row, (y0, phi0, zj, name) in enumerate(((0.0, PHI0, Z_J[0], "at $s$"),
                                                (-3.1, PHI0 + DPHI0, Z_J[1], r"at $s + \delta z$"))):
        ax.plot([-0.6, 3.6], [y0, y0], color=ink, lw=0.8)
        arrow(ax, 3.6, y0, 3.85, y0, ink)
        ax.text(3.9, y0, "$z$", va="center", fontsize=10)
        ax.plot(z, y0 + 0.62 * np.cos(2 * np.pi * (phi0 + z)), color=wave, lw=1.4)
        ax.plot([0, 0], [y0 - 0.85, y0 + 0.85], color=ink, lw=0.8, ls=(0, (4, 3)))
        ax.text(-1.40, y0 + 0.45, name, ha="left", va="center", fontsize=10)
        # The reference phase: the phase of the wave at z = 0, drawn as the distance to the
        # crest behind it.
        crest = -phi0
        ax.annotate("", xy=(0, y0 + 0.98), xytext=(crest, y0 + 0.98),
                    arrowprops=dict(arrowstyle="<|-|>", color=wave, lw=1.0, shrinkA=0, shrinkB=0))
        ax.plot([crest, crest], [y0 + 0.62, y0 + 1.05], color=wave, lw=0.7)
        ax.text(0.5 * crest, y0 + 1.12, r"$\varphi_0$", ha="center", va="bottom", color=wave, fontsize=10)
        # The particle and its lag.
        yj = y0 + 0.62 * np.cos(2 * np.pi * (phi0 + zj))
        ax.plot([zj, zj], [y0, yj], color=beam, lw=0.8)
        ax.plot([zj], [yj], "o", color=beam, ms=7, zorder=3)
        ax.annotate("", xy=(zj, y0 - 0.98), xytext=(0, y0 - 0.98),
                    arrowprops=dict(arrowstyle="<|-|>", color=beam, lw=1.0, shrinkA=0, shrinkB=0))
        ax.plot([zj, zj], [y0 - 1.05, y0], color=beam, lw=0.7)
        ax.text(0.5 * zj, y0 - 1.08, r"$k_s z_j/\beta_j$", ha="center", va="top", color=beam, fontsize=10)
        if row == 0:
            ax.text(0.03, y0 - 0.80, r"$t = t_{\mathrm{ref}}$", ha="left", va="center", fontsize=9, color=ink)
            ax.annotate("", xy=(2.0, y0 + 0.98), xytext=(1.0, y0 + 0.98),
                        arrowprops=dict(arrowstyle="<|-|>", color=ink, lw=0.9, shrinkA=0, shrinkB=0))
            ax.text(1.5, y0 + 1.06, r"$\beta_j \lambda_s$", ha="center", va="bottom", fontsize=9.5, color=ink)
            ax.text(zj + 0.12, yj + 0.05, r"particle $j$", ha="left", va="bottom", color=beam, fontsize=9.5)
            ax.text(3.6, y0 + 1.10, "head", ha="right", va="bottom", fontsize=9.5, color=ink)
    # The motion of the particle over the step.
    y1 = -3.1
    ax.plot([Z_J[0]], [y1 + 0.62 * np.cos(2 * np.pi * (PHI0 + DPHI0 + Z_J[0]))], "o", mfc="white", mec=beam,
            ms=7, zorder=2)
    ax.text(1.9, -1.62, r"$\theta_j = \varphi_0 + k_s z_j/\beta_j$", ha="center", va="center", fontsize=11)
    lp.save(fig, path)
    plt.close(fig)


def draw_step_slip(plt, lp, path):
    """step-slip.svg."""
    fig, axes = plt.subplots(2, 1, figsize=(6.6, 5.0), sharex=True, layout="constrained")
    even, odd, ink = lp.COLORS[0], lp.COLORS[1], lp.INK2
    for ax, r in zip(axes, (1, 2)):
        for n in range(N_STEP):
            for i in range(1, N_SLICE + 1):
                p = i - r * n                      # the plane over slice i at step n
                if p < 1:
                    ax.add_patch(plt.Rectangle((i - 0.5, n - 0.36), 1, 0.72, facecolor="white", edgecolor=lp.GRAY,
                                               lw=0.7))
                    continue
                color = even if p % 2 == 0 else odd
                ax.add_patch(plt.Rectangle((i - 0.5, n - 0.36), 1, 0.72, facecolor=color, alpha=0.30,
                                           edgecolor="none"))
                ax.add_patch(plt.Rectangle((i - 0.5, n - 0.36), 1, 0.72, facecolor="none", edgecolor=color, lw=0.9))
                ax.text(i, n, str(p), ha="center", va="center", fontsize=9, color=lp.INK)
        ax.add_patch(plt.Rectangle((MARKED - 0.5, -0.5), 1, N_STEP, facecolor="none", edgecolor=lp.INK, lw=1.6,
                                   zorder=4))
        ax.set_ylim(N_STEP - 0.5, -1.0)
        ax.set_yticks(range(N_STEP))
        ax.set_ylabel("step")
        ax.grid(False)
        ax.text(1.01, 0.5, f"$r = {r}$", transform=ax.transAxes, ha="left", va="center", fontsize=11)
        for side in ("left", "bottom"):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=0)
    axes[1].set_xlim(0.4, N_SLICE + 0.6)
    axes[1].set_xticks(range(1, N_SLICE + 1))
    axes[1].set_xlabel("slice $i$")
    arrow(axes[0], 6.0, -0.72, 10.4, -0.72, ink)
    axes[0].text(5.85, -0.72, "slippage", ha="right", va="center", fontsize=9.5, color=ink, clip_on=False)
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
        draw_chart(plt, lp, out / f"chart-phase{args.suffix}")
        draw_step_slip(plt, lp, out / f"step-slip{args.suffix}")


if __name__ == "__main__":
    main()
