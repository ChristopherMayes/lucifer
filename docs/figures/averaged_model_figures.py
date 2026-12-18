#!/usr/bin/env python3
"""
Draw the figures of docs/averaged-model.md.

  python docs/figures/averaged_model_figures.py [--out docs/figures] [--suffix .png]

    step-composition.svg   the six operations of one integration step inside an undulator,
                           in their order, on the beam and on the field
    coupling-factor.svg    the coupling factor of the first three odd harmonics of a planar
                           undulator and of the fundamental of a helical undulator, divided
                           by the rms undulator parameter, as functions of that parameter
    transverse-maps.svg    the operations of the two transverse maps of an averaged segment
                           over the two halves of one integration step

No figure holds a measurement. step-composition.svg and transverse-maps.svg are schematics.
coupling-factor.svg draws Eq. eq-fc of docs/averaged-model.md.

The style and the colors are those of python/lucifer/plot.py, and every figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the images it writes are committed, so the two are kept together.
"""
import argparse
import pathlib

import numpy as np


def bessel_j(n, x):
    """J_n(x) for an integer n, from Bessel's integral by the midpoint rule, which is
    exact to rounding for a periodic integrand."""
    tau = (np.arange(256) + 0.5) * np.pi / 256
    x = np.asarray(x, dtype=float)
    return np.mean(np.cos(n * tau[None, :] - x[..., None] * np.sin(tau[None, :])), axis=-1)


def coupling_over_aw(h, aw):
    """f_c(h)/a_w of a planar undulator for an odd harmonic h, Eq. eq-fc."""
    xi = 0.5 * h * aw ** 2 / (1 + aw ** 2)
    return (-1) ** ((h - 1) // 2) * (bessel_j((h - 1) // 2, xi) - bessel_j((h + 1) // 2, xi))


def box(ax, x, y, w, h, color, fill="white", lw=1.2, ls="-"):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.07", facecolor=fill,
                                edgecolor=color, lw=lw, ls=ls))


def arrow(ax, x0, y0, x1, y1, color):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.2, shrinkA=0, shrinkB=0))


def draw_step(plt, lp, path):
    """step-composition.svg. The coordinates of the drawing are inches."""
    width, height = 7.9, 2.75
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis("off")
    beam, field, ink = lp.COLORS[0], lp.COLORS[1], lp.INK2
    x0, w, gap, h = 0.62, 1.10, 0.12, 0.72
    y_beam, y_field = 1.58, 0.40

    def col(k):
        return x0 + k * (w + gap)

    def cell(k, y, color, number, lines, ls="-", below=False):
        box(ax, col(k), y, w, h, color, ls=ls)
        if number and below:
            ax.text(col(k) + 0.5 * w, y - 0.07, number, ha="center", va="top", fontsize=9, color=color)
        elif number:
            ax.text(col(k) + 0.5 * w, y + h + 0.07, number, ha="center", va="bottom", fontsize=9, color=color)
        for j, line in enumerate(lines):
            ax.text(col(k) + 0.5 * w, y + h * (0.5 + 0.19 * (len(lines) - 1) - 0.38 * j), line, ha="center",
                    va="center", fontsize=8.6)

    ax.text(0.06, y_beam + 0.5 * h, "beam", ha="left", va="center", fontsize=10, color=beam)
    ax.text(0.06, y_field + 0.5 * h, "field", ha="left", va="center", fontsize=10, color=field)
    cell(0, y_beam, beam, "(i)", ("transverse map,", r"first $\delta z/2$"))
    cell(1, y_beam, beam, "(ii)", (r"$(\theta, \gamma)$ over $\delta z$,", "Runge-Kutta"))
    cell(2, y_beam, beam, "(iii)", ("loss to", "the wakes"))
    cell(3, y_beam, beam, "(iv)", ("transverse map,", r"second $\delta z/2$"))
    cell(1, y_field, field, "", ("field at the start", "of the step, held"), ls=(0, (4, 2)))
    cell(4, y_field, field, "(v)", ("source added,", r"propagated $\delta z$"), below=True)
    cell(5, y_field, field, "(vi)", ("slippage",), below=True)
    for k in range(3):
        arrow(ax, col(k) + w, y_beam + 0.5 * h, col(k + 1), y_beam + 0.5 * h, ink)
    arrow(ax, col(4) + w, y_field + 0.5 * h, col(5), y_field + 0.5 * h, ink)
    # The field that drives the particles, and the source that the particles deposit.
    arrow(ax, col(1) + 0.5 * w, y_field + h, col(1) + 0.5 * w, y_beam, field)
    ax.text(col(1) + 0.5 * w + 0.08, 0.5 * (y_field + h + y_beam), "$E$", ha="left", va="center", fontsize=10,
            color=field)
    x_s = col(4) + 0.5 * w
    ax.plot([col(3) + w, x_s], [y_beam + 0.5 * h, y_beam + 0.5 * h], color=beam, lw=1.2, solid_capstyle="butt")
    arrow(ax, x_s, y_beam + 0.5 * h, x_s, y_field + h, beam)
    ax.text(x_s + 0.08, 0.5 * (y_field + h + y_beam), "$S$", ha="left", va="center", fontsize=10, color=beam)
    lp.save(fig, path)
    plt.close(fig)


def draw_coupling(plt, lp, path):
    """coupling-factor.svg."""
    aw = np.linspace(0, 3, 301)
    fig, ax = plt.subplots(figsize=(6.0, 3.6), layout="constrained")
    ax.plot(aw, np.ones_like(aw), color=lp.GRAY, lw=1.8, ls=":")
    ax.text(2.95, 1.03, "helical, $h = 1$", ha="right", va="bottom", fontsize=9, color=lp.INK2)
    styles = ((1, lp.COLORS[0], "-"), (3, lp.COLORS[1], "--"), (5, lp.COLORS[2], "-."))
    for h, color, ls in styles:
        f = coupling_over_aw(h, aw)
        ax.plot(aw, f, color=color, ls=ls, lw=1.8)
        ax.text(2.95, f[-1] + 0.03, f"planar, $h = {h}$", ha="right", va="bottom", fontsize=9, color=lp.INK2)
    ax.axhline(0, color=lp.INK2, lw=0.8)
    ax.set_xlabel("$a_w$")
    ax.set_ylabel("$f_c(h)/a_w$")
    ax.set_xlim(0, 3)
    ax.set_ylim(-0.4, 1.16)
    lp.save(fig, path)
    plt.close(fig)


def draw_maps(plt, lp, path):
    """transverse-maps.svg. The coordinates of the drawing are inches."""
    width, height = 7.9, 2.9
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis("off")
    ink = lp.INK2
    xa, xb = 1.55, 7.45
    xm = 0.5 * (xa + xb)
    gap, kick, h = 0.22, 0.10, 0.62
    rows = (('"bmad"', 1.62, lp.COLORS[0], ("matrix of a quadrupole,", r"$k_1$, $\ell = \delta z/2$"), True),
            ('"genesis"', 0.72, lp.COLORS[1], ("drift with the natural", r"focusing, $\ell = \delta z/2$"), False))
    for name, y, color, lines, kicks in rows:
        ax.text(0.08, y + 0.5 * h, name, ha="left", va="center", fontsize=9.5, color=color, family="monospace")
        for x0, x1 in ((xa + gap, xm - gap), (xm + gap, xb - gap)):
            box(ax, x0, y, x1 - x0, h, color)
            for j, line in enumerate(lines):
                ax.text(0.5 * (x0 + x1), y + h * (0.69 - 0.38 * j), line, ha="center", va="center", fontsize=8.6)
        if kicks:
            for x0, ha in ((xa, "left"), (xb - kick, "right")):
                ax.add_patch(plt.Rectangle((x0, y), kick, h, facecolor=color, edgecolor=color, lw=1.2))
                ax.text(x0 + (0 if ha == "left" else kick), y + h + 0.07, "octupole kick", ha=ha, va="bottom",
                        fontsize=8.6, color=color)
    # The operations between the two halves of the step.
    ax.plot([xm, xm], [0.60, 2.36], color=ink, lw=1.0, ls=(0, (4, 2)))
    ax.text(xm, 2.42, "(ii) and (iii)", ha="center", va="bottom", fontsize=9, color=ink)
    # The axis of the step.
    y_ax = 0.42
    arrow(ax, xa - 0.15, y_ax, xb + 0.3, y_ax, ink)
    for x, label in ((xa, "$s$"), (xm, r"$s + \delta z/2$"), (xb, r"$s + \delta z$")):
        ax.plot([x, x], [y_ax - 0.05, y_ax + 0.05], color=ink, lw=1.0)
        ax.text(x, y_ax - 0.10, label, ha="center", va="top", fontsize=9.5)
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
        draw_step(plt, lp, out / f"step-composition{args.suffix}")
        draw_coupling(plt, lp, out / f"coupling-factor{args.suffix}")
        draw_maps(plt, lp, out / f"transverse-maps{args.suffix}")


if __name__ == "__main__":
    main()
