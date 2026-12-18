#!/usr/bin/env python3
"""
Draw the figures of docs/unaveraged-mode.md.

  python docs/figures/unaveraged_mode_figures.py [--out docs/figures] [--suffix .png]

    substep-splitting.svg   the substeps of a segment: the two halves of the magnetic push,
                            the kick and the deposit at the midpoint, and the planes of the
                            field at the midpoints with the transports at the two ends
    entrance-ramp.svg       the envelope and the field of a planar undulator through its
                            entrance ramp, and the transverse momentum and the position of
                            a particle on the axis
    ledger-terms.svg        the terms of the energy ledger and the transfers between them

No figure holds a measurement. substep-splitting.svg and ledger-terms.svg are schematics.
entrance-ramp.svg draws the potential that docs/unaveraged-mode.md states for a planar
undulator, a_x = a_0 g(s) cos(k_u s) on the axis, with the sin^2 envelope over N_RAMP
periods. The field is b_y = da_x/ds with the term in g', the momentum of a particle that
enters on the axis without transverse momentum is u_x = a_x by the first of Eqs.
eq-unavgode, and its position is the integral of u_x/u_s with u_s held constant.

The style and the colors are those of python/lucifer/plot.py, and every figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the images it writes are committed, so the two are kept together.
"""
import argparse
import pathlib

import numpy as np

# substep-splitting.svg: the substeps drawn.
N_SUBSTEP = 3
# entrance-ramp.svg: the periods of the ramp, the periods drawn, and the points in a period.
N_RAMP = 2
N_PERIOD = 5
N_POINT = 400


def arrow(ax, x0, y0, x1, y1, color, style="-|>", lw=1.2):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), annotation_clip=False,
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, shrinkA=0, shrinkB=0))


def box(ax, x, y, w, h, color, lines, fontsize=9, ls="-"):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.07", facecolor="white",
                                edgecolor=color, lw=1.2, ls=ls))
    for j, line in enumerate(lines):
        ax.text(x + 0.5 * w, y + 0.5 * h + 0.19 * (0.5 * (len(lines) - 1) - j), line, ha="center", va="center",
                fontsize=fontsize)


def draw_substep(plt, lp, path):
    """substep-splitting.svg. The coordinates of the drawing are inches."""
    width, height = 7.6, 3.2
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis("off")
    beam, field, ink = lp.COLORS[0], lp.COLORS[1], lp.INK2
    z0, d = 1.25, 1.72
    y_beam, y_mid, y_end = 2.30, 1.10, 0.42
    z = [z0 + n * d for n in range(N_SUBSTEP + 1)]
    mid = [z0 + (n + 0.5) * d for n in range(N_SUBSTEP + 1)]      # the last is beyond the exit
    for n, x in enumerate(z):
        ax.plot([x, x], [0.22, 2.72], color=lp.GRAY, lw=0.8, zorder=1)
        name = f"$z_{n}$" + (", entrance" if n == 0 else ", exit" if n == N_SUBSTEP else "")
        ax.text(x, 2.78, name, ha="center", va="bottom", fontsize=9.5)
    ax.text(0.08, y_beam, "beam", ha="left", va="center", fontsize=10, color=beam)
    ax.text(0.08, y_mid, "field", ha="left", va="center", fontsize=10, color=field)
    for n in range(N_SUBSTEP):
        arrow(ax, z[n] + 0.04, y_beam, mid[n] - 0.09, y_beam, beam)
        arrow(ax, mid[n] + 0.09, y_beam, z[n + 1] - 0.04, y_beam, beam)
        ax.plot([mid[n]], [y_beam], ls="none", marker="o", ms=7, color=beam, zorder=3)
        # The kick from the plane of the midpoint and the source into the same plane.
        arrow(ax, mid[n] - 0.07, y_mid + 0.13, mid[n] - 0.07, y_beam - 0.13, field, lw=1.0)
        arrow(ax, mid[n] + 0.07, y_beam - 0.13, mid[n] + 0.07, y_mid + 0.13, beam, lw=1.0)
        ax.text(mid[n] + 0.14, 0.5 * (y_beam + y_mid), f"$2S_{n}$", ha="left", va="center", fontsize=9.5, color=beam)
        arrow(ax, mid[n] + 0.10, y_mid, mid[n + 1] - 0.10, y_mid, field)
        ax.text(0.5 * (mid[n] + mid[n + 1]) + 0.18, y_mid - 0.07, "$D_h$", ha="center", va="top", fontsize=9.5,
                color=field)
    for n in range(N_SUBSTEP + 1):
        ax.plot([mid[n]], [y_mid], ls="none", marker="o", ms=7, mfc="white", mec=field, mew=1.6, zorder=3)
        ax.text(mid[n], y_mid - 0.14, f"$M_{n}$", ha="center", va="top", fontsize=9.5, color=field)
    ax.text(0.5 * (z[0] + mid[0]), y_beam + 0.09, "half push", ha="center", va="bottom", fontsize=8.8, color=beam)
    ax.text(0.5 * (mid[0] + z[1]), y_beam + 0.09, "half push", ha="center", va="bottom", fontsize=8.8, color=beam)
    ax.text(mid[0] - 0.14, 0.5 * (y_beam + y_mid), "kick", ha="right", va="center", fontsize=8.8, color=field)
    # The transports at the two ends of the segment.
    for x in (z[0], z[-1]):
        ax.plot([x], [y_end], ls="none", marker="s", ms=7, mfc="white", mec=field, mew=1.6, zorder=3)
    ax.text(z[0] - 0.12, y_end, "$E(z_0)$", ha="right", va="center", fontsize=9.5, color=field)
    ax.text(z[-1] - 0.12, y_end, f"$E(z_{N_SUBSTEP})$", ha="right", va="center", fontsize=9.5, color=field)
    arrow(ax, z[0] + 0.09, y_end + 0.07, mid[0] - 0.10, y_mid - 0.08, field)
    ax.text(0.5 * (z[0] + mid[0]) + 0.12, 0.5 * (y_end + y_mid) - 0.10, "$D_{h/2}$", ha="left", va="top",
            fontsize=9.5, color=field)
    arrow(ax, mid[-1] - 0.10, y_mid - 0.08, z[-1] + 0.09, y_end + 0.07, field)
    ax.text(0.5 * (z[-1] + mid[-1]) + 0.10, 0.5 * (y_end + y_mid) - 0.10, "$D_{-h/2}$", ha="left", va="top",
            fontsize=9.5, color=field)
    lp.save(fig, path)
    plt.close(fig)


def ramp():
    """s/lambda_u, the envelope, the field b_y/(a_0 k_u), the momentum u_x/a_0 and the
    position k_u u_s x/a_0 of a particle on the axis."""
    t = np.linspace(0, N_PERIOD, N_PERIOD * N_POINT + 1)          # s/lambda_u
    phase = 2 * np.pi * t
    g = np.where(t < N_RAMP, np.sin(0.5 * np.pi * t / N_RAMP) ** 2, 1.0)
    dg = np.where(t < N_RAMP, np.sin(np.pi * t / N_RAMP) / (4 * N_RAMP), 0.0)       # g'/k_u
    b = dg * np.cos(phase) - g * np.sin(phase)
    u = g * np.cos(phase)
    x = np.concatenate(([0.0], np.cumsum(0.5 * (u[1:] + u[:-1]) * np.diff(phase))))
    return t, g, b, u, x


def draw_ramp(plt, lp, path):
    """entrance-ramp.svg."""
    t, g, b, u, x = ramp()
    fig, axes = plt.subplots(3, 1, figsize=(6.2, 5.0), sharex=True, layout="constrained")
    rows = ((b, lp.COLORS[0], r"$b_y/a_0 k_u$"), (u, lp.COLORS[1], r"$u_x/a_0$"), (x, lp.COLORS[2], r"$k_u u_s\,x/a_0$"))
    for ax, (y, color, label) in zip(axes, rows):
        ax.axvspan(0, N_RAMP, color=lp.GRAY, alpha=0.14, lw=0)
        ax.axhline(0, color=lp.INK2, lw=0.8)
        ax.plot(t, y, color=color, lw=1.6)
        ax.set_ylabel(label)
        ax.set_ylim(-1.25, 1.25)
        ax.set_yticks([-1, 0, 1])
    for sign in (1, -1):
        axes[0].plot(t, sign * g, color=lp.INK2, lw=1.0, ls=(0, (4, 2)))
    axes[0].text(0.45 * N_RAMP, 0.93, r"$\pm g(s)$", ha="right", va="center", fontsize=9.5, color=lp.INK2)
    axes[0].text(0.5 * N_RAMP, -1.02, "ramp", ha="center", va="center", fontsize=9.5, color=lp.INK2)
    axes[-1].set_xlim(0, N_PERIOD)
    axes[-1].set_xlabel(r"$s/\lambda_u$")
    lp.save(fig, path)
    plt.close(fig)


def draw_ledger(plt, lp, path):
    """ledger-terms.svg. The coordinates of the drawing are inches."""
    width, height = 7.4, 3.0
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis("off")
    beam, field, ink = lp.COLORS[0], lp.COLORS[1], lp.INK2
    w, h = 1.75, 0.80
    x_beam, x_field, x_esc = 0.35, 2.95, 5.40
    y_top, y_low = 1.85, 0.30
    box(ax, x_beam, y_top, w, h, beam, (r"$E_{\mathrm{beam}}$", "the beam"))
    box(ax, x_field, y_top, w, h, field, ("$U$", "the field in the window"), fontsize=8.8)
    box(ax, x_esc, y_top, w, h, field, (r"$U_{\mathrm{esc}}$", "the escaped field"))
    box(ax, x_beam, y_low, w, h, ink, (r"$E_{\mathrm{rad}}$", "radiated under bmad_com"), fontsize=8.8)
    box(ax, x_field, y_low, w, h, ink, (r"$U_{\mathrm{sp}}$", "the energy of the deposits"), fontsize=8.8,
        ls=(0, (4, 2)))
    yc = y_top + 0.5 * h
    arrow(ax, x_beam + w + 0.05, yc, x_field - 0.05, yc, ink, style="<|-|>")
    ax.text(0.5 * (x_beam + w + x_field), yc + 0.08, "kick and", ha="center", va="bottom", fontsize=8.8, color=ink)
    ax.text(0.5 * (x_beam + w + x_field), yc - 0.08, "deposit", ha="center", va="top", fontsize=8.8, color=ink)
    arrow(ax, x_field + w + 0.05, yc, x_esc - 0.05, yc, ink)
    ax.text(0.5 * (x_field + w + x_esc), yc + 0.08, "slippage", ha="center", va="bottom", fontsize=8.8, color=ink)
    arrow(ax, x_beam + 0.5 * w, y_top - 0.05, x_beam + 0.5 * w, y_low + h + 0.05, ink)
    ax.text(x_beam + 0.5 * w + 0.10, 0.5 * (y_top + y_low + h), "damping", ha="left", va="center", fontsize=8.8,
            color=ink)
    arrow(ax, x_field + 0.5 * w, y_low + h + 0.05, x_field + 0.5 * w, y_top - 0.05, ink)
    ax.text(x_field + 0.5 * w + 0.10, 0.5 * (y_top + y_low + h), r"$\sum|\Delta E_{\mathrm{src}}|^2$", ha="left",
            va="center", fontsize=9.5, color=ink)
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
        draw_substep(plt, lp, out / f"substep-splitting{args.suffix}")
        draw_ramp(plt, lp, out / f"entrance-ramp{args.suffix}")
        draw_ledger(plt, lp, out / f"ledger-terms{args.suffix}")


if __name__ == "__main__":
    main()
