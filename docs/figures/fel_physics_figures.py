#!/usr/bin/env python3
"""
Draw the figures of docs/fel-physics.md.

  python docs/figures/fel_physics_figures.py [--out docs/figures] [--suffix .png]

    walk-of-a-line.svg     the walk of a line: two FEL segments, one of each method, the
                           interludes between and after them, and the positions of the
                           comb at which a row of the statistics file is written
    fel-growth.svg         the energy of the pulse and the bunching of the beam along a
                           line of four undulators, for a bunch that starts from noise
    fel-pulse.svg          the power along the window at three positions of that line
    fel-phase-space.svg    the electrons of one slice in the plane of the phase and the
                           energy at the same three positions, with the separatrix of the
                           field at the slice

No figure holds a measurement, and none is a run of Lucifer. walk-of-a-line.svg is a
schematic, and its numbers of elements, of steps and of records are for the picture.

The other three figures are drawn from one integration, by this script, of the
one-dimensional equations of the FEL in the variables scaled by the Pierce parameter rho,

    d theta_j/dz = p_j,    dp_j/dz = -2 Re[A exp(i theta_j)],
    (d/dz + d/ds) A = chi(s) <exp(-i theta)>,

where z is the distance along the undulator in units of lambda_u/(4 pi rho), s is the
position in the window in units of the cooperation length lambda_s/(4 pi rho),
p = (gamma - gamma_0)/(rho gamma_0), |A|^2 is the power in units of rho times the power of
the beam, and chi is the current in units of its peak. The integration is arranged as the
walk of the averaged model is: the particles of every slice take a step of the fourth-order
Runge-Kutta method with the field held constant, the source of the step is added to the
field, and the field is moved by one slice toward the head each time the slippage exceeds
0.8 of a slice. In a break the field is unchanged, and the phases and the slippage advance
at 1/(1 + a_w^2) of their rate in the undulator. The bunch starts with the energy of the
reference and with a bunching of rms BUNCHING_0 in each slice, of independent phases, drawn
with the seed SEED. That amplitude, the lattice and the bunch are set for the picture.

The style and the colors are those of python/lucifer/plot.py, and every figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the images it writes are committed, so the two are kept together.
"""
import argparse
import math
import pathlib

import numpy as np

# The elements of the line, in inches: the two segments with the number of steps drawn in
# each, the quadrupoles of the two interludes, and the spacing of the comb.
SEGMENTS = (("averaged", 0.75, 2.75, 8), ("unaveraged", 3.95, 5.95, 40))
QUADS = (3.25, 6.45)
QUAD_HALF = 0.10
LINE_END = 7.15
COMB = 0.80

# The one-dimensional model, in the scaled units of the module header: the slices of the
# window and the particles of a slice, the slice spacing, the steps of an undulator in one
# slice of slippage, the undulators and the breaks between them, the factor
# 1/(1 + a_w^2) of a break, the start-up bunching, the first and the last slice of the flat
# part of the current with the slices of each of its edges, and the positions of the three
# snapshots along the line.
SEED = 20261218
N_SLICE, N_PART = 480, 128
SPACING = 0.1
STEPS_IN_SLICE = 4
N_UND, UND_LENGTH, BREAK_LENGTH = 4, 3.6, 0.6
BREAK_FACTOR = 0.5
BUNCHING_0 = 2.0e-3
FLAT, EDGE = (30, 300), 20
SNAPSHOTS = (3.6, 11.2, 14.4)


def arrow(ax, x0, y0, x1, y1, color, style="-|>", lw=1.1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), annotation_clip=False,
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, shrinkA=0, shrinkB=0))


def draw_walk(plt, lp, path):
    """walk-of-a-line.svg. The coordinates of the drawing are inches."""
    width, height = 7.6, 2.8
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis("off")
    seg, bmad, ink = lp.COLORS[0], lp.COLORS[1], lp.INK2
    y, half = 1.45, 0.24
    start = SEGMENTS[0][1]
    ax.plot([start, LINE_END], [y, y], color=ink, lw=1.0, zorder=1)
    for method, x0, x1, n in SEGMENTS:
        ax.add_patch(plt.Rectangle((x0, y - half), x1 - x0, 2 * half, facecolor="white", edgecolor="none", zorder=2))
        ax.add_patch(plt.Rectangle((x0, y - half), x1 - x0, 2 * half, facecolor=seg, alpha=0.14, edgecolor="none",
                                   zorder=2))
        for x in np.linspace(x0, x1, n + 1)[1:-1]:
            ax.plot([x, x], [y - half, y + half], color=seg, lw=0.6, zorder=3)
        ax.add_patch(plt.Rectangle((x0, y - half), x1 - x0, 2 * half, facecolor="none", edgecolor=seg, lw=1.2,
                                   zorder=4))
        ax.text(0.5 * (x0 + x1), y - half - 0.10, f"fel_method = {method}", ha="center", va="top", fontsize=8.6,
                family="monospace", color=seg)
    for x in QUADS:
        ax.add_patch(plt.Rectangle((x - QUAD_HALF, y - 0.19), 2 * QUAD_HALF, 0.38, facecolor="white",
                                   edgecolor=bmad, lw=1.2, zorder=4))
    breaks = ((SEGMENTS[0][2], SEGMENTS[1][1]), (SEGMENTS[1][2], LINE_END))
    for x0, x1 in breaks:
        ax.text(0.5 * (x0 + x1), y - half - 0.10, "interlude", ha="center", va="top", fontsize=9, color=bmad)
    # What advances the beam and the field in each part.
    y_text = y - half - 0.52
    ax.text(0.5 * sum(SEGMENTS[0][1:3]), y_text, "beam and field,\nintegration steps", ha="center", va="top",
            fontsize=9, color=ink, linespacing=1.35)
    ax.text(0.5 * sum(SEGMENTS[1][1:3]), y_text, "beam and field,\nsubsteps", ha="center", va="top", fontsize=9,
            color=ink, linespacing=1.35)
    for x0, x1 in breaks:
        ax.text(0.5 * (x0 + x1), y_text, "beam: Bmad\nfield: free space", ha="center", va="top", fontsize=9,
                color=ink, linespacing=1.35)
    # The comb: a row at each multiple of its spacing and at the end of each element.
    ends = [SEGMENTS[0][2], QUADS[0] - QUAD_HALF, QUADS[0] + QUAD_HALF, SEGMENTS[1][1], SEGMENTS[1][2],
            QUADS[1] - QUAD_HALF, QUADS[1] + QUAD_HALF, LINE_END]
    comb = sorted(set(np.round(np.concatenate((np.arange(start, LINE_END, COMB), ends)), 3)))
    ax.plot(comb, [y + half + 0.20] * len(comb), ls="none", marker="v", ms=5.5, color=ink, zorder=3)
    ax.text(start - 0.12, y + half + 0.21, "records", ha="right", va="center", fontsize=9, color=ink)
    arrow(ax, start, 2.52, LINE_END, 2.52, ink)
    ax.text(start, 2.59, "run.track_start", ha="left", va="bottom", fontsize=8.6, family="monospace", color=ink)
    ax.text(LINE_END, 2.59, "run.track_end", ha="right", va="bottom", fontsize=8.6, family="monospace", color=ink)
    ax.text(0.5 * (start + LINE_END), 2.59, "the walk", ha="center", va="bottom", fontsize=9.5, color=ink)
    lp.save(fig, path)
    plt.close(fig)


def slip(field, total):
    """Move the field by one slice toward the head each time the accumulated slippage, in
    slices, exceeds 0.8, with a field of zero entering at the tail."""
    while total > 0.8:
        total -= 1
        field = np.roll(field, 1)
        field[0] = 0
    return field, total


def model():
    """Integrate the one-dimensional equations of the module header. Returns the current
    of the slices, the ends of the undulators, the rows (z, energy of the pulse, mean
    bunching) of every step, and at each of SNAPSHOTS the tuple (z, field, phases, p)."""
    rng = np.random.default_rng(SEED)
    k = np.arange(N_SLICE)
    ramp = np.clip((k - FLAT[0]) / EDGE + 0.5, 0, 1) * np.clip((FLAT[1] - k) / EDGE + 0.5, 0, 1)
    chi = np.sin(0.5 * np.pi * ramp) ** 2
    # Evenly spaced phases, displaced so that slice k has the bunching b_k.
    even = 2 * np.pi * (np.arange(N_PART) + 0.5) / N_PART
    b = BUNCHING_0 * (rng.normal(size=N_SLICE) + 1j * rng.normal(size=N_SLICE)) / math.sqrt(2)
    theta = even[None, :] + 2 * np.abs(b)[:, None] * np.sin(even[None, :] - np.angle(-b)[:, None])
    p = np.zeros_like(theta)
    field = np.zeros(N_SLICE, dtype=complex)
    dz = SPACING / STEPS_IN_SLICE
    z, slipped = 0.0, 0.0
    rows, snaps, ends = [], [], []

    def rate(th, pp):
        return pp, -2 * np.real(field[:, None] * np.exp(1j * th))

    def record():
        bunching = np.abs(np.exp(-1j * theta).mean(axis=1))
        rows.append((z, np.sum(np.abs(field) ** 2) * SPACING, np.sum(chi * bunching) / chi.sum()))
        if len(snaps) < len(SNAPSHOTS) and z >= SNAPSHOTS[len(snaps)] - 1e-9:
            snaps.append((z, field.copy(), theta.copy(), p.copy()))

    record()
    for und in range(N_UND):
        ends.append((z, z + UND_LENGTH))
        for _ in range(int(round(UND_LENGTH / dz))):
            k1 = rate(theta, p)
            k2 = rate(theta + 0.5 * dz * k1[0], p + 0.5 * dz * k1[1])
            k3 = rate(theta + 0.5 * dz * k2[0], p + 0.5 * dz * k2[1])
            k4 = rate(theta + dz * k3[0], p + dz * k3[1])
            theta = theta + dz / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            p = p + dz / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            field = field + dz * chi * np.exp(-1j * theta).mean(axis=1)
            field, slipped = slip(field, slipped + dz / SPACING)
            z += dz
            record()
        if und < N_UND - 1:
            theta = theta + p * BREAK_LENGTH * BREAK_FACTOR
            field, slipped = slip(field, slipped + BREAK_LENGTH * BREAK_FACTOR / SPACING)
            z += BREAK_LENGTH
            record()
    return chi, ends, np.array(rows), snaps


def draw_growth(plt, lp, path, chi, ends, rows, snaps):
    """fel-growth.svg. The distance is in one-dimensional gain lengths, sqrt(3) to the unit
    of the model."""
    to_gain = math.sqrt(3)
    fig, axes = plt.subplots(2, 1, figsize=(6.4, 4.4), sharex=True, layout="constrained")
    series = ((rows[:, 1], lp.COLORS[0], r"$U$  ($\rho P_b\,\ell_c/c$)"), (rows[:, 2], lp.COLORS[1], r"$\langle|b|\rangle$"))
    for ax, (y, color, label) in zip(axes, series):
        for z0, z1 in ends:
            ax.axvspan(to_gain * z0, to_gain * z1, color=lp.GRAY, alpha=0.14, lw=0)
        ax.semilogy(to_gain * rows[1:, 0], y[1:], color=color, lw=1.8)
        for (z, *_), name in zip(snaps, "abc"):
            ax.axvline(to_gain * z, color=lp.INK2, lw=0.9, ls=(0, (4, 2)))
        ax.set_ylabel(label)
    for (z, *_), name in zip(snaps, "abc"):
        axes[0].text(to_gain * z - 0.25, 0.93, name, transform=axes[0].get_xaxis_transform(), ha="right", va="top",
                     fontsize=10.5)
    axes[0].text(to_gain * 0.5 * sum(ends[0]), 0.08, "undulator", transform=axes[0].get_xaxis_transform(),
                 ha="center", va="bottom", fontsize=9, color=lp.INK2)
    axes[-1].set_xlim(0, to_gain * ends[-1][1])
    axes[-1].set_xlabel("$z/L_{1D}$")
    lp.save(fig, path)
    plt.close(fig)


def draw_pulse(plt, lp, path, chi, ends, rows, snaps):
    """fel-pulse.svg."""
    s = np.arange(N_SLICE) * SPACING
    fig, axes = plt.subplots(len(snaps), 1, figsize=(6.4, 4.8), sharex=True, layout="constrained")
    for ax, (z, field, _, _), name in zip(axes, snaps, "abc"):
        power = np.abs(field) ** 2
        top = 1.15 * power.max()
        ax.fill_between(s, 0, 0.9 * top * chi, color=lp.GRAY, alpha=0.22, lw=0)
        ax.plot(s, power, color=lp.COLORS[0], lw=1.4)
        ax.set_ylim(0, top)
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 3), useMathText=True)
        ax.set_ylabel(r"$P/\rho P_b$")
        ax.text(0.985, 0.90, name, transform=ax.transAxes, ha="right", va="top", fontsize=10.5)
    axes[0].text(s[FLAT[1]] + 3.2, 0.5, "current", transform=axes[0].get_xaxis_transform(), ha="left",
                 va="center", fontsize=9, color=lp.INK2)
    axes[0].annotate("", xy=(s[FLAT[1]] + 0.2, 0.5), xytext=(s[FLAT[1]] + 3.0, 0.5),
                     xycoords=axes[0].get_xaxis_transform(), textcoords=axes[0].get_xaxis_transform(),
                     arrowprops=dict(arrowstyle="-|>", color=lp.INK2, lw=0.9, shrinkA=0, shrinkB=0))
    axes[-1].set_xlim(0, s[-1])
    axes[-1].set_xlabel(r"position in the window, from the tail  ($\ell_c$)")
    lp.save(fig, path)
    plt.close(fig)


def draw_phase_space(plt, lp, path, chi, ends, rows, snaps):
    """fel-phase-space.svg. The slice is the one of the largest power within the bunch at
    the last snapshot."""
    ks = int(np.argmax(np.abs(snaps[-1][1]) ** 2 * (chi > 0.99)))
    fig, axes = plt.subplots(1, len(snaps), figsize=(7.4, 3.0), sharex=True, layout="constrained")
    psi = np.linspace(0, 2 * np.pi, 361)
    for ax, (z, field, theta, p), name in zip(axes, snaps, "abc"):
        amp, phase = abs(field[ks]), np.angle(field[ks])
        bucket = 2 * np.sqrt(amp * np.maximum(0.0, 1 - np.sin(psi + phase)))
        for sign in (1, -1):
            ax.plot(psi / np.pi, sign * bucket, color=lp.COLORS[1], lw=1.2)
        ax.plot(np.mod(theta[ks], 2 * np.pi) / np.pi, p[ks], ls="none", marker="o", ms=2.6, color=lp.COLORS[0])
        top = 1.25 * max(np.abs(p[ks]).max(), bucket.max())
        ax.set_ylim(-top, top)
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 3), useMathText=True)
        ax.set_xlim(0, 2)
        ax.set_xticks([0, 1, 2], ["0", r"$\pi$", r"$2\pi$"])
        ax.set_xlabel(r"$\theta$ (rad)")
        ax.text(0.06, 0.95, name, transform=ax.transAxes, ha="left", va="top", fontsize=10.5)
    axes[0].set_ylabel(r"$(\gamma - \gamma_0)/\rho\gamma_0$")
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
        draw_walk(plt, lp, out / f"walk-of-a-line{args.suffix}")
        run = model()
        draw_growth(plt, lp, out / f"fel-growth{args.suffix}", *run)
        draw_pulse(plt, lp, out / f"fel-pulse{args.suffix}", *run)
        draw_phase_space(plt, lp, out / f"fel-phase-space{args.suffix}", *run)


if __name__ == "__main__":
    main()
