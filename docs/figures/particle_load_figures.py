#!/usr/bin/env python3
"""
Draw the figures of docs/particle-load.md and the schematic of docs/migration.md.

  python docs/figures/particle_load_figures.py [--out docs/figures]

    load-path.svg          the paths from a source to the load: the particles that each value
                           of beam.load_mode generates from a Bmad description and from a
                           file of particles, the switches quiet_start and shot_noise in
                           one slice, and the dump of slices of beam.file
    load-slice.svg         one slice under each value of beam.load_mode, on shared axes: the
                           phase within the slice and one transverse coordinate
    load-count.svg         the number of particles in a slice and the number of electrons
                           that a particle represents, as functions of the number of
                           electrons in the slice, under each value of beam.load_mode
    migration-beamlet.svg  the members of one beamlet before and after two of them have
                           been transferred to the next slice

No figure holds a measurement. load-path.svg, load-slice.svg and migration-beamlet.svg are
schematics, and every count drawn in them is for the picture. The random positions of
load-path.svg and of load-slice.svg come from generators with fixed seeds. load-count.svg draws the formulas
that docs/particle-load.md states, at the default number of beamlets and for a bunch from a
file whose particles each represent ELECTRONS_PER_FILE_PARTICLE electrons.

The style and the colors are those of python/lucifer/plot.py, and every figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the images it writes are committed, so the two are kept together.
"""
import argparse
import pathlib

import numpy as np

# load-slice.svg: a slice of one wavelength that contains N_SLICE electrons.
BEAMLET = 4                 # beamlet_size, in every figure
N_SLICE = 96                # electrons in the slice drawn
SAMPLE_BEAMLETS = 6         # beamlets of the sample mode, so 24 macroparticles of 4 electrons
KEEP_ELECTRONS = (28, 20, 16, 12, 12, 8)   # electrons of each particle of the bunch in the slice
SEED = 20261205

# load-path.svg: the slices of each panel, the particles of the file, the macroparticles of a
# slice in the sample mode, the electrons of the bunch in the electrons mode and the beamlets
# of the slice of the two switches.
N_PATH_SLICE = 9
N_PATH_FILE = 60
N_PATH_SAMPLE = 4
N_PATH_ELECTRONS = 220
N_PATH_BEAMLET = 5
N_PATH_NOISE = 8                      # electrons of one macroparticle in the drawings of the shot noise

# load-count.svg.
N_BEAMLET_DEFAULT = 512               # beamlets in a slice when beam.n_particle is not set
ELECTRONS_PER_FILE_PARTICLE = 1000    # of the bunch drawn for the keep mode

# migration-beamlet.svg: the phases of the members before the drift, in wavelengths from the
# tail of slice i, and the drift, the same for every member.
MEMBERS = 0.22 + np.arange(BEAMLET) / BEAMLET
DRIFT = 0.35
# The drifts of the other beamlets drawn, each of one energy.
OTHER_DRIFTS = (0.10, 0.25, 0.05, 0.30, 0.15)


def mode_colors(lp):
    """The colors of "sample", "keep" and "electrons", the same in every figure."""
    return lp.COLORS[0], lp.COLORS[1], lp.COLORS[2]


def gaussian(x):
    return np.exp(-0.5 * x * x)


def box(ax, x, y, w, h, color, fill="white", lw=1.2, rounding=0.012):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={rounding}", facecolor=fill,
                                edgecolor=color, lw=lw))


def arrow(ax, x0, y0, x1, y1, color):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.2, shrinkA=0, shrinkB=0))


def draw_path(plt, lp, path):
    """load-path.svg. The coordinates of the drawing are inches."""
    code = dict(family="monospace", fontsize=9)
    width, height = 7.6, 6.78
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis("off")
    rng = np.random.default_rng(SEED + 1)
    ink = lp.INK2

    # Four columns, the bunch and one for each mode. Two rows of loads, one for each source
    # of a bunch, then the row of the switches and of the dump, then the load.
    xs, xm, wm = 0.08, (2.17, 4.00, 5.83), 1.70
    rows, y3, hr = (4.40, 2.59), 0.78, 1.55
    bar_y, bar_h = 0.10, 0.36
    names = ('"sample"', '"keep"', '"electrons"')
    heads = ("equal number per slice", "the particles of a bunch", "one particle per electron")
    ax.text(xs + 0.5 * wm, 6.33, "the source", ha="center", va="center", fontsize=9.5)
    ax.text(xm[1] + 0.5 * wm, 6.65, "beam.load_mode", ha="center", va="center", **code)
    ax.plot([xm[0], xm[2] + wm], [6.50] * 2, color=ink, lw=0.8)
    for x, name, head, color in zip(xm, names, heads, mode_colors(lp)):
        ax.text(x + 0.5 * wm, 6.33, name, ha="center", va="center", color=color, **code)
        ax.text(x + 0.5 * wm, 6.12, head, ha="center", va="center", color=color, fontsize=8.6)
        ax.add_patch(plt.Rectangle((x - 0.05, rows[1] + 0.18), wm + 0.10, rows[0] + hr - rows[1] - 0.12,
                                   facecolor=color, alpha=0.08, lw=0))
    for y in (0.5 * (rows[0] + rows[1] + hr), 0.5 * (rows[1] + y3 + hr)):
        ax.text(xs + 0.5 * wm, y, "or", ha="center", va="center", fontsize=9.5)

    def rbox(x, y, w, h, color):
        box(ax, x, y, w, h, color, rounding=0.09)

    # A panel is the plane of the arrival coordinate and one transverse coordinate, the same
    # in every box of the first three rows. to_x and to_y place a point in it. A box with no
    # label ends trim above the foot of its row, and its axes stay level with the labeled ones.
    hp, trim = 0.86, 0.24

    def panel(x, y0, color, label="", key="", slices=True):
        low = 0.0 if label else trim
        rbox(x, y0 + low, wm, hr - low, color)
        yb = y0 + 0.40
        px0, px1 = x + 0.29, x + wm - 0.29
        edges = np.linspace(px0, px1, N_PATH_SLICE + 1)
        if slices:
            for e in edges:
                ax.plot([e, e], [yb, yb + hp], color=ink, lw=0.4)
        arrow(ax, px0 - 0.08, yb, px1 + 0.10, yb, ink)
        ax.text(px1 + 0.13, yb, r"$\tau$", va="center", fontsize=9)
        arrow(ax, px0 - 0.08, yb, px0 - 0.08, yb + hp + 0.08, ink)
        ax.text(px0 - 0.08, yb + hp + 0.10, r"$x$", ha="center", va="bottom", fontsize=9)
        ax.text(x + 0.5 * wm, y0 + (0.24 if key else 0.17), label, ha="center", va="center", fontsize=8.6,
                color=lp.INK if color == ink else color)
        ax.text(x + 0.5 * wm, y0 + 0.10, key, ha="center", va="center", family="monospace", fontsize=7.6)
        return edges, yb

    def to_x(edges, t):
        """t in slices from the first boundary."""
        return edges[0] + t * (edges[1] - edges[0])

    def to_y(yb, u):
        """u in rms sizes, clipped to the panel."""
        return yb + hp * np.clip(0.5 + 0.17 * u, 0.06, 0.94)

    def in_slices(n, lo, hi):
        """The arrival coordinates of n(i) particles in slice i, each between lo and hi of it."""
        return np.concatenate([i + rng.uniform(lo, hi, size=k) for i, k in enumerate(n)])

    # The bunch of the picture. The description drawn is a Gaussian in both coordinates. The
    # file holds more detail than a description states: a current with a peak at each end, a
    # transverse centroid that curves along the bunch, and particles of unequal weight. Its
    # current at a slice is the charge of its particles within a sampling window of three
    # slices.
    from matplotlib.patches import Ellipse
    centers = np.arange(N_PATH_SLICE) + 0.5
    mid, sigma, half = 0.5 * N_PATH_SLICE, 0.17 * N_PATH_SLICE, 0.37 * N_PATH_SLICE

    def gaussian_x(tau):
        return rng.normal(size=np.size(tau))

    def file_x(tau):
        """A transverse coordinate at the arrival coordinate tau, as the file distributes it."""
        u = np.clip((np.asarray(tau) - mid) / half, -1, 1)
        return 2.6 * u * u - 1.0 + 0.5 * u + 0.42 * rng.normal(size=u.size)

    n_end = int(0.3 * N_PATH_FILE)
    f_tau = mid + half * np.concatenate([rng.normal(-0.80, 0.09, n_end), rng.normal(0.80, 0.09, n_end),
                                         rng.uniform(-0.75, 0.75, N_PATH_FILE - 2 * n_end)])
    f_x = file_x(f_tau)
    f_area = rng.uniform(4, 20, size=N_PATH_FILE)
    described = gaussian((centers - mid) / sigma)
    from_file = np.array([f_area[np.abs(f_tau - c) < 1.5].sum() for c in centers])
    from_file[(centers < f_tau.min() - 0.5) | (centers > f_tau.max() + 0.5)] = 0
    described, from_file = described / described.max(), from_file / from_file.max()
    c_sample, c_keep, c_electrons = mode_colors(lp)

    for y0, current, is_file in zip(rows, (described, from_file), (False, True)):
        arrow(ax, xs + wm + 0.09, y0 + 0.40 + 0.5 * hp, xm[0] - 0.14, y0 + 0.40 + 0.5 * hp, ink)
        draw_x = file_x if is_file else gaussian_x

        # The source, in the same plane as the loads: the particles of the file, or the
        # Gaussian density of the description at 1, 2 and 3 of 0.8 rms sizes.
        if is_file:
            edges, yb = panel(xs, y0, ink, "a file of particles", "beam.position_file", slices=False)
            ax.scatter(to_x(edges, f_tau), to_y(yb, f_x), s=f_area, color=ink, linewidths=0, zorder=3)
        else:
            edges, yb = panel(xs, y0, ink, "a Bmad description", slices=False)
            for k in (2.4, 1.6, 0.8):
                ax.add_patch(Ellipse((to_x(edges, mid), yb + 0.5 * hp), 2 * k * sigma * (edges[1] - edges[0]),
                                     2 * k * 0.17 * hp, facecolor=ink, alpha=0.16, lw=0, zorder=2))

        # "sample": the same number of macroparticles in every slice that holds charge, their
        # weight from the current.
        edges, yb = panel(xm[0], y0, c_sample)
        t = in_slices(np.where(current > 0, N_PATH_SAMPLE, 0), 0.14, 0.86)
        area = np.repeat(34 * current[current > 0], N_PATH_SAMPLE)
        ax.scatter(to_x(edges, t), to_y(yb, draw_x(t)), s=area, color=c_sample, linewidths=0, zorder=3)

        # "keep": the particles of the file, or a bunch of particles of equal weight that Bmad
        # generates from the description.
        if is_file:
            edges, yb = panel(xm[1], y0, c_keep)
            t, u, area = f_tau, f_x, f_area
        else:
            edges, yb = panel(xm[1], y0, c_keep)
            t = np.clip(mid + sigma * rng.normal(size=N_PATH_FILE), 0.08, N_PATH_SLICE - 0.08)
            u, area = gaussian_x(t), np.full(N_PATH_FILE, 12.0)
        ax.scatter(to_x(edges, t), to_y(yb, u), s=area, color=c_keep, linewidths=0, zorder=3)

        # "electrons": a number of electrons in every slice that is proportional to the current.
        edges, yb = panel(xm[2], y0, c_electrons)
        t = in_slices(np.rint(N_PATH_ELECTRONS * current / current.sum()).astype(int), 0.06, 0.94)
        ax.scatter(to_x(edges, t), to_y(yb, draw_x(t)), s=2.6, color=c_electrons, linewidths=0, zorder=3)

    # The two switches, which act within each slice of a load of the modes "sample" and
    # "keep". One slice is drawn in the plane of the phase and the transverse coordinate:
    # N_PATH_BEAMLET samples, each at BEAMLET evenly spaced phases, and then the same
    # macroparticles with the shot noise of each method. Under the weight method the areas are
    # one multinomial draw of N_PATH_NOISE electrons for each macroparticle, and under the
    # first-order kick each beamlet has the phase displacement of Fawley's algorithm for that
    # number of electrons in each of its members.
    xw, ww = xm[0], xm[1] + wm - xm[0]
    rbox(xw, y3, ww, hr, ink)
    ax.text(xw + 0.5 * ww, 0.5 * (rows[1] + trim + y3 + hr), "in each slice", ha="center", va="center", fontsize=9.5)
    b_x = np.linspace(-1.9, 1.9, N_PATH_BEAMLET)[rng.permutation(N_PATH_BEAMLET)]
    b_theta = rng.uniform(size=(N_PATH_BEAMLET, 1)) / BEAMLET + np.arange(BEAMLET) / BEAMLET
    n_macro = b_theta.size
    amplitude = 2 * np.sqrt(-np.log(rng.uniform(size=(N_PATH_BEAMLET, 1))) / (BEAMLET * N_PATH_NOISE))
    kicked = b_theta - amplitude * np.sin(2 * np.pi * (b_theta + rng.uniform(size=(N_PATH_BEAMLET, 1)))) / (2 * np.pi)
    b_theta, kicked, b_x = b_theta.ravel(), kicked.ravel() % 1.0, np.repeat(b_x, BEAMLET)
    equal = np.full(n_macro, 13.0)
    counted = 13.0 * rng.multinomial(N_PATH_NOISE * n_macro, np.full(n_macro, 1 / n_macro)) / N_PATH_NOISE
    yb, length, hs = y3 + 0.40, 0.58, hp - 0.22
    starts = (xw + 0.21, xw + 1.72, xw + 2.70)
    drawings = (("beamlets", b_theta, equal), ('"weight"', b_theta, counted), ('"first_order"', kicked, equal))
    for p0, (what, theta, area) in zip(starts, drawings):
        for e in (p0, p0 + length):
            ax.plot([e, e], [yb, yb + hs], color=ink, lw=0.4)
        arrow(ax, p0 - 0.08, yb, p0 + length + 0.10, yb, ink)
        arrow(ax, p0 - 0.08, yb, p0 - 0.08, yb + hs + 0.08, ink)
        ax.text(p0 - 0.08, yb + hs + 0.10, r"$x$", ha="center", va="bottom", fontsize=9)
        ax.text(p0, yb - 0.07, "0", ha="center", va="top", fontsize=7.6)
        ax.text(p0 + 0.5 * length, yb - 0.05, r"$\theta$", ha="center", va="top", fontsize=9)
        ax.text(p0 + length, yb - 0.07, r"$2\pi$", ha="center", va="top", fontsize=7.6)
        rows_y = yb + hs * (0.5 + 0.2 * b_x)
        for y in np.unique(rows_y):
            ax.plot([p0, p0 + length], [y, y], color=lp.GRAY, lw=0.5, zorder=1)
        ax.scatter(p0 + length * theta, rows_y, s=area, color=ink, linewidths=0, zorder=3)
        ax.text(p0 + 0.5 * length, y3 + 0.11, what, ha="center", va="center",
                **(dict(family="monospace", fontsize=8.2) if what.startswith('"') else dict(fontsize=8.6)))
    mid_y = yb + 0.5 * hs
    arrow(ax, starts[0] + length + 0.14, mid_y, starts[1] - 0.14, mid_y, ink)
    ax.text(0.5 * (starts[0] + length + starts[1]), mid_y + 0.10, "shot_noise", ha="center", va="center",
            family="monospace", fontsize=7.6)
    between = 0.5 * (starts[1] + length + starts[2])
    ax.text(between, mid_y, "or", ha="center", va="center", fontsize=9.5)
    ax.text(starts[0] + 0.5 * length, y3 + hr - 0.17, "quiet_start", ha="center", va="center", **code)
    ax.text(between, y3 + hr - 0.17, "shot_noise_method", ha="center", va="center", **code)

    # The dump of slices, which is a load already and passes by the modes and the switches.
    edges, yb = panel(xs, y3, ink, "a dump of slices", "beam.file")
    t = in_slices(np.where(described > 0.05, 3, 0), 0.14, 0.86)
    ax.scatter(to_x(edges, t), to_y(yb, 0.8 * rng.normal(size=t.size)), s=np.repeat(22 * described[described > 0.05], 3),
               color=ink, linewidths=0, zorder=3)

    # The load, into which every path leads.
    rbox(xs, bar_y, xm[2] + wm - xs, bar_h, ink)
    ax.text(0.5 * (xs + xm[2] + wm), bar_y + 0.5 * bar_h, "the load", ha="center", va="center", fontsize=9.5)
    top = bar_y + bar_h + 0.03
    for x, color in zip(xm[:2], (c_sample, c_keep)):
        arrow(ax, x + 0.5 * wm, rows[1] + 0.15, x + 0.5 * wm, y3 + hr + 0.03, color)
    arrow(ax, xm[2] + 0.5 * wm, rows[1] + 0.15, xm[2] + 0.5 * wm, top, c_electrons)
    arrow(ax, xw + 0.5 * ww, y3 - 0.03, xw + 0.5 * ww, top, ink)
    arrow(ax, xs + 0.5 * wm, y3 - 0.03, xs + 0.5 * wm, top, ink)
    lp.save(fig, path)
    plt.close(fig)


def slice_loads():
    """The particles of the slice of load-slice.svg under each mode: phase in wavelengths,
    transverse coordinate in rms sizes, electrons represented, and the index of the beamlet
    or -1."""
    rng = np.random.default_rng(SEED)
    b = BEAMLET
    # "sample": the uniform grid of fel_slice_fill for a slice of one wavelength.
    n = SAMPLE_BEAMLETS * b
    x_s = rng.normal(size=SAMPLE_BEAMLETS)
    phase = (np.arange(n) + 0.5) / n
    sample = (phase, x_s[np.arange(n) % SAMPLE_BEAMLETS], np.full(n, N_SLICE / n), np.arange(n) % SAMPLE_BEAMLETS)
    # "keep": each particle of the bunch at its own phase, with its copies in its wavelength.
    m = len(KEEP_ELECTRONS)
    x_k, theta0 = rng.normal(size=m), rng.uniform(size=m)
    keep = (((theta0[:, None] + np.arange(b)[None, :] / b) % 1.0).ravel(), np.repeat(x_k, b),
            np.repeat(np.array(KEEP_ELECTRONS) / b, b), np.repeat(np.arange(m), b))
    original = (theta0, x_k)
    # "electrons": independent coordinates.
    electrons = (rng.uniform(size=N_SLICE), rng.normal(size=N_SLICE), np.ones(N_SLICE), np.full(N_SLICE, -1))
    return sample, keep, electrons, original


def draw_slice(plt, lp, path):
    """load-slice.svg."""
    sample, keep, electrons, original = slice_loads()
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.4), layout="constrained", sharex=True, sharey=True)
    area = 9.0   # points squared for one electron
    source = ("6 samples drawn from the\ndistribution of the bunch",
              "6 particles of the bunch,\neach with 3 copies",
              "96 electrons, each drawn from\nthe distribution of the bunch")
    for ax, name, what, color, (phase, x, w, group) in zip(axes, ('"sample"', '"keep"', '"electrons"'), source,
                                                           mode_colors(lp), (sample, keep, electrons)):
        for g in np.unique(group[group >= 0]):
            ax.plot([0, 1], [x[group == g][0]] * 2, color=lp.GRAY, lw=0.6, zorder=1)
        ax.scatter(phase, x, s=area * w, color=color, zorder=3, linewidths=0)
        ax.set_title(name, family="monospace", fontsize=10, pad=30)
        ax.text(0.5, 1.03, what, transform=ax.transAxes, ha="center", va="bottom", fontsize=8, color=lp.INK2,
                linespacing=1.25)
        ax.set_xlim(0, 1)
        ax.set_ylim(-2.9, 2.9)
        ax.set_xticks([0, 0.5, 1], ["0", r"$\pi$", r"$2\pi$"])
        ax.set_xlabel(r"$\theta$")
        ax.grid(False)
        ax.text(0.03, 0.035, f"{len(phase)} particles", transform=ax.transAxes, fontsize=8.5, color=lp.INK2)
    axes[1].scatter(*original, s=area * np.array(KEEP_ELECTRONS) / BEAMLET + 55, facecolors="none",
                    edgecolors=lp.INK, linewidths=1.0, zorder=4)
    axes[0].set_ylabel(r"$x/\sigma_x$")
    lp.save(fig, path)
    plt.close(fig)


def counts(n_lambda):
    """For a slice of n_lambda electrons: the particles of the slice under each mode, in the
    order "sample", "keep", "electrons"."""
    b = BEAMLET
    # A beamlet to which the multinomial draw assigns no electron is omitted, and the number of
    # electrons of a beamlet is Poisson for a bunch of many electrons.
    sample = b * N_BEAMLET_DEFAULT * -np.expm1(-n_lambda / N_BEAMLET_DEFAULT)
    keep = b * n_lambda / ELECTRONS_PER_FILE_PARTICLE
    return sample, keep, n_lambda


def draw_count(plt, lp, path):
    """load-count.svg."""
    n = np.logspace(0, 6, 241)
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(6.4, 5.2), layout="constrained", sharex=True)
    names = ('"sample"', '"keep"', '"electrons"')
    styles = ((lp.COLORS[0], "-"), (lp.COLORS[1], "--"), (lp.COLORS[2], "-."))
    for name, count, (color, ls) in zip(names, counts(n), styles):
        top.loglog(n, count, color=color, ls=ls, lw=1.8, label=name)
        bottom.loglog(n, n / count, color=color, ls=ls, lw=1.8)
    top.set_ylabel("particles in the slice")
    bottom.set_ylabel("electrons per particle")
    bottom.set_xlabel(r"$N_\lambda$")
    top.set_ylim(0.5, 2e6)
    bottom.set_ylim(0.1, 2e3)
    bottom.set_xlim(1, 1e6)
    top.legend(frameon=False, prop=dict(family="monospace", size=9))
    lp.save(fig, path)
    plt.close(fig)


def draw_migration(plt, lp, path):
    """migration-beamlet.svg."""
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 3.3), layout="constrained", sharex=True)
    rng = np.random.default_rng(SEED)
    others = (rng.uniform(0, 1 / BEAMLET, size=5)[:, None] + np.arange(BEAMLET)[None, :] / BEAMLET)
    rows = [1, 2, 4, 5, 6]
    for ax, shift, name in zip(axes, (0.0, DRIFT), ("before", "after")):
        ax.axvspan(0, 1, color=lp.COLORS[0], alpha=0.07, lw=0)
        ax.axvspan(1, 2, color=lp.COLORS[2], alpha=0.07, lw=0)
        ax.axvline(1, color=lp.INK2, lw=0.8)
        for y, phases, drift in zip(rows, others, OTHER_DRIFTS):
            for k in (-1, 0, 1):
                ax.plot(phases + k + (drift if shift else 0.0), np.full(BEAMLET, y), "o", color=lp.GRAY, ms=4.5,
                        zorder=2)
        z = MEMBERS + shift
        ax.plot(z, np.full(BEAMLET, 3), color=lp.COLORS[1], lw=0.7, zorder=2)
        inside = z < 1
        ax.plot(z[inside], np.full(inside.sum(), 3), "o", color=lp.COLORS[0], ms=8, zorder=3)
        ax.plot(z[~inside], np.full((~inside).sum(), 3), "o", color=lp.COLORS[2], ms=8, zorder=3)
        ax.set_ylim(0.2, 6.8)
        ax.set_yticks([])
        ax.grid(False)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.text(-0.02, 0.5, name, transform=ax.transAxes, ha="right", va="center", fontsize=9.5)
    axes[0].text(0.5, 1.04, "slice $i$", transform=axes[0].get_xaxis_transform(), ha="center", fontsize=9.5,
                 color=lp.COLORS[0])
    axes[0].text(1.5, 1.04, "slice $i+1$", transform=axes[0].get_xaxis_transform(), ha="center", fontsize=9.5,
                 color=lp.COLORS[2])
    axes[1].set_xlim(0, 2)
    axes[1].set_xticks([0, 0.5, 1, 1.5, 2], ["0", r"$\pi$", r"$2\pi$", r"$3\pi$", r"$4\pi$"])
    axes[1].set_xlabel(r"$\theta$, from the beginning of slice $i$")
    lp.save(fig, path)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default=str(pathlib.Path(__file__).parent))
    args = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import lucifer.plot as lp
    out = pathlib.Path(args.out)
    with lp._style():
        draw_path(plt, lp, out / "load-path.svg")
        draw_slice(plt, lp, out / "load-slice.svg")
        draw_count(plt, lp, out / "load-count.svg")
        draw_migration(plt, lp, out / "migration-beamlet.svg")


if __name__ == "__main__":
    main()
