#!/usr/bin/env python3
"""
Draw the figures of docs/collective-effects.md.

  python docs/figures/collective_effects_figures.py [--out docs/figures] [--suffix .png]

    wake-sum.svg          the intervals of one wavelength over the slices of the window, with
                          one term of the sum of the wake over the charge ahead of a slice
    resistive-wake.svg    the resistive-wall wake function of a round and of a flat chamber
                          against the distance behind the source, without and with the
                          relaxation time of the Drude model
    longrange-field.svg   the long-range space-charge field along a bunch of Gaussian
                          current, for three ratios of its length to its transverse size

No figure holds a measurement. wake-sum.svg is a schematic. resistive-wake.svg draws
Eq. eq-bszk of docs/collective-effects.md in units in which it has no parameter but
c tau/s_0: the distance in units of s_0 and the wake in units of e Z_0 c/(pi a^2). The
integrals are taken on the grids that the page states, K_MAX and N_K for the wavenumber
and X_MAX and N_X for the flat chamber. longrange-field.svg draws the sum of
Eq. eq-longrange over N_SLICE slices of equal transverse size.

The style and the colors are those of python/lucifer/plot.py, and every figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the images it writes are committed, so the two are kept together.
"""
import argparse
import pathlib

import numpy as np

# wake-sum.svg: the slices drawn, the intervals of a slice, the intervals beyond the head,
# and the indices j and k of the term drawn.
N_DRAWN = 4
N_WAVELENGTH = 3
N_BEYOND = 2
J_TERM, K_TERM = 1, 6
# resistive-wake.svg: the grids of the integrals, in units of 1/s_0 for the wavenumber, and
# the two values of c tau/s_0.
K_MAX, N_K = 100.0, 1000
X_MAX, N_X = 15.0, 20000
RELAXATION = (0.0, 1.0)
# longrange-field.svg: the slices, the half length of the window in rms lengths of the
# bunch, and the ratios gamma_z sigma_s/sqrt(A).
N_SLICE = 801
HALF_LENGTH = 5.0
RATIOS = (1.0, 3.0, 10.0)


def arrow(ax, x0, y0, x1, y1, color, style="-|>", lw=1.1, rad=0.0):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), annotation_clip=False,
                arrowprops=dict(arrowstyle=style, color=color, lw=lw, shrinkA=0, shrinkB=0,
                                connectionstyle=f"arc3,rad={rad}"))


def draw_sum(plt, lp, path):
    """wake-sum.svg. The unit of the horizontal coordinate is one interval."""
    fig, ax = plt.subplots(figsize=(7.4, 2.5), layout="constrained")
    plain, witness, source, ink = lp.GRAY, lp.COLORS[0], lp.COLORS[1], lp.INK2
    n = N_DRAWN * N_WAVELENGTH
    h = 0.5
    for m in range(n + N_BEYOND):
        beyond = m >= n
        color = witness if m == J_TERM else source if m == J_TERM + K_TERM else plain
        if m in (J_TERM, J_TERM + K_TERM):
            ax.add_patch(plt.Rectangle((m, 0), 1, h, facecolor=color, alpha=0.30, edgecolor="none"))
        ax.add_patch(plt.Rectangle((m, 0), 1, h, facecolor="none", edgecolor=color if not beyond else plain,
                                   lw=1.0 if not beyond else 0.8, ls="-" if not beyond else (0, (3, 2)),
                                   zorder=3 if m in (J_TERM, J_TERM + K_TERM) else 2))
        if beyond:
            ax.text(m + 0.5, 0.5 * h, "0", ha="center", va="center", fontsize=9, color=ink)
    for i in range(N_DRAWN + 1):
        ax.plot([i * N_WAVELENGTH] * 2, [-0.12, h + 0.12], color=lp.INK, lw=1.4, zorder=4)
    names = ["$i$"] + [f"$i+{m}$" for m in range(1, N_DRAWN)]
    for i, name in enumerate(names):
        ax.text((i + 0.5) * N_WAVELENGTH, -0.22, f"slice {name}", ha="center", va="top", fontsize=9.5)
    ax.text(n + 0.5 * N_BEYOND, -0.22, "beyond\nthe head", ha="center", va="top", fontsize=9, color=ink)
    xj, xk = J_TERM + 0.5, J_TERM + K_TERM + 0.5
    ax.text(xj, 0.5 * h, "$j$", ha="center", va="center", fontsize=10)
    ax.text(xk, 0.5 * h, "$j+k$", ha="center", va="center", fontsize=9.5)
    arrow(ax, xk, h + 0.06, xj, h + 0.06, source, rad=0.32)
    ax.text(0.5 * (xj + xk), h + 0.82, r"$N_{i,j+k}\,w_k$", ha="center", va="bottom", fontsize=10.5, color=source)
    arrow(ax, xj, -0.78, xk, -0.78, ink, style="<|-|>", lw=0.9)
    ax.text(0.5 * (xj + xk), -0.84, r"$s_k = k\lambda_s$", ha="center", va="top", fontsize=10)
    for x in (xj, xk):
        ax.plot([x, x], [-0.86, -0.50], color=ink, lw=0.6, ls=(0, (2, 2)), zorder=1)
    arrow(ax, 0.0, 1.72, 3.2, 1.72, ink)
    ax.text(3.35, 1.72, "toward the head", ha="left", va="center", fontsize=9.5, color=ink)
    ax.set_xlim(-0.3, n + N_BEYOND + 0.3)
    ax.set_ylim(-1.25, 1.95)
    ax.axis("off")
    lp.save(fig, path)
    plt.close(fig)


def trapezoid(y, dx, axis=-1):
    y = np.moveaxis(y, axis, -1)
    return dx * (y[..., 1:-1].sum(axis=-1) + 0.5 * (y[..., 0] + y[..., -1]))


def resistive_wake(x, relaxation, flat):
    """w(s) of Eq. eq-bszk in units of e Z_0 c/(pi a^2) at s = x s_0, for c tau = relaxation
    s_0. In these units zeta = (1 - i) (s_0/2a) sqrt(kappa (1 - i kappa relaxation)) with
    kappa = k s_0, and a and s_0 cancel from the wake."""
    kappa = np.linspace(0, K_MAX, N_K + 1)[1:]
    inv_zeta = 2 / ((1 - 1j) * np.sqrt(kappa * (1 - 1j * kappa * relaxation)))
    if flat:
        t = np.linspace(0, X_MAX, N_X + 1)
        cosh = np.cosh(t)
        sinhc = np.ones_like(t)
        sinhc[1:] = np.sinh(t[1:]) / t[1:]
        z = np.empty(len(kappa), dtype=complex)
        for m, (kap, iz) in enumerate(zip(kappa, inv_zeta)):
            z[m] = trapezoid(1 / (cosh * (cosh * iz - 1j * kap * sinhc)), t[1] - t[0])
    else:
        z = 1 / (inv_zeta - 0.5j * kappa)
    re_z = np.concatenate(([0.0], z.real))             # Re Z vanishes at k = 0
    kappa = np.concatenate(([0.0], kappa))
    return -trapezoid(re_z[None, :] * np.cos(np.outer(x, kappa)), kappa[1] - kappa[0]) / np.pi


def draw_resistive(plt, lp, path):
    """resistive-wake.svg."""
    x = np.linspace(0, 8, 321)
    fig, ax = plt.subplots(figsize=(6.0, 3.7), layout="constrained")
    ax.axhline(0, color=lp.INK2, lw=0.8)
    for flat, color, name in ((False, lp.COLORS[0], "round"), (True, lp.COLORS[1], "flat")):
        for relaxation, ls in zip(RELAXATION, ("-", "--")):
            ax.plot(x, resistive_wake(x, relaxation, flat), color=color, ls=ls, lw=1.8,
                    label=rf"{name}, $c\tau/s_0 = {relaxation:g}$")
    ax.set_xlabel("$s/s_0$")
    ax.set_ylabel(r"$w(s)$  ($e Z_0 c/\pi a^2$)")
    ax.set_xlim(0, 8)
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    lp.save(fig, path)
    plt.close(fig)


def longrange_field(ratio):
    """E_i of Eq. eq-longrange in units of I_0/(2 pi c eps_0 gamma_z sqrt(A)) for a bunch of
    Gaussian current of peak I_0 and rms length sigma_s, with gamma_z sigma_s/sqrt(A) =
    ratio. Returns the positions of the slices in units of sigma_s and the field."""
    s = np.linspace(-HALF_LENGTH, HALF_LENGTH, N_SLICE)
    du = (s[1] - s[0]) * ratio                        # Delta s gamma_z/sqrt(A)
    current = np.exp(-0.5 * s ** 2)
    index = np.arange(N_SLICE)
    d = np.abs(index[None, :] - index[:, None]) * du
    root = np.sqrt(d ** 2 + 1)
    kernel = np.sign(index[:, None] - index[None, :]) / (root * (root + d))
    return s, du * kernel @ current


def draw_longrange(plt, lp, path):
    """longrange-field.svg."""
    fig, ax = plt.subplots(figsize=(6.0, 3.7), layout="constrained")
    ax.axhline(0, color=lp.INK2, lw=0.8)
    for ratio, color, ls in zip(RATIOS, lp.COLORS, ("-", "--", "-.")):
        s, e = longrange_field(ratio)
        ax.plot(s, e, color=color, ls=ls, lw=1.8, label=f"{ratio:g}")
    ax.set_xlabel(r"$s/\sigma_s$")
    ax.set_ylabel(r"$E_i$  ($I_0/2\pi c\,\varepsilon_0\gamma_z\sqrt{A}$)")
    ax.set_xlim(-HALF_LENGTH, HALF_LENGTH)
    ax.legend(frameon=False, fontsize=9, loc="upper left", title=r"$\gamma_z\sigma_s/\sqrt{A}$")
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
        draw_sum(plt, lp, out / f"wake-sum{args.suffix}")
        draw_resistive(plt, lp, out / f"resistive-wake{args.suffix}")
        draw_longrange(plt, lp, out / f"longrange-field{args.suffix}")


if __name__ == "__main__":
    main()
