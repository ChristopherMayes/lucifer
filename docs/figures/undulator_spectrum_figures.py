#!/usr/bin/env python3
"""
Draw the figures of the formulas of docs/undulator-spectrum.md.

  python docs/figures/undulator_spectrum_figures.py [--out docs/figures] [--suffix .png]

    undulator-peak.svg      the fundamental peak, sinc^2(pi N nu), against N nu, with its
                            full width at half maximum
    undulator-redshift.svg  the relative frequency of the peak against x for the two values
                            of field.propagator: -x under the envelope equation, and the
                            resonance of undulator radiation, nu (1 + nu) = -x
    undulator-angular.svg   the spectral intensity of undulator radiation per unit area of
                            transverse wavenumber, over its value on the axis, against x,
                            for a planar and for a helical undulator

No figure holds a measurement. The formulas are those of tests/scripts/undulator_radiation.py,
which the validation suite holds the runs to. x is gamma_z^2 (k_perp/k_0)^2, the square of
the transverse wavenumber in units of the carrier wavenumber over gamma_z.

undulator-angular.svg draws W_1(theta)/k^2 at theta = k_perp/k, where k = k_0 (1 + nu) is
the wavenumber of the resonance at that transverse wavenumber. As a function of x the
quantity depends on the deflection parameter and, at order 1/gamma^2, on the energy. The
two undulators drawn are PLANAR and HELICAL below.

The style and the colors are those of python/lucifer/plot.py, and every figure is written
through lucifer.plot.save, so that the same script gives the same bytes. The script is run
by hand and the images it writes are committed, so the two are kept together.
"""
import argparse
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "tests" / "scripts"))
import undulator_radiation as ur  # noqa: E402

SIZE = (6.0, 3.6)
# undulator-angular.svg: the total energy [eV], the field [T] and the period [m] of the two
# undulators, for which K is 1.198 and 2.391, and the largest x drawn.
PLANAR = dict(e_tot=6.684941e8, b_max=0.47, l_period=0.0273, helical=False)
HELICAL = dict(e_tot=4e9, b_max=0.80015309, l_period=0.032, helical=True)
X_MAX = 0.2
N_X = 81
X_LABEL = r"$x = \gamma_z^2 (k_\perp/k_0)^2$"


def resonance(x):
    """The root of nu (1 + nu) = -x that is zero at x = 0."""
    return 0.5 * (np.sqrt(1 - 4 * np.asarray(x)) - 1)


def factor(und, x, axis):
    """W_1(theta)/k^2 over its value on the axis, at the transverse wavenumber of x along
    the axis named, x for the plane of the oscillation of a planar undulator."""
    u = ur.Undulator(und["e_tot"], und["b_max"], und["l_period"], 1, und["helical"])
    out = []
    for xi in x:
        nu = float(resonance(xi))
        theta = np.sqrt(xi / u.gamma_z2) / (1 + nu)
        f = u.angular_factor(theta, 0.0) if axis == "x" else u.angular_factor(0.0, theta)
        out.append(f / (1 + nu) ** 2)
    return np.array(out)


def draw_peak(plt, lp, path):
    """undulator-peak.svg."""
    fig, ax = plt.subplots(figsize=SIZE, layout="constrained")
    u = np.linspace(-4, 4, 1601)
    ax.plot(u, ur.line(1, u), color=lp.COLORS[0], lw=1.8)
    half = ur.LINE_WIDTH / 2
    ax.annotate("", xy=(half, 0.5), xytext=(-half, 0.5), arrowprops=dict(arrowstyle="<|-|>", color=lp.INK2, lw=1.0))
    ax.text(half + 0.15, 0.5, "0.8859", ha="left", va="center", fontsize=9, color=lp.INK2)
    ax.axhline(0, color=lp.INK2, lw=0.8)
    ax.set_xlim(-4, 4)
    ax.set_ylim(-0.04, 1.06)
    ax.set_xlabel(r"$N\nu$")
    ax.set_ylabel(r"$\mathrm{sinc}^2(\pi N\nu)$")
    lp.save(fig, path)
    plt.close(fig)


def draw_redshift(plt, lp, path):
    """undulator-redshift.svg."""
    fig, ax = plt.subplots(figsize=SIZE, layout="constrained")
    x = np.linspace(0, 0.25, 501)
    ax.plot(x, -x, color=lp.COLORS[0], lw=1.8, label='"slices"')
    ax.plot(x, resonance(x), color=lp.COLORS[1], lw=1.8, ls="--", label='"spectral"')
    ax.set_xlim(0, 0.25)
    ax.set_xlabel(X_LABEL)
    ax.set_ylabel(r"$\nu$")
    ax.legend(frameon=False, fontsize=9)
    lp.save(fig, path)
    plt.close(fig)


def draw_angular(plt, lp, path):
    """undulator-angular.svg."""
    fig, ax = plt.subplots(figsize=SIZE, layout="constrained")
    x = np.linspace(0, X_MAX, N_X)
    ax.axhline(1, color=lp.GRAY, lw=1.8, ls=":")
    curves = ((PLANAR, "x", "planar, along $x$", lp.COLORS[0], "-"), (PLANAR, "y", "planar, along $y$", lp.COLORS[1], "--"),
              (HELICAL, "x", "helical", lp.COLORS[2], "-."))
    for und, axis, label, color, ls in curves:
        ax.plot(x, factor(und, x, axis), color=color, ls=ls, lw=1.8, label=label)
    ax.set_xlim(0, X_MAX)
    ax.set_ylim(0, 1.15)
    ax.set_xlabel(X_LABEL)
    ax.set_ylabel(r"$w(k_\perp)/w(0)$")
    ax.legend(frameon=False, fontsize=9, loc="lower left")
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
        draw_peak(plt, lp, out / f"undulator-peak{args.suffix}")
        draw_redshift(plt, lp, out / f"undulator-redshift{args.suffix}")
        draw_angular(plt, lp, out / f"undulator-angular{args.suffix}")


if __name__ == "__main__":
    main()
