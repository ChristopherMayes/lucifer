#!/usr/bin/env python3
"""
Measure and draw the kernels of the draw of electrons from the particles of a bunch file,
the record el-kernel of docs/electrons-mode.md.

  python docs/figures/electrons_kernel_figure.py [--measure] [--tsv <file>] [--out <image>]

With --measure the script writes docs/figures/electrons-kernel.tsv. Without it the script
reads that file and draws docs/figures/electrons-kernel.svg, and holds no measurement.

The measurement is of the estimator and runs no program. A distribution in five coordinates
is sampled as n candidates, which stand for the particles of a file in one sampling window.
N_ELECTRONS electrons are drawn from the candidates as load_electrons_from_bunch of
src/fel_init_mod.f90 draws them: an electron takes a candidate with equal probability and is
displaced by a Gaussian kernel whose covariance is h**2 times that of the candidates, and the
displacement from the mean is divided by sqrt(1 + h**2) and multiplied by sqrt(n / (n - 1)),
for the mean that is taken from the candidates. No line is fitted here, since the candidates
have no arrival time. The electrons are then held against the distribution itself, over
TRIALS sets of candidates.

The distributions, each with unit rms in every coordinate before the correlation of x with px:

    gauss     a Gaussian
    disc      a uniform disc in (x, y)
    halo      in (x, px), nine tenths of the particles in a Gaussian and one tenth in a
              Gaussian three times as wide
    arcsine   in the energy, the arcsine distribution of a sinusoidal modulation convolved
              with a Gaussian of 0.22 of its amplitude

The kernels:

    copies        h = 0, so that an electron is a candidate, displaced from the mean by the
                  factor sqrt(n / (n - 1)) alone
    silverman_1   h = (4 / 3n)**(1/5), the rule of Silverman for one coordinate
    half, twice   that rule multiplied by 1/2 and by 2
    silverman_5   h = (4 / 7n)**(1/9), the rule of Silverman for five coordinates
    neighbor      h of a candidate is its distance to its NEIGHBOR-th nearest candidate in
                  the coordinates of unit covariance, divided by sqrt(5)
    interpolation the rule of Genesis4's addParticles: the candidates are kept, and each
                  added particle is the midpoint of a candidate and its nearest candidate,
                  displaced in each coordinate by their difference multiplied by a number
                  uniform in [-1, 1]. The set is enlarged to INTERPOLATION_RATIO times n,
                  and its profile errors are not recorded, since the set is smaller.

The columns of the file: the emittance of (x, px) and the rms of the energy, each as a
ratio to that of the distribution, as the mean over the trials and as the rms deviation from
1, then the L1 error of the profile of x and of the energy, the integral of the absolute
difference between the histogram of the electrons and that of the distribution over BINS,
and the kurtosis of x. The rows named floor hold the L1 error of N_ELECTRONS samples of the
distribution itself, which no draw can go below.
"""
import argparse
import pathlib

import numpy as np

D = 5
N_ELECTRONS = 400000
TRIALS = 12
NEIGHBOR = 4
INTERPOLATION_RATIO = 8
INTERPOLATION_N_MAX = 3000
N_CANDIDATES = (30, 100, 300, 1000, 3000, 10000)
TRUTHS = ("gauss", "disc", "halo", "arcsine")
KERNELS = ("copies", "silverman_1", "half", "twice", "silverman_5", "neighbor", "interpolation")
BINS = np.linspace(-4, 4, 81)
SEED = 1
HERE = pathlib.Path(__file__).parent

# The figure: the panel of each distribution, its coordinate and the text that names it, and
# the kernels drawn.
PANELS = (("gauss", "l1_x", "Gaussian, $x$"), ("disc", "l1_x", "uniform disc, $x$"),
          ("halo", "l1_x", "core and halo, $x$"), ("arcsine", "l1_energy", r"arcsine, $\delta$"))
DRAWN = (("copies", "copies, $h = 0$"), ("silverman_1", "Silverman, one coordinate"),
         ("silverman_5", "Silverman, five coordinates"), ("neighbor", "distance to a neighbor"))
SIZE = (7.2, 5.4)


def truth(rng, kind, n):
    """n samples of a distribution, in the columns x, px, y, py and the energy."""
    z = rng.standard_normal((n, D))
    if kind == "disc":
        r, ph = 2.0 * np.sqrt(rng.random(n)), 2 * np.pi * rng.random(n)
        z[:, 0], z[:, 2] = r * np.cos(ph), r * np.sin(ph)
    elif kind == "halo":
        a = 1 / np.sqrt(0.9 + 0.1 * 9)
        s = np.where(rng.random(n) < 0.1, 3 * a, a)
        z[:, 0] *= s
        z[:, 1] *= s
    elif kind == "arcsine":
        amp, g = 1.35, 0.3
        z[:, 4] = (amp * np.sin(2 * np.pi * rng.random(n)) + g * z[:, 4]) / np.sqrt(amp * amp / 2 + g * g)
    z[:, 1] = z[:, 1] + 0.7 * z[:, 0]        # A beam away from its waist.
    return z


def interpolate(rng, c, m):
    """The candidates enlarged to m particles by the rule of Genesis4's addParticles."""
    n = len(c)
    mean, std = c.mean(0), c.std(0)
    z = (c - mean) / std
    kids = np.empty((m - n, D))
    for lo in range(0, m - n, 256):
        i = rng.integers(0, n, min(256, m - n - lo))
        r = np.sum((z[i][:, None, :] - z[None, :, :]) ** 2 * rng.random((len(i), n, D)), axis=2)
        r[np.arange(len(i)), i] = np.inf
        j = np.argmin(r, axis=1)
        v = 2 * rng.random((len(i), D)) - 1
        kids[lo:lo + len(i)] = 0.5 * (z[i] + z[j]) + v * (z[i] - z[j])
    return np.vstack([z, kids]) * std + mean


def draw(rng, c, kernel):
    """The electrons drawn from the candidates c under one kernel."""
    n = len(c)
    if kernel == "interpolation":
        return interpolate(rng, c, INTERPOLATION_RATIO * n)
    j = rng.integers(0, n, N_ELECTRONS)
    mean = c.mean(0)
    grow = np.sqrt(n / (n - 1))
    if kernel == "copies":
        return mean + grow * (c[j] - mean)
    chol = np.linalg.cholesky(np.cov(c.T, bias=True))
    rule = (4 / (3 * n)) ** 0.2
    if kernel == "neighbor":
        from scipy.spatial import cKDTree
        y = np.linalg.solve(chol, (c - mean).T).T
        h = cKDTree(y).query(y, k=NEIGHBOR + 1)[0][:, NEIGHBOR] / np.sqrt(D)
    else:
        h = np.full(n, {"silverman_1": rule, "half": 0.5 * rule, "twice": 2 * rule,
                        "silverman_5": (4 / ((D + 2) * n)) ** (1 / (D + 4))}[kernel])
    g = rng.standard_normal((N_ELECTRONS, D))
    return mean + grow * (c[j] - mean + h[j, None] * (g @ chol.T)) / np.sqrt(1 + np.mean(h ** 2))


def emittance(a, b):
    return np.sqrt(np.var(a) * np.var(b) - np.cov(a, b, bias=True)[0, 1] ** 2)


def l1(a, ref):
    return np.sum(np.abs(np.histogram(a, BINS, density=True)[0] - ref)) * (BINS[1] - BINS[0])


def measure(tsv):
    rng = np.random.default_rng(SEED)
    lines = ["# The kernels of the draw of electrons from the particles of a bunch file, the record el-kernel of",
             "# docs/electrons-mode.md. docs/figures/electrons_kernel_figure.py --measure writes this file and states",
             f"# its columns. {N_ELECTRONS} electrons from n candidates, {TRIALS} sets of candidates for each row,",
             f"# the generator numpy.random.default_rng({SEED}). The columns are separated by tabs.",
             "distribution\tn\tkernel\temittance\temittance_dev\tenergy_rms\tenergy_rms_dev\tl1_x\tl1_energy\tkurtosis_x"]
    for kind in TRUTHS:
        big = truth(rng, kind, 4000000)
        e0, s0 = emittance(big[:, 0], big[:, 1]), big[:, 4].std()
        ref_x = np.histogram(big[:, 0], BINS, density=True)[0]
        ref_e = np.histogram(big[:, 4], BINS, density=True)[0]
        floor = np.array([[l1(t[:, 0], ref_x), l1(t[:, 4], ref_e)]
                          for t in (truth(rng, kind, N_ELECTRONS) for _ in range(TRIALS))]).mean(0)
        kurt = np.mean((big[:, 0] - big[:, 0].mean()) ** 4) / np.var(big[:, 0]) ** 2
        lines.append(f"{kind}\t0\tfloor\t1\t0\t1\t0\t{floor[0]:.4f}\t{floor[1]:.4f}\t{kurt:.3f}")
        for n in N_CANDIDATES:
            for kernel in KERNELS:
                if kernel == "interpolation" and n > INTERPOLATION_N_MAX:
                    continue
                r = []
                for _ in range(TRIALS):
                    e = draw(rng, truth(rng, kind, n), kernel)
                    r.append((emittance(e[:, 0], e[:, 1]) / e0, e[:, 4].std() / s0, l1(e[:, 0], ref_x),
                              l1(e[:, 4], ref_e), np.mean((e[:, 0] - e[:, 0].mean()) ** 4) / np.var(e[:, 0]) ** 2))
                r = np.array(r)
                dev = np.sqrt(np.mean((r[:, :2] - 1) ** 2, axis=0))
                profile = "nan\tnan" if kernel == "interpolation" else f"{r[:, 2].mean():.4f}\t{r[:, 3].mean():.4f}"
                lines.append(f"{kind}\t{n}\t{kernel}\t{r[:, 0].mean():.4f}\t{dev[0]:.4f}\t{r[:, 1].mean():.4f}\t"
                             f"{dev[1]:.4f}\t{profile}\t{r[:, 4].mean():.3f}")
                print(lines[-1], flush=True)
    pathlib.Path(tsv).write_text("\n".join(lines) + "\n", encoding="utf-8")


def read_rows(tsv):
    lines = [x for x in pathlib.Path(tsv).read_text(encoding="utf-8").split("\n") if x and not x.startswith("#")]
    head = lines[0].split("\t")
    return [dict(zip(head, line.split("\t"))) for line in lines[1:]]


def figure(tsv, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import lucifer.plot as lp
    rows = read_rows(tsv)
    styles = ((lp.GRAY, ":", "o"), (lp.COLORS[0], "-", "s"), (lp.COLORS[1], "--", "^"), (lp.COLORS[2], "-.", "D"))
    with lp._style():
        fig, axes = plt.subplots(2, 2, figsize=SIZE, layout="constrained", sharex=True, sharey=True)
        for ax, (kind, column, text) in zip(axes.ravel(), PANELS):
            for (kernel, label), (color, ls, marker) in zip(DRAWN, styles):
                sel = [r for r in rows if r["distribution"] == kind and r["kernel"] == kernel]
                ax.loglog([int(r["n"]) for r in sel], [float(r[column]) for r in sel], color=color, ls=ls,
                          marker=marker, ms=4, lw=1.6, label=label)
            floor = [r for r in rows if r["distribution"] == kind and r["kernel"] == "floor"][0]
            ax.axhline(float(floor[column]), color=lp.INK2, lw=0.8)
            ax.text(0.96, 0.93, text, transform=ax.transAxes, ha="right", va="top", fontsize=9.5)
        for ax in axes[1]:
            ax.set_xlabel("$n$")
        for ax in axes[:, 0]:
            ax.set_ylabel(r"$\epsilon_1$")
        axes[0, 0].legend(frameon=False, fontsize=8, loc="lower left")
        lp.save(fig, out)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--measure", action="store_true")
    ap.add_argument("--tsv", default=str(HERE / "electrons-kernel.tsv"))
    ap.add_argument("--out", default=str(HERE / "electrons-kernel.svg"))
    args = ap.parse_args()
    if args.measure:
        measure(args.tsv)
    else:
        figure(args.tsv, args.out)


if __name__ == "__main__":
    main()
