#!/usr/bin/env python3
"""
Draw docs/figures/seed-waist.svg, the power in the exponential gain as a function of the
waist of the seed, for the record val-seed-waist of docs/validation.md, and print its tables.

  python docs/figures/seed_waist_figure.py [--tsv <file>] [--out <image>]
  python docs/figures/seed_waist_figure.py --table

The script holds no measurement. It reads docs/figures/seed-waist.tsv, whose head states its
columns. A row is one waist on one line.

A curve is one line, and the points are its waists. The open diamond is the waist that setup
derives for the line (derive_seed_waist of src/fel_setup_mod.f90),

  w0^2 = (sigma / pi) sqrt(lambda lambda_u / rho),

which the script evaluates, at the power of the curve. Between the points the logarithm of the
power is a cubic spline of the logarithm of the waist. With --table the script prints the two
tables of the page and draws nothing.

The style and the colors are those of python/lucifer/plot.py, and the figure is written
through lucifer.plot.save. The script is run by hand and the image is committed with its
line of docs/figures/sources.tsv.
"""
import argparse
import pathlib

import numpy as np
from scipy.interpolate import CubicSpline

HERE = pathlib.Path(__file__).parent
MARKS = ("o", "s", "^", "v", "P")


class Line:
    """The scan of one line, with the waist of the rule and that of the limit of a wide beam."""

    def __init__(self, name, rows):
        self.name = name
        self.sigma, self.lam, self.period, self.rho, self.s = (float(rows[0][k]) for k in
                                                               ("sigma_m", "lambda_m", "lambda_u_m", "rho", "s_m"))
        self.waist = np.array([float(r["waist_m"]) for r in rows])
        self.power = np.array([float(r["power"]) for r in rows])
        self.std = np.array([float(r["std"]) for r in rows])
        gain_length = self.period / (4 * np.pi * np.sqrt(3) * self.rho)
        self.eta = gain_length * self.lam / (4 * np.pi * self.sigma**2)
        self.rule = np.sqrt(self.sigma / np.pi * np.sqrt(self.lam * self.period / self.rho))
        self.limit = self.rule / 2**0.25
        self.fit = CubicSpline(np.log(self.waist), np.log(self.power))
        fine = np.linspace(np.log(self.waist[0]), np.log(self.waist[-1]), 4001)
        curve = self.fit(fine)
        self.best, self.peak = np.exp(fine[np.argmax(curve)]), np.exp(curve.max())
        self.curve = np.exp(fine), np.exp(curve) / self.peak

    def at(self, waist):
        """The power at a waist over the largest power of the curve."""
        return float(np.exp(self.fit(np.log(waist)))) / self.peak


def read(path):
    """The lines of the file, in the order of their first row."""
    text = [x for x in pathlib.Path(path).read_text(encoding="utf-8").split("\n") if x and not x.startswith("#")]
    head = text[0].split("\t")
    rows = [dict(zip(head, x.split("\t"))) for x in text[1:]]
    return [Line(n, [r for r in rows if r["line"] == n]) for n in dict.fromkeys(r["line"] for r in rows)]


def tables(lines):
    """The two tables of the page."""
    ratios = lines[0].waist / lines[0].sigma
    out = ["| line | $s$ | " + " | ".join(f"{r:.2f}" for r in ratios) + " |", "|---|---|" + "---|" * len(ratios)]
    for x in lines:
        out.append(f"| {x.name} | {x.s:.1f} m | " + " | ".join(f"{p:.3f}" for p in x.power) + " |")
    out += ["", "| line | $\\eta_d$ | $\\sigma$ | best waist | derived waist | power at the derived waist | at the limit "
            "| at $\\sigma$ | at $2\\sigma$ |", "|---|---|---|---|---|---|---|---|---|"]
    for x in lines:
        out.append(f"| {x.name} | {x.eta:.4f} | {x.sigma * 1e6:.1f} µm | {x.best / x.sigma:.2f} $\\sigma$ | "
                   f"{x.rule / x.sigma:.2f} $\\sigma$, {x.rule * 1e6:.1f} µm | {x.at(x.rule):.3f} | {x.at(x.limit):.3f} | "
                   f"{x.at(x.sigma):.3f} | {x.at(2 * x.sigma):.3f} |")
    return "\n".join(out)


def draw(lines, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter
    import lucifer.plot as lp

    with lp._style():
        fig, ax = plt.subplots(figsize=(6.4, 4.0), layout="constrained")
        for k, x in enumerate(lines):
            color = lp.COLORS[k]
            ax.plot(x.curve[0] / x.sigma, x.curve[1], color=color, lw=1.6)
            ax.plot(x.waist / x.sigma, x.power / x.peak, color=color, ls="none", marker=MARKS[k], ms=4.5, label=x.name)
        for k, x in enumerate(lines):
            ax.plot(x.rule / x.sigma, x.at(x.rule), color=lp.COLORS[k], ls="none", marker="D", ms=9, mfc="none", mew=1.6,
                    zorder=5)
        ax.plot([], [], color="#555555", ls="none", marker="D", ms=8, mfc="none", mew=1.5, label="derived waist")
        ax.set_xscale("log", base=2)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.set_ylim(0, 1.08)
        ax.set_xlabel(r"$w_0 / \sigma$")
        ax.set_ylabel(r"$P / P_{\max}$")
        ax.legend(frameon=False, fontsize=9, loc="lower center", ncol=2)
        lp.save(fig, out)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tsv", default=str(HERE / "seed-waist.tsv"))
    ap.add_argument("--out", default=str(HERE / "seed-waist.svg"))
    ap.add_argument("--table", action="store_true", help="print the tables of the page and draw nothing")
    args = ap.parse_args()
    lines = read(args.tsv)
    if args.table:
        print(tables(lines))
    else:
        draw(lines, args.out)


if __name__ == "__main__":
    main()
