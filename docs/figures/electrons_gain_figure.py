#!/usr/bin/env python3
"""
Draw docs/figures/electrons-file-gain.svg, the radiated energy along the Aramis line of the
record el-file-gain of docs/electrons-mode.md.

  python docs/figures/electrons_gain_figure.py [--tsv <file>] [--out <image>]

The script holds no measurement. It reads docs/figures/electrons-file-gain.tsv, which
tests/scripts/measure_electrons_file.py genesis --curves writes and whose head states its
columns: the radiated energy of Genesis4 under one4one from a bunch file and from the
description of the bunch, of this program with the electrons drawn from the same file and
from the description, and of this program from the description with the slice emittances and
the energy spread of Genesis4's load of the file.

The style and the colors are those of python/lucifer/plot.py, and the figure is written
through lucifer.plot.save. The script is run by hand and the image is committed with its
line of docs/figures/sources.tsv.
"""
import argparse
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).parent
SIZE = (6.6, 3.8)
# The column of each curve, the text that names it, its color in the series of lucifer.plot
# and its line. The two loads from the description lie on one another, and the second is
# drawn dashed over the first.
CURVES = (("genesis4_file", "Genesis4, one4one from the file", 0, "-"),
          ("matched", "this program, description with the moments of Genesis4's load of the file", 3, ":"),
          ("genesis4_described", "Genesis4, one4one from the description", 2, "-"),
          ("described", "this program, electrons from the description", 4, "--"),
          ("file", "this program, electrons drawn from the file", 1, "-"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tsv", default=str(HERE / "electrons-file-gain.tsv"))
    ap.add_argument("--out", default=str(HERE / "electrons-file-gain.svg"))
    args = ap.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import lucifer.plot as lp

    lines = [x for x in pathlib.Path(args.tsv).read_text(encoding="utf-8").split("\n") if x and not x.startswith("#")]
    head = lines[0].split("\t")
    data = np.array([[float(v) for v in line.split("\t")] for line in lines[1:]])
    col = {name: data[:, i] for i, name in enumerate(head)}

    with lp._style():
        fig, ax = plt.subplots(figsize=SIZE, layout="constrained")
        for name, text, color, ls in CURVES:
            ax.plot(col["s"], 1e6 * col[name], color=lp.COLORS[color], ls=ls, lw=1.8, label=text)
        ax.set_xlabel("$s$ (m)")
        ax.set_ylabel(r"radiated energy ($\mu$J)")
        ax.set_xlim(0, col["s"][-1])
        ax.legend(frameon=False, fontsize=8.5, loc="upper left")
        lp.save(fig, args.out)
        plt.close(fig)


if __name__ == "__main__":
    main()
