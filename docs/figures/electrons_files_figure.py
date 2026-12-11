#!/usr/bin/env python3
"""
Draw docs/figures/electrons-files.svg, the scatter of the radiated energy from one bunch file
to another of the record el-files of docs/electrons-mode.md, and print its tables.

  python docs/figures/electrons_files_figure.py [--tsv <file>] [--out <image>]
  python docs/figures/electrons_files_figure.py --table files|window|smoothing|replaced|seeds

The script holds no measurement. It reads docs/figures/electrons-files.tsv, to which
tests/scripts/measure_electrons_file.py files --tsv appends the runs of a call and whose
head states its columns. A row is one run: a seeded Gaussian bunch loaded from its
description, or its electrons drawn from one file of the bunch.

A set is the files of one line and one number of particles, loaded with one sampling
window and one width of the kernel. The mean of a set is divided by the mean of the
described bunch of its line over its seeds, and the standard error of the ratio is that of
the two means. The runs of a set differ in file and in seed. The standard deviation of the
radiated energy between files is that over the runs of the set less that of the described
bunch over its seeds, in quadrature. Where two sets are compared, the ratio is taken file by
file over the files that both hold, which have the same seeds, and its standard error is
that of the mean of those ratios.

The first panel of the figure is the standard deviation between files against the number of
particles of the file, at the derived window and the default kernel, with a line that falls as the inverse
square root of that number from the set of 20,000 particles. The second is the standard
deviation over the runs against the width of the kernel, over the files that the sets of a
line share, with that of the described bunch over its seeds. A bar is the standard error of
a standard deviation.

With --table the script prints one table of the page and draws nothing: the sets at the
derived window, the sets with a stated window, the widths of the kernel, the runs of the
build in which properties of the draw were replaced, which the head of the file states,
and the two parts of the scatter of the files that were loaded with several seeds.

The style and the colors are those of python/lucifer/plot.py, and the figure is written
through lucifer.plot.save. The script is run by hand and the image is committed with its
line of docs/figures/sources.tsv.
"""
import argparse
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).parent
PANEL = (4.4, 3.6)
LINES = {"aramis": "Aramis", "lcls": "LCLS"}
COLOR = {"aramis": 0, "lcls": 1}
# The number of particles from which the line of the first panel is drawn.
M_REF = 20000
# run.ran_seed of the load of file k that the sets hold. The other seeds of a file enter
# the table of the seeds alone.
RUN_SEED = 200
# The properties that the build of the last table replaces, by the value of the column.
REPLACED = ((1, "numbers of electrons"), (2, "mean and slope"), (4, "covariance"), (7, "those three"),
            (8, "form of the distribution"), (15, "all four"))
TEXT = ("machine", "kind")
WHOLE = ("particles", "file", "seed", "replaced", "candidates")


def read(path):
    """The rows of the file as dicts, numbers where a column holds one."""
    lines = [x for x in pathlib.Path(path).read_text(encoding="utf-8").split("\n") if x and not x.startswith("#")]
    head = lines[0].split("\t")
    rows = []
    for line in lines[1:]:
        row = dict(zip(head, line.split("\t")))
        for key in head:
            if key in WHOLE:
                row[key] = int(row[key])
            elif key not in TEXT:
                row[key] = float(row[key])
        rows.append(row)
    return rows


def mean_error(x):
    """The mean of the values, their standard deviation and the standard error of the mean."""
    x = np.asarray(x, dtype=float)
    rms = float(x.std(ddof=1)) if len(x) > 1 else 0.0
    return float(x.mean()), rms, rms / np.sqrt(len(x))


class Line:
    """The runs of one line: the described bunch by rms length, and the sets of files."""

    def __init__(self, rows, machine):
        mine = [r for r in rows if r["machine"] == machine]
        files = [r for r in mine if r["kind"] == "file"]
        if not files:
            raise SystemExit(f"no file of the line {machine!r} in the file")
        self.sig_z = files[0]["sig_z"]
        self.described = {}
        for r in mine:
            if r["kind"] == "described":
                self.described.setdefault(r["sig_z"], {})[r["seed"]] = r
        self.sets = {}
        self.seeds = {}
        for r in files:
            key = (r["particles"], r["window_stated"], r["smoothing"], r["replaced"])
            if r["seed"] == RUN_SEED + r["file"]:
                self.sets.setdefault(key, {})[r["file"]] = r
            if key[1:] == (0.0, 1.0, 0):
                self.seeds.setdefault(r["particles"], {}).setdefault(r["file"], {})[r["seed"]] = r["radiated"]
        self.d = np.array([r["radiated"] for r in self.described[self.sig_z].values()])
        self.d_mean, self.d_rms, self.d_err = mean_error(self.d)
        self.d_emit = np.mean([[r["emit_x"], r["emit_y"]] for r in self.described[self.sig_z].values()], axis=0)

    def ratio(self, key, files=None):
        """Of a set, or of the given files of it: the number of files, the mean over the
        described bunch with its standard error, the standard deviation over the runs in
        units of the mean, that between files, and the standard errors of the two."""
        rows = self.sets[key]
        v = np.array([rows[k]["radiated"] for k in (files if files is not None else sorted(rows))])
        f_mean, f_rms, f_err = mean_error(v)
        n, n_d = len(v), len(self.d)
        raw, seeds = f_rms / f_mean, self.d_rms / self.d_mean
        net = np.sqrt(max(raw ** 2 - seeds ** 2, 0.0))
        raw_err = raw / np.sqrt(2 * (n - 1))
        net_err = np.hypot(raw * raw_err, seeds * seeds / np.sqrt(2 * (n_d - 1))) / net if net > 0 else raw_err
        r = f_mean / self.d_mean
        return n, r, r * np.hypot(f_err / f_mean, self.d_err / self.d_mean), raw, net, raw_err, net_err

    def paired(self, key, base):
        """The files that both sets hold, and the ratio of the first set to the second file
        by file: its mean, the standard deviation of the ratios and the standard error of the mean."""
        a, b = self.sets[key], self.sets[base]
        files = sorted(set(a) & set(b))
        return files, mean_error([a[k]["radiated"] / b[k]["radiated"] for k in files])

    def lengthened_runs(self, window):
        """The runs of the described bunch whose rms length is that which a window gives
        the current, or None where no such bunch was run. The bunch is that whose added
        length is within a twentieth of the added length of the window."""
        sig = np.sqrt(self.sig_z ** 2 + window ** 2 / 12)
        for sig_z, runs in self.described.items():
            if sig_z != self.sig_z and abs(sig_z - sig) < 0.05 * (sig - self.sig_z):
                return runs
        return None

    def lengthened(self, window, base_window=None):
        """The described bunch lengthened by a window over the described bunch, or over
        the described bunch lengthened by a second window, seed by seed: the text of the
        mean and its standard error. The text is empty where the first bunch was not run,
        and the second bunch is the described one where it was not run."""
        runs = self.lengthened_runs(window)
        if runs is None:
            return ""
        base = self.lengthened_runs(base_window) if base_window else None
        if base is runs:
            return "1"
        if base is None:
            base = self.described[self.sig_z]
        seeds = sorted(set(runs) & set(base))
        m, _, e = mean_error([runs[sd]["radiated"] / base[sd]["radiated"] for sd in seeds])
        return f"{m:.4f} ± {e:.4f}"

    def of_set(self, key, files=None):
        """The window, the candidates and the width of the kernel of a set, as texts."""
        rows = [self.sets[key][k] for k in (files if files is not None else sorted(self.sets[key]))]
        w = [1e9 * r["window"] for r in rows]
        c = [r["candidates"] for r in rows]
        window = f"{min(w):.1f} nm" if max(w) - min(w) < 0.05 else f"{min(w):.1f} to {max(w):.1f} nm"
        return window, f"{min(c)} to {max(c)}", f"{np.mean([r['kernel_width'] for r in rows]):.3f}"

    def mean_window(self, key):
        return float(np.mean([r["window"] for r in self.sets[key].values()]))


def percent(x):
    return f"{100 * x:.1f}%"


def table_files(lines):
    out = ["| line | particles of a file | files | $W$ | candidates of the densest slice | $h$ | radiated energy | "
           "standard deviation between files | described, lengthened |", "|---|---|---|---|---|---|---|---|---|"]
    for name, ln in lines.items():
        for key in sorted(k for k in ln.sets if k[1:] == (0.0, 1.0, 0)):
            n, r, err, _, net, _, _ = ln.ratio(key)
            window, cand, h = ln.of_set(key)
            out.append(f"| {LINES[name]} | {key[0]:,} | {n} | {window} | {cand} | {h} | {r:.4f} ± {err:.4f} | "
                       f"{percent(net)} | {ln.lengthened(ln.mean_window(key))} |")
    return "\n".join(out)


def table_window(lines):
    out = ["| line | particles of a file | files | $W$ | candidates of the densest slice | over the same file at the "
           "derived window | standard deviation of those ratios | standard deviation between files, at $W$ | at the derived window | "
           "described, lengthened by the two windows |", "|---|---|---|---|---|---|---|---|---|---|"]
    for name, ln in lines.items():
        for key in sorted(k for k in ln.sets if k[1] != 0 and k[2:] == (1.0, 0)):
            base = (key[0], 0.0, 1.0, 0)
            files, (m, rms, err) = ln.paired(key, base)
            window, cand, _ = ln.of_set(key, files)
            out.append(f"| {LINES[name]} | {key[0]:,} | {len(files)} | {window} | {cand} | {m:.4f} ± {err:.4f} | "
                       f"{percent(rms)} | {percent(ln.ratio(key, files)[4])} | {percent(ln.ratio(base, files)[4])} | "
                       f"{ln.lengthened(key[1], ln.mean_window(base))} |")
    return "\n".join(out)


def kernel_sets(ln):
    """The sets of a line of M_REF particles at the derived window by the factor of the
    kernel, and the files that all of them hold."""
    keys = sorted(k for k in ln.sets if k[0] == M_REF and k[1] == 0 and k[3] == 0)
    files = sorted(set.intersection(*(set(ln.sets[k]) for k in keys)))
    return keys, files


def table_smoothing(lines):
    out = ["| line | $\\kappa$ | $h$ | files | over the same file at $\\kappa = 1$ | standard deviation of those ratios | "
           "standard deviation over the runs | at $\\kappa = 1$ |", "|---|---|---|---|---|---|---|---|"]
    for name, ln in lines.items():
        base = (M_REF, 0.0, 1.0, 0)
        for key in kernel_sets(ln)[0]:
            if key == base:
                continue
            files, (m, rms, err) = ln.paired(key, base)
            out.append(f"| {LINES[name]} | {key[2]:g} | {ln.of_set(key, files)[2]} | {len(files)} | {m:.4f} ± {err:.4f} | "
                       f"{percent(rms)} | {percent(ln.ratio(key, files)[3])} | {percent(ln.ratio(base, files)[3])} |")
    return "\n".join(out)


def table_replaced(lines):
    out = ["| line | replaced | files | over the same file with no replacement | standard deviation of those ratios | "
           "standard deviation over the runs |", "|---|---|---|---|---|---|"]
    for name, ln in lines.items():
        base = (M_REF, 0.0, 1.0, 0)
        first = True
        for value, text in REPLACED:
            key = (M_REF, 0.0, 1.0, value)
            if key not in ln.sets:
                continue
            files, (m, rms, err) = ln.paired(key, base)
            if first:
                out.append(f"| {LINES[name]} | none | {len(files)} | 1 | | {percent(ln.ratio(base, files)[3])} |")
                first = False
            out.append(f"| {LINES[name]} | {text} | {len(files)} | {m:.4f} ± {err:.4f} | {percent(rms)} | "
                       f"{percent(ln.ratio(key, files)[3])} |")
    return "\n".join(out)


def components(v):
    """The two components of the variance of an array of (file, seed): the standard deviation
    over the seeds of one file, from the mean over the files of the variance over the seeds,
    and that between the files, from the variance of the means of the files less the part that
    the seeds leave in a mean. Each is returned with its standard error after the two."""
    n_f, n_s = v.shape
    ms_w = float(v.var(axis=1, ddof=1).mean())
    ms_b = float(n_s * v.mean(axis=1).var(ddof=1))
    var_b = (ms_b - ms_w) / n_s
    err_w = ms_w * np.sqrt(2.0 / (n_f * (n_s - 1)))
    err_b = np.hypot(ms_b * np.sqrt(2.0 / (n_f - 1)), err_w) / n_s
    within, between = np.sqrt(ms_w), np.sqrt(max(var_b, 0.0))
    return within, between, err_w / (2 * within), err_b / (2 * between) if between > 0 else np.sqrt(err_b)


def table_seeds(lines):
    out = ["| line | particles of a file | files | seeds of a file | standard deviation over the seeds of one file | "
           "standard deviation between files | described bunch, standard deviation over its seeds |", "|---|---|---|---|---|---|---|"]
    for name, ln in lines.items():
        for m in sorted(ln.seeds):
            n_s = max(len(x) for x in ln.seeds[m].values())
            if n_s < 2:
                continue
            v = np.array([[x[sd] for sd in sorted(x)] for x in ln.seeds[m].values() if len(x) == n_s]) / ln.d_mean
            within, between, w_err, b_err = components(v)
            out.append(f"| {LINES[name]} | {m:,} | {len(v)} | {n_s} | {100 * within:.2f} ± {100 * w_err:.2f}% | "
                       f"{100 * between:.2f} ± {100 * b_err:.2f}% | {100 * ln.d_rms / ln.d_mean:.2f}% |")
    return "\n".join(out)


TABLES = {"files": table_files, "window": table_window, "smoothing": table_smoothing, "replaced": table_replaced,
          "seeds": table_seeds}


def draw(lines, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter
    import lucifer.plot as lp

    with lp._style():
        fig, (ax, bx) = plt.subplots(1, 2, figsize=(2 * PANEL[0], PANEL[1]), layout="constrained")
        for name, ln in lines.items():
            color = lp.COLORS[COLOR[name]]
            keys = sorted(k for k in ln.sets if k[1:] == (0.0, 1.0, 0))
            pts = [(k[0], *ln.ratio(k)) for k in keys]
            ax.errorbar([p[0] for p in pts], [100 * p[5] for p in pts], yerr=[100 * p[7] for p in pts], color=color,
                        ls="none", marker="o", ms=4.5, capsize=2.5, lw=1.2, label=LINES[name])
            ref = [p for p in pts if p[0] == M_REF]
            if ref:
                span = np.array([pts[0][0], pts[-1][0]], dtype=float)
                ax.plot(span, 100 * ref[0][5] * np.sqrt(M_REF / span), color=color, ls=":", lw=1.2)

            keys, files = kernel_sets(ln)
            pts = [(float(ln.of_set(k, files)[2]), *ln.ratio(k, files)) for k in keys]
            bx.errorbar([p[0] for p in pts], [100 * p[4] for p in pts], yerr=[100 * p[6] for p in pts], color=color,
                        ls="-", marker="o", ms=4.5, capsize=2.5, lw=1.4, label=f"{LINES[name]}, {len(files)} files")
            bx.axhline(100 * ln.d_rms / ln.d_mean, color=color, ls="--", lw=1.0)
        ax.plot([], [], color="#888888", ls=":", lw=1.2, label=r"as $M^{-1/2}$ from 20,000 particles")
        bx.plot([], [], color="#888888", ls="--", lw=1.0, label="described bunch, over its seeds")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: f"{v:g}" if round(v, 6) in (0.5, 2, 5, 20) else ""))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
        ax.set_xlabel("particles of a file, $M$")
        ax.set_ylabel("standard deviation of the radiated energy\nbetween files (%)")
        ax.legend(frameon=False, fontsize=8.5, loc="upper right")
        bx.set_xlabel("width of the kernel, $h$")
        bx.set_ylabel("standard deviation of the radiated energy\nover the runs (%)")
        bx.set_ylim(bottom=0)
        bx.legend(frameon=False, fontsize=8.5, loc="upper right")
        lp.save(fig, out)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tsv", default=str(HERE / "electrons-files.tsv"))
    ap.add_argument("--out", default=str(HERE / "electrons-files.svg"))
    ap.add_argument("--table", choices=tuple(TABLES), help="print one table of the page and draw nothing")
    args = ap.parse_args()
    rows = read(args.tsv)
    lines = {name: Line(rows, name) for name in LINES if any(r["machine"] == name for r in rows)}
    if args.table:
        print(TABLES[args.table](lines))
    else:
        draw(lines, args.out)


if __name__ == "__main__":
    main()
