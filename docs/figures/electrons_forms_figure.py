#!/usr/bin/env python3
"""
Draw docs/figures/electrons-forms.svg, the electrons drawn from bunch files of forms that are
not Gaussian against the width of the kernel and against the number of particles of a file,
of the record el-forms of docs/electrons-mode.md, and print the tables of that record.

  python docs/figures/electrons_forms_figure.py [--tsv <file>] [--out <image>]
  python docs/figures/electrons_forms_figure.py --table <name>

The script holds no measurement. It reads docs/figures/electrons-forms.tsv, to which
tests/scripts/measure_electrons_forms.py --tsv appends the runs of a call and whose head
states its columns. A row is one run of a seeded bunch of one form on one line: the bunch
loaded from its description, a file of the bunch in which each particle is one electron, or
the electrons drawn from a file of fewer particles.

The reference of a form on a line is the mean over its files of single electrons. The bunch
loaded from its description is compared with it in the table of the references. A set
is the files of one form, one line, one build and one number of particles, loaded with one
sampling window and one width of the kernel. The mean of a set is divided by the reference,
and the standard error of the ratio is that of the two means. The runs of a set differ in
file and in seed, as the runs of the reference do. The standard deviation between files is
that over the runs of the set less that over the runs of the reference, in quadrature. Where
two sets are compared, the ratio is taken file by file over the files that both hold, which
have the same seeds, and its standard error is that of the mean of those ratios.

Four quantities of a run are compared: the radiated energy, the greatest power of a slice
at the exit, the energy of the field of the window at the exit above the power of the seed,
and the energy absorbed, which is the third less the first and is the energy that the slices
of a power below that of the seed have lost. The quantity of a form in the figure and in a
column of ratios file by file is the radiated energy. For the horn it is the greatest power, since the pedestal of the horn
absorbs more of the seed than the horn radiates, and for the modulated energy it is the
energy above the power of the seed, since the radiated energy of that form is the difference
between the energy that some slices gain and the energy that others absorb.

The figure has two panels, of the first line and of the build of the program of the newest
day in the file. The left panel shows, for the files of 20,000 particles, the quantity of
each form at a width of the kernel over that of the same file with no kernel, against the
mean width h of the set. A bar is the standard error of the mean of the ratios. The right
panel shows the quantity of each form at the derived window and the default width, in units
of the reference, against the number of particles of a file, for the sets of 5000 particles
or more. A bar is the standard error of the ratio. The points of the forms at one number of
particles are drawn side by side.

With --table the script prints one table of the page and draws nothing. references: the
runs of the references. draws: the window, the candidates and the greatest current of the
sets at the derived window and the default width of the two states of the program.
defaults: the quantities of those sets. settings: the sets with a stated width or window. particles:
the sets of each number of particles. pedestal: the slices of the pedestal of the horn, and
the energy absorbed, file by file over that at the derived window where a window is stated.
builds: the sets of the builds that were made for the record. repeated: the runs of a
reference that the file holds for two states of the program. flat: the flat bunch loaded
from its description before and after the state of 2026-12-30, whose slices at the ends of
the bunch have the current of the part that the bunch covers. The runs of that state enter
no other table.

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
FORMS = {"gauss": "Gaussian", "flat": "flat current", "horn": "horn on a pedestal", "halo": "transverse halo",
         "modulated": "modulated energy"}
QUANTITIES = {"radiated": "radiated energy", "exit_peak_power": "greatest power",
              "exit_gained": "energy above the seed power"}
# The quantity of a form that the figure and a column of ratios file by file compare.
QUANTITY = {"gauss": "radiated", "flat": "radiated", "horn": "exit_peak_power", "halo": "radiated",
            "modulated": "exit_gained"}
# The number of particles of the files of the left panel and of the tables of the settings and the builds.
M_REF = 20000
# The right panel: the fewest particles of a file that it shows, and the factor between the abscissas of two
# forms at one number of particles, which separates their bars.
M_MIN = 5000
SHIFT = 1.05
# The states of the program, by the day that the column program holds: the rule of the derived window and the
# default factor of the kernel.
PROGRAMS = {"2026-12-11": ("median", 1.0), "2026-12-12": ("shortest", 0.0)}
# The builds made for the record, which have the window and the default of the newest state of the program and
# another mean of a slice, in the order of the table.
BUILDS = {"2026-12-12-line": "the value of the line at the center",
          "2026-12-12-quadratic": "the value at the center of a polynomial of the second degree",
          "2026-12-12-difference": "the line and its second difference, for the value at the center",
          "2026-12-12-mean": "the line and its second difference, for the mean over the slice",
          "2026-12-12": "the same, with the slope of the line along the slice"}
# The state of the program in which the slices at the ends of a described flat bunch have the current of the
# part that the bunch covers. Its runs of the described load are compared with the references by table_flat.
COVERED = "2026-12-30"
TEXT = ("machine", "form", "kind", "program")
WHOLE = ("particles", "file", "seed", "candidates")


def read(path):
    """The rows of the file as dicts, numbers where a column holds one. The column absorbed
    is added: the energy above the seed power less the radiated energy, which is the energy
    that the slices of a power below that of the seed have lost."""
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
        row["absorbed"] = row["exit_gained"] - row["radiated"]
        rows.append(row)
    return rows


def mean_error(x):
    """The mean of the values, their standard deviation and the standard error of the mean."""
    x = np.asarray(x, dtype=float)
    rms = float(x.std(ddof=1)) if len(x) > 1 else 0.0
    return float(x.mean()), rms, rms / np.sqrt(len(x))


class Form:
    """The runs of one form on one line: the references by kind, and the sets of files."""

    def __init__(self, rows, machine, form):
        mine = sorted((r for r in rows if r["machine"] == machine and r["form"] == form), key=lambda r: r["program"])
        self.machine, self.form = machine, form
        # A run of a reference that the file holds for two states of the program enters once, from the earlier.
        self.kinds, self.again, self.covered = {}, [], []
        for r in mine:
            if r["program"] == COVERED:
                self.covered.append(r)
            elif r["kind"] != "file":
                runs = self.kinds.setdefault(r["kind"], {})
                if r["seed"] in runs:
                    self.again.append((runs[r["seed"]], r))
                else:
                    runs[r["seed"]] = r
        self.reference = list(self.kinds.get("electrons", {}).values())
        self.sets = {}
        for r in mine:
            if r["kind"] == "file":
                key = (r["program"], r["particles"], r["window_stated"], r["smoothing"])
                self.sets.setdefault(key, {})[r["file"]] = r

    def of_reference(self, column, kind=None):
        """The mean of a column over the runs of the reference, or over the runs of one
        kind, with its standard deviation and the standard error of the mean."""
        rows = self.reference if kind is None else list(self.kinds[kind].values())
        return mean_error([r[column] for r in rows])

    def ratio(self, key, column, files=None):
        """Of a set, or of the given files of it: the number of files, the mean of a column
        over the reference with its standard error, and the standard deviation over the
        runs and that between files, each in units of the mean."""
        rows = self.sets[key]
        v = np.array([rows[k][column] for k in (files if files is not None else sorted(rows))])
        f_mean, f_rms, f_err = mean_error(v)
        d_mean, d_rms, d_err = self.of_reference(column)
        raw, seeds = abs(f_rms / f_mean), abs(d_rms / d_mean)
        net = np.sqrt(max(raw ** 2 - seeds ** 2, 0.0))
        r = f_mean / d_mean
        return len(v), r, abs(r) * np.hypot(f_err / f_mean, d_err / d_mean), raw, net

    def cell(self, key, column, files=None):
        """The mean of a column of a set over the reference and its standard error, as a text."""
        _, r, err, _, _ = self.ratio(key, column, files)
        return f"{r:.4f} ± {err:.4f}"

    def paired(self, key, base, column):
        """The files that both sets hold, and the ratio of the first set to the second file
        by file: its mean, the standard deviation of the ratios and the standard error of the mean."""
        a, b = self.sets[key], self.sets[base]
        files = sorted(set(a) & set(b))
        return files, mean_error([a[k][column] / b[k][column] for k in files])

    def of_set(self, key, files=None):
        """The window, the candidates and the width of the kernel of a set, as texts."""
        rows = [self.sets[key][k] for k in (files if files is not None else sorted(self.sets[key]))]
        w = [1e9 * r["window"] for r in rows]
        c = [r["candidates"] for r in rows]
        window = f"{min(w):.2f} nm" if max(w) - min(w) < 0.005 else f"{min(w):.2f} to {max(w):.2f} nm"
        cand = f"{min(c)}" if min(c) == max(c) else f"{min(c)} to {max(c)}"
        return window, cand, f"{np.mean([r['kernel_width'] for r in rows]):.3f}"

    def mean_of(self, key, column, files=None):
        rows = [self.sets[key][k] for k in (files if files is not None else sorted(self.sets[key]))]
        return float(np.mean([r[column] for r in rows]))

    def default_key(self, program, particles=M_REF):
        return (program, particles, 0.0, PROGRAMS[program][1] if program in PROGRAMS else 0.0)


def percent(x):
    return f"{100 * x:.1f}%"


def newest(forms):
    """The newest day of a state of the program among the sets."""
    return max(key[0] for f in forms for key in f.sets if key[0] in PROGRAMS)


def table_references(forms):
    out = ["| line | form | load | runs | charge of the load | radiated energy | standard deviation over the runs | "
           "greatest power at the exit | energy above the seed power | radiated energy over that of the files of "
           "single electrons |", "|---|---|---|---|---|---|---|---|---|---|"]
    names = {"electrons": "files of single electrons", "described": "from the description"}
    for f in forms:
        for kind in ("electrons", "described"):
            if kind not in f.kinds:
                continue
            e, e_rms, e_err = f.of_reference("radiated", kind)
            over = ""
            if kind == "described" and "electrons" in f.kinds:
                b, _, b_err = f.of_reference("radiated", "electrons")
                over = f"{e / b:.4f} ± {abs(e / b) * np.hypot(e_err / e, b_err / b):.4f}"
            out.append(f"| {LINES[f.machine]} | {FORMS[f.form]} | {names[kind]} | {len(f.kinds[kind])} | "
                       f"{1e12 * f.of_reference('charge', kind)[0]:.4f} pC | {1e9 * e:.3f} nJ | "
                       f"{percent(abs(e_rms / e))} | {1e-6 * f.of_reference('exit_peak_power', kind)[0]:.1f} MW | "
                       f"{1e9 * f.of_reference('exit_gained', kind)[0]:.3f} nJ | {over} |")
    return "\n".join(out)


def table_draws(forms):
    out = ["| line | form | state of the program | $\\kappa$ | files | $W$ | candidates of the slice of the greatest "
           "charge | greatest current of a slice |", "|---|---|---|---|---|---|---|---|"]
    for f in forms:
        for program in sorted(PROGRAMS):
            key = f.default_key(program)
            if key not in f.sets:
                continue
            window, cand, _ = f.of_set(key)
            cur = f.mean_of(key, "peak_current") / f.of_reference("peak_current")[0]
            out.append(f"| {LINES[f.machine]} | {FORMS[f.form]} | {program} | {key[3]:g} | {len(f.sets[key])} | "
                       f"{window} | {cand} | {cur:.3f} |")
    return "\n".join(out)


def table_defaults(forms):
    out = ["| line | form | state of the program | files | radiated energy | standard deviation between files | "
           "greatest power at the exit | energy above the seed power | energy absorbed |",
           "|---|---|---|---|---|---|---|---|---|"]
    for f in forms:
        for program in sorted(PROGRAMS):
            key = f.default_key(program)
            if key not in f.sets:
                continue
            n, _, _, _, net = f.ratio(key, "radiated")
            out.append(f"| {LINES[f.machine]} | {FORMS[f.form]} | {program} | {n} | {f.cell(key, 'radiated')} | "
                       f"{percent(net)} | {f.cell(key, 'exit_peak_power')} | {f.cell(key, 'exit_gained')} | "
                       f"{f.cell(key, 'absorbed')} |")
    return "\n".join(out)


def setting_keys(f, program):
    """The sets of M_REF particles of a build with a stated width or a stated window, in
    the order of the width and then of the window."""
    base = f.default_key(program)
    keys = [k for k in f.sets if k[:2] == base[:2] and k != base]
    return base, sorted(keys, key=lambda k: (k[2] != 0, k[3], k[2]))


def table_settings(forms):
    program = newest(forms)
    out = ["| line | form | $\\kappa$ | $W$ | files | candidates of the slice of the greatest charge | quantity "
           "| over the same file at the defaults | standard deviation of those ratios | energy absorbed over the "
           "same file at the defaults |", "|---|---|---|---|---|---|---|---|---|---|"]
    for f in forms:
        base, keys = setting_keys(f, program)
        if base not in f.sets or not keys:
            continue
        for key in [base] + keys:
            files = sorted(set(f.sets[key]) & set(f.sets[base]))
            if key == base:
                files = sorted(set.intersection(*(set(f.sets[k]) for k in keys)) & set(f.sets[base]))
            window, cand, _ = f.of_set(key, files)
            pair, pair_rms, lost = "1", "", "1"
            if key != base:
                _, (m, rms, m_err) = f.paired(key, base, QUANTITY[f.form])
                pair, pair_rms = f"{m:.4f} ± {m_err:.4f}", percent(rms)
                _, (m, _, m_err) = f.paired(key, base, "absorbed")
                lost = f"{m:.4f} ± {m_err:.4f}"
            out.append(f"| {LINES[f.machine]} | {FORMS[f.form]} | {key[3]:g} | {window} | {len(files)} | {cand} | "
                       f"{QUANTITIES[QUANTITY[f.form]]} | {pair} | {pair_rms} | {lost} |")
    return "\n".join(out)


def table_particles(forms):
    program = newest(forms)
    out = ["| line | form | particles of a file | files | candidates of the slice of the greatest charge | "
           "radiated energy | standard deviation between files | greatest power at the exit | energy above the seed "
           "power | energy absorbed |", "|---|---|---|---|---|---|---|---|---|---|"]
    for f in forms:
        keys = sorted(k for k in f.sets if k[0] == program and k[2:] == (0.0, PROGRAMS[program][1]))
        if len(keys) < 2:
            continue
        for key in keys:
            n, _, _, _, net = f.ratio(key, "radiated")
            _, cand, _ = f.of_set(key)
            out.append(f"| {LINES[f.machine]} | {FORMS[f.form]} | {key[1]:,} | {n} | {cand} | "
                       f"{f.cell(key, 'radiated')} | {percent(net)} | {f.cell(key, 'exit_peak_power')} | "
                       f"{f.cell(key, 'exit_gained')} | {f.cell(key, 'absorbed')} |")
    return "\n".join(out)


def table_pedestal(forms):
    out = ["| line | state of the program | particles of a file | $W$ | files | emittance in $x$ | "
           "emittance in $y$ | relative energy spread | energy absorbed | over the same file at the derived window |",
           "|---|---|---|---|---|---|---|---|---|---|"]
    low = ("emit_x_low", "emit_y_low", "sig_delta_low", "absorbed")
    for f in forms:
        if f.form != "horn":
            continue
        for program in sorted(PROGRAMS):
            base, keys = setting_keys(f, program)
            more = sorted(k for k in f.sets if k[0] == program and k[2:] == base[2:] and k != base)
            for key in [base] + [k for k in keys if k[3] == base[3]] + more:
                if key not in f.sets:
                    continue
                pair = "1" if key == base else ""
                if key[1] == base[1] and key != base:
                    _, (m, _, m_err) = f.paired(key, base, "absorbed")
                    pair = f"{m:.4f} ± {m_err:.4f}"
                cells = " | ".join(f.cell(key, c) for c in low)
                out.append(f"| {LINES[f.machine]} | {program} | {key[1]:,} | {f.of_set(key)[0]} | "
                           f"{len(f.sets[key])} | {cells} | {pair} |")
    return "\n".join(out)


def table_builds(forms):
    last = list(BUILDS)[-1]
    out = ["| line | form | mean of a slice | files | radiated energy | greatest power at the exit | energy above "
           "the seed power | quantity | over the same file in the last build |", "|---|---|---|---|---|---|---|---|---|"]
    for f in forms:
        if sum(f.default_key(b) in f.sets for b in BUILDS) < 2:
            continue
        for build, text in BUILDS.items():
            key = f.default_key(build)
            if key not in f.sets:
                continue
            pair = "1"
            if build != last and f.default_key(last) in f.sets:
                _, (m, _, m_err) = f.paired(key, f.default_key(last), QUANTITY[f.form])
                pair = f"{m:.4f} ± {m_err:.4f}"
            out.append(f"| {LINES[f.machine]} | {FORMS[f.form]} | {text} | {len(f.sets[key])} | {f.cell(key, 'radiated')} | "
                       f"{f.cell(key, 'exit_peak_power')} | {f.cell(key, 'exit_gained')} | "
                       f"{QUANTITIES[QUANTITY[f.form]]} | {pair} |")
    return "\n".join(out)


def table_repeated(forms):
    out = ["| line | form | load | seed | states of the program | radiated energy of the second over that of the "
           "first, less 1 |", "|---|---|---|---|---|---|"]
    names = {"electrons": "file of single electrons", "described": "from the description"}
    for f in forms:
        for a, b in f.again:
            out.append(f"| {LINES[f.machine]} | {FORMS[f.form]} | {names[a['kind']]} | {a['seed']} | {a['program']} and "
                       f"{b['program']} | {b['radiated'] / a['radiated'] - 1:.1e} |")
    return "\n".join(out)


def table_flat(forms):
    out = ["| line | state of the program | runs | charge of the load | radiated energy | greatest power at the exit | "
           "radiated energy over that of the files of single electrons |", "|---|---|---|---|---|---|---|"]
    for f in forms:
        if not f.covered:
            continue
        b, _, b_err = f.of_reference("radiated", "electrons")
        for rows in (list(f.kinds["described"].values()), f.covered):
            e, _, e_err = mean_error([r["radiated"] for r in rows])
            out.append(f"| {LINES[f.machine]} | {rows[0]['program']} | {len(rows)} | "
                       f"{1e12 * np.mean([r['charge'] for r in rows]):.4f} pC | {1e9 * e:.3f} nJ | "
                       f"{1e-6 * np.mean([r['exit_peak_power'] for r in rows]):.1f} MW | "
                       f"{e / b:.4f} ± {abs(e / b) * np.hypot(e_err / e, b_err / b):.4f} |")
    return "\n".join(out)


TABLES = {"references": table_references, "draws": table_draws, "defaults": table_defaults, "settings": table_settings,
          "particles": table_particles, "pedestal": table_pedestal, "builds": table_builds,
          "repeated": table_repeated, "flat": table_flat}


def draw(forms, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import lucifer.plot as lp

    program = newest(forms)
    machine = next(iter(LINES))
    mine = [f for f in forms if f.machine == machine]
    color = {form: lp.COLORS[i] for i, form in enumerate(FORMS)}
    with lp._style():
        fig, (ax, bx) = plt.subplots(1, 2, figsize=(2 * PANEL[0], PANEL[1]), layout="constrained")
        ax.axhline(1.0, color="#888888", ls="--", lw=1.0)
        for f in mine:
            base = (program, M_REF, 0.0, 0.0)
            keys = sorted(k for k in f.sets if k[:3] == base[:3] and k != base)
            if base not in f.sets or not keys:
                continue
            pts = [(0.0, 1.0, 0.0)]
            for key in keys:
                files, (m, _, err) = f.paired(key, base, QUANTITY[f.form])
                pts.append((f.mean_of(key, "kernel_width", files), m, err))
            ax.errorbar([p[0] for p in pts], [p[1] for p in pts], yerr=[p[2] for p in pts], color=color[f.form],
                        ls="-", marker="o", ms=4.0, capsize=2.5, lw=1.4,
                        label=f"{FORMS[f.form]}, {QUANTITIES[QUANTITY[f.form]]}")
        ax.set_xlabel("width of the kernel, $h$")
        ax.set_ylabel("over the same file with no kernel")
        ax.legend(frameon=False, fontsize=7.5, loc="lower left")

        bx.axhline(1.0, color="#888888", ls="--", lw=1.0)
        for i, f in enumerate(mine):
            keys = sorted(k for k in f.sets if k[0] == program and k[2:] == (0.0, PROGRAMS[program][1])
                          and k[1] >= M_MIN)
            if len(keys) < 2:
                continue
            pts = [(key[1] * SHIFT ** (i - 0.5 * (len(mine) - 1)), *f.ratio(key, QUANTITY[f.form])[1:3])
                   for key in keys]
            bx.errorbar([p[0] for p in pts], [p[1] for p in pts], yerr=[p[2] for p in pts], color=color[f.form],
                        ls="-", marker="o", ms=4.0, capsize=2.5, lw=1.2)
        bx.set_xscale("log")
        bx.set_xlabel("particles of a file")
        bx.set_ylabel("in units of the reference")
        lp.save(fig, out)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--tsv", default=str(HERE / "electrons-forms.tsv"))
    ap.add_argument("--out", default=str(HERE / "electrons-forms.svg"))
    ap.add_argument("--table", choices=tuple(TABLES), help="print one table of the page and draw nothing")
    args = ap.parse_args()
    rows = read(args.tsv)
    forms = [Form(rows, machine, form) for machine in LINES for form in FORMS
             if any(r["machine"] == machine and r["form"] == form for r in rows)]
    if args.table:
        print(TABLES[args.table](forms))
    else:
        draw(forms, args.out)


if __name__ == "__main__":
    main()
