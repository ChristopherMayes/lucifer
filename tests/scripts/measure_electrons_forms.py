#!/usr/bin/env python3
"""
Measure the electrons drawn from bunch files of forms that are not Gaussian, the record
el-forms of docs/electrons-mode.md. The script is run by hand and by no test.

  measure_electrons_forms.py files     --exe <lucifer> --workdir <dir> --machine aramis|lcls --form <form>
                                       [--particles M] [--n-files K] [--window W ...] [--smoothing X ...]
                                       [--tsv <file>] [--jobs N] [--threads T]
  measure_electrons_forms.py electrons --exe <lucifer> --workdir <dir> --machine aramis|lcls --form <form>
                                       [--n-files K] [--tsv <file>] [--jobs N]
  measure_electrons_forms.py described --exe <lucifer> --workdir <dir> --machine aramis|lcls --form gauss|flat
                                       [--n-described S] [--tsv <file>] [--jobs N]
  Each of the three takes --program <day>.

The line, the seed of 100 MW and the measure are those of measure_electrons_file.py: the
radiated energy is the pulse energy at the exit less the energy of the seed in the window.
A form is gauss, the Gaussian bunch of that script, or one of the forms of bunch_forms.py,
each of which has the charge, the peak current and the rms emittances of the Gaussian
bunch. Every load is in the electrons mode. The window of a run holds the extent of the
form, twice the slippage of the undulators and 8 slices.

files. K files of M particles, by default 32 of 20,000. File k is the map of bunch_forms.py
of the Gaussian file that Bmad generates with beam.n_particle = M and the seed
M + FILE_SEED + k, so that the files of two numbers of particles are independent. It is
loaded with run.ran_seed = RUN_SEED + k at the derived window and the default kernel, and
once more for each --window W, with beam.electrons_window = W, and for each --smoothing X,
with beam.electrons_smoothing = X.

electrons. K files in which each particle is one electron, by default 16. File k holds as
many independent particles of the form as the bunch has electrons, generated with the seed
ELECTRON_SEED + k. The program keeps the particles of such a file as they are, so that the
run involves no sampling window and no kernel. The file is removed after its run.

described. The bunch loaded from its description over S seeds from RUN_SEED, by default
32, for the Gaussian and for the flat current, which is beam.z_distribution = "GRID"
between -L/2 and L/2.

Each run has two threads, or the number of --threads, and --jobs runs are made at once. A
result does not depend on the number of threads.

--program is the day of the newest entry of docs/changelog.md that the build of --exe
includes, or that day and a word for a build that was made for the record and is not a
state of the program. It is written in the rows of the file of --tsv and does not change
a run.

A run whose stats file is in the workdir is read and is not repeated, and the workdir must
hold the runs of one build of the program alone. The field files of each run are removed.
With --tsv the runs of the call are appended to a file of columns separated by tabs, one
row for each run that the file does not hold. docs/figures/electrons_forms_figure.py draws
its figure and prints the tables of the record from that file.

The workdir must hold the lattice of the machine, examples/aramis.bmad or
examples/lcls/lcls.bmad.
"""

from __future__ import annotations

import argparse
import math
import pathlib
import sys

import h5py
import numpy as np

import bunch_forms
import measure_electrons_file
from bunchfile import write_bunch
from measure_electrons_file import C_LIGHT, E_CHARGE, FILE_SEED, RUN_SEED, SEED_POWER, Setup, in_pool, mean_error

ELECTRON_SEED = 5000
ALL_FORMS = ("gauss",) + bunch_forms.FORMS


class FormSetup(Setup):
    """The quantities of one machine and one form that every run of them shares."""

    def __init__(self, exe, wd, name, form):
        super().__init__(exe, wd, name)
        mc = self.mc
        self.form = form
        self.extent = 10 * mc["sig_z"]
        if form == "flat":
            self.extent = math.sqrt(2 * math.pi) * mc["sig_z"]
        elif form == "horn":
            self.extent = bunch_forms.horn_shape(mc["sig_z"], mc["l_coop"])[2]
        slip = mc["n_und"] * mc["l_und"] / mc["l_period"] / mc["n_wavelength"]
        self.n_slice = int(np.ceil(self.extent / self.spacing)) + 2 * int(np.ceil(slip)) + 8
        self.seed_energy = SEED_POWER * self.n_slice * self.spacing / C_LIGHT
        self.n_electron = round(self.charge / E_CHARGE)

    def gaussian(self, m, k):
        """The Gaussian file k of m particles, generated once."""
        name = f"g{m}_{k}"
        if not (self.wd / f"{name}.h5").exists():
            self.make_file(name, m, m + FILE_SEED + k)
            for path in self.wd.glob(f"mk_{name}-*.h5"):
                path.unlink()
        return name

    def form_file(self, m, k):
        """The file k of m particles of the form, written once."""
        gaussian = self.gaussian(m, k)
        if self.form == "gauss":
            return gaussian
        name = f"{self.form}{m}_{k}"
        mc = self.mc
        if not (self.wd / f"{name}.h5").exists():
            bunch_forms.write_form(self.wd / f"{gaussian}.h5", self.wd / f"{name}.h5", self.form, mc["sig_z"],
                                   mc["l_coop"], mc["sig_pz"], m + FILE_SEED + k)
        return name

    def run_electrons(self, root, k):
        """The run of file k of single electrons. The file is written before the run and
        removed after it."""
        if not (self.wd / f"{root}.stats.h5").exists():
            mc = self.mc
            template = self.gaussian(20000, 0)
            b = bunch_forms.gaussian_electrons(self.wd / f"{template}.h5", self.n_electron, ELECTRON_SEED + k)
            b = bunch_forms.to_form(b, self.form, mc["sig_z"], mc["l_coop"], mc["sig_pz"], ELECTRON_SEED + k)
            write_bunch(self.wd / f"{template}.h5", self.wd / f"{root}.h5", b)
            del b
            self.run_file(root, root, RUN_SEED + k, resume=True)
            (self.wd / f"{root}.h5").unlink()
        return self.result(root)

    def result(self, root):
        """The columns of a run after those that identify it. beam.electrons_smoothing of
        the run, the radiated energy, the candidates, the width of the kernel and the
        window of the draw, and the greatest power of a slice at the exit. Then the
        properties of the load at the first record: the greatest current of a slice, and
        the normalized emittances and the relative energy spread as means, weighted by the
        charge, over the slices above half the greatest charge and over the slices between
        0.1 and 0.3 of it, which for the horn are the slices of the pedestal. A mean over
        no slice is nan. Then the energy of the field of the window at the exit above the
        power of the seed, summed over the slices whose power exceeds it, and the charge
        of the load at the first record."""
        with h5py.File(self.wd / f"{root}.stats.h5") as h:
            out = [float(h["params/beam/electrons_smoothing"][()]),
                   float(h["run/exit_pulse_energy"][()]) - self.seed_energy,
                   int(h["setup/electrons_window_particles"][()]), float(h["setup/electrons_kernel_width"][()]),
                   float(h["params/beam/electrons_window"][()]), float(h["field/total/power"][-1].max()),
                   float(h["beam/slice/current"][0].max())]
            q = h["beam/slice_twiss/charge_live"][0]
            emit = h["beam/slice_twiss/twiss/norm_emit"][0]
            spread = h["beam/slice/sigma_energy"][0] / h["beam/slice/energy"][0]
            for part in (q > 0.5 * q.max(), (q > 0.1 * q.max()) & (q < 0.3 * q.max())):
                if not part.any():
                    out += [float("nan")] * 3
                    continue
                out += [float(np.average(emit[part, 0], weights=q[part])),
                        float(np.average(emit[part, 1], weights=q[part])),
                        float(np.average(spread[part], weights=q[part]))]
            gained = np.clip(h["field/total/power"][-1] - SEED_POWER, 0, None).sum() * self.spacing / C_LIGHT
            out += [float(gained), float(np.sum(q))]
        return tuple(out)


# The columns of the file of --tsv, and the lines of its head.
TSV_COLUMNS = ("machine", "form", "kind", "particles", "file", "seed", "window_stated", "smoothing", "program",
               "radiated", "candidates", "kernel_width", "window", "exit_peak_power", "peak_current",
               "emit_x", "emit_y", "sig_delta", "emit_x_low", "emit_y_low", "sig_delta_low", "exit_gained", "charge")
TSV_HEAD = """\
# The runs of the record el-forms of docs/electrons-mode.md, seeded bunches of several forms on two lines, to
# which tests/scripts/measure_electrons_forms.py appends the runs of a call with --tsv.
# docs/figures/electrons_forms_figure.py draws the figure and prints the tables from this file. A row is one
# run. form is gauss for the Gaussian bunch or a form of tests/scripts/bunch_forms.py. kind is described for
# the bunch loaded from its description, electrons for a file in which each particle is one electron, which
# the program keeps as it is, and file for the electrons drawn from a file of fewer particles. particles is
# the number of particles of the file and file its number k, and both are 0 and -1 for a described bunch.
# A file of the kind file is the map of the Gaussian file that Bmad generates with the seed
# particles + 7 + k, and a file of the kind electrons is generated with the seed 5000 + k. seed is
# run.ran_seed. window_stated is beam.electrons_window in m, 0 where the window is derived. smoothing is
# params/beam/electrons_smoothing of the stats file, the factor of the kernel, which only a run of the kind
# file reads. program is the build of the run: the day of the newest entry of docs/changelog.md that the
# build includes, or that day and a word for a build that was made for the record and is not a state of the
# program, which the record describes. radiated is the pulse energy at the exit less that of the seed, in J.
# candidates, kernel_width and window are setup/electrons_window_particles, setup/electrons_kernel_width and
# params/beam/electrons_window of the stats file. exit_peak_power is the greatest power of a slice at the
# exit in W. The next columns are properties of the load at the first record: peak_current is the greatest
# current of a slice in A, and emit_x, emit_y and sig_delta are the normalized emittances in m and the
# relative energy spread as means, weighted by the charge, over the slices above half the greatest charge.
# The columns that end in low are the same means over the slices between 0.1 and 0.3 of the greatest charge,
# and are nan where there is no such slice. exit_gained is the energy in J of the field of the window at the
# exit above the power of the seed, summed over the slices whose power exceeds it. charge is the charge of
# the load at the first record in C, the sum over the slices. The columns are separated by tabs.
"""
N_KEY = 9


def append_rows(path, program, runs):
    """Append to the file of --tsv the runs that it does not hold. A run is the first seven
    columns of TSV_COLUMNS and the tuple that FormSetup.result returns. The first N_KEY
    columns of a row identify the run."""
    path = pathlib.Path(path)
    rows = [(*key, out[0], program, *out[1:]) for key, out in runs]
    text = [f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]}\t{r[6]:.6e}\t{r[7]:g}\t{r[8]}\t{r[9]:.9e}\t{r[10]}\t"
            f"{r[11]:.4f}\t{r[12]:.6e}\t{r[13]:.6e}\t{r[14]:.2f}\t" + "\t".join(f"{x:.6e}" for x in r[15:])
            for r in rows]
    if not path.exists():
        path.write_text(TSV_HEAD + "\t".join(TSV_COLUMNS) + "\n", encoding="utf-8")
    held = {tuple(line.split("\t")[:N_KEY]) for line in path.read_text(encoding="utf-8").split("\n")}
    new = [line for line in text if tuple(line.split("\t")[:N_KEY]) not in held]
    with open(path, "a", encoding="utf-8") as fh:
        fh.write("".join(line + "\n" for line in new))


def report(text, out, roots):
    """Print the mean of the radiated energy of a set with its standard error and the
    standard deviation over its runs, and the means of the other columns."""
    v = np.array([out[r] for r in roots])
    mean, rms, err = mean_error(v[:, 1])
    print(f"\n{text}: {len(roots)} runs")
    print(f"  radiated energy      {mean:.5e} +- {err:.2e} J, standard deviation over the runs {abs(rms / mean):.4f}")
    c_mean, c_rms, c_err = mean_error(v[:, 5])
    print(f"  greatest power at the exit   {c_mean:.5e} +- {c_err:.2e} W, standard deviation over the runs "
          f"{abs(c_rms / c_mean):.4f}")
    g_mean, g_rms, g_err = mean_error(v[:, 13])
    print(f"  energy above the seed power  {g_mean:.5e} +- {g_err:.2e} J, standard deviation over the runs "
          f"{abs(g_rms / g_mean):.4f}")
    print(f"  candidates {v[:, 2].min():.0f} to {v[:, 2].max():.0f}, kernel width {v[:, 3].mean():.3f}, "
          f"window {v[:, 4].min():.3e} to {v[:, 4].max():.3e} m, peak current {v[:, 6].mean():.1f} A")
    print("  emittances and energy spread, core " + "  ".join(f"{x:.4e}" for x in v[:, 7:10].mean(axis=0))
          + ", low current " + "  ".join(f"{x:.4e}" for x in v[:, 10:13].mean(axis=0)))
    return mean, err


def files(su, name, n_jobs, m, n_files, windows, smoothings, tsv):
    settings = [("", "", 0.0)]
    settings += [(f"_w{w * 1e9:.2f}", f"  beam.electrons_window = {w}\n", w) for w in windows]
    settings += [(f"_k{x:g}", f"  beam.electrons_smoothing = {x}\n", 0.0) for x in smoothings]
    names = in_pool([(f"file {k}", lambda k=k: su.form_file(m, k)) for k in range(n_files)], n_jobs)
    jobs, rows = [], []
    for k in range(n_files):
        sd = RUN_SEED + k
        for tag, extra, w in settings:
            root = f"{su.form}_{m}_{k}_s{sd}{tag}"
            jobs.append((root, lambda root=root, k=k, sd=sd, extra=extra: (
                su.run_file(root, names[f"file {k}"], sd, extra, resume=True), su.result(root))[1]))
            rows.append((root, name, su.form, "file", m, k, sd, w))
    out = in_pool(jobs, n_jobs)
    if tsv:
        append_rows(tsv, su.program, [(row[1:], out[row[0]]) for row in rows])
    base = None
    for tag, _, _ in settings:
        roots = [f"{su.form}_{m}_{k}_s{RUN_SEED + k}{tag}" for k in range(n_files)]
        report(f"{su.form}, files of {m} particles, {tag.strip('_') or 'the derived window and the default kernel'}",
               out, roots)
        e = np.array([[out[r][1], out[r][5], out[r][13]] for r in roots])
        if base is None:
            base = e
        else:
            for col, what in ((0, "radiated energy"), (1, "greatest power"), (2, "energy above the seed power")):
                p_mean, p_rms, p_err = mean_error(e[:, col] / base[:, col])
                print(f"  {what} over the same file at the derived window and the default kernel   "
                      f"{p_mean:.4f} +- {p_err:.4f}, standard deviation {p_rms:.4f}")


def electrons(su, name, n_jobs, n_files, tsv):
    su.gaussian(20000, 0)
    roots = [f"{su.form}_e_{k}" for k in range(n_files)]
    out = in_pool([(root, lambda root=root, k=k: su.run_electrons(root, k)) for k, root in enumerate(roots)], n_jobs)
    if tsv:
        append_rows(tsv, su.program, [((name, su.form, "electrons", su.n_electron, k, RUN_SEED + k, 0.0), out[root])
                                      for k, root in enumerate(roots)])
    report(f"{su.form}, files of single electrons", out, roots)


def described(su, name, n_jobs, n_described, tsv):
    mc = su.mc
    if su.form == "gauss":
        extra = ""
    elif su.form == "flat":
        extra = (f'  beam.z_distribution = "GRID"\n  beam.z_min = {-0.5 * su.extent:.15e}\n'
                 f"  beam.z_max = {0.5 * su.extent:.15e}\n")
    else:
        sys.exit("the described load has the forms gauss and flat")
    seeds = [RUN_SEED + i for i in range(n_described)]
    roots = [f"{su.form}_d_{sd}" for sd in seeds]
    out = in_pool([(root, lambda root=root, sd=sd: (
        su.run_described(root, sd, mc["sig_z"], extra, resume=True), su.result(root))[1])
        for root, sd in zip(roots, seeds)], n_jobs)
    if tsv:
        append_rows(tsv, su.program, [((name, su.form, "described", 0, -1, sd, 0.0), out[root])
                                      for root, sd in zip(roots, seeds)])
    report(f"{su.form}, described", out, roots)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("measurement", choices=("files", "electrons", "described"))
    p.add_argument("--exe", required=True)
    p.add_argument("--workdir", required=True)
    p.add_argument("--machine", choices=("aramis", "lcls"), default="aramis")
    p.add_argument("--form", choices=ALL_FORMS, required=True)
    p.add_argument("--jobs", type=int, default=6)
    p.add_argument("--particles", type=int, default=20000)
    p.add_argument("--n-files", type=int)
    p.add_argument("--n-described", type=int, default=32)
    p.add_argument("--window", type=float, action="append", default=[])
    p.add_argument("--smoothing", type=float, action="append", default=[])
    p.add_argument("--threads", type=int)
    p.add_argument("--program", required=True)
    p.add_argument("--tsv")
    a = p.parse_args()
    wd = pathlib.Path(a.workdir).resolve()
    if a.threads:
        measure_electrons_file.THREADS = a.threads
    su = FormSetup(pathlib.Path(a.exe).resolve(), wd, a.machine, a.form)
    su.program = a.program
    if not (wd / su.mc["lattice"]).exists():
        sys.exit(f"{wd} does not hold {su.mc['lattice']}")
    if a.measurement == "files":
        files(su, a.machine, a.jobs, a.particles, a.n_files or 32, a.window, a.smoothing, a.tsv)
    elif a.measurement == "electrons":
        electrons(su, a.machine, a.jobs, a.n_files or 16, a.tsv)
    else:
        described(su, a.machine, a.jobs, a.n_described, a.tsv)


if __name__ == "__main__":
    main()
