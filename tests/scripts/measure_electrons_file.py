#!/usr/bin/env python3
"""
Measure the electrons drawn from a bunch file on a seeded line, the records el-window,
el-files and el-file-gain of docs/electrons-mode.md. The script is run by hand and by no test.

  measure_electrons_file.py window  --exe <lucifer> --workdir <dir> --machine aramis|lcls [--jobs N]
  measure_electrons_file.py files   --exe <lucifer> --workdir <dir> --machine aramis|lcls [--jobs N]
                                    [--particles M] [--n-files K] [--n-described S]
                                    [--window W] [--smoothing X] [--seeds J] [--tsv <file>]
  measure_electrons_file.py genesis --exe <lucifer> --workdir <dir> --genesis <genesis4> [--jobs N]
                                    [--curves <file>]

A Gaussian bunch of the machine's current, a few cooperation lengths long, is tracked through
the first undulators of the line with a seed of 100 MW, a power beside which the shot noise
is small, so that one run measures the gain of its load. The measure is the radiated
energy, the pulse energy at the exit less the energy of the seed in the window. Every load
is in the electrons mode. Bmad generates the bunch files from the same description in the
keep mode, with beam.n_particle particles and run.ran_seed = FILE_SEED.

window. The bunch from its description, over SEEDS, against the same bunch from a file of
the machine's first number of particles at the derived sampling window, over the same
seeds. Over the first two seeds: the same file at a window of one slice, of one
cooperation length and of four, the files of the other numbers of particles, and the bunch
described with the rms length that a window of one and of four cooperation lengths gives
the current. That length is sqrt(sig_z**2 + W**2 / 12), and on the Aramis line it is the
rms length of the current that the first file had when loaded at those windows. The Aramis
line also runs a file of ten times the first number, and the first file with
beam.electrons_smoothing = 0.
The table gives, with each radiated energy, the slice emittances of the load of the first
seed, which core_emittance states, in units of those of the described bunch.

files. K files of M particles, by default 32 files of the machine's first number, against
the described bunch over S seeds, by default 32. File k is generated with the seed
FILE_SEED + k and loaded at the derived window with run.ran_seed = RUN_SEED + k, and the
described bunch is run with the seeds RUN_SEED to RUN_SEED + S - 1. A file is one sample of
the bunch and a seed is one draw of the electrons, so that the mean over the files is
divided by the mean over the described runs, and the standard error of the ratio is that
of the two means. Two ratios that share a described run, or a set of files that share a
seed, have errors in common that the standard deviation over the files does not show. The
standard deviation of the radiated energy over the runs of a set, less in quadrature that
of the described bunch over its seeds, is that between files, the sampling error that one
file carries. The slice emittances of the loads are
printed as means over the files, in units of the described bunch's.
With --window W or --smoothing X the files are loaded a second time with
beam.electrons_window = W or beam.electrons_smoothing = X and the same seeds, and the
ratio of each such load to the load of the same file at the derived window and the default
kernel is printed as a mean over the files with its standard error. With --window the
described bunch is also run with the rms length sqrt(sig_z**2 + W**2 / 12) that the window
gives the current, over the first 16 of its seeds, against itself at those seeds.
With --seeds J each file is loaded J times at the derived window and the default kernel, the
load j of file k with run.ran_seed = RUN_SEED + k + SEED_STEP * j, and the two parts of the
scatter are printed, which components states: the standard deviation over the seeds of one file
and that between the files.
A run of this measurement whose stats file is in the workdir is read and is not repeated.
A second call with more files therefore extends a table, and the workdir must hold the
runs of one build of the program alone. The field files of each run are removed.
With --tsv the runs of the call are appended to a file of columns separated by tabs, one
row for each run that the file does not hold, which docs/figures/electrons_files_figure.py
draws and from which it prints the tables of the record el-files.

genesis. On the Aramis line, the first file through Genesis4 under one4one, with slicewidth
equal to the derived window of this program over the length of the bunch, against this
program from the same file and from the description, on the grid of 64 points that both
codes take, with run.source_filter off here since Genesis4 has no such filter. Genesis4
also loads the bunch from its description under one4one, with the Twiss parameters of the
head of the Bmad lattice, which separates a difference between the codes from a difference
between the loads of a file. The window of Genesis4 is started so that the bunch is centered
in it, as this program centers it. The radiated energy of both codes is the sum that
radiated_curve states. It is printed at the exit of this program's run and at one third and
two thirds of it, with the slice emittances and the energy spread of Genesis4's load of the
file. The bunch is then run from its description with those emittances and that energy
spread, which gives the part of a difference that the second moments of the load make.
With --curves the radiated energy of the runs along the line is written to a file of
columns separated by tabs, which docs/figures/electrons_gain_figure.py draws.

The workdir must hold the lattice of the machine, examples/aramis.bmad or
examples/lcls/lcls.bmad, and for genesis tests/genesis4/Aramis.lat.
"""

from __future__ import annotations

import argparse
import os
import pathlib
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np

from lucifer.flat import to_toml

from check_electron_load import read_bunch_file

E_CHARGE = 1.602176634e-19
C_LIGHT = 299792458.0
SEEDS = (101, 102, 103, 104)
FILE_SEED = 7
RUN_SEED = 200
N_LONG = 16
# The step of run.ran_seed between two loads of one file under --seeds.
SEED_STEP = 100
SEED_POWER = 1e8
THREADS = 2

# A machine: its lattice, the keys of its beam and its field, the rms length of the bunch,
# the cooperation length that the windows are stated in, the number of undulators tracked
# with their length and period, the numbers of particles of the files, and the rms lengths
# of the two longer described bunches where they are not the formula's.
MACHINES = {
    "aramis": dict(lattice="aramis.bmad", lambda0=1e-10, n_wavelength=16, emit=4e-7, sig_pz=1e-4, current=3000.0,
                   sig_z=30e-9, l_coop=15.5e-9, track_end="UND##3", n_und=3, l_und=4.75, l_period=0.015,
                   twiss=(8.53711, -0.703306, 17.3899, 1.40348),
                   files=(20000, 5000, 1000, 200), longer=(30.342e-9, 34.917e-9)),
    "lcls": dict(lattice="lcls.bmad", lambda0=1.50992e-10, n_wavelength=34, emit=4e-7, sig_pz=1.3e-4, current=3000.0,
                 sig_z=60e-9, l_coop=20.55e-9, track_end="UND##5", n_und=5, l_und=3.42, l_period=0.03,
                 files=(20000, 5000), longer=None),
}

BASE = """  lattice = "{lattice}"
  out_root = "{root}"
  ran_seed = {seed}
  lambda0 = {lambda0}
  n_wavelength = {n_wavelength}
  n_slice = {n_slice}
  seed_power = {seed_power}
  seed_waist_size = 4e-05
  grid_n_pts = 64
  grid_half_width = 0.0002
  track_end = "{track_end}"
{extra}&end
"""

GENESIS = """&setup
rootname={root}
lattice=Aramis.lat
beamline=ARAMIS
lambda0={lambda0}
gamma0={gamma0}
delz=0.045
shotnoise=1
one4one=true
&end

&time
s0 = {s0:.15e}
slen = {slen:.15e}
sample = {sample}
&end

{beam}

&field
power={seed_power}
waist_size=4e-5
dgrid=2.0e-04
ngrid=64
&end

&track
zstop = {zstop}
fft_fieldsolver = true
&end
"""


GENESIS_FILE = """&importdistribution
file = {dist}
slicewidth = {slicewidth:.15e}
&end"""

GENESIS_DESCRIBED = """&profile_gauss
label = cur
c0 = {current}
s0 = {center:.15e}
sig = {sig_z}
&end

&beam
current = @cur
delgam = {delgam:.15e}
ex = {emit}
ey = {emit}
betax = {betax}
alphax = {alphax}
betay = {betay}
alphay = {alphay}
&end"""


class Setup:
    """The quantities of one machine that every run of it shares."""

    def __init__(self, exe, wd, name):
        self.exe, self.wd, self.mc = exe, wd, MACHINES[name]
        mc = self.mc
        self.spacing = mc["n_wavelength"] * mc["lambda0"]
        slip = mc["n_und"] * mc["l_und"] / mc["l_period"] / mc["n_wavelength"]
        # Ten rms lengths of the bunch, twice the slippage of the undulators and 8 slices.
        self.n_slice = int(np.ceil(10 * mc["sig_z"] / self.spacing)) + 2 * int(np.ceil(slip)) + 8
        self.charge = round(mc["current"] * np.sqrt(2 * np.pi) * mc["sig_z"] / C_LIGHT / E_CHARGE) * E_CHARGE
        self.seed_energy = SEED_POWER * self.n_slice * self.spacing / C_LIGHT

    def text(self, root, seed, extra):
        mc = self.mc
        return BASE.format(lattice=mc["lattice"], root=root, seed=seed, lambda0=mc["lambda0"],
                           n_wavelength=mc["n_wavelength"], n_slice=self.n_slice, track_end=mc["track_end"], extra=extra,
                           seed_power=SEED_POWER)

    def described(self, sig_z, emit_a=None, emit_b=None, sig_pz=None):
        mc = self.mc
        return (f"  beam.a_norm_emit = {emit_a or mc['emit']}\n  beam.b_norm_emit = {emit_b or mc['emit']}\n"
                f"  beam.sig_pz = {sig_pz or mc['sig_pz']}\n"
                f"  beam.sig_z = {sig_z}\n  beam.bunch_charge = {self.charge:.15e}\n")

    def run(self, root, seed, extra, resume=False):
        """Run the program. With resume a run whose stats file exists is not repeated, and
        the field files of the run are removed."""
        if resume and (self.wd / f"{root}.stats.h5").exists():
            return
        (self.wd / f"{root}.toml").write_text(to_toml(self.text(root, seed, extra)))
        r = subprocess.run([str(self.exe), f"{root}.toml"], cwd=self.wd, capture_output=True, text=True,
                           env={"OMP_NUM_THREADS": str(THREADS), "PATH": "/usr/bin:/bin"})
        (self.wd / f"{root}.out").write_text(r.stdout + r.stderr)
        if r.returncode:
            sys.exit(f"{root} exited {r.returncode}:\n{(r.stdout + r.stderr)[-1500:]}")
        if resume:
            for path in self.wd.glob(f"{root}-*.wf.h5"):
                path.unlink()

    def radiated(self, root):
        """The radiated energy at the exit, and the record of the draw where there was one."""
        with h5py.File(self.wd / f"{root}.stats.h5") as h:
            e = float(h["run/exit_pulse_energy"][()]) - self.seed_energy
            n = int(h["setup/electrons_window_particles"][()])
            return e, n, float(h["setup/electrons_kernel_width"][()]), float(h["params/beam/electrons_window"][()])

    def run_described(self, root, seed, sig_z, extra="", resume=False):
        self.run(root, seed, self.described(sig_z) + '  beam.load_mode = "electrons"\n' + extra, resume)
        return self.radiated(root)

    def run_file(self, root, name, seed, extra="", resume=False):
        self.run(root, seed, f'  beam.load_mode = "electrons"\n  beam.position_file = "{name}.h5"\n' + extra, resume)
        return self.radiated(root)

    def make_file(self, name, m, seed=FILE_SEED):
        self.run(f"mk_{name}", seed, self.described(self.mc["sig_z"]) + f"  beam.n_particle = {m}\n"
                 '  beam.load_mode = "keep"\n  beam.quiet_start = F\n'
                 f'  beam.write_openpmd_file = "{name}.h5"\n  load_only = T\n')


def in_pool(jobs, n_jobs):
    """Run the jobs, a list of (name, function), n_jobs at once, and return their results by name."""
    out = {}
    with ThreadPoolExecutor(max_workers=n_jobs) as pool:
        futures = [(name, pool.submit(fn)) for name, fn in jobs]
        for name, fut in futures:
            out[name] = fut.result()
            print(name, out[name], flush=True)
    return out


def window(su, name, n_jobs):
    mc = su.mc
    sig_z, l_coop = mc["sig_z"], mc["l_coop"]
    names = [f"f{m // 1000}k" if m >= 1000 else f"f{m}" for m in mc["files"]]
    first = names[0]
    for nm, m in zip(names, mc["files"]):
        su.make_file(nm, m)
    if name == "aramis":
        su.make_file("f200k", 10 * mc["files"][0])
    jobs = []
    for sd in SEEDS:
        jobs.append((f"d_{sd}", lambda sd=sd: su.run_described(f"d_{sd}", sd, sig_z)))
        jobs.append((f"{first}_{sd}", lambda sd=sd: su.run_file(f"{first}_{sd}", first, sd)))
        if name == "aramis":
            jobs.append((f"f200k_{sd}", lambda sd=sd: su.run_file(f"f200k_{sd}", "f200k", sd)))
    for sd in SEEDS[:2]:
        for i, (tag, w) in enumerate((("long", l_coop), ("4lc", 4 * l_coop))):
            sig = mc["longer"][i] if mc["longer"] else float(np.sqrt(sig_z ** 2 + w ** 2 / 12))
            jobs.append((f"d{tag}_{sd}", lambda sd=sd, tag=tag, sig=sig: su.run_described(f"d{tag}_{sd}", sd, sig)))
        for tag, w in (("wslice", su.spacing), ("wlc", l_coop), ("w4lc", 4 * l_coop)):
            jobs.append((f"{first}_{tag}_{sd}", lambda sd=sd, tag=tag, w=w: su.run_file(
                f"{first}_{tag}_{sd}", first, sd, f"  beam.electrons_window = {w}\n")))
        for nm in names[1:]:
            jobs.append((f"{nm}_{sd}", lambda sd=sd, nm=nm: su.run_file(f"{nm}_{sd}", nm, sd)))
        if name == "aramis":
            jobs.append((f"{first}_copies_{sd}", lambda sd=sd: su.run_file(
                f"{first}_copies_{sd}", first, sd, "  beam.electrons_smoothing = 0\n")))
    window_table(su, in_pool(jobs, n_jobs))


def window_table(su, out):
    """Print the table of window from the results of its runs by name."""
    ref = float(np.mean([out[f"d_{sd}"][0] for sd in SEEDS]))
    e_d = core_emittance(su, f"d_{SEEDS[0]}")
    print(f"\nradiated energy of the described bunch, mean of {len(SEEDS)} seeds: {ref:.4e} J")
    print("The slice emittances are those of the load of the first seed, over those of the described bunch.")
    print("case              seeds  radiated / described   scatter   candidates  kernel   window (m)   emit_x   emit_y")
    cases = sorted({n.rsplit("_", 1)[0] for n in out})
    for case in cases:
        v = np.array([out[n] for n in out if n.rsplit("_", 1)[0] == case])
        r = v[:, 0] / ref
        # A case of two seeds is compared seed by seed with the described bunch of those seeds.
        if len(r) < len(SEEDS):
            r = v[:, 0] / np.array([out[f"d_{sd}"][0] for sd in SEEDS[:len(r)]])
        e = core_emittance(su, f"{case}_{SEEDS[0]}") / e_d
        print(f"{case:16s} {len(r):5d}   {r.mean():8.4f}            {r.std(ddof=1):7.4f}  {v[:, 1].mean():9.0f}  "
              f"{v[:, 2].mean():6.3f}  {v[:, 3].mean():10.3e}   {e[0]:6.4f}   {e[1]:6.4f}")


def core_emittance(su, root):
    """The normalized slice emittances of a load in x and y, at the first record of the slice
    Twiss, as means over the slices above half the greatest charge, weighted by the charge."""
    with h5py.File(su.wd / f"{root}.stats.h5") as h:
        q = h["beam/slice_twiss/charge_live"][0]
        core = q > 0.5 * q.max()
        return np.average(h["beam/slice_twiss/twiss/norm_emit"][0][core, :2], axis=0, weights=q[core])


def mean_error(x):
    """The mean of the values, their standard deviation and the standard error of the mean."""
    x = np.asarray(x, dtype=float)
    rms = float(x.std(ddof=1)) if len(x) > 1 else 0.0
    return float(x.mean()), rms, rms / np.sqrt(len(x))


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


def files(su, name, n_jobs, m=None, n_files=32, n_described=32, window=None, smoothing=None, n_seeds=1, tsv=None):
    mc = su.mc
    m = m or mc["files"][0]
    names = [f"p{m}_{k}" for k in range(n_files)]
    in_pool([(f"mk_{nm}", lambda nm=nm, k=k: su.make_file(nm, m, FILE_SEED + k))
             for k, nm in enumerate(names) if not (su.wd / f"{nm}.h5").exists()], n_jobs)

    extra, tag = "", ""
    if window is not None:
        extra += f"  beam.electrons_window = {window}\n"
        tag += f"_w{window * 1e9:.2f}"
    if smoothing is not None:
        extra += f"  beam.electrons_smoothing = {smoothing}\n"
        tag += f"_k{smoothing:g}"
    seeds_d = [RUN_SEED + i for i in range(n_described)]
    seeds_l = seeds_d[:N_LONG] if window is not None else []
    sig_long = float(np.sqrt(mc["sig_z"] ** 2 + (window or 0.0) ** 2 / 12))
    jobs = []
    rows = []
    for sd in seeds_d:
        jobs.append((f"d_{sd}", lambda sd=sd: su.run_described(f"d_{sd}", sd, mc["sig_z"], resume=True)))
        rows.append((f"d_{sd}", "described", 0, -1, sd, mc["sig_z"], 0.0, 1.0))
    for sd in seeds_l:
        root = f"d_{sd}_z{sig_long * 1e9:.3f}"
        jobs.append((root, lambda sd=sd, root=root: su.run_described(root, sd, sig_long, resume=True)))
        rows.append((root, "described", 0, -1, sd, sig_long, 0.0, 1.0))
    for k, nm in enumerate(names):
        sd = RUN_SEED + k
        for tg, ex in (("", ""), (tag, extra)) if tag else (("", ""),):
            root = f"q{m}_{k}_s{sd}{tg}"
            jobs.append((root, lambda root=root, nm=nm, sd=sd, ex=ex: su.run_file(root, nm, sd, ex, resume=True)))
            rows.append((root, "file", m, k, sd, mc["sig_z"], (window or 0.0) if tg else 0.0,
                         1.0 if smoothing is None or not tg else smoothing))
        for j in range(1, n_seeds):
            sd = RUN_SEED + k + SEED_STEP * j
            root = f"q{m}_{k}_s{sd}"
            jobs.append((root, lambda root=root, nm=nm, sd=sd: su.run_file(root, nm, sd, "", resume=True)))
            rows.append((root, "file", m, k, sd, mc["sig_z"], 0.0, 1.0))
    out = in_pool(jobs, n_jobs)
    if tsv:
        append_rows(tsv, [(name, *row[1:], 0, out[row[0]][0], out[row[0]][1], out[row[0]][2], out[row[0]][3],
                           *core_emittance(su, row[0])) for row in rows])

    d = np.array([out[f"d_{sd}"][0] for sd in seeds_d])
    d_mean, d_rms, d_err = mean_error(d)
    e_d = np.mean([core_emittance(su, f"d_{sd}") for sd in seeds_d], axis=0)
    print(f"\nthe described bunch over the {n_described} seeds from {RUN_SEED}: mean {d_mean:.4e} J, "
          f"standard deviation {d_rms / d_mean:.4f} of it")

    def table(tg, text):
        roots = [f"q{m}_{k}_s{RUN_SEED + k}{tg}" for k in range(n_files)]
        v = np.array([out[r] for r in roots])
        f_mean, f_rms, f_err = mean_error(v[:, 0])
        ratio = f_mean / d_mean
        emit = np.mean([core_emittance(su, r) for r in roots], axis=0) / e_d
        net = np.sqrt(max((f_rms / f_mean) ** 2 - (d_rms / d_mean) ** 2, 0.0))
        print(f"\n{n_files} files of {m} particles, file k with the seeds {FILE_SEED} + k and {RUN_SEED} + k, {text}")
        print(f"  radiated / described              {ratio:.4f} +- {ratio * np.hypot(f_err / f_mean, d_err / d_mean):.4f}")
        print(f"  standard deviation over the runs  {f_rms / f_mean:.4f}")
        print(f"  standard deviation between files  {net:.4f}")
        print(f"  candidates {v[:, 1].min():.0f} to {v[:, 1].max():.0f}, window {v[:, 3].min():.3e} to "
              f"{v[:, 3].max():.3e} m, kernel width {v[:, 2].mean():.3f}")
        print(f"  slice emittances / described      {emit[0]:.4f}  {emit[1]:.4f}")
        return v[:, 0]

    base = table("", "at the derived window")
    if tag:
        varied = table(tag, "with" + extra.replace("\n", "").replace("  beam.", " beam."))
        p_mean, p_rms, p_err = mean_error(varied / base)
        print(f"  over the same file at the derived window and the default kernel"
              f"   {p_mean:.4f} +- {p_err:.4f}, standard deviation {p_rms:.4f}")
    if n_seeds > 1:
        v = np.array([[out[f"q{m}_{k}_s{RUN_SEED + k + SEED_STEP * j}"][0] for j in range(n_seeds)]
                      for k in range(n_files)]) / d_mean
        within, between, w_err, b_err = components(v)
        print(f"\n{n_files} files of {m} particles, each with the {n_seeds} seeds {RUN_SEED} + k + {SEED_STEP} j")
        print(f"  standard deviation over the seeds of one file  {within:.4f} +- {w_err:.4f}")
        print(f"  standard deviation between files               {between:.4f} +- {b_err:.4f}")
    if seeds_l:
        r = np.array([out[f"d_{sd}_z{sig_long * 1e9:.3f}"][0] / out[f"d_{sd}"][0] for sd in seeds_l])
        l_mean, l_rms, l_err = mean_error(r)
        print(f"\nthe described bunch with sig_z = {sig_long:.6e} m over the described bunch, "
              f"seed by seed over {len(seeds_l)} seeds: {l_mean:.4f} +- {l_err:.4f}")


# The columns of the file of --tsv, and the lines of its head.
TSV_COLUMNS = ("machine", "kind", "particles", "file", "seed", "sig_z", "window_stated", "smoothing", "replaced",
               "radiated", "candidates", "kernel_width", "window", "emit_x", "emit_y")
TSV_HEAD = """\
# The runs of the record el-files of docs/electrons-mode.md, a seeded Gaussian bunch on two lines, to which
# tests/scripts/measure_electrons_file.py files --tsv appends the runs of a call.
# docs/figures/electrons_files_figure.py draws the figure and prints the tables from this file. A row is
# one run. kind is described for the bunch loaded from its description and file for the electrons drawn
# from a bunch file. particles is the number of particles of the file and file its number k, generated
# with the seed 7 + k, and both are 0 and -1 for a described bunch. seed is run.ran_seed. sig_z is the rms
# length of the described bunch in m, and for a file that of the bunch it was generated from.
# window_stated is beam.electrons_window in m, 0 where the window is derived. smoothing is
# beam.electrons_smoothing. replaced is 0 for a run of the program. Another value is a run of a build made
# for this record, which is not part of the program, in which properties of the draw were replaced. The
# value is the sum of 1 for the numbers of electrons of the slices, taken from a Gaussian current with the
# mean and the rms length of the file, 2 for the mean and the slope of a window, replaced by the mean of
# the file, 4 for the covariance of a window, replaced by that of the file, and 8 for the form of the
# distribution, each electron being a Gaussian deviate of the covariance of its window. radiated is the
# pulse energy at the exit less that of the seed, in J. candidates, kernel_width and window are
# setup/electrons_window_particles, setup/electrons_kernel_width and params/beam/electrons_window of the
# stats file. emit_x and emit_y are the normalized slice emittances of the load in m, as means over the
# slices above half the greatest charge. The columns are separated by tabs.
"""
N_KEY = 9


def append_rows(path, rows):
    """Append to the file of --tsv the rows that it does not hold. A row is a tuple in the
    order of TSV_COLUMNS, and its first N_KEY values identify the run."""
    path = pathlib.Path(path)
    text = [f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{r[5]:.6e}\t{r[6]:.6e}\t{r[7]:g}\t{r[8]}\t{r[9]:.9e}\t"
            f"{r[10]}\t{r[11]:.4f}\t{r[12]:.6e}\t{r[13]:.6e}\t{r[14]:.6e}" for r in rows]
    if not path.exists():
        path.write_text(TSV_HEAD + "\t".join(TSV_COLUMNS) + "\n", encoding="utf-8")
    held = {tuple(line.split("\t")[:N_KEY]) for line in path.read_text(encoding="utf-8").split("\n")}
    new = [line for line in text if tuple(line.split("\t")[:N_KEY]) not in held]
    with open(path, "a", encoding="utf-8") as fh:
        fh.write("".join(line + "\n" for line in new))


def radiated_curve(power, current, spacing):
    """The radiated energy at each record from the power of the slices, an array of
    (record, slice): the sum of the power less that of the seed over the slices from two
    slices behind the first slice whose current is above 1e-4 of the peak to the head of
    the window. The radiation of the bunch is within those slices. The slices behind them
    hold no radiation, and the seed leaves them as it slips forward, so they are left out
    of the sum. Both codes set the field that enters at the tail of the window to zero,
    and the sum is the same quantity for both."""
    first = max(int(np.nonzero(current > 1e-4 * current.max())[0][0]) - 2, 0)
    return (power[:, first:] - SEED_POWER).sum(axis=1) * spacing / C_LIGHT


# The runs of genesis: the column of the curves file, the text of the table, and the file.
GENESIS_RUNS = (("genesis4_file", "Genesis4, file", "g4.out.h5"),
                ("genesis4_described", "Genesis4, described", "g4d.out.h5"),
                ("file", "file", "g_file.stats.h5"),
                ("described", "described", "g_described.stats.h5"),
                ("matched", "described, moments of Genesis4's file load", "g_matched.stats.h5"))


def curves_of(su):
    """The radiated energy of the runs of genesis along the line: the positions of this
    program's records, and by name the energy at them, with Genesis4's interpolated."""
    with h5py.File(su.wd / "g_file.stats.h5") as h:
        s = h["coords/s"][...]
    cols = {}
    for name, _, fname in GENESIS_RUNS:
        with h5py.File(su.wd / fname) as h:
            if fname.endswith(".out.h5"):
                e = radiated_curve(h["Field/power"][...], h["Beam/current"][0], su.spacing)
                cols[name] = np.interp(s, h["Lattice/zplot"][...], e)
            else:
                cols[name] = radiated_curve(h["field/total/power"][...], h["beam/slice/current"][0], su.spacing)
    return s, cols


def write_curves(su, path):
    """Write the radiated energy of the runs of genesis along the line."""
    s, cols = curves_of(su)
    names = [name for name, _, _ in GENESIS_RUNS]
    lines = ["# The radiated energy along the Aramis line of the record el-file-gain of docs/electrons-mode.md, in J,",
             "# against the position s in m. tests/scripts/measure_electrons_file.py genesis --curves writes this",
             "# file. genesis4_file: Genesis4 under one4one from the bunch file. genesis4_described: Genesis4 under",
             "# one4one from the description of the bunch. file: this program, electrons drawn from the same file.",
             "# described: this program, electrons from the description. matched: this program from the description",
             "# with the slice emittances and the energy spread of Genesis4's load of the file. The columns are",
             "# separated by tabs.",
             "s\t" + "\t".join(names)]
    for i in range(len(s)):
        lines.append(f"{s[i]:.5f}\t" + "\t".join(f"{cols[n][i]:.6e}" for n in names))
    pathlib.Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_genesis(su, genesis4, root, beam, s0):
    mc = su.mc
    (su.wd / f"{root}.in").write_text(GENESIS.format(
        root=root, lambda0=mc["lambda0"], gamma0=su.gamma0, s0=s0, seed_power=SEED_POWER, slen=su.n_slice * su.spacing,
        sample=mc["n_wavelength"], beam=beam, zstop=mc["n_und"] * mc["l_und"]))
    with open(su.wd / f"{root}.log", "w") as fh:
        r = subprocess.run([str(genesis4), f"{root}.in"], cwd=su.wd, stdout=fh, stderr=subprocess.STDOUT,
                           env=dict(os.environ, OMP_NUM_THREADS="1", FI_PROVIDER="tcp"))
    if r.returncode:
        sys.exit(f"genesis4 exited {r.returncode}:\n{(su.wd / (root + '.log')).read_text()[-1500:]}")


def genesis(su, genesis4, n_jobs, curves_file=None):
    mc = su.mc
    name, m = "g20k", mc["files"][0]
    # The resampler's validation route writes the bunch that Bmad generates in both formats.
    su.run(f"mk_{name}", FILE_SEED, su.described(mc["sig_z"]) + "  beam.resample.use_beam_init = T\n"
           "  beam.resample.slice_width = 0.01\n"
           f"  beam.n_particle = {m}\n  beam.resample.n_particle_per_slice = 64\n"
           f'  beam.write_openpmd_file = "{name}.h5"\n  beam.write_genesis_dist = "{name}.dist.h5"\n  load_only = T\n')
    off = "  source_filter = F\n"
    jobs = [("file", lambda: su.run_file("g_file", name, SEEDS[0], off)),
            ("described", lambda: su.run_described("g_described", SEEDS[0], mc["sig_z"], off))]
    out = in_pool(jobs, n_jobs)
    window_m = out["file"][3]
    s, _, _ = read_bunch_file(su.wd / f"{name}.h5")
    length = float(s.max() - s.min())
    with h5py.File(su.wd / "g_file.stats.h5") as h:
        su.gamma0 = float(h["setup/gamma0"][()])
    # Genesis4 places the earliest particle of a file at the position zero. The start of
    # its window is set so that the bunch is centered in the window, as this program
    # centers it, with the first slice at the center of this program's first slice. The
    # described bunch is centered in a window that starts at zero.
    slen = su.n_slice * su.spacing
    s0 = -0.5 * (slen - length) + 0.5 * su.spacing
    tw = mc["twiss"]
    beams = (("g4", GENESIS_FILE.format(dist=f"{name}.dist.h5", slicewidth=window_m / length), s0),
             ("g4d", GENESIS_DESCRIBED.format(current=mc["current"], center=0.5 * slen, sig_z=mc["sig_z"],
                                              delgam=mc["sig_pz"] * su.gamma0, emit=mc["emit"], betax=tw[0],
                                              alphax=tw[1], betay=tw[2], alphay=tw[3]), 0.0))
    in_pool([(root, lambda root=root, beam=beam, start=start: run_genesis(su, genesis4, root, beam, start))
             for root, beam, start in beams], n_jobs)

    with h5py.File(su.wd / "g4.out.h5") as h:
        current = h["Beam/current"][0]
        core = current > 0.5 * current.max()
        g4 = {k: float(np.average(h["Beam/" + k][0][core], weights=current[core]))
              for k in ("emitx", "emity", "energyspread")}
        print("\nGenesis4's load of the file at the entrance, mean over the slices above half the peak current: "
              + "  ".join(f"{k} {v:.6e}" for k, v in g4.items()))
        print(f"Genesis4: slices with current {np.nonzero(current > 0)[0][[0, -1]]} of {len(current)}")
    with h5py.File(su.wd / "g_file.stats.h5") as h:
        cur = h["beam/slice/current"][0]
        print(f"this program: slices with current {np.nonzero(cur > 0)[0][[0, -1]]} of {len(cur)}")
    # The described bunch with the moments of Genesis4's load of the file. Genesis4 states
    # the energy spread in units of the rest energy.
    su.run("g_matched", SEEDS[0], su.described(mc["sig_z"], g4["emitx"], g4["emity"], g4["energyspread"] / su.gamma0)
           + '  beam.load_mode = "electrons"\n' + off)

    # The positions: the exit of this program's run, the end of the last undulator, and the
    # points at one third and two thirds of it. Genesis4 tracks to the end of the cell.
    s, cols = curves_of(su)
    ends = s[-1] * np.array([1, 2, 3]) / 3
    print(f"sampling window {window_m:.4e} m, slicewidth {window_m / length:.6f}")
    print("radiated energy (J) at" + " " * 26 + "  ".join(f"{x:9.2f} m" for x in ends))
    for name, text, _ in GENESIS_RUNS:
        print(f"{text:46s} " + "  ".join(f"{x:11.4e}" for x in np.interp(ends, s, cols[name])))
    print("at the exit, over Genesis4 from the description")
    for name, text, _ in GENESIS_RUNS:
        print(f"{text:46s} {cols[name][-1] / cols['genesis4_described'][-1]:11.4f}")
    if curves_file:
        write_curves(su, curves_file)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("measurement", choices=("window", "files", "genesis"))
    p.add_argument("--exe", required=True)
    p.add_argument("--workdir", required=True)
    p.add_argument("--machine", choices=tuple(MACHINES), default="aramis")
    p.add_argument("--genesis")
    p.add_argument("--jobs", type=int, default=6)
    p.add_argument("--curves")
    p.add_argument("--particles", type=int)
    p.add_argument("--n-files", type=int, default=32)
    p.add_argument("--n-described", type=int, default=32)
    p.add_argument("--window", type=float)
    p.add_argument("--smoothing", type=float)
    p.add_argument("--seeds", type=int, default=1)
    p.add_argument("--tsv")
    args = p.parse_args()
    wd = pathlib.Path(args.workdir).resolve()
    su = Setup(pathlib.Path(args.exe).resolve(), wd, args.machine)
    if not (wd / su.mc["lattice"]).exists():
        sys.exit(f"{wd} does not hold {su.mc['lattice']}")
    if args.measurement == "window":
        window(su, args.machine, args.jobs)
    elif args.measurement == "files":
        files(su, args.machine, args.jobs, args.particles, args.n_files, args.n_described, args.window,
              args.smoothing, args.seeds, args.tsv)
    else:
        if not args.genesis or args.machine != "aramis":
            sys.exit("genesis needs --genesis and runs the Aramis line")
        genesis(su, pathlib.Path(args.genesis).resolve(), args.jobs, args.curves)


if __name__ == "__main__":
    main()
