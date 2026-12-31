#!/usr/bin/env python3
"""
Checks of the transverse transform's plan (run.fft_plan, docs/input-reference.md).

The transform of one plane is FFTW's, and FFTW can make more than one plan for it. Two
plans give outputs that differ in the last bit, so a run's digits belong to its plan.
`wisdom`, the default, makes the measured plan the source records
(src/wavefront_wisdom_mod.f90) and makes it alike in every run. `estimate` makes FFTW's
estimated plan, also alike in every run. `measure` measures a plan in the run itself,
which can differ from one run to the next. Where the recorded text holds no plan for a
transform, or the FFTW of the build does not accept the text, `wisdom` makes the
estimated plan, the run says so on a warning line, and the stats file and the resolved
input file name `estimate` as the plan in use.

One time-dependent probe, eight slices on a 128-point grid, is run:

  1. Under `wisdom` twice. Every array of the two stats files is the same.
  2. Under `estimate`. Where the plan in use under `wisdom` is the recorded one, the
     window energy of the two runs agrees to RTOL, and a pair of runs on a 256-point grid
     differs in at least one array, which shows the recorded plan is the one that ran. On
     128 points the two plans of a build can differ in the order of the memory alone and
     give the same bits, as those of the FFTW build with signature 93a54889 do. Where the
     plan in use is the estimated one, as on a platform without a recorded text, every
     array of the `wisdom` run is the `estimate` run's. On Apple silicon the plan in use
     must be the recorded one, since the source has a text for each signature of the
     conda-forge packages of FFTW 3.3.11. A build with another signature fails here until
     util/make_fft_wisdom.py has added its text.
  3. Under `measure`, held to `estimate` in the window energy at RTOL. The difference
     is printed and not recorded, since the plan of this run can differ from the next.
  4. On a 127-point grid under `wisdom`, a size the recorded text does not hold. The
     plan in use is `estimate`, the warning line is printed, the resolved input file
     names `estimate`, and every array is that of the same run under `estimate`.
  5. At one thread and at eight under `wisdom`. Every array is the same.
  6. From a wisdom file. `lucifer --fft-wisdom 127` measures the 127-point plan into a
     file of a cache directory this script makes, and never the user's. Two runs that
     plan from the file name `wisdom_file` and give the same arrays, the window energy
     agrees with the estimated plan's to RTOL, a second `--fft-wisdom 127` leaves the
     file's bytes alone, and a run with `run.fft_wisdom_file = ""` beside that file
     gives the arrays of `estimate`.
  7. Beside a wisdom file of another build of FFTW, under the name without a signature
     that earlier versions wrote. `--fft-wisdom 127` succeeds, writes a file of its own
     name and leaves the bytes of the other. A file under the earlier name that this FFTW
     accepts is read, and `--fft-wisdom 63` adds to it in the file of the present name.

Every run here but those of 6 and 7 has neither a home nor a cache directory in its
environment, so no wisdom file of the machine reaches it.

The script also prints the field solve's seconds on the 256-point grid under each value
of the key. They are printed for a reader of the log and are not judged.

Run by the validation suite. Exits nonzero on failure.
"""

from __future__ import annotations

import argparse
import pathlib
import platform
import re
import subprocess
import sys

import h5py
import numpy as np

from checkrec import purpose, record

from lucifer.flat import to_toml

FAILED = False
# Two plans of one transform differ in the last bits. The window energy of the probe
# under the recorded plan and under the estimated one differs by 9.6e-16 of itself.
RTOL = 1e-10
SKIP = ("params", "meta", "timing", "setup/fft_plan")

PURPOSE = (
    "The section checks the plan of the transverse transform under each value of `run.fft_plan`: "
    "that the plan in use is the one that the stats file and the resolved input file name, that a "
    "run under the recorded plan or under the estimated plan is reproduced to the bit, and that a "
    "wisdom file ([](#ug-cache)) is written, read and turned off as the key "
    "`run.fft_wisdom_file` states. The probe is a time-dependent run of eight slices on a "
    "128-point grid at eight threads, or of sixteen on a 256-point grid, with shot noise from a "
    "fixed seed. Every run but those of the wisdom file has neither a home directory nor a cache "
    "directory in its environment, so that no wisdom file of the computer reaches it. Two runs are compared in one of two ways. The "
    "count of the arrays that differ is the number of arrays of the stats file that differ in any "
    "byte between the two runs or that one file lacks, apart from the groups `params`, `meta` and "
    "`timing` and the array `setup/fft_plan`. The difference of the energy is the largest "
    "difference of the energy of the field in the window, `field/total/energy`, along the line, "
    "divided by the largest energy of the second run.")

W_TWICE = (
    "The probe is run twice under `wisdom`, and the value is the count of the arrays that differ. "
    "The count is required to be zero, since each run makes its plan from the text that the "
    "source records, with no timing, and one plan gives one rounding.")
W_USED = (
    "The stats file of the first run under `wisdom` names the plan in use in `setup/fft_plan`. "
    "On a Mac with Apple silicon the name is required to be `wisdom`. The source records a text "
    "for each of the two signatures that the conda-forge packages of FFTW 3.3.11 have on that "
    "platform, and a build that accepts neither fails here until `util/make_fft_wisdom.py` has "
    "added its text. On another platform "
    "the name `estimate` is accepted as well, since the source has no text for it.")
W_EST_NAME = "The stats file of the run under `estimate` is required to name `estimate` as the plan in use."
W_DIFFER = (
    "The value is the count of the arrays that differ between a run under `wisdom` and a run "
    "under `estimate`, both on a grid of 256 points. "
    "The check is made where the plan in use under `wisdom` is the recorded one, and the count is "
    "required to be at least one. The two plans of 256 by 256 points have different factors, and "
    "their outputs differ in the last bit, so a count of zero would show that the recorded plan "
    "was not the plan of the run. On 128 points the two plans of one build of FFTW can have the "
    "same arithmetic, and the count is not judged there.")
W_ENERGY = (
    "The value is the difference of the energy between the run under `wisdom` and the run under "
    "`estimate`. "
    "The bound of 1e-10 admits the difference of rounding between two plans of one transform and "
    "no difference of the result.")
W_NOPLAN = (
    "The value is the count of the arrays that differ between the run under `wisdom` and the run "
    "under `estimate`. "
    "The check is made where the FFTW of the build gives no plan from the recorded text, so that "
    "the plan in use under `wisdom` is the estimated one. The count is required to be zero, since "
    "the two runs then make the same plan.")
W_MEAS_NAME = "The stats file of the run under `measure` is required to name `measure` as the plan in use."
W_MEAS_ENERGY = (
    "The difference of the energy between the run under `measure` and the run under `estimate` is "
    "required to be within 1e-10. "
    "The difference is printed and is not recorded as a value, since FFTW measures the plan in "
    "the run itself and the plan of one run can differ from that of the next.")
W_127_PLAN = (
    "The recorded text contains the plans of the grids whose number of points is a power of two "
    "from 32 to 2048, and a grid of 127 points is therefore a size without a recorded plan. The "
    "stats file of the run under `wisdom` on that grid is required to name `estimate` as the plan "
    "in use.")
W_127_WARN = (
    "The printout of the run under `wisdom` on the grid of 127 points is required to contain the "
    "warning line which states that `fft_plan = wisdom` has no plan for a transform of 127 by "
    "127 points.")
W_127_RESOLVED = (
    "The resolved input file of the run under `wisdom` on the grid of 127 points is required to "
    "give `fft_plan` as `estimate` and to mark the value as derived, so that the file names the "
    "plan that ran.")
W_127_SAME = (
    "The value is the count of the arrays that differ between the run under `wisdom` and the run "
    "under `estimate`, both on the grid of 127 points. "
    "The count is required to be zero, since both runs make the estimated plan, which is a "
    "function of the transform alone.")
W_THREADS = (
    "The value is the count of the arrays that differ between the run under `wisdom` at eight "
    "threads and the same run at one thread. "
    "The count is required to be zero. Every thread makes its plans from the same text, so the "
    "plan of a thread depends neither on the number of threads nor on the thread that planned "
    "first.")
W_FILE_MADE = (
    "`lucifer --fft-wisdom 127` is run with `XDG_CACHE_HOME` set to a directory that the script "
    "makes. The printout is required to report the plan of 127 by 127 points as measured, and "
    "the directory `lucifer` of that cache directory is required to contain one wisdom file, "
    "which is not empty.")
W_FILE_PLAN = (
    "Two runs under `wisdom` on the grid of 127 points are made with the cache directory of the "
    "script in their environment. The stats file of the first is required to name `wisdom_file` "
    "as the plan in use, the name of a plan that is made from a wisdom file where the recorded "
    "text has none.")
W_FILE_RESOLVED = (
    "The resolved input file of the first run that plans from the wisdom file is required to "
    "give `fft_plan` as `wisdom_file` and to mark the value as derived.")
W_FILE_TWICE = (
    "The value is the count of the arrays that differ between the two runs that plan from the "
    "wisdom file. "
    "The count is required to be zero, since each run makes its plan from the text of the file, "
    "with no timing.")
W_FILE_ENERGY = (
    "The difference of the energy between the first run that plans from the wisdom file and the "
    "run under `estimate` on the same grid is required to be within 1e-10. "
    "The difference is printed and is not recorded as a value, since the file is measured in "
    "each run of the script and its plan can differ from one measurement to the next.")
W_FILE_SECOND = (
    "`lucifer --fft-wisdom 127` is run a second time with the same cache directory. The printout "
    "is required to report the plan of 127 by 127 points as in the file already, and the bytes "
    "of the file are required to be those that the first command wrote.")
W_FILE_OFF = (
    "The value is the count of the arrays that differ between a run under `wisdom` on the grid "
    "of 127 points with `run.fft_wisdom_file` set to an empty string, made with the cache "
    "directory of the script in its environment, and the run under `estimate` on that grid. "
    "The count is required to be zero, since an empty value of the key names no file and the "
    "plan is then the estimated one.")
W_OTHER_BUILD = (
    "A wisdom file whose signature is not that of the FFTW in use is placed in a second cache "
    "directory of the script, under the name without a signature that earlier versions of the "
    "program wrote. `lucifer --fft-wisdom 127` is required to exit with status zero, to report "
    "the plan of 127 by 127 points as measured, to write one file whose name contains the "
    "signature, and to leave the bytes of the other file as they were.")
W_OLD_NAME = (
    "The wisdom file of the first cache directory is copied to a third under the name without a "
    "signature. A run under `wisdom` on the grid of 127 points is required to name `wisdom_file` "
    "as the plan in use and to give the arrays of the run that read the file under its present "
    "name.")
W_OLD_ADDED = (
    "`lucifer --fft-wisdom 127 63` is run with the third cache directory. The printout is required "
    "to report the plan of 127 by 127 points as in the file already and that of 63 by 63 points as "
    "measured. The present name is required to have a file, and the file under the earlier name is "
    "required to have the bytes that it had.")


FLAT = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "crossed_probe.bmad"
  out_root = "{root}"
  lambda0 = 1e-10
  beam.n_particle = 2048
  beam.bunch_charge = 8.0e-15
  beam.z_distribution = "GRID"
  beam.z_min = -4e-10
  beam.z_max = 4e-10
  beam.sig_pz = 8.804506566858e-05
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beamlet_size = 8
  seed_power = 1e4
  seed_waist_size = 30e-6
  grid_n_pts = {grid}
  grid_half_width = 2e-4
  window_length = {window}
  n_wavelength = 1
  shot_noise = T
  ran_seed = 777
  keep_escaped_field = F
  fft_plan = "{plan}"
{extra}&end
"""


def check(name, value, bound, kind="max", why=None):
    """Print and record one check of a number against its bound."""
    global FAILED
    ok = {"max": value <= bound, "min": value >= bound, "equal": value == bound}[kind]
    print(f"--- {name}: {value:.3e} ({kind} {bound:.0e}) {'ok' if ok else '** FAIL **'}")
    record(name, value, bound, kind, ok, why=why)
    FAILED = FAILED or not ok


def check_true(name, ok, note="", why=None):
    """Print and record one check that has no number."""
    global FAILED
    print(f"--- {name}: {note} {'ok' if ok else '** FAIL **'}")
    record(name, None, None, "bool", ok, why=why)
    FAILED = FAILED or not ok


def run(exe, wd, root, plan, grid=128, window="8e-10", threads="8", env=None, extra=""):
    """Run the probe under one plan and return the program's printout."""
    (wd / f"{root}.toml").write_text(to_toml(FLAT.format(root=root, plan=plan, grid=grid, window=window,
                                                         extra=extra)))
    r = subprocess.run([str(exe), f"{root}.toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin", **(env or {})})
    if r.returncode != 0:
        print(f"FAIL: {root} exited {r.returncode}:\n{r.stdout[-2500:]}\n{r.stderr[-800:]}")
        sys.exit(1)
    return r.stdout


def arrays(wd, root):
    """Every dataset of a run's stats file, by path, as raw bytes."""
    out = {}
    with h5py.File(wd / f"{root}.stats.h5") as h:
        def walk(name, obj):
            if isinstance(obj, h5py.Dataset) and not name.startswith(SKIP):
                out[name] = np.asarray(obj[()]).tobytes()
        h.visititems(walk)
    return out


def differing(wd, a, b):
    """The number of stats arrays that differ between two runs."""
    x, y = arrays(wd, a), arrays(wd, b)
    return len(set(x) ^ set(y)) + sum(1 for k in x if k in y and x[k] != y[k])


def plan_in_use(wd, root):
    """The plan the run's stats file names."""
    with h5py.File(wd / f"{root}.stats.h5") as h:
        v = h["setup/fft_plan"][()]
    return v.decode() if isinstance(v, bytes) else str(v)


def energy_difference(wd, a, b):
    """The largest relative difference of the window energy along the line."""
    with h5py.File(wd / f"{a}.stats.h5") as h:
        x = np.asarray(h["field/total/energy"])
    with h5py.File(wd / f"{b}.stats.h5") as h:
        y = np.asarray(h["field/total/energy"])
    return float(np.max(np.abs(x - y)) / np.max(np.abs(y)))


def solve_seconds(wd, root):
    """The seconds the run's field solve took."""
    with h5py.File(wd / f"{root}.stats.h5") as h:
        return float(np.asarray(h["timing/field_solve"]).ravel()[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--workdir", required=True)
    args = ap.parse_args()
    exe = pathlib.Path(args.exe).resolve()
    wd = pathlib.Path(args.workdir).resolve()
    purpose(PURPOSE)

    # 1. The default plan, twice.
    run(exe, wd, "fp_w1", "wisdom")
    run(exe, wd, "fp_w2", "wisdom")
    check("wisdom twice: stats arrays that differ", differing(wd, "fp_w1", "fp_w2"), 0, "equal",
          why=W_TWICE)
    used = plan_in_use(wd, "fp_w1")
    print(f"--- the plan in use under wisdom on a 128-point grid: {used}")
    recorded_here = platform.system() == "Darwin" and platform.machine() == "arm64"
    if recorded_here and used != "wisdom":
        print("    the FFTW of this build accepts no text of src/wavefront_wisdom_mod.f90: "
              "util/make_fft_wisdom.py adds one")
    check_true("the plan in use is the recorded one, where the source has one for the platform",
               used == "wisdom" or (used == "estimate" and not recorded_here), used, why=W_USED)

    # 2. The estimated plan.
    run(exe, wd, "fp_e", "estimate")
    check_true("estimate: the stats file names estimate", plan_in_use(wd, "fp_e") == "estimate",
               why=W_EST_NAME)
    for plan in ("estimate", "measure", "wisdom"):
        run(exe, wd, f"fp_t_{plan}", plan, grid=256, window="16e-10")
    if used == "wisdom":
        check("wisdom against estimate on a 256-point grid: stats arrays that differ",
              differing(wd, "fp_t_wisdom", "fp_t_estimate"), 1, "min", why=W_DIFFER)
        check("wisdom against estimate: window energy", energy_difference(wd, "fp_w1", "fp_e"), RTOL,
              why=W_ENERGY)
    else:
        check("wisdom without a plan: stats arrays that differ from estimate",
              differing(wd, "fp_w1", "fp_e"), 0, "equal", why=W_NOPLAN)

    # 3. A plan measured in the run.
    run(exe, wd, "fp_m", "measure")
    check_true("measure: the stats file names measure", plan_in_use(wd, "fp_m") == "measure",
               why=W_MEAS_NAME)
    d_m = energy_difference(wd, "fp_m", "fp_e")
    check_true(f"measure against estimate: window energy within {RTOL:.0e}", d_m <= RTOL, f"{d_m:.3e}",
               why=W_MEAS_ENERGY)

    # 4. A size the recorded text does not hold.
    out = run(exe, wd, "fp_w127", "wisdom", grid=127)
    run(exe, wd, "fp_e127", "estimate", grid=127)
    check_true("127-point grid under wisdom: the plan in use is estimate",
               plan_in_use(wd, "fp_w127") == "estimate", why=W_127_PLAN)
    check_true("127-point grid under wisdom: the warning line",
               "! fft_plan = wisdom has no plan for a 127 by 127 transform" in out, why=W_127_WARN)
    check_true("127-point grid under wisdom: the resolved input file names estimate",
               'fft_plan = "estimate"   # derived' in (wd / "fp_w127.resolved.toml").read_text(),
               why=W_127_RESOLVED)
    check("127-point grid: stats arrays that differ from estimate",
          differing(wd, "fp_w127", "fp_e127"), 0, "equal", why=W_127_SAME)

    # 5. One thread and eight.
    run(exe, wd, "fp_w1t", "wisdom", threads="1")
    check("wisdom at 1 and 8 threads: stats arrays that differ", differing(wd, "fp_w1", "fp_w1t"), 0, "equal",
          why=W_THREADS)

    # 6. A wisdom file, in a cache directory of this script's own.
    cache = wd / "cache"
    env_c = {"XDG_CACHE_HOME": str(cache)}

    def make_file():
        r = subprocess.run([str(exe), "--fft-wisdom", "127"], cwd=wd, capture_output=True, text=True,
                           env={"PATH": "/usr/bin:/bin", **env_c})
        if r.returncode != 0:
            print(f"FAIL: --fft-wisdom exited {r.returncode}:\n{r.stdout[-1500:]}\n{r.stderr[-800:]}")
            sys.exit(1)
        files = sorted((cache / "lucifer").glob("fft-wisdom-*.txt"))
        return r.stdout, (files[0].read_bytes() if len(files) == 1 else b"")

    out_1, bytes_1 = make_file()
    check_true("wisdom file: --fft-wisdom 127 measures the plan and writes one file",
               "127 by 127: measured" in out_1 and len(bytes_1) > 0, why=W_FILE_MADE)
    run(exe, wd, "fp_f1", "wisdom", grid=127, env=env_c)
    run(exe, wd, "fp_f2", "wisdom", grid=127, env=env_c)
    check_true("wisdom file: the plan in use is wisdom_file", plan_in_use(wd, "fp_f1") == "wisdom_file",
               plan_in_use(wd, "fp_f1"), why=W_FILE_PLAN)
    check_true("wisdom file: the resolved input file names wisdom_file",
               'fft_plan = "wisdom_file"   # derived' in (wd / "fp_f1.resolved.toml").read_text(),
               why=W_FILE_RESOLVED)
    check("wisdom file twice: stats arrays that differ", differing(wd, "fp_f1", "fp_f2"), 0, "equal",
          why=W_FILE_TWICE)
    d_f = energy_difference(wd, "fp_f1", "fp_e127")
    check_true(f"wisdom file against estimate: window energy within {RTOL:.0e}", d_f <= RTOL, f"{d_f:.3e}",
               why=W_FILE_ENERGY)
    out_2, bytes_2 = make_file()
    check_true("wisdom file: a second --fft-wisdom 127 measures nothing and leaves the bytes",
               "127 by 127: in the file already" in out_2 and bytes_2 == bytes_1,
               why=W_FILE_SECOND)
    run(exe, wd, "fp_f0", "wisdom", grid=127, env=env_c, extra='  fft_wisdom_file = ""\n')
    check("wisdom file turned off: stats arrays that differ from estimate",
          differing(wd, "fp_f0", "fp_e127"), 0, "equal", why=W_FILE_OFF)

    # 7. Beside a file under the name that earlier versions wrote, without the signature:
    # first one of another build, then one that this FFTW accepts.
    def command(cache_dir, *grids):
        return subprocess.run([str(exe), "--fft-wisdom", *grids], cwd=wd, capture_output=True, text=True,
                              env={"PATH": "/usr/bin:/bin", "XDG_CACHE_HOME": str(cache_dir)})

    def signed(cache_dir):
        return [f for f in (cache_dir / "lucifer").glob("fft-wisdom-*.txt") if f.name != earlier]

    written = next((cache / "lucifer").glob("fft-wisdom-*.txt"))
    signature = re.search(rb"#x([0-9a-f]{8})", bytes_1).group(1).decode()
    earlier = written.name.replace(f"-{signature}-", "-")

    other = wd / "cache_other" / "lucifer"
    other.mkdir(parents=True, exist_ok=True)
    foreign = bytes_1.replace(f"#x{signature}".encode(), b"#x00000000", 1)
    (other / earlier).write_bytes(foreign)
    r = command(other.parent, "127")
    new = signed(other.parent)
    ok = (r.returncode == 0 and "127 by 127: measured" in r.stdout and len(new) == 1
          and signature in new[0].name and (other / earlier).read_bytes() == foreign)
    check_true("wisdom file of another build: --fft-wisdom 127 writes a file of its own beside it", ok,
               f"[exit {r.returncode}]", why=W_OTHER_BUILD)

    old = wd / "cache_old" / "lucifer"
    old.mkdir(parents=True, exist_ok=True)
    (old / earlier).write_bytes(bytes_1)
    run(exe, wd, "fp_f3", "wisdom", grid=127, env={"XDG_CACHE_HOME": str(old.parent)})
    check_true("wisdom file under the earlier name: read, with the arrays of the present name",
               plan_in_use(wd, "fp_f3") == "wisdom_file" and differing(wd, "fp_f1", "fp_f3") == 0,
               plan_in_use(wd, "fp_f3"), why=W_OLD_NAME)
    r = command(old.parent, "127", "63")
    ok = (r.returncode == 0 and "127 by 127: in the file already" in r.stdout
          and "63 by 63: measured" in r.stdout and len(signed(old.parent)) == 1
          and (old / earlier).read_bytes() == bytes_1)
    check_true("wisdom file under the earlier name: --fft-wisdom adds to it in a file of the present name", ok,
               f"[exit {r.returncode}]", why=W_OLD_ADDED)

    # The field solve's seconds on the 256-point grid, for a reader of the log.
    for plan in ("estimate", "measure", "wisdom"):
        print(f"    field solve on a 256-point grid, {plan}: {solve_seconds(wd, f'fp_t_{plan}'):.3f} s "
              f"(plan in use {plan_in_use(wd, f'fp_t_{plan}')}, not judged)")

    if FAILED:
        print("FAIL: fft-plan checks")
        sys.exit(1)
    print("PASS: fft-plan checks")


if __name__ == "__main__":
    main()
