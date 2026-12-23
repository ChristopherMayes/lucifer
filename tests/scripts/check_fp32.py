#!/usr/bin/env python3
"""Checks of the FP32 lockstep instrument (performance.md, and validation.md at
val-fp32-lockstep). The divergence of the single-precision particle path from the FP64
path is a recorded number, the instrument leaves the FP64 physics alone, and the check
can fail.

1. Lockstep levels. A steady one-segment run with fp32_check = "lockstep" must land its
   worst divergence per quantity inside the recorded ceilings. This holds for the
   particle rows and for the field twin's source and post-solve rows. The residual
   guard must stay at or above 256 ulps, and the bucket renormalization round trip must
   stay within 1.5 ulps.
2. Read-only. The same input file with the instrument off must reproduce the instrumented
   run's diag file byte for byte. The twin observes the FP64 path and never steers it.
3. Falsifiable. fp32_mutate = T coarsens the FP32 residual by eight mantissa bits. The
   theta level must then grow by 10 times and the field twin's source row by 5 times,
   so each level responds to an error of the twin on its side. The comparison is with
   the level of the run without the mutation and not with the ceiling.
4. Compounding and the end-to-end number. Freerun carries the FP32 longitudinal state
   and the FP32 field across steps. The phasor must diverge past lockstep, and the
   end-to-end power divergence on this gain-regime segment must lie in (0, 1e-2]. That
   number is the figure a device port is judged against.
5. Time dependence. An 8-slice shot-noise window holds the same ceilings. The
   instrument's stream is byte-identical at 1 and 8 threads, since its work is per slice.
6. Refused. The twin mirrors the advance at the fundamental with no collective effects,
   so a wake run with the instrument on must be refused rather than measured wrongly.
7. The spectral propagator (spectral-field.md). The twin's record takes the kernel pass
   along tau in single precision over the window and its pad, and its rows are read
   after the FP64 kernel pass and deposit and before the slip. The steady state and the
   eight-slice window hold the same ceilings, the FP64 diag is byte-identical with the
   twin on against off, the mutation moves the source and the field rows, and the
   stream is byte-identical at 1 and 8 threads. Freerun under the propagator and a
   field coarser than the slices with the twin are refused.

Usage: check_fp32.py --exe <lucifer> --workdir <dir>
The workdir must hold aramis_1seg.bmad. Exit 0 only if all pass.
"""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

from checkrec import group, purpose, record
from lucifer.flat import to_toml


def to_groups(text):
    """The input file from flat keys, with beamlets of 8 where the text states no size.

    Every level here was recorded on beamlets of 8, the size of every load before the
    loader took it from the harmonics carried."""
    if "beamlet_size" not in text:
        text = text.replace("&end", "  beamlet_size = 8\n&end")
    return to_toml(text)


FAILED = False

BASE = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "aramis_1seg.bmad"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 1024
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  seed_power = 5e3
  seed_waist_size = 30e-6
  grid_n_pts = 64
  grid_half_width = 2e-4
  ran_seed = 777
  write_diag = T
{extra}&end
"""

TD_EXTRA = """  beam.current = 0
  beam.bunch_charge = 1.601107656951e-14
  beam.sig_z = 0
  beam.z_distribution = "GRID"
  beam.z_min = -1.200000e-09
  beam.z_max = 1.200000e-09
  seed_power = 0
  shot_noise = T
  shot_noise_method = "first_order"
  beamlet_size = 8
  window_length = 2.4e-9
  n_wavelength = 3
"""

# The ceilings were fixed when the script was written. The levels of the cases below,
# which docs/generated/validation-measured.md records, lie under them. The production and
# debug builds give the same pz, theta and guard, and their phasor, source and field
# levels agree within a few percent. A level past its ceiling means the error of the FP32
# path changed.

CEIL = {"pz": 2e-6, "theta": 3e-4, "phasor": 3e-5, "source": 1e-4, "field": 1e-4}
GUARD_FLOOR = 256.0
RENORM_CEIL = 1.5

# The spectral propagator, with the field's plane the window's slice on the
# time-dependent window, so the twin's rows compare slice for slice.
SPECTRAL = '  field.propagator = "spectral"\n'
SP_PLANE = '  field.n_wavelength = 3\n'
# A window of 48 slices, where a plane of 6 wavelengths leaves the 8 planes a stated
# sampling must and the twin's own refusal is the one that fires.
SP_COARSE_EXTRA = TD_EXTRA.replace("z_min = -1.200000e-09", "z_min = -7.200000e-09").replace(
    "z_max = 1.200000e-09", "z_max = 7.200000e-09").replace(
    "window_length = 2.4e-9", "window_length = 1.44e-8").replace(
    "1.601107656951e-14", "9.606645941706e-14") + '  field.n_wavelength = 6\n'

# The statements of the checks, which the generator writes as notes under the tables of
# the levels page. A statement is shared by the rows that differ in the case alone.

PURPOSE = (
    "The section checks the single-precision twin of the averaged FEL step, which the key "
    "`run.fp32_check` runs beside the double-precision step on the CPU (`src/fel_fp32_mod.f90`). "
    "The twin advances every slice in single precision from the state that the double-precision "
    "step received, and the program writes the largest difference of each quantity at every "
    "step, and the worst of the run, to `<out_root>.fp32.txt`. The checks compare the "
    "differences of one step with fixed ceilings, in a steady state and on a time-dependent "
    "window, under the slice propagator and under the spectral propagator. They require that the "
    "double-precision results of a run be unchanged by the twin, that the levels respond to an "
    "error introduced into the twin, and that configurations outside the scope of the twin be "
    "refused. Every run is one helical undulator segment of 3.99 m of the Benchmark1-SASE line "
    "at a wavelength of 0.1 nm, with 1024 macroparticles per slice in beamlets of 8, a "
    "transverse grid of 64 points and the source filter off, at 4 threads unless a part states "
    "otherwise. The script is `tests/scripts/check_fp32.py`.")

G_STEADY = (
    "The run is a steady state, one slice with a current of 3000 A and a seed of 5 kW, under "
    "`run.fp32_check = \"lockstep\"`. In this mode the single-precision state of the twin is "
    "formed again from the double-precision state before every step, so that each level is the "
    "error of one step, and an erroneous expression of the twin appears as a large level at the "
    "first step. The segment is traversed in 89 steps of three undulator periods. The transverse "
    "coordinates are advanced in double precision and enter the twin rounded, and their columns "
    "of the file are not checked.")
G_INSTRUMENT = (
    "The steady state of the first part is run twice more, once without the twin and once with "
    "the twin and `run.fp32_mutate = true`. That key exists for this check. It rounds the "
    "longitudinal residual that the twin integrates, and the residual phase that its deposit "
    "reads, to 256 spacings of the single-precision number, which removes eight bits of the "
    "mantissa. The two rows of the mutation show that the levels of the phase and of the source "
    "respond to an error of the twin.")
G_FREERUN = (
    "The steady state is run with `run.fp32_check = \"freerun\"`. The twin then retains its "
    "longitudinal residuals, its momenta and its field record from one step to the next. Its "
    "deposit enters its own field and its particles read that field, so that the twin is a "
    "complete single-precision run beside the double-precision run. The transverse coordinates "
    "are taken from the double-precision run at every step in this mode also. The program admits "
    "the mode on a window of one slice alone, since the twin does not slip its field.")
G_WINDOW = (
    "The window contains 8 slices of 3 wavelengths with a uniform current of 2000 A, no seed and "
    "shot noise by the method `\"first_order\"`. The run is made under "
    "`run.fp32_check = \"lockstep\"` at 8 threads. The levels are those of the first part, and "
    "the worst is taken over the 8 slices as well as over the steps. The run is repeated at 1 "
    "thread.")
G_WAKE = (
    "The twin on the CPU repeats the advance of the fundamental in one polarization without "
    "collective effects. At the first step with the twin, `fel_track_und_step` refuses harmonic "
    "members of the field set, a second polarization, the coherent source model, a wake and the "
    "space charge. The steady state is run here with the resistive-wall wake of the chamber, and "
    "the section does not run the other four refusals.")
G_SP_STEADY = (
    "The steady state of the first part is run with `field.propagator = \"spectral\"` "
    "([](#spectral-what-changes)). The record of the twin then takes the kernel pass of the "
    "propagator in single precision, in the order of the double-precision pass: the transverse "
    "transform of every plane, the transform along $\\tau$ with factors rounded from the "
    "double-precision table, and the inverse transforms, followed by the deposit of each slice "
    "(`fel_fp32_spectral_pass`, `fel_spectral_twin_close`). The rows of the source and of the "
    "field are read after the double-precision kernel pass and deposit and before the slip. A "
    "window of one slice has no pad, and its transform along $\\tau$ has length one. The levels "
    "and the ceilings are those of the first part. The run is repeated without the twin and with "
    "`run.fp32_mutate = true`.")
G_SP_WINDOW = (
    "The window of 8 slices is run under the spectral propagator with `field.n_wavelength = 3`, "
    "so that a plane of the field is a slice of the window and the rows of the twin are compared "
    "slice by slice. The record of the twin contains the planes of the window and those of the "
    "pad, all rounded from the double-precision record before the step. The run is made at 8 "
    "threads and repeated at 1 thread.")
G_SP_REFUSE = (
    "Under the spectral propagator and without the device, `fel_setup_mod` refuses two "
    "configurations of the twin before the run begins.")

CEILING = "The value is compared with a ceiling that was fixed when the check was written."
WORST = "It is the worst over the slices and over the steps of the run."

W_PZ = (
    "The value is the largest difference between the relative momentum deviation "
    "$p_z = (p - p_0)/p_0$ of a particle after one step of the twin and after the "
    "double-precision step, divided by the largest $|p_z|$ of the slice. " + WORST + " The twin "
    "integrates the energy as the offset $\\gamma - \\gamma_0$ and converts it to $p_z$ at the "
    "end of the step. " + CEILING)
W_THETA = (
    "The value is the largest difference, in radians, between the ponderomotive phase of a "
    "particle after one step of the twin and after the double-precision step. " + WORST + " Both "
    "phases are measured from the reference phase of the slice, which is evaluated once in double "
    "precision, so that the twin integrates a small residual. The difference is absolute and is "
    "divided by no scale. " + CEILING)
W_PHASOR = (
    "The value is the modulus of the difference between the source phasor "
    "$\\sum_j w_j f_j e^{-i\\theta_j}$ of a slice after one step of the twin and after the "
    "double-precision step, divided by $\\sum_j w_j f_j$, where $w_j$ is the weight of a "
    "macroparticle, $\\theta_j$ its phase and $f_j$ the ratio of the undulator parameter at its "
    "position to that on the axis. " + WORST + " With this normalization the value is the error "
    "of the bunching factor. " + CEILING)
W_SOURCE = (
    "The value is the Euclidean norm, over the transverse grid, of the difference between the "
    "source of a slice deposited in single precision and that deposited in double precision, "
    "multiplied by the factor of two with which the source enters the field and divided by the "
    "norm of the double-precision field after the step. " + WORST + " Both deposits take the "
    "particles after the double-precision step, rounded for the single-precision deposit, so "
    "that the value is the error of the deposit alone. " + CEILING)
W_FIELD = (
    "The value is the Euclidean norm, over the transverse grid, of the difference between the "
    "field record of the twin and the double-precision field of a slice after one step, divided "
    "by the norm of the latter. " + WORST + " The record of the twin is rounded from the "
    "double-precision record before the step and is advanced with the single-precision "
    "transforms of FFTW, with the rounded factors of the double-precision propagator and with "
    "the single-precision source. " + CEILING)
W_GUARD = (
    "The value is the guard of the residual ([](#perf-fp32-twin)). For each slice and step it is "
    "the median, over the particles, of the magnitude of the increment of the residual phase in "
    "the step, in units of the spacing of single-precision numbers at the largest residual phase "
    "of the slice, and the value is the smallest over the slices and over the steps of the run. "
    "An increment below one such unit is lost in the rounding, and the bunching then does not "
    "develop in single precision. The program refuses a run whose guard is below 32, and the "
    "check requires 256.")
W_RENORM = (
    "The value is the largest change of a single-precision residual under a shift by "
    "$\\beta$ times the spacing of the slices followed by the opposite shift (`fel_fp32_renorm`), "
    "the operation that refers a residual to the reference of another slice. It is taken over "
    "4097 residuals evenly spaced across one slice, in units of the spacing of single-precision "
    "numbers at the magnitude of the shift. Each of the two subtractions is rounded once, the "
    "first by at most one such unit and the second by at most half of one, so that 1.5 units "
    "bound the round trip of a correct operation.")
W_READONLY = (
    "The assertion is that the diagnostic file `<out_root>.diag.txt` of the run with the twin is "
    "identical, byte for byte, to that of the same run without it. The twin reads the "
    "double-precision state and writes none of it, so that the double-precision results of a run "
    "must not depend on the instrument.")
W_MUT_THETA = (
    "The value is the worst difference of the phase, defined as in the rows of the lockstep "
    "levels, in the run with `run.fp32_mutate = true`. It must reach ten times the level of the "
    "run without the mutation. It is not required to exceed the ceiling of the phase.")
W_MUT_SOURCE = (
    "The value is the worst difference of the source, defined as in the rows of the lockstep "
    "levels, in the run with `run.fp32_mutate = true`. It must reach five times the level of the "
    "run without the mutation. It is not required to exceed the ceiling of the source.")
W_MUT_FIELD = (
    "The value is the worst difference of the field, defined as in the rows of the lockstep "
    "levels, in the run with `run.fp32_mutate = true`. It must reach five times the level of the "
    "run without the mutation. It is not required to exceed the ceiling of the field.")
W_FREERUN = (
    "The value is the worst difference of the source phasor, defined as in the rows of the "
    "lockstep levels, in the run in the freerun mode. It must exceed the level of the lockstep "
    "run of the first part. A twin that retains its state accumulates the error of every step, "
    "so that a level equal to that of the lockstep run would show that the state had not been "
    "retained.")
W_E2E = (
    "The value is the relative difference between the power of the single-precision field and "
    "that of the double-precision field after the last step of the run in the freerun mode, "
    "where the power is the sum of the squared modulus of the field over the transverse grid. "
    "The segment is in the regime of exponential gain. The value must be positive, since a "
    "difference of zero would show that the twin had not run on a state of its own, and it must "
    "not exceed $10^{-2}$.")
W_THREADS = (
    "The assertion is that the file `<out_root>.fp32.txt` of the run at 8 threads is identical, "
    "byte for byte, to that of the same run at 1 thread. The twin of a slice writes to the state "
    "and to the row of that slice alone, and the reduction over the slices is serial, so that "
    "the record of the instrument must not depend on the number of threads.")
W_WAKE = (
    "The assertion is that the run with the twin and `wake.on = true` ends with a nonzero status "
    "and prints `FP32_CHECK DOES NOT COVER WAKES`. The levels of a twin without the wake would "
    "describe a step other than the step of the run.")
W_SP_FREERUN = (
    "The assertion is that the steady state with `run.fp32_check = \"freerun\"` under the "
    "spectral propagator ends with a nonzero status and a message that contains "
    "`DOES NOT COVER FP32_CHECK = \"freerun\"`. The freerun mode is restricted to a window of one "
    "slice, which has neither a pad nor a slip, so that such a run would measure the slice "
    "propagator.")
W_SP_COARSE = (
    "The assertion is that a lockstep run on a window of 48 slices of 3 wavelengths with "
    "`field.n_wavelength = 6`, one plane of the field for two slices, ends with a nonzero status "
    "and a message that contains `WHICH THE FP32 CHECK'S CPU TWIN DOES NOT COVER`. The rows of "
    "the twin are read slice by slice, which requires one plane of the field per slice. The "
    "window has 24 planes, more than the 8 that a stated `field.n_wavelength` must leave, so that "
    "the refusal of too few planes does not precede this one.")
LEVELS = {"pz": W_PZ, "theta": W_THETA, "phasor": W_PHASOR, "source": W_SOURCE, "field": W_FIELD}


def ok(label, value, check, good, num=None, bound=None, kind="bool", why=None):
    global FAILED
    tag = "ok" if good else "FAIL"
    print(f"--- {label}: {value} (check {check})  {tag}")

    # The printed value and check are strings. The record takes the number the caller
    # compared and the bound it compared against, and kind "bool" where there is none,
    # with the statement of the check.

    record(label, num, bound, kind, good, why=why)
    if not good:
        FAILED = True


def run(exe, wd, name, text, threads="4", expect_fail=False):
    (wd / name).write_text(to_groups(text))
    r = subprocess.run([exe, name], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})
    if expect_fail:
        return r
    if r.returncode != 0:
        print(f"FAIL: {name} exited {r.returncode}:")
        print(r.stdout[-3000:])

        # A runtime error from the compiler goes to stderr and not to out_io. A run that
        # stops there prints nothing on stdout after its banner, so the tail of stderr is
        # printed too.

        if r.stderr:
            print(f"--- {name} stderr:")
            print(r.stderr[-3000:])
        sys.exit(1)
    return r


def summary(wd, root):
    vals = {}
    for line in (wd / f"{root}.fp32.txt").read_text().splitlines():
        if line.startswith("worst_"):
            k, v = line.split()
            vals[k.removeprefix("worst_")] = float(v)
        elif line.startswith("guard_ulp_min"):
            vals["guard"] = float(line.split()[1])
        elif line.startswith("endtoend_power_rel"):
            vals["e2e_power"] = float(line.split()[1])
        elif line.startswith("endtoend_bunching_abs"):
            vals["e2e_bunching"] = float(line.split()[1])
        elif line.startswith("# renorm_roundtrip_ulp"):
            vals["renorm"] = float(line.split()[2])
    return vals


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--workdir", required=True)
    args = ap.parse_args()
    wd = pathlib.Path(args.workdir)

    purpose(PURPOSE)

    # 1. Steady lockstep: the recorded levels, particle and field rows alike.
    with group("steady", "The levels of one step in a steady state", G_STEADY):
        run(args.exe, wd, "fp32_ss.in", BASE.format(root="fp32ss",
            extra='  run.fp32_check = "lockstep"\n'))
        s = summary(wd, "fp32ss")
        for q in ("pz", "theta", "phasor", "source", "field"):
            ok(f"lockstep steady worst_{q}", f"{s[q]:.3e}", f"<= {CEIL[q]:.0e}", s[q] <= CEIL[q],
               num=s[q], bound=CEIL[q], kind="max", why=LEVELS[q])
        ok("lockstep steady guard ulps", f"{s['guard']:.3e}", f">= {GUARD_FLOOR:.0f}",
           s["guard"] >= GUARD_FLOOR,
           num=s["guard"], bound=GUARD_FLOOR, kind="min", why=W_GUARD)
        ok("bucket renormalization round trip [ulp]", f"{s['renorm']:.2f}", f"<= {RENORM_CEIL}",
           s["renorm"] <= RENORM_CEIL,
           num=s["renorm"], bound=RENORM_CEIL, kind="max", why=W_RENORM)

    with group("instrument", "The effect of the twin on the run, and its response to an error",
               G_INSTRUMENT):

        # 2. Read-only: the instrumented run's FP64 output is the uninstrumented run's.
        run(args.exe, wd, "fp32_off.in", BASE.format(root="fp32off", extra=""))
        same = (wd / "fp32ss.diag.txt").read_bytes() == (wd / "fp32off.diag.txt").read_bytes()
        ok("FP64 diag byte-identical, instrument on vs off", same, "True", same, why=W_READONLY)

        # 3. Falsifiable: the mutation must move the theta level and the field twin's source row.
        run(args.exe, wd, "fp32_mut.in", BASE.format(root="fp32mut",
            extra='  run.fp32_check = "lockstep"\n  run.fp32_mutate = T\n'))
        m = summary(wd, "fp32mut")
        ok("mutation moves worst_theta", f"{m['theta']:.3e} vs {s['theta']:.3e}",
           ">= 10x", m["theta"] >= 10 * s["theta"],
           num=m["theta"], bound=10 * s["theta"], kind="min", why=W_MUT_THETA)
        ok("mutation moves worst_source", f"{m['source']:.3e} vs {s['source']:.3e}",
           ">= 5x", m["source"] >= 5 * s["source"],
           num=m["source"], bound=5 * s["source"], kind="min", why=W_MUT_SOURCE)

    # 4. Compounding: freerun must diverge past lockstep, and its end-to-end power
    # divergence on this gain-regime segment must lie in (0, 1e-2]. That number is the
    # figure a device port is judged against.
    with group("freerun", "The divergence accumulated over the segment", G_FREERUN):
        run(args.exe, wd, "fp32_fr.in", BASE.format(root="fp32fr",
            extra='  run.fp32_check = "freerun"\n'))
        f = summary(wd, "fp32fr")
        ok("freerun compounds past lockstep (phasor)", f"{f['phasor']:.3e} vs {s['phasor']:.3e}",
           "> 1x", f["phasor"] > s["phasor"],
           num=f["phasor"], bound=s["phasor"], kind="min", why=W_FREERUN)
        ok("freerun end-to-end power divergence recorded", f"{f['e2e_power']:.3e}",
           "<= 1e-2 on the gain segment", 0 < f["e2e_power"] <= 1e-2,
           num=f["e2e_power"], bound=[0, 1e-2], kind="range", why=W_E2E)

    # 5. Time dependence, and thread identity of the instrument's own stream.
    with group("window", "The levels of one step on a time-dependent window", G_WINDOW):
        run(args.exe, wd, "fp32_td.in", BASE.format(root="fp32td",
            extra=TD_EXTRA + '  run.fp32_check = "lockstep"\n'), threads="8")
        t8 = (wd / "fp32td.fp32.txt").read_bytes()
        t = summary(wd, "fp32td")
        for q in ("pz", "theta", "phasor", "source", "field"):
            ok(f"lockstep TD worst_{q}", f"{t[q]:.3e}", f"<= {CEIL[q]:.0e}", t[q] <= CEIL[q],
               num=t[q], bound=CEIL[q], kind="max", why=LEVELS[q])
        ok("lockstep TD guard ulps", f"{t['guard']:.3e}", f">= {GUARD_FLOOR:.0f}",
           t["guard"] >= GUARD_FLOOR,
           num=t["guard"], bound=GUARD_FLOOR, kind="min", why=W_GUARD)
        run(args.exe, wd, "fp32_td.in", BASE.format(root="fp32td",
            extra=TD_EXTRA + '  run.fp32_check = "lockstep"\n'), threads="1")
        same = t8 == (wd / "fp32td.fp32.txt").read_bytes()
        ok("instrument stream byte-identical, 1 vs 8 threads", same, "True", same, why=W_THREADS)

    # 6. A wake run lies outside the twin's coverage and must be refused.
    with group("wake", "The refusal of a wake", G_WAKE):
        r = run(args.exe, wd, "fp32_ref.in", BASE.format(root="fp32ref",
            extra='  run.fp32_check = "lockstep"\n  wake_on = T\n  wake_radius = 2.5e-3\n'
                  '  wake_conductivity = 5.813e7\n  wake_relaxation = 8.1e-6\n'),
            expect_fail=True)
        refused = r.returncode != 0 and "FP32_CHECK DOES NOT COVER WAKES" in r.stdout
        ok("wake with the instrument refused", refused, "True", refused, why=W_WAKE)

    # 7. The spectral propagator: the twin's kernel pass along tau in single precision,
    # its rows read before the slip. The same ceilings, the read-only proof against the
    # CPU's own spectral run, the mutation on the source and the field rows, the
    # time-dependent window at 1 and 8 threads, and the two refusals.
    with group("spectral-steady", "The steady state under the spectral propagator", G_SP_STEADY):
        run(args.exe, wd, "fp32_spss.in", BASE.format(root="fp32spss",
            extra=SPECTRAL + '  run.fp32_check = "lockstep"\n'))
        sp = summary(wd, "fp32spss")
        for q in ("pz", "theta", "phasor", "source", "field"):
            ok(f"spectral lockstep steady worst_{q}", f"{sp[q]:.3e}", f"<= {CEIL[q]:.0e}", sp[q] <= CEIL[q],
               num=sp[q], bound=CEIL[q], kind="max", why=LEVELS[q])
        ok("spectral lockstep steady guard ulps", f"{sp['guard']:.3e}", f">= {GUARD_FLOOR:.0f}",
           sp["guard"] >= GUARD_FLOOR,
           num=sp["guard"], bound=GUARD_FLOOR, kind="min", why=W_GUARD)
        run(args.exe, wd, "fp32_spoff.in", BASE.format(root="fp32spoff", extra=SPECTRAL))
        same = (wd / "fp32spss.diag.txt").read_bytes() == (wd / "fp32spoff.diag.txt").read_bytes()
        ok("spectral FP64 diag byte-identical, instrument on vs off", same, "True", same,
           why=W_READONLY)
        run(args.exe, wd, "fp32_spmut.in", BASE.format(root="fp32spmut",
            extra=SPECTRAL + '  run.fp32_check = "lockstep"\n  run.fp32_mutate = T\n'))
        m = summary(wd, "fp32spmut")
        ok("spectral mutation moves worst_source", f"{m['source']:.3e} vs {sp['source']:.3e}",
           ">= 5x", m["source"] >= 5 * sp["source"],
           num=m["source"], bound=5 * sp["source"], kind="min", why=W_MUT_SOURCE)
        ok("spectral mutation moves worst_field", f"{m['field']:.3e} vs {sp['field']:.3e}",
           ">= 5x", m["field"] >= 5 * sp["field"],
           num=m["field"], bound=5 * sp["field"], kind="min", why=W_MUT_FIELD)

    with group("spectral-window", "The time-dependent window under the spectral propagator",
               G_SP_WINDOW):
        run(args.exe, wd, "fp32_sptd.in", BASE.format(root="fp32sptd",
            extra=TD_EXTRA + SPECTRAL + SP_PLANE + '  run.fp32_check = "lockstep"\n'), threads="8")
        t8 = (wd / "fp32sptd.fp32.txt").read_bytes()
        t = summary(wd, "fp32sptd")
        for q in ("pz", "theta", "phasor", "source", "field"):
            ok(f"spectral lockstep TD worst_{q}", f"{t[q]:.3e}", f"<= {CEIL[q]:.0e}", t[q] <= CEIL[q],
               num=t[q], bound=CEIL[q], kind="max", why=LEVELS[q])
        ok("spectral lockstep TD guard ulps", f"{t['guard']:.3e}", f">= {GUARD_FLOOR:.0f}",
           t["guard"] >= GUARD_FLOOR,
           num=t["guard"], bound=GUARD_FLOOR, kind="min", why=W_GUARD)
        run(args.exe, wd, "fp32_sptd.in", BASE.format(root="fp32sptd",
            extra=TD_EXTRA + SPECTRAL + SP_PLANE + '  run.fp32_check = "lockstep"\n'), threads="1")
        same = t8 == (wd / "fp32sptd.fp32.txt").read_bytes()
        ok("spectral instrument stream byte-identical, 1 vs 8 threads", same, "True", same,
           why=W_THREADS)

    with group("spectral-refusals", "The refusals under the spectral propagator", G_SP_REFUSE):
        r = run(args.exe, wd, "fp32_spfr.in", BASE.format(root="fp32spfr",
            extra=SPECTRAL + '  run.fp32_check = "freerun"\n'), expect_fail=True)
        refused = r.returncode != 0 and 'DOES NOT COVER FP32_CHECK = "freerun"' in r.stdout
        ok("freerun under the spectral propagator refused", refused, "True", refused,
           why=W_SP_FREERUN)
        r = run(args.exe, wd, "fp32_spco.in", BASE.format(root="fp32spco",
            extra=SP_COARSE_EXTRA + SPECTRAL + '  run.fp32_check = "lockstep"\n'), expect_fail=True)
        refused = r.returncode != 0 and "WHICH THE FP32 CHECK'S CPU TWIN DOES NOT COVER" in r.stdout
        ok("a field coarser than the slices with the twin refused", refused, "True", refused,
           why=W_SP_COARSE)

    print("PASS" if not FAILED else "FAIL")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main())
