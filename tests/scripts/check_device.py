#!/usr/bin/env python3
"""Device backend checks (validation.md, val-device and val-device-unaveraged). The
divergence of the Metal backend from the FP64 path is a recorded number, judged by the
lockstep instrument with the device in the twin's role. The instrument leaves the FP64
physics alone, the check can fail, and everything the backend does not cover is refused.

1. Lockstep levels. A steady one-segment run with device = "metal" and fp32_check =
   "lockstep" must land its worst divergence per quantity inside the recorded device
   ceilings. These are three times the CPU twin's recorded levels where those exist,
   and three times the device's own first measurement for the transverse rows, since
   the CPU twin refreshed those from FP64 and the device runs its own FP32 maps. The
   stream must carry the exact-wrap verdict. Bucket shifts on the fixed-point phase are
   modular arithmetic and are asserted exactly on the device, never to a tolerance.
2. Read-only. The instrumented run must reproduce the uninstrumented run's diag file
   byte for byte. The device twin observes the FP64 path and never steers it.
3. Falsifiable. fp32_mutate = T perturbs a kernel constant (the detuning resonance,
   inside the shader) and coarsens the uploaded phase and the phase the deposit reads.
   The theta row must then grow by 10 times and the source row by 5 times, so a wrong
   kernel fails the check.
4. End to end. freerun with the device carries the resident state across steps. The
   phasor must compound past lockstep, and the exit-power divergence must lie in
   (0, 1.6e-3]. The resident production run (fp32_check off) must land in the same
   band against the CPU run's diag rows, so the instrumented twin and the production
   path corroborate each other.
5. Time dependence. An 8-slice shot-noise window with slippage rotating the resident
   record holds the same ceilings, read-only proof and production band.
6. Refused. Spontaneous radiation, harmonics together with two live
   polarizations, source_filter_mutate, an unsupported grid (the message names the
   nearest supported size), an unknown backend name, and keep_escaped_field or
   write_escaped set in the input file each stop the run. The bank is on by default, so a device run that does
   not set it runs without one, says so, and writes neither field file, while its stats
   file still records the escaped and pulse energies.
7. The field set. Harmonic members ride the device (planar segment, harmonics 1 and 3)
   and so do two polarization planes (the crossed undulator of check_two_polarization).
   Each is judged the same four ways: the lockstep rows inside the recorded ceilings
   with the per-member footer lines the set adds, the read-only proof, the mutation
   moving the levels, and the production run against the CPU on the fundamental and on
   the harmonic or the second plane. The harmonic's own identity check is the one-step
   dark deposit's P3/P1 against the Bessel closed form from the dumped particles
   (check_harmonics' identity, its helper shared), which the device holds in FP32. A
   time-dependent Genesis run with shot noise and a third-harmonic field is imported
   on both the CPU and the device at grid 64, the same particles and the same field,
   so both are judged against one reference. One figure is printed and not asserted.
   A quiet-start dark harmonic whose true bunching sits far below the device's FP32
   phase floor (the planar steady-state tier input file) radiates that floor instead,
   ~1e-7 of the charge in the phasor row, and its P3 lands far above the CPU's. The device resolves harmonic bunching down to that floor and not below,
   which the phasor row states per member. The harmonic checks here sit above it.
8. Slice migration, from check_migration's own input files at the device's grid. Migration
   needs no kernel. At an element's last step the walk reads the beam back and releases
   residency before re-slicing, so conservation and phase continuity hold on the device
   exactly as on the CPU, and the check shows the order is right. The production run
   lands in a band against the CPU on the heavy-migration window. The no-op check is
   exact: zero moves, two migrate = F device runs with identical final beams, and the
   migrate = T run identical to them. Lockstep on the migrating window holds the
   ceilings and the read-only proof, the twin re-staging each step across the changed
   fills. A slice outgrowing the setup rectangle exercises the seam's growth-only
   resize, which the statistics file records.
9. Two device runs of one input file agree bit for bit, every array of the statistics file,
   with the source filter on and off.
10. The deposit's accuracy. The lockstep source row of the fixed-point deposit must stay
   under the source ceiling and no worse than the float deposit it replaced, and its
   quantum must sit at least 24 bits below the FP32 spacing of its bound.
11. The deposit's quantum. A quantum 20 bits coarser must leave the source row unmoved,
   and one 30 bits coarser must be refused.
12. The source filter. The device and the CPU must agree on the window power with the
   filter on, and the filter must remove wide-angle power on the device.
13. The unaveraged mode, whose quiver-resolving push, kick and deposit and ledger
   reduction are the kernels this mode adds and whose field solve is the one above.
   It is judged the same ways, with the transform pair's own energy loss measured
   beside them because that loss sets its ceilings. The mode runs the pair nsub times a
   record step where the averaged mode runs it once. The frame series rides the comb
   there too, so a frame is written from arrays the readback refreshed. What a frame
   must carry is the chart: the undulator quiver sits in px as a common offset, which
   the mean sees and an rms does not. See unaveraged() below.
14. The spectral propagator (docs/spectral-field.md) on the device: the kernel pass
   along tau over the window and its pad, the ramp as the slippage, the bank fed by the
   planes the slip passes read at the pad's first slot, and the field coarser than the
   slices. It is judged as the slice propagator is: the lockstep rows inside the same
   ceilings on the steady state and on the time-dependent window, with the rows read
   before either record slips, the read-only proof, the mutation moving the levels, and
   the production run against the CPU's own spectral run. The bank's ledger closes on
   the device at the CPU's level on a seeded chargeless window, with the pulse file's
   planes the CPU's. The coarse field at its derived default lands against the CPU's
   coarse run per slice. Harmonic members and two polarization planes ride under it at
   one plane a slice. Two device runs agree bit for bit. See spectral().
15. The chamber wake, which the push applies as each slice's decrement of gamma. The
   lockstep rows with the wake on hold the ceilings and the FP64 run is untouched, and
   the CPU twin still refuses a wake. The production run lands against the CPU's in
   window power and in the energy the wake removes, a decrement enlarged through
   run.device_wake_mutate moves that row, two device runs agree bit for bit, and the
   run under the spectral propagator lands against the CPU's. On a migrating window
   the wake record holds the CPU's refreshes. See wake().

16. The spontaneous radiation of one undulator (docs/undulator-spectrum.md). One loaded
   slice in 55 periods of the FLASH1 undulator, in a window that holds the whole pulse,
   since a device run keeps no pulse file. The line on the axis and its level are held
   as check_undulator_spectrum.py holds the CPU's, and the planes of the device's pulse
   to the CPU's. See undulator_spectrum().

17. The moments of a stats record, which the device reduces where the state is
   (run.device_stats). Each of eight input files runs with them and with the host's own
   from a readback: unequal weights, harmonics, two polarizations, the electrons load,
   the chamber wake, a migrating window, and the spectral propagator with one slice a
   plane and with several. The two runs must end in the same files bit for bit and their
   rows must agree to a bound. The rows must also differ somewhere, since otherwise the
   device's were never taken. With several slices a plane both runs read the state back
   and nothing may differ. See record_moments().

The deposit accumulates in fixed point, so two device runs of one input file agree bit for
bit, and checks 8, 9 and the unaveraged section assert that. Against the CPU the
device is held to the ceilings, and the read-only proof compares FP64 outputs only.

Usage: check_device.py --exe <lucifer> --workdir <dir> --latdir <tests/bmad>
                       --genesis <genesis4>
The workdir must hold aramis_1seg.bmad and aramis_1seg_unavg.bmad. Exit 0 only if
all pass.
"""

from __future__ import annotations

import argparse
import os
import pathlib
import shutil
import re
import subprocess
import sys

import h5py
import numpy as np

import lucifer.beam as beamio
import check_harmonics as ch
import check_migration as cm
import check_two_polarization as tp
import convert_genesis
import fieldio
from checkrec import group, purpose, record
from lucifer.flat import to_toml


def to_groups(text):
    """The input file from flat keys, with beamlets of 8 where the text states no size.

    Every level here was recorded on beamlets of 8, the size of every load before the
    loader took it from the harmonics carried."""
    if "beamlet_size" not in text:
        text = text.replace("&end", "  beamlet_size = 8\n&end")
    return to_toml(text)
from lucifer.stats import read_stats, scalars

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
  beam.beamlet_min_electrons = 0
  beamlet_size = 8
  window_length = 2.4e-9
  n_wavelength = 3
"""

DEV = '  run.device = "metal"\n'
# The exit orbit of the offset probe on the device against the CPU, in single
# precision over 40 periods. Measured first (validation.md, val-element-offsets).
OFFSET_CEIL = 5e-5

# The recorded ceilings. pz through field are three times the levels that the CPU twin
# gave when the check was written (docs/changelog.md, 2026-09-02), absorbing that the
# device's sincos is not libm and its fused ops round differently. The CPU twin's levels
# of today are in docs/generated/validation-measured.md (val-levels-fp32-lockstep-steady). x through py are three times the device's
# own first recorded levels (2.8e-7 worst, steady and time dependent, both builds),
# since the CPU twin's transverse rows measured representation only and the device
# runs its own FP32 maps. A level past its ceiling means the kernels' error changed.

CEIL = {"x": 1e-6, "px": 1e-6, "y": 1e-6, "py": 1e-6,
        "pz": 1.3e-6, "theta": 1.5e-4, "phasor": 2.2e-5, "source": 2.2e-4, "field": 2.2e-4}

# The guard is the median per-step phase increment in ticks of 2 pi / 2^32. The
# recorded minimum is 6.8e6, and the floor sits a factor of several under it. The
# silent failure is this number collapsing toward zero.

GUARD_FLOOR = 1e6

# The end-to-end band. Freerun on this gain segment gives 5.1e-4 on exit power, both
# builds, and the ceiling is three times that. The production run must land in the
# same band, or the two roles disagree and the check fails.

E2E_CEIL = 1.6e-3

# The field set's own levels, each at three times its first measurement on the debug
# build (validation.md, val-device). The harmonic phasor row is the device's harmonic
# bunching floor, 6.6e-8 steady and 2.0e-7 time dependent, three times the
# fundamental's phase error as h = 3 predicts. The harmonic's source and field rows are
# normalized by the fundamental's field and read 3.5e-9 steady and 2.7e-6 time
# dependent, the latter on a shot-noise window where the third harmonic is a quarter
# of the fundamental's power. The harmonic end-to-end band is the third-harmonic power
# against the CPU on a strongly bunched beam, 6.0e-4, which is the fundamental's phase
# error tripled and squared into a power. The Bessel identity is the one-step P3/P1 in
# FP32, 4.4e-6 against 2.7e-14 on the CPU. The isolation level is |ln(Px/P_drift)|
# through the y set on the device, 4.3e-6. The CPU's is 1.6e-15, so 4.3e-6 is what
# FP32 costs the statement that the y set only diffracts Ex. The second plane's own
# band is wider than the fundamental's because Py is a hundredth of Px on this line
# and its relative error carries that ratio, 4.3e-3. Against the one Genesis reference
# the device lands at 1.5e-5 on P1 and 2.3e-5 on P3 where the CPU lands at 8.4e-7 and
# 1.1e-6, both inside these bands.

CEIL_H = {"phasor_h3": 6e-7, "source_h3": 8e-6, "field_h3": 8e-6}
H_E2E_CEIL = 1.8e-3
BESSEL_CEIL = 1.3e-5
ISO_CEIL = 1.3e-5
PY_E2E_CEIL = 1.3e-2
PYPX_FLOOR = 1 / 1.28e4     # check_two_polarization's afterburner floor.

# Migration: the bound of the heavy-migration window's exit power against the CPU. The
# fixed-point deposit makes the no-op comparison exact, so the no-op needs no level.
MIG_E2E_CEIL = 3e-3

# The source filter's device-against-CPU ceiling. The device filters the source by four
# FP32 passes of its own where the CPU multiplies inside the field's FP64 transform pair,
# so the two differ by more than the plain solve does. The difference is 1.7e-4 end to
# end.
SF_E2E_CEIL = 1.0e-3

# The unaveraged mode's own ceilings, each three times its first measurement (both
# builds, the check's own input files). They are wider than the averaged ones, and the reason
# is arithmetic rather than the port. This mode runs the transform pair nsub times a
# record step where the averaged mode runs it once, and an FP32 pair loses about 1.3e-7
# of the field's energy every time it runs (validation.md, val-device-unaveraged). The
# transverse rows are the FP32 push's own, so they sit an order above the averaged
# mode's, whose transverse maps are one map a step.
#
# The source column carries this mode's ledger term rather than a source grid, scaled
# by the energy the record step turned over. On a dark-start shot-noise window a slice
# can turn over almost nothing, which widens that row and nothing else.

CEIL_U = {"x": 3.5e-6, "px": 2.5e-5, "y": 3.0e-6, "py": 2.1e-5, "pz": 6.5e-6,
          "theta": 1.1e-5, "phasor": 2.5e-7, "source": 5.0e-3, "field": 2.0e-5}
GUARD_FLOOR_U = 1e9
# The crossed probe's own guard floor. The guard is the median phase increment per
# record step in ticks, so it belongs to the input file and not to the mode. This line's
# record step is one period where the steady input file's is three, its first and last
# steps of an undulator lie within the ramp of two periods, and the guard reads 1.1e8.
GUARD_FLOOR_2P = 1e7
# The two-plane rows all sit inside the one-plane ceilings above. On the crossed
# unaveraged input file they read x 1.9e-6, px 2.5e-6, y 2.2e-6, py 3.0e-6, pz 5.0e-7, theta
# 2.0e-6, phasor 1.6e-8, source 2.2e-4, field 2.0e-6. The field row is the whole record,
# both planes summed, and the source row is the ledger's kick-side term.
U_E2E_CEIL = 5.0e-3

# The frame series with the device resident in this mode. The mean px a frame carries is
# the quiver chart's own. The device's differs from the CPU's by the FP32 round trip of
# the chart, 1.9e-7, rather than by the transform loss that sets the band above. This
# ceiling sits well under that band, so a chart error cannot hide in it.

U_FRAME_CEIL = 1.0e-5

# The end-to-end band against the CPU's own unaveraged run, U_E2E_CEIL above. The
# transform pair's loss below is one part of the difference. On the steady input file,
# whose seed barely grows over one segment, the exit power sits 1.7e-3 under the CPU's,
# and the 5340 pairs of the segment remove 7.2e-4 of the field's energy at that loss.
# The time-dependent window reads 1.5e-6, because its power comes from a beam that is
# radiating rather than from a seed that each pair reduces.

# What one FP32 transform pair does to the field's energy, with no beam to feed it.
# The loss is -1.29e-7 a pair on the averaged path and -1.34e-7 on the unaveraged one,
# and it sets the ceilings above. The band is wide enough to carry a grid change and
# narrow enough that a pair which stopped being nearly unitary would show.

PAIR_LOSS = (5e-8, 4e-7)
# Setup's projection of that loss (setup/device_pair_loss) against what the same run
# measures. The rate it projects from is one computer's fit to four grids, so a factor of
# two either way.
PROJ_BAND = (0.5, 2.0)

# The planar segment of check_harmonics, since fc(3) is alive there where the Aramis
# segment is helical and couples only the fundamental, at the device's grid.
PLANAR_LAT = ch.BMAD_LAT

HARM_BASE = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 8192
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-05
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beamlet_size = 8
  seed_power = 1e9
  seed_waist_size = 30e-6
  grid_n_pts = 64
  grid_half_width = 2e-4
  ran_seed = 777
  harmonics = 1, 3
  write_diag = T
{extra}&end
"""


def ok(label, value, check, good, num=None, bound=None, kind="bool", why=None):
    global FAILED
    tag = "ok" if good else "FAIL"
    print(f"--- {label}: {value} (check {check})  {tag}")

    # The printed value and check are strings. The record takes the number the caller
    # compared and the bound it compared against, and kind "bool" where there is none.
    # why is the statement the page of levels writes as the note of the check (checkrec.record).

    record(label, num, bound, kind, good, why)
    if not good:
        FAILED = True


def run(exe, wd, name, text, threads="4", expect_fail=False, beamlets=True):
    # A load with one particle for every electron has no beamlets, and to_groups sizes them.
    (wd / name).write_text(to_groups(text) if beamlets else to_toml(text))
    r = subprocess.run([exe, name], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})
    if expect_fail:
        return r
    if r.returncode != 0:
        print(f"FAIL: {name} exited {r.returncode}:")
        print(r.stdout[-3000:])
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
        elif line.startswith("# device_wrap_exact"):
            vals["wrap"] = line.split()[2]
    return vals


def diag_power(wd, root, nslice):
    rows = [l.split() for l in (wd / f"{root}.diag.txt").read_text().splitlines()
            if not l.startswith("#")]
    return sum(float(r[2]) for r in rows[-nslice:])


# The statements of the checks, which the generator writes as notes under the tables of the
# levels page (checkrec.record). A statement is shared by the rows that differ in a quantity
# or in a case alone. Those of main are here, with the ones that field_set shares with it.

PURPOSE = (
    'The section checks the device backend, `run.device = "metal"`, which executes the FEL step on '
    "a GPU in single precision through Metal (`src/fel_device_mod.f90`, "
    "`src/device/lucifer_metal.mm`). The device holds the phase of a particle as a 64-bit integer "
    "in units of $2\\pi/2^{32}$ and accumulates the source of a cell of the grid as an integer. The "
    "beam and the field are held on the device from the entry of an FEL element to its end and are "
    "returned to the host there and at the records of the stats file that the device does not "
    "reduce itself (`run.device_stats`). With "
    "`run.fp32_check` the device takes the role of the single-precision twin "
    "([](#val-levels-fp32-lockstep)): the double-precision step is made on the CPU as it is "
    "without the device, the device advances the same step from the same state, and the program "
    "writes the largest difference of each quantity to `<out_root>.fp32.txt`. The parts compare "
    "the differences of one step with fixed ceilings, require that the double-precision results of "
    "a run be unchanged by the device in the role of the twin and that the levels respond to an "
    "error introduced into the kernels, and compare runs that the device executes with the same "
    "runs on the CPU. They cover the averaged model in a steady state and on a time-dependent "
    "window, the configurations that are refused, harmonic members and two polarizations of the "
    "field set ([](#sec-field-set)), slice migration, the reproducibility and the accuracy of the "
    "deposit, the source filter, the unaveraged model, the spectral propagator, the chamber wake, "
    "the spontaneous radiation of one undulator and the moments of a record of the stats file. Unless a part states otherwise, a run is one "
    "helical undulator segment of 3.99 m of the Benchmark1-SASE line at a wavelength of 0.1 nm, "
    "with 1024 macroparticles per slice in beamlets of 8, a transverse grid of 64 points and the "
    "source filter off, at 4 threads. The validation suite runs the section where the program "
    "reports a usable device under `--version`, and omits it otherwise. The script is "
    "`tests/scripts/check_device.py`.")

G_STEADY = (
    "The run is a steady state, one slice with a current of 3000 A and a seed of 5 kW, with "
    '`run.device = "metal"` and `run.fp32_check = "lockstep"`. In this mode the state of the device '
    "is formed again before every step from the double-precision state: the transverse coordinates "
    "and the energy offset $\\gamma - \\gamma_0$ of each particle are rounded to single precision, its "
    "phase is converted to an integer number of units of $2\\pi/2^{32}$, measured from the mean "
    "position of its slice, and the field is rounded from the double-precision record. The device "
    "then executes the whole step, which consists of its transverse maps, the longitudinal push, the "
    "deposit of the source and the field solve, so that each level is the error of one step. The "
    "segment is traversed in 89 steps of at most three undulator periods. The notes of this part "
    "define the levels for every lockstep run of the section. Where the field set of a run has more "
    "than one member, the phasor of the member of harmonic number $h$ is evaluated at $h\\theta_j$, "
    "and the levels of the phasor, of the source and of the field are the largest over the members. "
    "The steady state is run four more times. The first of these runs has neither the device nor the "
    "twin. The second is the lockstep run with `run.fp32_mutate = true`, a key that exists for checks "
    "of this kind. With the device it rounds the integer phase that is sent to the device to a "
    "multiple of 65536 units, multiplies the constant term of the detuning in the kernel of the push "
    "by $1 + 2^{-12}$, and rounds the phase that the kernel of the deposit reads to 256 spacings of "
    'the single-precision number. The third has `run.fp32_check = "freerun"`, in which the state is '
    "sent to the device at the first step alone and the device retains its particles and its field "
    "from one step to the next. The fourth has the device and no twin, so that the device executes "
    "the steps of the run and the double-precision step is not made.")
G_WINDOW = (
    "The window contains 8 slices of 3 wavelengths with a uniform current of 2000 A, no seed and "
    'shot noise by the method `"first_order"`. A step of three undulator periods slips the field '
    "by one slice, and the device then displaces its record of the field by one slice at every "
    'step. Three runs are made at 8 threads: under `run.fp32_check = "lockstep"` with the device '
    "in the role of the twin, with neither the device nor the twin, and with the device and no "
    "twin.")
G_REFUSALS = (
    "Five runs of the steady state of [](#val-levels-device-steady) request the device with a "
    "configuration outside its scope, or a device that the program does not have. Each must end "
    "with an error, since the program does not replace a run that the device cannot make by a "
    "run on the CPU. A sixth run states "
    '`run.device = "metal"` and neither key of the escaped-field bank. The bank is on by default, '
    "and under the slice propagator the device does not form it, so that this run is made without "
    "the bank.")

WORST = "It is the worst over the slices and over the steps of the run."
CEIL_TWIN = (
    "The ceiling is three times the level that the twin on the CPU gave for this quantity when the "
    "check was written.")
W_TRANSVERSE = (
    "The value is the largest difference between a transverse coordinate of a particle, $x$, $p_x$, "
    "$y$ or $p_y$ as the row names it, after one step of the device and after the double-precision "
    "step, divided by the largest magnitude of that coordinate in the slice. " + WORST +
    " The device advances these coordinates with its own single-precision maps. The twin on the "
    "CPU ([](#val-levels-fp32-lockstep-steady)) takes them from the double-precision step, and its "
    "four columns are not checked. The ceiling of the four rows was fixed when the check was "
    "written, above the first levels of the device.")
W_PZ = (
    "The value is the largest difference between the relative momentum deviation "
    "$p_z = (p - p_0)/p_0$ of a particle after one step of the device and after the "
    "double-precision step, divided by the largest $|p_z|$ of the slice. " + WORST + " The device "
    "integrates the energy as the single-precision offset $\\gamma - \\gamma_0$, and the host "
    "converts the offset to $p_z$ in double precision. " + CEIL_TWIN)
W_THETA = (
    "The value is the largest difference, in radians, between the ponderomotive phase of a "
    "particle after one step of the device and after the double-precision step. " + WORST + " The "
    "device holds the phase as an integer number of units of $2\\pi/2^{32}$, measured from a "
    "reference of the slice that the host holds in double precision, and the phase of the "
    "double-precision step is referred to the same reference. The difference is not divided by a "
    "scale. " + CEIL_TWIN)
W_PHASOR = (
    "The value is the modulus of the difference between the source phasor $\\sum_j w_j f_j "
    "e^{-i\\theta_j}$ of a slice after one step of the device and after the double-precision step, "
    "divided by $\\sum_j w_j f_j$, where $w_j$ is the weight of a macroparticle, $\\theta_j$ its phase "
    "and $f_j$ the ratio of the undulator parameter at its position to that on the axis. Both sums "
    "are evaluated in double precision, each from the coordinates and the phases of its own "
    "step. " + WORST +
    " With this normalization the value is the error of the bunching factor. " + CEIL_TWIN)
W_SOURCE = (
    "The value is the Euclidean norm, over the transverse grid, of the difference between the source "
    "of a slice that the device deposited and the source deposited in double precision from the "
    "particles after the double-precision step, multiplied by the factor of two with which the source "
    "enters the field and divided by the norm of the double-precision field of the fundamental after "
    "the step. " + WORST +
    " The device deposits the particles after its own push, so that the value contains the error of "
    "that push as well as the error of the deposit, where the row of the twin on the CPU contains the "
    "error of the deposit alone. " + CEIL_TWIN)
W_FIELD = (
    "The value is the Euclidean norm, over the transverse grid and the components of the "
    "polarization, of the difference between the field of a slice on the device and the "
    "double-precision field after one step, divided by the norm of the double-precision field of the "
    "fundamental. " + WORST +
    " The field of the device is rounded from the double-precision record before the step and is "
    "advanced by the single-precision transforms of the device with its own source. " + CEIL_TWIN)
LEVELS = {"x": W_TRANSVERSE, "px": W_TRANSVERSE, "y": W_TRANSVERSE, "py": W_TRANSVERSE,
          "pz": W_PZ, "theta": W_THETA, "phasor": W_PHASOR, "source": W_SOURCE, "field": W_FIELD}
W_GUARD = (
    "For each slice and step the guard of the phase is the median, over the particles, of the "
    "magnitude of the increment that the integration of the step adds to the integer phase of a "
    "particle, in units of $2\\pi/2^{32}$. The value is the smallest over the slices and over the "
    "steps of the run. The unit is the same for every particle, where the guard of the twin on "
    "the CPU is counted in spacings of single-precision numbers at the residual phase "
    "([](#perf-fp32-twin)). An increment below one unit is lost in the rounding. The program "
    "refuses a run whose guard is below 32, and the check requires $10^{6}$.")
W_WRAP = (
    "The assertion is that the file `<out_root>.fp32.txt` of the lockstep run contains the line `# "
    "device_wrap_exact T`. At its setup the program shifts 4096 integer phases on the device by the "
    "whole number of radiation periods of one slice spacing and then by the opposite amount "
    "(`luc_dev_wrap_check`). It requires that every integer return to its value and that the "
    "single-precision phase which the kernels extract from each integer be identical, bit for bit, "
    "before and after the first shift. A run in which the comparison fails is refused before the line "
    "is written, so that the line can state `T` alone and the row establishes that the comparison was "
    "made.")
W_READONLY = (
    "The assertion is that the diagnostic file `<out_root>.diag.txt` of the lockstep run with the "
    "device in the role of the twin is identical, byte for byte, to that of the same run with "
    "neither the device nor the twin. The device receives a copy of the double-precision state "
    "and writes none of it, so that the double-precision results of a run must not depend on the "
    "instrument.")
W_MUTATION = (
    "The value is the worst difference of the quantity that the row names, the phase or the source, "
    "defined as in [](#val-levels-device-steady), in the run with `run.fp32_mutate = true`. It must "
    "reach ten times the level of the run without the mutation for the phase, and five times that "
    "level for the source. It is not required to exceed its ceiling.")
W_FREERUN = (
    "The value is the worst difference of the source phasor, defined as in "
    "[](#val-levels-device-steady), in the run in the freerun mode. It must exceed the level of the "
    "lockstep run of the same part. A device that retains its state accumulates the error of every "
    "step, so that a level equal to that of the lockstep run would show that the state had not been "
    "retained.")
W_E2E_FREERUN = (
    "The value is the relative difference between the power of the field on the device and that "
    "of the double-precision field after the last step of the run in the freerun mode, where the "
    "power is the sum of the squared modulus of the field over the transverse grid. The value "
    "must be positive, since a difference of zero "
    "would show that the device had not advanced a state of its own. The upper bound was fixed "
    "at approximately three times the first measurement of this difference.")
W_E2E_PRODUCTION = (
    "The value is the relative difference of the power at the exit of the segment, in the last "
    "record of the diagnostic file, between the run that the device executes without a twin and "
    "the run on the CPU. The value must be positive, since a difference of zero would show that "
    "the steps had been made on the CPU. The upper bound is that of the preceding row, since the "
    "run on the device and the twin in the freerun mode both retain the single-precision state "
    "over the segment.")
W_SAME_LEVELS = (
    "The value is the level of the quantity that the row names, as [](#val-levels-device-steady) "
    "defines it, in the lockstep run of this part. The ceiling is that of the same quantity "
    "there.")
W_WINDOW_POWER = (
    "The value is the relative difference of the power of the window at the last record of the "
    "diagnostic file, summed over the 8 slices, between the run that the device executes without "
    "a twin and the run on the CPU. The bound is the upper bound of the two end-to-end rows of "
    "[](#val-levels-device-steady).")
W_REFUSED = {
    "dev_rr.in": (
        "The assertion is that a run with the device and `bmad.radiation_damping_on = true` ends "
        "with a nonzero status and a message that contains `DOES NOT COVER SPONTANEOUS RADIATION`. "
        "The kernels of the device do not apply the radiation damping or the radiation "
        "fluctuations of Bmad, and `fel_setup_mod` refuses either of them with the device."),
    "dev_rn.in": (
        'The assertion is that a run with `run.device = "cuda"` ends with a nonzero status and a '
        'message that contains `device = "cuda" IS NOT ONE OF`. The table of the input keys admits '
        'the values `"off"` and `"metal"`, and a value outside its list is refused where the input '
        "file is read."),
    "dev_rb.in": (
        "The assertion is that a run with the device and `run.keep_escaped_field = true` ends with "
        "a nonzero status and a message that contains `DOES NOT COVER THE ESCAPED-FIELD BANK`. "
        "Under the slice propagator the device does not form the bank, and a bank that the input "
        "file requests is refused."),
}
W_REFUSED_WRITE = (
    "The assertion is that a run with the device and `run.write_escaped = true` ends with a "
    "nonzero status and the message of the preceding row. The file of the escaped field is "
    "written from the bank, so that a request for the file is a request for the bank.")
W_REFUSED_GRID = (
    "The assertion is that a run with the device and `field.grid_n_pts = 65` ends with a nonzero "
    "status and a message that contains `nearest supported size is 64`. The field solver of the "
    "device transforms grids of 64, 128, 256, 512 and 1024 points, and its message names the "
    "nearest of these sizes.")
W_BANK_DEFAULT = (
    "The assertion has three conditions for the run that states the device and neither key of the "
    "bank. The stats file contains `field/total/escaped_energy` and `field/total/pulse_energy`. "
    "It records `run.keep_escaped_field` as false with the origin `derived`. The run writes "
    "neither the file of the escaped field nor the pulse file. `fel_setup_mod` turns the bank off "
    "for a run on the device that states neither key.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--latdir", required=True, help="tests/bmad, for crossed_probe.bmad")
    ap.add_argument("--genesis", required=True)
    args = ap.parse_args()
    wd = pathlib.Path(args.workdir)
    exe = pathlib.Path(args.exe).resolve()
    purpose(PURPOSE)

    with group("steady", "The step of the device in a steady state", G_STEADY):
        # 1. Steady lockstep: the device in the twin's role, the recorded ceilings, the
        # exact-wrap verdict from the device's own arithmetic.
        run(args.exe, wd, "dev_ss.in", BASE.format(root="devss",
            extra=DEV + '  run.fp32_check = "lockstep"\n'))
        s = summary(wd, "devss")
        for q in CEIL:
            ok(f"device lockstep steady worst_{q}", f"{s[q]:.3e}", f"<= {CEIL[q]:.1e}", s[q] <= CEIL[q],
               num=s[q], bound=CEIL[q], kind="max", why=LEVELS[q])
        ok("device lockstep steady guard [ticks]", f"{s['guard']:.3e}", f">= {GUARD_FLOOR:.0e}",
           s["guard"] >= GUARD_FLOOR,
           num=s["guard"], bound=GUARD_FLOOR, kind="min", why=W_GUARD)
        ok("bucket wraps asserted exact on device", s.get("wrap", "absent"), "T", s.get("wrap") == "T",
           why=W_WRAP)

        # 2. Read-only: the instrumented run's FP64 output is the uninstrumented run's.
        run(args.exe, wd, "dev_off.in", BASE.format(root="devoff", extra=""))
        same = (wd / "devss.diag.txt").read_bytes() == (wd / "devoff.diag.txt").read_bytes()
        ok("FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=W_READONLY)

        # 3. Falsifiable: the perturbed kernel constant, the coarsened upload and the
        # coarsened phase of the deposit must move the recorded levels.
        run(args.exe, wd, "dev_mut.in", BASE.format(root="devmut",
            extra=DEV + '  run.fp32_check = "lockstep"\n  run.fp32_mutate = T\n'))
        m = summary(wd, "devmut")
        ok("mutation moves worst_theta", f"{m['theta']:.3e} vs {s['theta']:.3e}",
           ">= 10x", m["theta"] >= 10 * s["theta"],
           num=m["theta"], bound=10 * s["theta"], kind="min", why=W_MUTATION)
        ok("mutation moves worst_source", f"{m['source']:.3e} vs {s['source']:.3e}",
           ">= 5x", m["source"] >= 5 * s["source"],
           num=m["source"], bound=5 * s["source"], kind="min", why=W_MUTATION)

        # 4. End to end, both roles. The freerun twin carries the resident state and
        # compounds. The production run replaces the CPU step outright. Both must land in
        # the recorded band, so they corroborate each other.
        run(args.exe, wd, "dev_fr.in", BASE.format(root="devfr",
            extra=DEV + '  run.fp32_check = "freerun"\n'))
        f = summary(wd, "devfr")
        ok("device freerun compounds past lockstep (phasor)", f"{f['phasor']:.3e} vs {s['phasor']:.3e}",
           "> 1x", f["phasor"] > s["phasor"],
           num=f["phasor"], bound=s["phasor"], kind="min", why=W_FREERUN)
        ok("device freerun end-to-end power", f"{f['e2e_power']:.3e}",
           f"in (0, {E2E_CEIL:.1e}]", 0 < f["e2e_power"] <= E2E_CEIL,
           num=f["e2e_power"], bound=[0, E2E_CEIL], kind="range", why=W_E2E_FREERUN)

        run(args.exe, wd, "dev_pr.in", BASE.format(root="devpr", extra=DEV))
        pc = diag_power(wd, "devoff", 1)
        pd = diag_power(wd, "devpr", 1)
        rel = abs(pd - pc) / pc
        ok("device production exit power vs CPU", f"{rel:.3e}",
           f"in (0, {E2E_CEIL:.1e}]", 0 < rel <= E2E_CEIL,
           num=rel, bound=[0, E2E_CEIL], kind="range", why=W_E2E_PRODUCTION)

    with group("window", "The time-dependent window", G_WINDOW):
        # 5. Time dependence: slippage rotates the resident record. Same ceilings,
        # same read-only proof, same production band, at 8 threads.
        run(args.exe, wd, "dev_td.in", BASE.format(root="devtd",
            extra=TD_EXTRA + DEV + '  run.fp32_check = "lockstep"\n'), threads="8")
        t = summary(wd, "devtd")
        for q in CEIL:
            ok(f"device lockstep TD worst_{q}", f"{t[q]:.3e}", f"<= {CEIL[q]:.1e}", t[q] <= CEIL[q],
               num=t[q], bound=CEIL[q], kind="max", why=W_SAME_LEVELS)
        ok("device lockstep TD guard [ticks]", f"{t['guard']:.3e}", f">= {GUARD_FLOOR:.0e}",
           t["guard"] >= GUARD_FLOOR,
           num=t["guard"], bound=GUARD_FLOOR, kind="min", why=W_GUARD)
        run(args.exe, wd, "dev_tdoff.in", BASE.format(root="devtdoff", extra=TD_EXTRA), threads="8")
        same = (wd / "devtd.diag.txt").read_bytes() == (wd / "devtdoff.diag.txt").read_bytes()
        ok("TD FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=W_READONLY)
        run(args.exe, wd, "dev_tdpr.in", BASE.format(root="devtdpr", extra=TD_EXTRA + DEV), threads="8")
        pc = diag_power(wd, "devtdoff", 8)
        pd = diag_power(wd, "devtdpr", 8)
        rel = abs(pd - pc) / pc
        ok("device production TD window power vs CPU", f"{rel:.3e}",
           f"<= {E2E_CEIL:.1e}", rel <= E2E_CEIL,
           num=rel, bound=E2E_CEIL, kind="max", why=W_WINDOW_POWER)

    with group("refusals", "Refusals, and the bank at its default", G_REFUSALS):
        # 6. Refused, never a quiet CPU fallback.
        refusals = [
            ("dev_rr.in", DEV + '  bmad.radiation_damping_on = T\n',
             "DOES NOT COVER SPONTANEOUS RADIATION"),
            # The key table refuses a name outside run.device's set as the input file is read.
            ("dev_rn.in", '  run.device = "cuda"\n', 'device = "cuda" IS NOT ONE OF', "unrecognized device"),
            ("dev_rb.in", DEV + '  keep_escaped_field = T\n', "DOES NOT COVER THE ESCAPED-FIELD BANK"),
        ]
        for name, extra, msg, *label in refusals:
            r = run(args.exe, wd, name, BASE.format(root=name.removesuffix(".in"), extra=extra),
                    expect_fail=True)
            refused = r.returncode != 0 and msg in r.stdout
            ok(f"refused: {label[0] if label else msg.lower()}", refused, "True", refused,
               why=W_REFUSED[name])

        # Asking for the escaped file asks for the bank, so it is refused with the same message.
        r = run(args.exe, wd, "dev_rw.in", BASE.format(root="dev_rw", extra=DEV + '  write_escaped = T\n'),
                expect_fail=True)
        refused = r.returncode != 0 and "DOES NOT COVER THE ESCAPED-FIELD BANK" in r.stdout
        ok("refused: write_escaped, which asks for the bank", refused, "True", refused,
           why=W_REFUSED_WRITE)

        r = run(args.exe, wd, "dev_rg.in",
                BASE.format(root="dev_rg", extra=DEV).replace("grid_n_pts = 64", "grid_n_pts = 65"),
                expect_fail=True)
        refused = r.returncode != 0 and "nearest supported size is 64" in r.stdout
        ok("refused: unsupported grid, nearest size named", refused, "True", refused,
           why=W_REFUSED_GRID)

        r = run(args.exe, wd, "dev_bank.in", BASE.format(root="dev_bank", extra=DEV))
        with h5py.File(wd / "dev_bank.stats.h5") as h5:
            recorded = "field/total/escaped_energy" in h5 and "field/total/pulse_energy" in h5
            recorded = (recorded and not bool(h5["params/run/keep_escaped_field"][()])
                        and h5["params/run/keep_escaped_field"].attrs["origin"].decode() == "derived")
        dropped = (not list(wd.glob("dev_bank-escaped*.wf.h5"))
                   and not list(wd.glob("dev_bank-pulse*.wf.h5"))
                   and recorded)
        ok("bank at its default: the device runs without it, records the key as false, writes no field file",
           dropped, "True", dropped, why=W_BANK_DEFAULT)

    field_set(args, wd, exe)
    with group("source-filter", "The source filter", G_SOURCE_FILTER):
        source_filter(args, wd, exe)
    unaveraged(args, wd, exe)
    spectral(args, wd, exe)
    with group("wake", "The chamber wake on the device", WAKE_PURPOSE):
        wake(args, wd, exe)
    with group("undulator-spectrum", "The spontaneous radiation of one undulator", G_UNDULATOR):
        undulator_spectrum(args, wd, exe)
    with group("record-moments", "The moments of a stats record on the device", G_MOMENTS):
        record_moments(args, wd, exe)

    print("PASS" if not FAILED else "FAIL")
    return 1 if FAILED else 0


# The spectral propagator's own levels (section 14). The lockstep rows' ceilings are
# three times the CPU twin's recorded levels under the propagator (check_fp32.py,
# docs/generated/validation-measured.md, val-levels-fp32-lockstep-spectral-steady and
# val-levels-fp32-lockstep-spectral-window), the rule the ceilings above follow, taken over the
# steady state and the time-dependent window and over both builds: pz 2.2e-7, theta
# 9.7e-6, phasor 1.3e-7, source 1.3e-5 and field 1.3e-5. The transverse rows keep the
# device's own, since the CPU twin's transverse maps stay FP64 and measure representation
# alone. The device's rows sit at the slice propagator's own levels, since the deposit and
# the push are the same kernels and the rows are read before the ramp. The production
# bands are the slice path's too: 6.0e-4 steady and 2.2e-5 on the time-dependent window
# against the CPU's spectral run. The harmonic and two-plane rows under the propagator
# keep the ceilings above, since the CPU twin does not cover the set.
# The coarse field at its derived default, nine planes of six slices over 48, lands at
# 5.4e-5 on the window power and 9.2e-5 per slice over the peak. The bank's ledger on a
# seeded chargeless window of eight slices over the segment closes at 1.2e-4 on the CPU
# and 1.2e-4 on the device, the two closures 4.1e-7 apart, and the escaped energies 4.1e-7
# apart, both the FP32 transform pairs' own. The levels moved in their last digits when
# the pass along tau was rewritten (docs/performance.md, perf-device-tau), since its
# sums run in another order, and every one stayed inside its ceiling.

SP_CEIL = {"x": 1e-6, "px": 1e-6, "y": 1e-6, "py": 1e-6,
           "pz": 6.5e-7, "theta": 2.9e-5, "phasor": 3.8e-7, "source": 3.8e-5, "field": 3.8e-5}
SP_COARSE_CEIL = 3.0e-4
SP_BANK_CEIL = 1.2e-6
SP_ESCAPED_CEIL = 1.2e-6

SPECTRAL = '  field.propagator = "spectral"\n'
# The time-dependent window's own plane, so a spectral run compares with the slice run
# plane for plane; the coarse run leaves the key to derive.
SP_PLANE = '  field.n_wavelength = 3\n'
# The bank's window: the time-dependent window seeded and without charge, so a drift
# through the segment conserves the energy that entered and the ledger can close.
SP_BANK_EXTRA = TD_EXTRA.replace(
    "beam.bunch_charge = 1.601107656951e-14", "beam.bunch_charge = 1e-30").replace(
    "seed_power = 0", "seed_power = 1e3") + "  write_initial = T\n"
# The coarse window: 48 slices of 3 wavelengths, where the derived sampling of a tenth of
# the cooperation length is 6 slices a plane and the window keeps 9 planes.
SP_COARSE_EXTRA = TD_EXTRA.replace("z_min = -1.200000e-09", "z_min = -7.200000e-09").replace(
    "z_max = 1.200000e-09", "z_max = 7.200000e-09").replace(
    "window_length = 2.4e-9", "window_length = 1.44e-8").replace(
    "1.601107656951e-14", "9.606645941706e-14")
SP_Z0 = 376.730313668
SP_C = 299792458.0


def sp_field_energy(path):
    """A field file's energy [J] as the tracker sums it: |E|^2 over the grid times dx^2 / 2 Z0
    is a plane's power, times the plane's light time its energy."""
    from lucifer.field import read_field
    f = read_field(path)
    return float((np.abs(f["u"])**2).sum() * f["dx"]**2 / (2 * SP_Z0) * f["dz"] / SP_C)


def sp_escaped(wd, root):
    """The fundamental's escaped energy, run/escaped_energy_h1 of the stats file [J]."""
    return scalars(wd / f"{root}.stats.h5", "run").get("escaped_energy_h1", float("nan"))


# The paragraphs of the parts and the statements of the checks of spectral(), which the page
# of levels writes (checkrec.group, checkrec.record). A statement is shared by the rows that
# differ in the quantity or in the run alone.

G_SP_STEADY = (
    'The run is a steady state on one helical undulator segment of 3.99 m of the Benchmark1-SASE '
    'line, `tests/bmad/aramis_1seg.bmad`: one slice with a current of 3000 A, 1024 macroparticles '
    'and a seed of 5 kW at a wavelength of 0.1 nm, on a transverse grid of 64 points with the '
    'source filter off. It is the steady state of [](#val-levels-device-steady) with '
    '`field.propagator = "spectral"` ([](#spectral-what-changes)). Four runs are made at 4 threads: '
    'with the device as the single-precision twin under `run.fp32_check = "lockstep"`, on the CPU '
    'without a twin, with the twin and `run.fp32_mutate = true`, and with the device as the run. '
    'Under this propagator the rows of the twin are evaluated after the kernel pass and the '
    'deposit of the double-precision step and before the record of either is slipped '
    '(`fel_spectral_step_field`, `fel_track_und_twin_close`). After the slip the slices at the tail '
    'of a window contain the remainder of a displaced field alone, and a difference divided by the '
    'norm of that remainder would not measure the error of the step.')
G_SP_WINDOW = (
    'The window contains 8 slices of 3 wavelengths with a uniform current of 2000 A, no seed and '
    'shot noise by the method `"first_order"`, on the segment of the preceding part. It is the '
    'window of [](#val-levels-device-window) under the spectral propagator with '
    '`field.n_wavelength = 3`, so that a plane of the field is a slice of the window. The '
    'transforms along $\\tau$ are taken over the planes of the window and of its pad, and the '
    'slippage is applied as the ramp ([](#spectral-bank)). Three runs are made at 8 threads: with '
    'the device as twin under `run.fp32_check = "lockstep"`, on the CPU without a twin, and with '
    'the device as the run. The rows of the twin are evaluated before the slip, as in '
    '[](#val-levels-device-spectral-steady).')
G_SP_BANK = (
    'The window of the preceding part is run with a charge of $10^{-30}$ C in place of that of its '
    'beam and with a seed of 1 kW, under the spectral propagator with one plane of the field per '
    'slice, on the CPU and on the device at 8 threads. With no beam to exchange energy with the '
    'field, the energy of the field at the entrance of the segment is equal to the sum of the '
    'energy in the window at the exit and of the energy that the slippage carried out of the '
    'window, whose planes the bank receives ([](#spectral-bank)). The energy of a field file is the '
    'sum of $|E|^2$ over the cells of the grid and over the planes, multiplied by the area of a '
    'cell and by the light time of a plane and divided by $2 Z_0$. The closure of a run is '
    '$(U_\\text{final} + U_\\text{escaped})/U_\\text{initial} - 1$, where $U_\\text{initial}$ and '
    '$U_\\text{final}$ are the energies of the field files written at the start and at the end of '
    'the run, and $U_\\text{escaped}$ is `run/escaped_energy_h1` of the statistics file.')
G_SP_COARSE = (
    'The window contains 48 slices of 3 wavelengths with the current, the load and the shot noise '
    'of the window of 8 slices, under the spectral propagator with `field.n_wavelength` not set. '
    'The spacing of the planes of the field along $\\tau$ is then derived at setup, and on this '
    'window a plane of the field spans several slices ([](#spectral-coarse)). On the device, as on '
    'the CPU, a slice takes its field from the two planes about it, and its source is distributed '
    'between the same two planes with the same weights. The run is made on the CPU and on the '
    'device at 8 threads.')
G_SP_TWO_RUNS = (
    'The run of the window of 8 slices with the device as the run '
    '([](#val-levels-device-spectral-window)) is made a second time at 8 threads, and the '
    'statistics files of the two runs are compared.')
G_SP_HARMONICS = (
    'The run is a steady state on a planar undulator of 1.98 m with a period of 15 mm, the lattice '
    'of `tests/scripts/check_harmonics.py` at that length, with the harmonics 1 and 3 in the field '
    'set, under the spectral propagator: one slice with a current of 3000 A, 8192 macroparticles '
    'and a seed of 1 GW at the fundamental. It is the first run of '
    '[](#val-levels-device-harmonics) under this propagator. Three runs are made at 4 threads: with '
    'the device as twin under `run.fp32_check = "lockstep"`, on the CPU without a twin, and with '
    'the device as the run.')
G_SP_TWO_PLANES = (
    'The run is a steady state on the crossed undulator of `tests/bmad/crossed_probe.bmad`, a '
    'planar undulator of 0.60 m that deflects in $x$, a pipe of 0.20 m and the same undulator '
    'rotated by a quarter turn, with both polarization components of the field, under the spectral '
    'propagator: one slice with a current of 3000 A, 2048 macroparticles and a seed of 10 kW. It '
    'is the first run of [](#val-levels-device-two-polarization) under this propagator. Three runs '
    'are made at 4 threads: with the device as twin under `run.fp32_check = "lockstep"`, on the '
    'CPU without a twin, and with the device as the run.')

W_SP_LEVELS = (
    'The value is the level of the lockstep comparison in the quantity that the row names '
    '([](#val-levels-device-steady)): the largest difference, over the slices and the steps, '
    'between the state after one step of the device and the state after the double-precision step '
    'from the same state. From `x` to `py` the bound is that of the slice propagator, since the '
    'twin on the CPU advances the transverse coordinates in double precision. From `pz` to `field` '
    'it is three times the level of the twin on the CPU under this propagator '
    '([](#val-levels-fp32-lockstep-spectral-steady), [](#val-levels-fp32-lockstep-spectral-window)), '
    'the larger of the steady state and of the window, as the changelog records it under '
    '2026-11-08.')
W_SP_GUARD = (
    'The value is the guard of the phase, which [](#val-levels-device-steady) defines: the '
    'smallest, over the slices and the steps of the run, of the median over the particles of the '
    'magnitude of the advance of the phase in one step, in ticks of $2\\pi/2^{32}$. The bound is '
    'that of the slice propagator.')
W_SP_READONLY = (
    'The diagnostic file `<out_root>.diag.txt` of the run with the device as twin must be '
    'identical, byte for byte, to that of the run on the CPU without a twin under the same '
    'propagator. The twin reads the state of the double-precision run and writes none of it.')
W_SP_MUTATION = (
    'The value is the level of the phase, or of the source, in the lockstep run with '
    '`run.fp32_mutate = true`. With this key the phase of a particle is rounded to 65536 ticks '
    'where it is uploaded (`fel_device_twin_begin`), the kernel of the push multiplies the '
    'constant $2 k_u/k_s$ of the rate of the phase by $1 + 2^{-12}$, and the kernel of the deposit '
    'rounds the phase that it reads to 256 spacings of a single-precision number. The level must '
    'reach ten times that of the run without the mutation for the phase and five times for the '
    'source. It is not required to exceed its ceiling.')
W_SP_EXIT = (
    'The value is the relative difference of the power of the slice at the last record of the '
    'diagnostic file between the run on the device and the run on the CPU, both under the spectral '
    'propagator. It must be positive, since the two files would agree in every digit only if the '
    'step had not been executed on the device, and it must not exceed the bound of the same '
    'comparison under the slice propagator ([](#val-levels-device-steady)).')
W_SP_WINDOW_POWER = (
    'The value is the relative difference of the power of the window at the last record of the '
    'diagnostic file, the sum over the 8 slices, between the run on the device and the run on the '
    'CPU, both under the spectral propagator. The bound is that of the same comparison under the '
    'slice propagator ([](#val-levels-device-window)).')
W_SP_BANK_CLOSURE = (
    'The value is the magnitude of the difference between the closure of the run on the device and '
    'the closure of the run on the CPU, where the closure is that of the paragraph of this part.')
W_SP_BANK_PLANES = (
    'The value is the number of planes of the pulse file of the run on the device. It must be '
    'equal to that of the run on the CPU and greater than 8, the number of planes of the window. '
    'The pulse file contains the planes of the window and the planes that the bank received, so '
    'that a number above 8 shows that planes were stored in the bank on the device.')
W_SP_BANK_ESCAPED = (
    'The value is the relative difference of the escaped energy, `run/escaped_energy_h1` of the '
    'statistics file, between the run on the device and the run on the CPU.')
W_SP_COARSE_N = (
    'The value is the number of slices that a plane of the field spans, `setup/slices_per_plane` '
    'of the statistics file, in the run on the device. It must be equal to that of the run on the '
    'CPU and greater than one, so that the two rows that follow compare runs with a field coarser '
    'than the slices.')
W_SP_COARSE_WINDOW = (
    'The value is the relative difference of the power of the window at the last record of the '
    'diagnostic file, the sum over the 48 slices, between the run on the device and the run on the '
    'CPU. The bound is that of the window of 8 slices under the slice propagator '
    '([](#val-levels-device-window)).')
W_SP_COARSE_SLICE = (
    'The value is the largest magnitude, over the 48 slices, of the difference of the power of a '
    'slice at the last record between the run on the device and the run on the CPU, divided by the '
    'largest power of a slice of the run on the CPU. The power of a slice is evaluated from the '
    'field that the slice takes from its planes.')
W_SP_TWO_RUNS = (
    'The value is the number of arrays of the statistics file of the first run that differ, as '
    'bytes, from the array of the same name of the second run. Every dataset is compared except '
    'the resolved parameters, the copy of the input, the time of the run and the timers. The value '
    'must be zero, and the file must contain at least one array. The deposit of the device '
    'accumulates in integers, whose sum does not depend on the order in which the threads of the '
    'device reach a cell of the grid ([](#val-levels-device-two-runs)).')
W_SP_H_LEVELS = (
    'The value is the level of the lockstep comparison in the quantity that the row names '
    '([](#val-levels-device-steady)), with the device as twin under the spectral propagator and the '
    'rows evaluated before the slip. With several members in the field set, the levels of the '
    'phasor, of the source and of the field are the largest over the members. The bounds are those '
    'of the slice propagator. The twin on the CPU refuses harmonic members of the field set and '
    'therefore gives no level from which a bound under this propagator could be taken.')
W_SP_H_MEMBER = (
    'The value is the level of the phasor, of the source or of the field of the third harmonic '
    'alone, which the device writes for each member of the field set at the end of '
    '`<out_root>.fp32.txt` ([](#val-levels-device-harmonics)). The source and the field of a '
    'member are divided by the norm of the field of the fundamental. A file without the line fails '
    'the row. The bounds are those of the slice propagator.')
W_SP_H_POWER = (
    'The value is the relative difference of the power of the fundamental, or of the third '
    'harmonic, at the exit, `field/total/power` or `field/harm3/total/power` of the statistics '
    'file, between the run on the device and the run on the CPU, both under the spectral '
    'propagator. The bounds are those of the same comparison under the slice propagator '
    '([](#val-levels-device-harmonics)).')
W_SP_P_LEVELS = (
    'The value is the level of the lockstep comparison in the quantity that the row names '
    '([](#val-levels-device-steady)), with the device as twin under the spectral propagator and the '
    'rows evaluated before the slip. The level of the field is taken over both polarization '
    'components. The bounds are those of the slice propagator. The twin on the CPU refuses a second '
    'polarization and therefore gives no level from which a bound under this propagator could be '
    'taken.')
W_SP_P_POWER = (
    'The value is the relative difference of the power in the component $E_x$, or $E_y$, of the '
    'final field file between the run on the device and the run on the CPU, both under the '
    'spectral propagator. The bounds are those of the same comparison under the slice propagator '
    '([](#val-levels-device-two-polarization)).')


def spectral(args, wd, exe):
    """The spectral propagator on the device (validation.md, val-device-spectral)."""
    print("== 14. the spectral propagator on the device ==")

    def runlog(name, text, threads="4", expect_fail=False):
        return run(args.exe, wd, name, text, threads=threads, expect_fail=expect_fail)

    with group("spectral-steady", "The spectral propagator in a steady state", G_SP_STEADY):
        # 1. Steady lockstep: the device's spectral step in the twin's role against the
        # CPU's spectral run, the rows read before the slip.
        runlog("devsp_ss.in", BASE.format(root="devspss",
               extra=SPECTRAL + DEV + '  run.fp32_check = "lockstep"\n'))
        s = summary(wd, "devspss")
        for q in SP_CEIL:
            ok(f"spectral lockstep steady worst_{q}", f"{s[q]:.3e}", f"<= {SP_CEIL[q]:.1e}",
               s[q] <= SP_CEIL[q], num=s[q], bound=SP_CEIL[q], kind="max",
               why=W_SP_LEVELS)
        ok("spectral lockstep steady guard [ticks]", f"{s['guard']:.3e}", f">= {GUARD_FLOOR:.0e}",
           s["guard"] >= GUARD_FLOOR, num=s["guard"], bound=GUARD_FLOOR, kind="min",
           why=W_SP_GUARD)

        # 2. Read-only, against the CPU's own spectral run.
        runlog("devsp_off.in", BASE.format(root="devspoff", extra=SPECTRAL))
        same = (wd / "devspss.diag.txt").read_bytes() == (wd / "devspoff.diag.txt").read_bytes()
        ok("spectral FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=W_SP_READONLY)

        # 3. Falsifiable: the perturbed kernel constant must move the levels.
        runlog("devsp_mut.in", BASE.format(root="devspmut",
               extra=SPECTRAL + DEV + '  run.fp32_check = "lockstep"\n  run.fp32_mutate = T\n'))
        m = summary(wd, "devspmut")
        ok("spectral mutation moves worst_theta", f"{m['theta']:.3e} vs {s['theta']:.3e}", ">= 10x",
           m["theta"] >= 10 * s["theta"], num=m["theta"], bound=10 * s["theta"], kind="min",
           why=W_SP_MUTATION)
        ok("spectral mutation moves worst_source", f"{m['source']:.3e} vs {s['source']:.3e}", ">= 5x",
           m["source"] >= 5 * s["source"], num=m["source"], bound=5 * s["source"], kind="min",
           why=W_SP_MUTATION)

        # 4. The production role, steady, against the CPU's spectral run.
        runlog("devsp_pr.in", BASE.format(root="devsppr", extra=SPECTRAL + DEV))
        pc = diag_power(wd, "devspoff", 1)
        pd = diag_power(wd, "devsppr", 1)
        rel = abs(pd - pc) / pc
        ok("spectral production exit power vs CPU", f"{rel:.3e}", f"in (0, {E2E_CEIL:.1e}]",
           0 < rel <= E2E_CEIL, num=rel, bound=[0, E2E_CEIL], kind="range",
           why=W_SP_EXIT)

    with group("spectral-window", "The spectral propagator on the time-dependent window", G_SP_WINDOW):
        # 5. Time dependence under the ramp: the eight-slice window at one plane a slice,
        # the lockstep rows, the read-only proof and the production band, at 8 threads.
        td = TD_EXTRA + SPECTRAL + SP_PLANE
        runlog("devsp_td.in", BASE.format(root="devsptd", extra=td + DEV + '  run.fp32_check = "lockstep"\n'),
               threads="8")
        t = summary(wd, "devsptd")
        for q in SP_CEIL:
            ok(f"spectral lockstep TD worst_{q}", f"{t[q]:.3e}", f"<= {SP_CEIL[q]:.1e}", t[q] <= SP_CEIL[q],
               num=t[q], bound=SP_CEIL[q], kind="max",
               why=W_SP_LEVELS)
        ok("spectral lockstep TD guard [ticks]", f"{t['guard']:.3e}", f">= {GUARD_FLOOR:.0e}",
           t["guard"] >= GUARD_FLOOR, num=t["guard"], bound=GUARD_FLOOR, kind="min",
           why=W_SP_GUARD)
        runlog("devsp_tdoff.in", BASE.format(root="devsptdoff", extra=td), threads="8")
        same = (wd / "devsptd.diag.txt").read_bytes() == (wd / "devsptdoff.diag.txt").read_bytes()
        ok("spectral TD FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=W_SP_READONLY)
        runlog("devsp_tdpr.in", BASE.format(root="devsptdpr", extra=td + DEV), threads="8")
        pc = diag_power(wd, "devsptdoff", 8)
        pd = diag_power(wd, "devsptdpr", 8)
        rel = abs(pd - pc) / pc
        ok("spectral production TD window power vs CPU", f"{rel:.3e}", f"<= {E2E_CEIL:.1e}", rel <= E2E_CEIL,
           num=rel, bound=E2E_CEIL, kind="max",
           why=W_SP_WINDOW_POWER)

    with group("spectral-bank", "The bank under the spectral propagator", G_SP_BANK):
        # 6. The bank under the device: a seeded chargeless window through the segment. The
        # window's energy at the exit plus the escaped energy against the energy that entered
        # closes on the device at the CPU's level, the pulse file holds the planes the CPU's
        # does, and the escaped energies agree.
        closure, planes, escaped = {}, {}, {}
        for key, extra in (("cpu", SP_BANK_EXTRA + SPECTRAL + SP_PLANE),
                           ("dev", SP_BANK_EXTRA + SPECTRAL + SP_PLANE + DEV)):
            root = f"devspbk{key}"
            runlog(f"devsp_bk{key}.in", BASE.format(root=root, extra=extra), threads="8")
            e0 = sp_field_energy(wd / f"{root}-initial.wf.h5")
            e1 = sp_field_energy(wd / f"{root}-final.wf.h5")
            escaped[key] = sp_escaped(wd, root)
            closure[key] = (e1 + escaped[key]) / e0 - 1
            with h5py.File(wd / f"{root}-pulse.wf.h5") as h5:
                planes[key] = int(h5["data/1/meshes/electricField/x"].shape[0])
        d = abs(closure["dev"] - closure["cpu"])
        ok("spectral bank: the device's ledger closes at the CPU's level",
           f"{closure['dev']:+.3e} against {closure['cpu']:+.3e}", f"within {SP_BANK_CEIL:.1e}",
           d <= SP_BANK_CEIL, num=d, bound=SP_BANK_CEIL, kind="max",
           why=W_SP_BANK_CLOSURE)
        ok("spectral bank: pulse planes, device against CPU", f"{planes['dev']} against {planes['cpu']}",
           "equal", planes["dev"] == planes["cpu"] and planes["dev"] > 8,
           num=planes["dev"], bound=planes["cpu"], kind="equal",
           why=W_SP_BANK_PLANES)
        rel = abs(escaped["dev"] - escaped["cpu"]) / escaped["cpu"]
        ok("spectral bank: escaped energy, device against CPU", f"{rel:.3e}", f"<= {SP_ESCAPED_CEIL:.1e}",
           rel <= SP_ESCAPED_CEIL, num=rel, bound=SP_ESCAPED_CEIL, kind="max",
           why=W_SP_BANK_ESCAPED)

    with group("spectral-coarse", "A field coarser than the slices", G_SP_COARSE):
        # 7. The field coarser than the slices, at its derived default, against the CPU's
        # coarse run: the exit power per slice, which the stats take from the plane each
        # slice reads, and the window power.
        n_per = {}
        for key, extra in (("cpu", SP_COARSE_EXTRA + SPECTRAL), ("dev", SP_COARSE_EXTRA + SPECTRAL + DEV)):
            root = f"devspco{key}"
            runlog(f"devsp_co{key}.in", BASE.format(root=root, extra=extra), threads="8")
            n_per[key] = scalars(wd / f"{root}.stats.h5", "setup")["slices_per_plane"]
        ok("spectral coarse field: slices a plane, device against CPU",
           f"{n_per['dev']} against {n_per['cpu']}", "equal and above 1",
           n_per["dev"] == n_per["cpu"] and n_per["dev"] > 1,
           num=n_per["dev"], bound=n_per["cpu"], kind="equal",
           why=W_SP_COARSE_N)
        rows_c = [l.split() for l in (wd / "devspcocpu.diag.txt").read_text().splitlines()
                  if not l.startswith("#")]
        rows_d = [l.split() for l in (wd / "devspcodev.diag.txt").read_text().splitlines()
                  if not l.startswith("#")]
        pc = np.array([float(r[2]) for r in rows_c[-48:]])
        pd = np.array([float(r[2]) for r in rows_d[-48:]])
        rel = abs(pd.sum() - pc.sum()) / pc.sum()
        ok("spectral coarse production window power vs CPU", f"{rel:.3e}", f"<= {E2E_CEIL:.1e}",
           rel <= E2E_CEIL, num=rel, bound=E2E_CEIL, kind="max",
           why=W_SP_COARSE_WINDOW)
        rel = float(np.abs(pd - pc).max() / pc.max())
        ok("spectral coarse production exit power per slice vs CPU, over the peak", f"{rel:.3e}",
           f"<= {SP_COARSE_CEIL:.1e}", rel <= SP_COARSE_CEIL, num=rel, bound=SP_COARSE_CEIL, kind="max",
           why=W_SP_COARSE_SLICE)

    with group("spectral-two-runs", "Two runs under the spectral propagator", G_SP_TWO_RUNS):
        # 8. Two device runs of one spectral input file, every array of the statistics file.
        runlog("devsp_r2.in", BASE.format(root="devspr2", extra=td + DEV), threads="8")
        a = stats_arrays(wd / "devsptdpr.stats.h5")
        b = stats_arrays(wd / "devspr2.stats.h5")
        diff = [k for k in a if a[k] != b.get(k)]
        ok("two spectral device runs, every stats array identical", f"{len(diff)} of {len(a)} differ", "0",
           len(diff) == 0 and len(a) > 0, num=len(diff), bound=0, kind="equal",
           why=W_SP_TWO_RUNS)

    with group("spectral-harmonics", "A third harmonic under the spectral propagator", G_SP_HARMONICS):
        # 9. Harmonic members under the spectral propagator at one plane a slice, on the
        # planar segment of check_harmonics: the lockstep rows with the per-member footer,
        # and the production P1 and P3 against the CPU's spectral run.
        (wd / "devsp_planar.bmad").write_text(PLANAR_LAT.format(length="1.98"))
        hb = HARM_BASE.replace('lattice = "{lat}"', 'lattice = "devsp_planar.bmad"')
        runlog("devsph_ss.in", hb.format(root="devsphss",
               extra=SPECTRAL + DEV + '  run.fp32_check = "lockstep"\n'))
        sh = summary(wd, "devsphss")
        for q in CEIL:
            ok(f"spectral harmonic lockstep worst_{q}", f"{sh[q]:.3e}", f"<= {CEIL[q]:.1e}", sh[q] <= CEIL[q],
               num=sh[q], bound=CEIL[q], kind="max",
               why=W_SP_H_LEVELS)
        for q in CEIL_H:
            ok(f"spectral harmonic lockstep worst_{q} (per-member footer)", f"{sh.get(q, float('nan')):.3e}",
               f"<= {CEIL_H[q]:.1e}", q in sh and sh[q] <= CEIL_H[q],
               num=sh.get(q), bound=CEIL_H[q], kind="max",
               why=W_SP_H_MEMBER)
        runlog("devsph_off.in", hb.format(root="devsphoff", extra=SPECTRAL))
        runlog("devsph_pr.in", hb.format(root="devsphpr", extra=SPECTRAL + DEV))
        c1, c3 = harm_powers(wd, "devsphoff")
        d1, d3 = harm_powers(wd, "devsphpr")
        for tag, c, dd, band in (("P1", c1, d1, E2E_CEIL), ("P3", c3, d3, H_E2E_CEIL)):
            rel = abs(dd - c) / c
            ok(f"spectral harmonic production {tag} vs CPU", f"{rel:.3e}", f"<= {band:.1e}", rel <= band,
               num=rel, bound=band, kind="max",
               why=W_SP_H_POWER)

    with group("spectral-two-planes", "Two polarizations under the spectral propagator", G_SP_TWO_PLANES):
        # 10. Two polarization planes under the spectral propagator, on the crossed probe:
        # the lockstep rows and the production Px and Py against the CPU's spectral run.
        (wd / "crossed_probe.bmad").write_bytes(
            (pathlib.Path(args.latdir) / "crossed_probe.bmad").read_bytes())
        (wd / "devsp_c.bmad").write_text("call, file = crossed_probe.bmad\nuse, CROSSED\n")
        pn = tp.ss(tp.NML)
        runlog("devspp_ss.in", pn.format(lat="devsp_c.bmad", root="devsppss",
               extra=SPECTRAL + DEV + '  run.fp32_check = "lockstep"\n'))
        sp = summary(wd, "devsppss")
        for q in CEIL:
            ok(f"spectral two-plane lockstep worst_{q}", f"{sp[q]:.3e}", f"<= {CEIL[q]:.1e}",
               sp[q] <= CEIL[q], num=sp[q], bound=CEIL[q], kind="max",
               why=W_SP_P_LEVELS)
        runlog("devspp_off.in", pn.format(lat="devsp_c.bmad", root="devsppoff", extra=SPECTRAL))
        runlog("devspp_pr.in", pn.format(lat="devsp_c.bmad", root="devspppr", extra=SPECTRAL + DEV))
        for comp, band in (("x", E2E_CEIL), ("y", PY_E2E_CEIL)):
            pc = tp.dump_power(wd, "devsppoff-final.wf.h5", comp)
            pd = tp.dump_power(wd, "devspppr-final.wf.h5", comp)
            rel = abs(pd - pc) / pc
            ok(f"spectral crossed production P{comp} vs CPU", f"{rel:.3e}", f"<= {band:.1e}", rel <= band,
               num=rel, bound=band, kind="max",
               why=W_SP_P_POWER)



# The chamber wake on the device (validation.md, val-device-wake). The wake is the
# validation suite's wake tier's, all three kernels, on this check's own windows.

WAKE = """  wake.on = T
  wake.radius = 2.5e-3
  wake.conductivity = 5.813e7
  wake.relaxation = 8.1e-6
  wake.gap = 0.5e-3
  wake.lgap = 0.015
  wake.hrough = 100e-9
  wake.lrough = 100e-6
"""

# The energy the wake removes, the mean of pz at the exit with the wake less the mean
# without it, on the device against the CPU, as a fraction of itself. Three times the
# first measurement. The hook enlarges the device's decrement by 2^-4, which must show
# as that fraction.

WAKE_LOSS_CEIL = 9e-5
WAKE_MUTATE = 2.0**-4

# The refreshed loss rates of a migrating window, the device's run against the CPU's,
# block by block, over the largest rate of the block. The device's migration re-slices
# a beam read back from single precision, so a particle near a slice boundary can land
# on the other side of it and the profiles differ by that charge.

WAKE_REFRESH_CEIL = 1.2e-3

# What the wake's rows check, for the page of levels (checkrec.group).

WAKE_PURPOSE = (
    'The chamber wake ([](#sec-wakes)) is applied on the device in the averaged mode: the host forms '
    'the decrement of $\\gamma$ of each slice in double precision at the entry of an FEL element, and '
    'the kernel of the push adds it to the energy offset of each particle. The rows compare runs on '
    'the device with runs on the CPU, with the three kernels of the wake tier on, on the '
    'time-dependent window of the section and on its window of heavy migration. The function is '
    '`wake` of `tests/scripts/check_device.py`.')


def wake_blocks(path):
    """The blocks of a wake record: [(z, loss rates a slice)], one a refresh."""
    blocks = []
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith("# z ="):
            blocks.append((float(line.split("=")[1]), []))
        elif line.strip():
            blocks[-1][1].append(float(line.split()[1]))
    return [(z, np.array(v)) for z, v in blocks]


def exit_pz(wd, root):
    """The window's mean pz at the last element end."""
    with read_stats(wd / f"{root}.stats.h5") as st:
        return float(st["beam/bunch/centroid"][-1, 5])


def wake(args, wd, exe):
    """The chamber wake on the device: the push adds each slice's decrement of gamma."""
    print("== 15. the chamber wake on the device ==")

    # 15a. Lockstep on the time-dependent window with the wake on. The device twin runs
    # the whole step, the decrement included, and holds the ceilings of the run without
    # it. The FP64 run is untouched.
    run(exe, wd, "devw_l.in", BASE.format(root="devwl",
        extra=TD_EXTRA + WAKE + DEV + '  run.fp32_check = "lockstep"\n'), threads="8")
    s = summary(wd, "devwl")
    lockstep = ('With the device as the single-precision twin, `run.fp32_check = "lockstep"`, the value '
                "is the largest difference over the run between the double-precision step and the step "
                "of the device, in the quantity that the row names ([](#val-levels-device-steady)). The "
                "device executes the whole step with the decrement, and the bounds are those of the "
                "window without the wake ([](#val-levels-device-window)).")
    for q in CEIL:
        ok(f"wake lockstep TD worst_{q}", f"{s[q]:.3e}", f"<= {CEIL[q]:.1e}", s[q] <= CEIL[q],
           num=s[q], bound=CEIL[q], kind="max", why=lockstep)
    run(exe, wd, "devw_c.in", BASE.format(root="devwc", extra=TD_EXTRA + WAKE), threads="8")
    same = (wd / "devwl.diag.txt").read_bytes() == (wd / "devwc.diag.txt").read_bytes()
    ok("wake FP64 diag byte-identical, device twin on vs off", same, "True", same,
       why="The diagnostic file of the double-precision run must be identical, byte for byte, with the "
           "device as twin and with no twin, since the twin reads the state of the run and does not "
           "change it.")

    # The CPU twin does not cover the wake and still refuses it.
    r = run(exe, wd, "devw_r.in", BASE.format(root="devwr",
            extra=TD_EXTRA + WAKE + '  run.fp32_check = "lockstep"\n'), expect_fail=True)
    refused = r.returncode != 0 and "FP32_CHECK DOES NOT COVER WAKES" in r.stdout
    ok("refused: the FP32 check with a wake and no device", refused, "True", refused,
       why="The same input file with the lockstep comparison and no device must end with an error "
           "whose message contains `FP32_CHECK DOES NOT COVER WAKES`. The twin on the CPU does not "
           "apply the decrement.")

    # 15b. The production run against the CPU's, in window power and in the energy the
    # wake removes.
    run(exe, wd, "devw_d.in", BASE.format(root="devwd", extra=TD_EXTRA + WAKE + DEV), threads="8")
    pc = diag_power(wd, "devwc", 8)
    pd = diag_power(wd, "devwd", 8)
    rel = abs(pd - pc) / pc
    ok("wake production TD window power vs CPU", f"{rel:.3e}", f"<= {E2E_CEIL:.1e}", rel <= E2E_CEIL,
       num=rel, bound=E2E_CEIL, kind="max",
       why="The value is the relative difference of the power of the window at the exit between the "
           "device run and the CPU run. The bound is the upper bound of the end-to-end rows of "
           "[](#val-levels-device-steady).")
    loss_c = exit_pz(wd, "devwc") - exit_pz(wd, "devtdoff")
    loss_d = exit_pz(wd, "devwd") - exit_pz(wd, "devtdpr")
    frac = abs(loss_d / loss_c - 1)
    print(f"--- the wake's mean pz change: CPU {loss_c:.6e}, device {loss_d:.6e}")
    ok("energy the wake removes, device vs CPU, fraction of itself", f"{frac:.3e}",
       f"<= {WAKE_LOSS_CEIL:.1e}", loss_c < 0 and frac <= WAKE_LOSS_CEIL,
       num=frac, bound=WAKE_LOSS_CEIL, kind="max",
       why="The value is the relative difference between the device and the CPU in the energy that the "
           "wake removes, which is the mean of $p_z$ at the exit with the wake less the mean without "
           "it. The quantity measures the addition that the kernel makes, and the bound is three times "
           "the level first measured.")

    # 15c. Falsifiable: a decrement larger by 2^-4 removes that much more.
    run(exe, wd, "devw_m.in", BASE.format(root="devwm",
        extra=TD_EXTRA + WAKE + DEV + "  run.device_wake_mutate = T\n"), threads="8")
    loss_m = exit_pz(wd, "devwm") - exit_pz(wd, "devtdpr")
    moved = loss_m / loss_c - 1
    ok("the enlarged decrement moves the energy removed", f"{moved:.3e}",
       f">= {WAKE_MUTATE / 2:.2e}", moved >= WAKE_MUTATE / 2,
       num=moved, bound=WAKE_MUTATE / 2, kind="min",
       why="`run.device_wake_mutate` enlarges the decrement of the device by $2^{-4}$. The value is "
           "the relative excess of the energy removed over that of the CPU run, which must reach half "
           "of $2^{-4}$, so that a wrong decrement is shown to fail the preceding row.")

    # 15d. Two device runs of the wake's input file, every array of the statistics file.
    run(exe, wd, "devw_d2.in", BASE.format(root="devwd2", extra=TD_EXTRA + WAKE + DEV), threads="8")
    a = stats_arrays(wd / "devwd.stats.h5")
    b = stats_arrays(wd / "devwd2.stats.h5")
    same_keys = sorted(a) == sorted(b)
    differ = [k for k in sorted(a) if same_keys and a[k] != b[k]]
    ok(f"two wake runs bit for bit: {len(a)} arrays compared",
       "identical" if same_keys and not differ else f"{len(differ)} differ: {differ[:3]}",
       "every array identical", same_keys and not differ,
       num=len(differ) if same_keys else None, bound=0, kind="max",
       why="Two device runs of one input file are compared, as bytes, in every array of the "
           "statistics file other than the resolved parameters, the copy of the input, the time of the "
           "run and the timers. The value is the number of arrays that differ, which must be zero.")

    # 15e. Under the spectral propagator the push is the same kernel.
    for root, extra in (("devwsc", ""), ("devwsd", DEV)):
        run(exe, wd, f"{root}.in", BASE.format(root=root, extra=TD_EXTRA + WAKE + SPECTRAL + SP_PLANE + extra),
            threads="8")
    pc = diag_power(wd, "devwsc", 8)
    pd = diag_power(wd, "devwsd", 8)
    rel = abs(pd - pc) / pc
    ok("wake spectral production TD window power vs CPU", f"{rel:.3e}", f"<= {E2E_CEIL:.1e}",
       rel <= E2E_CEIL, num=rel, bound=E2E_CEIL, kind="max",
       why='The value is the same difference of the window power for the pair of runs under '
           '`field.propagator = "spectral"`. The push is the same kernel under both propagators, and '
           'the bound is the end-to-end bound of the section.')

    # 15f. A migrating window. Migration with the device re-slices on the host at an
    # element's last step, where the loss rates are refreshed, and the next element's
    # upload carries them. The wake record must hold the CPU run's refreshes at the
    # CPU's positions with the CPU's rates.
    base = cm.BASE.replace("&end\n", "{extra}&end\n").replace(
        "shot_noise = F\n  seed_power = 0\n", "seed_power = 1e4\n  seed_waist_size = 30e-6\n  shot_noise = T\n"
        "  shot_noise_method = \"first_order\"\n  beam.beamlet_min_electrons = 0\n")
    heavy = dict(lat="aramis.bmad", sig_pz="5.282703940115e-03", emit="4e-7", npart=1024,
                 slen="4.8e-9", q="4.803322970853e-14", half="2.4e-9")
    run(exe, wd, "devw_mc.in", base.format(root="devwmc", mig="T", extra=WAKE, **heavy), threads="8")
    run(exe, wd, "devw_md.in", base.format(root="devwmd", mig="T", extra=WAKE + DEV, **heavy), threads="8")
    bc = wake_blocks(wd / "devwmc.wake.txt")
    bd = wake_blocks(wd / "devwmd.wake.txt")
    same_z = len(bc) == len(bd) and all(zc == zd for (zc, _), (zd, _) in zip(bc, bd))
    ok("migrating wake record: refreshes at the CPU's positions", f"{len(bd)} blocks, CPU {len(bc)}",
       "the same positions, more than one", same_z and len(bc) > 1,
       num=len(bd), bound=2, kind="min",
       why="On the window of heavy migration the loss rates are refreshed on the host after each pass "
           "of the slice migration. The value is the number of refreshes in the wake record of the "
           "device run, which must exceed one and must stand at the positions of the CPU run.")
    worst = max(float(np.max(np.abs(vd - vc)) / np.max(np.abs(vc))) for (_, vc), (_, vd) in zip(bc, bd)) \
        if same_z else float("inf")
    ok("migrating wake record: refreshed loss rates vs CPU", f"{worst:.3e}", f"<= {WAKE_REFRESH_CEIL:.1e}",
       worst <= WAKE_REFRESH_CEIL, num=worst, bound=WAKE_REFRESH_CEIL, kind="max",
       why="The value is the largest difference of a refreshed loss rate between the device run and "
           "the CPU run, over the largest rate of the same refresh. The migration of a device run "
           "assigns to slices a beam that was read back from single precision, and a particle near a "
           "boundary can be assigned to the neighboring slice.")
    pc = diag_power(wd, "devwmc", 16)
    pd = diag_power(wd, "devwmd", 16)
    rel = abs(pd - pc) / pc
    ok("migrating wake window power, device vs CPU", f"{rel:.3e}", f"<= {MIG_E2E_CEIL:.1e}",
       rel <= MIG_E2E_CEIL, num=rel, bound=MIG_E2E_CEIL, kind="max",
       why="The value is the relative difference of the power of the window at the exit between the "
           "two runs. The bound is that of the same window without the wake "
           "([](#val-levels-device-migration)).")


G_U_STEADY = (
    "The segment of the Benchmark1-SASE line, a helical undulator of 3.99 m with a period of 15 mm "
    "and $a_w = 0.84853$ (`aramis_1seg.bmad`), is run with `fel_method = unaveraged` in a steady "
    "state of one slice. The beam has a current of 3000 A and 1024 macroparticles in beamlets of "
    "8, the seed has a power of 5 kW and a waist of $30\\ \\mu\\mathrm{m}$ at a wavelength of 0.1 "
    "nm, the grid has 64 points in each direction, the source filter is off, and the run is at 4 "
    "threads. It has 89 record steps of 60 substeps each ([](#sec-unavg-step)). With `run.device = "
    "\"metal\"` and `run.fp32_check = \"lockstep\"` the device takes the role of the "
    "single-precision twin of the step ([](#val-levels-unaveraged-twin)). At each record step the "
    "state that the double-precision step received is rounded to single precision and uploaded, "
    "and the device executes all the substeps of the record step with the kernels of a production "
    "run. Its differences from the double-precision step are formed after the last substep and are "
    "written to the file `<out_root>.fp32.txt`, each as the largest over the slices, and the "
    "device retains no state from one record step to the next. Each of the nine lockstep values of "
    "this part is the largest of a column of that file over the record steps. Three further runs "
    "complete the part: the same run on the CPU without the device, the lockstep run with "
    "`run.fp32_mutate = true`, and a production run, in which the device executes the step without "
    "a double-precision step beside it and the beam and the field remain on the device throughout "
    "the undulator. The bound of each of the nine is three times the value first measured in the "
    "runs of this check.")
U_TRANSVERSE = (
    "The value is the column of a transverse coordinate, $x$ or $y$, which is the largest absolute "
    "difference of the coordinate of a particle between the device and the double-precision step, "
    "divided by the largest absolute value of that coordinate in the slice. The device advances "
    "the transverse coordinates in single precision through every substep of the record step.")
U_MOMENTUM = (
    "The value is the column of a transverse momentum, $p_x$ or $p_y$, which is formed as the "
    "columns of the coordinates are, from the momentum in units of the reference momentum. In the "
    "unaveraged model the transverse momentum contains the oscillation in the undulator, and the "
    "difference is taken particle by particle, so that it includes an offset that the particles of "
    "a slice have in common.")
U_PZ = (
    "The value is the column of the energy, which is the largest absolute difference of the "
    "coordinate $p_z$ of a particle between the device and the double-precision step, divided by "
    "the largest $|p_z|$ of the slice. The device stores the energy of a particle as a "
    "single-precision offset $\\gamma - \\gamma_0$ from the reference energy, and its $p_z$ is "
    "formed on the host in double precision from that offset.")
U_THETA = (
    "The value is the column of the phase, which is the largest absolute difference of the phase "
    "$\\theta = -k_s\\tau$ of a particle between the device and the double-precision step, reduced "
    "to the interval from $-\\pi$ to $\\pi$, in radians. The device holds the lag $\\tau$ of a "
    "particle as a 64-bit integer in ticks of $2\\pi/2^{32}$ rad, measured from the mean lag of "
    "its slice, which the host keeps in double precision. Each half of the push of a substep adds "
    "to that integer the rounded increment of the lag, whose rate the kernel forms without the "
    "difference of two numbers near one that Eq. [](#eq-unavgrate) contains.")
U_PHASOR = (
    "The value is the column of the phasor, which is the absolute difference between the sums "
    "$\\sum_j w_j e^{-i\\theta_j}$ of the device and of the double-precision step over the "
    "particles of a slice, divided by the sum of the weights. With that divisor the column is the "
    "error of the bunching factor.")
U_LEDGER = (
    "The value is the column of the ledger, which in the unaveraged model replaces the column of "
    "the source ([](#val-levels-device-steady)). It is the absolute difference between the energy "
    "that the kicks of the device transfer to the particles of a slice in a record step and the "
    "same energy of the double-precision step. The device gives its energy as the weighted sum of "
    "the changes of the single-precision energy offsets over the record step. The divisor is the "
    "sum of the absolute energies of the kicks of the double-precision step, where the twin of the "
    "CPU divides by that sum of its own kicks ([](#val-levels-unaveraged-twin)).")
U_FIELD = (
    "The value is the column of the field, which is the norm of the difference between the field "
    "of the device and the double-precision field of a slice after the last substep, divided by "
    "the norm of the latter. The device rounds the double-precision field at the start of the "
    "record step and advances it in every substep by a pair of single-precision transforms and by "
    "the addition of the source. Its particles interpolate that field, where those of the twin of "
    "the CPU interpolate the double-precision field ([](#val-levels-unaveraged-twin)), so that the "
    "columns of the device do not separate the error of the particles from that of the field.")
U_GUARD = (
    "The value is the smallest, over the slices and the record steps, of the guard, which is the "
    "median over the particles of the absolute change of the 64-bit lag in a record step, in ticks "
    "of $2\\pi/2^{32}$ rad. The program refuses a lockstep run whose guard is below 32 ticks. At "
    "the full field the lag advances by $a_w^2/(1 + a_w^2)$ of a wavelength in a period, which is "
    "$1.8\\times10^9$ ticks. A record step contains three periods, of which two are a ramp of the "
    "field in the record steps at the ends of the undulator (`run.unaveraged_ramp_periods`), where "
    "the lag advances more slowly. The bound is $10^9$ ticks.")
U_READONLY = (
    "The assertion is that the file that the row names, the diagnostic file or the ledger file, of "
    "the lockstep run is identical, byte for byte, to that of the same run on the CPU without the "
    "device and without a twin. The device in the role of the twin reads the double-precision "
    "state and writes none of it, so that the double-precision results of a run must not depend on "
    "it.")
U_MUTATE = (
    "The value is the column of the phase, of the phasor or of the field, defined as in the rows "
    "of the lockstep levels, in the lockstep run with `run.fp32_mutate = true`. With that key the "
    "lag that is uploaded to the device is truncated to a multiple of 65536 ticks, which is "
    "$9.6\\times10^{-5}$ rad, and the kernel of the kick rounds the phase that it reads to 256 "
    "spacings of single-precision numbers. The value must reach 10 times the level of the run "
    "without the mutation for the phase, 50 times for the phasor and 20 times for the field. The "
    "other columns are not examined.")
U_PRODUCTION = (
    "The value is the relative difference of the power of the last record of the diagnostic file "
    "between the production run on the device and the run on the CPU. The bound of "
    "$5\\times10^{-3}$ is three times the value first measured in this steady state. Each of the "
    "5340 substeps of the run applies a pair of single-precision transforms to the field, and each "
    "pair removes a fraction of its energy ([](#val-levels-device-pair-loss)), which is one "
    "contribution to the difference.")
U_LEVELS = {"x": U_TRANSVERSE, "px": U_MOMENTUM, "y": U_TRANSVERSE, "py": U_MOMENTUM,
            "pz": U_PZ, "theta": U_THETA, "phasor": U_PHASOR, "source": U_LEDGER,
            "field": U_FIELD}
G_U_FRAMES = (
    "The steady state of [](#val-levels-device-unaveraged-steady) is run with `run.comb_ds_save = "
    "0.5` and `run.dump_at_comb = true`, as a production run on the device and on the CPU. A frame "
    "of the beam and a frame of the field are then written at the start of the line and at the "
    "positions of the comb, which are at intervals of 0.5 m within the undulator and at its end. "
    "In a production run the beam and the field are on the device within the undulator, and a "
    "frame is written from the state that is read back at a position of the comb. Each of the two "
    "runs is repeated with the comb and without the frames. A frame that is taken within an "
    "undulator of the unaveraged model contains the transverse momentum with the oscillation in "
    "the undulator, and the attribute `felMethod` of its group `lucifer/frame` names the model.")
U_FRAME_COUNT = (
    "The value is a number of frames of the device run, of the beam in one row and of the field in "
    "the other. The number of frames of the beam must equal that of the run on the CPU and must "
    "not be zero, and the number of frames of the field must equal the number of frames of the "
    "beam of the device run.")
U_FRAME_NOSTEER = (
    "The assertion is that every dataset of the final files of the beam and of the field of the "
    "run with frames is identical to that of the same run with the comb and without the frames, on "
    "the device in one row and on the CPU in the other. Within an undulator of the unaveraged "
    "model the record of the field is at the middle of a substep. A frame of the field is written "
    "from a copy that is propagated back by half a substep, and the record itself is not changed, "
    "so that the result of a run must not depend on its frames.")
U_FRAME_S = (
    "The value is the largest absolute difference of the attribute `sPosition` between a frame of "
    "the beam of the device run and the corresponding frame of the run on the CPU, in meters. The "
    "bound is $10^{-9}$ m.")
U_FRAME_CHART = (
    "The assertion is that every frame of the beam of the device run that has the attribute "
    "`felMethod` names the unaveraged model in it, and that at least one frame has the attribute. "
    "A frame that is taken outside an element with a model of the FEL, as the frame at the start "
    "of the line is, has no such attribute.")
U_FRAME_QUIVER = (
    "The value is the largest absolute mean of the momentum $p_x$ over the particles of a frame, "
    "among the frames of the device run that have the attribute `felMethod`, in eV/$c$. The "
    "oscillation in the undulator is common to the particles of a slice, so that it appears in the "
    "mean of the momentum and not in its spread. Its amplitude in one transverse direction is $a_w "
    "m_e c$, which is $4.3\\times10^5$ eV/$c$ in this undulator. The bound is $10^4$ eV/$c$.")
U_FRAME_MEAN = (
    "The value is the largest absolute difference of the mean of $p_x$ between a frame of the "
    "device run and the corresponding frame of the run on the CPU, over all the frames, divided by "
    "the largest absolute mean of a frame of the run on the CPU. The bound is $10^{-5}$.")
G_U_WINDOW = (
    "The undulator of [](#val-levels-device-unaveraged-steady) is run in a time-dependent window "
    "of 8 slices of 3 wavelengths each. The charge of $1.601\\times10^{-14}$ C is a uniform "
    "current of 2000 A, with 1024 macroparticles in a slice, there is no seed, and the shot noise "
    "is that of `shot_noise_method = \"first_order\"`. The field slips through the window between "
    "the record steps. The runs are a lockstep run with the device in the role of the twin, the "
    "same run on the CPU, and a production run, all at 4 threads, and two further production runs, "
    "one at 4 threads and one at 8.")
U_WINDOW_LEVELS = (
    "The value is one of the nine columns of the lockstep run of the window, defined as in "
    "[](#val-levels-device-unaveraged-steady), and is the largest over the 8 slices and over the "
    "record steps. The bounds are those of the steady state. The column of the ledger is divided "
    "by the sum of the absolute energies of the kicks of a slice in a record step, which can be "
    "small in a window that starts from noise.")
U_WINDOW_PRODUCTION = (
    "The value is the relative difference of the power of the window, which is the sum over the 8 "
    "slices of the last record of the diagnostic file, between the production run on the device "
    "and the run on the CPU. The bound of $5\\times10^{-3}$ is that of the steady state.")
U_TWO_RUNS = (
    "The assertion is that the diagnostic file and the ledger file of the production run at 8 "
    "threads are identical, byte for byte, to those of the production run at 4 threads. The "
    "deposit of the source accumulates in fixed point, and the kernel that sums the term of the "
    "spontaneous emission of the ledger adds in a fixed order without an atomic addition, so that "
    "neither depends on the order in which the threads of the device complete.")
G_U_PAIR_LOSS = (
    "The steady state of [](#val-levels-device-unaveraged-steady) is run on the device as a "
    "production run with the current reduced to $2.99792458\\times10^{-12}$ A, at which the beam "
    "adds no appreciable energy to the field and the seed is acted on by diffraction alone. Each "
    "step of the field on the device applies a pair of single-precision transforms, a forward "
    "transform and its inverse, and the pair removes a small fraction of the energy of the field. "
    "The undulator is run with the unaveraged model, in which the 89 record steps of 60 substeps "
    "apply 5340 pairs, and with the averaged model (`aramis_1seg.bmad`), in which the 89 steps "
    "apply 89 pairs. At setup the program estimates the loss of a pair on a grid of $N$ points in "
    "each direction as $0.17\\times2^{-24}\\times2\\log_2 N$, which is $1.2\\times10^{-7}$ at $N = "
    "64$, and writes the estimate to the stats file as `setup/device_pair_loss`.")
U_PAIR_LOSS = (
    "The value is $(P_0 - P_1)/(P_0 n)$, where $P_0$ and $P_1$ are the powers of the first and of "
    "the last record of the diagnostic file and $n$ is the number of pairs of transforms of the "
    "run, 5340 with the unaveraged model and 89 with the averaged model. The value must lie "
    "between $5\\times10^{-8}$ and $4\\times10^{-7}$.")
U_PAIR_COUNT = (
    "The value is the pair of counts `setup/n_fel_step` and `setup/n_unaveraged_substep` of the "
    "stats file. The first is the number of steps of the field of the run, in which a substep of "
    "the unaveraged model counts as a step, and the second is the number of the substeps among "
    "them. They must equal the numbers that follow from the input, 5340 and 5340 with the "
    "unaveraged model and 89 and 0 with the averaged model.")
U_PAIR_PROJ = (
    "The value is the ratio of the estimate `setup/device_pair_loss` to the loss of a pair that "
    "the same run measures. The rate of the estimate was fitted to the losses measured on four "
    "grids on one computer, and the ratio is therefore required to lie between 0.5 and 2.")
G_U_TWO_PLANES = (
    "The crossed line of `crossed_probe.bmad` is run with the unaveraged model in both of its "
    "undulators. The first is a planar undulator of 0.6 m with 40 periods that deflects in $x$, a "
    "drift of 0.2 m follows, and the second is the same undulator rotated by a quarter turn about "
    "the axis, so that it deflects in $y$. The beam, the seed and the grid are those of the steady "
    "state of [](#val-levels-device-unaveraged-steady), at 4 threads. The field has the two "
    "components $E_x$ and $E_y$, and each transverse component of the momentum of a particle "
    "exchanges energy with the corresponding component of the field. A record step is one period "
    "of 20 substeps, and the run has 80 record steps. The runs are a lockstep run with the device "
    "in the role of the twin, the same run on the CPU, the lockstep run with `run.fp32_mutate = "
    "true`, a production run, a production run with frames and its repetition without them, and a "
    "production run with the current reduced to $2.99792458\\times10^{-12}$ A.")
U_2P_LEVELS = (
    "The value is one of the nine columns of the lockstep run of the crossed line, defined as in "
    "[](#val-levels-device-unaveraged-steady), and is the largest over the 80 record steps. The "
    "column of the field is formed from the norms over both components of the field, and the kicks "
    "of the column of the ledger contain both components. The bounds are those of the steady state "
    "with one component.")
U_2P_GUARD = (
    "The value is the guard of the lockstep run of the crossed line, defined as in "
    "[](#val-levels-device-unaveraged-steady). A record step of this line is one period, so that "
    "the record steps at the ends of an undulator lie within its ramps of two periods "
    "(`run.unaveraged_ramp_periods`), in which the lag advances more slowly than at the full "
    "field. The guard is therefore smaller than that of the steady state. The bound is $10^7$ "
    "ticks.")
U_2P_PRODUCTION = (
    "The value is the relative difference of the power of one component of the final field, $E_x$ "
    "or $E_y$, between the production run on the device and the run on the CPU. The components are "
    "compared separately, because their sum would not show the absence of the weaker one. The "
    "bound of $E_x$ is that of the steady state, $5\\times10^{-3}$. The power of $E_y$ arises in "
    "the second undulator alone and is a small fraction of that of $E_x$. Its bound is 0.1, and "
    "the power of the run on the CPU must be positive, where a component without field on the "
    "device would give the value 1.")
U_2P_FRAMES = (
    "The assertion is that every dataset of the final files of the beam and of the field of the "
    "production run with `run.comb_ds_save = 0.5` and `run.dump_at_comb = true` is identical to "
    "that of the same run with the comb and without the frames. A frame of the field within an "
    "undulator is written from a copy of both components that is propagated back by half a substep "
    "([](#val-levels-device-unaveraged-frames)).")
U_2P_PAIR_LOSS = (
    "The value is $(P_0 - P_1)/(P_0 n)$ for the production run of the crossed line with the "
    "reduced current, where $P_0$ and $P_1$ are the powers of the initial and of the final field, "
    "each summed over both components, and $n$ is the count `setup/n_fel_step` of the run, which "
    "is 1600. The transforms act on each component separately, so that the fraction is that of one "
    "component, and the bounds are those of [](#val-levels-device-pair-loss).")


def unaveraged(args, wd, exe):
    """
    The unaveraged mode on the device (validation.md, val-device-unaveraged).

    The mode resolves the undulator quiver, so a record step is nsub Strang substeps of
    half push, radiation kick with its deposit, half push and the slice's own diffract
    and source add. Three kernels are the mode's own and the rest of the step is the
    kernels the averaged path already had, the four-pass solve above all.

    The instrument judges it the way it judges the averaged path: the device takes the
    twin's role in the unaveraged lockstep, the nine rows land inside recorded ceilings,
    the FP64 stream is byte identical with the twin on against off, and the mutation
    moves the rows the mutation reaches. What the mode's own twin makes the columns mean
    is in check_unaveraged.py: rows 1 to 4 are the quiver chart and are a worst
    per-particle difference, the source column carries the ledger's kick-side term, and
    the field column carries the twin's own record.

    The transform pair's energy loss is measured here rather than inferred, because it
    is what sets these ceilings: a run with no charge leaves the repeated diffract as the
    only thing acting on the field, and what the field then loses is the pair's own
    arithmetic.

    Under the spectral propagator the record step adds the kernel's remainder and the
    ramp on the resident record once a record step, and the sandwich probe holds it:
    the twin's rows, the exit power against the CPU's run, the ledger's closure with the
    pad and the sponge counted on the device, the pulse file's planes and two runs
    identical.
    """
    print("== the unaveraged mode on the device ==")
    latdir = pathlib.Path(args.latdir)
    for f in ("aramis_1seg.bmad", "aramis_1seg_unavg.bmad", "crossed_probe.bmad",
              "spont_probe.bmad"):
        (wd / f).write_bytes((latdir / f).read_bytes())
    (wd / "dvu_cross.bmad").write_text(
        "call, file = crossed_probe.bmad\nuse, CROSSED\nwiggler::*[FEL_METHOD] = unaveraged\n")
    lat = "aramis_1seg_unavg.bmad"
    base = BASE.replace("aramis_1seg.bmad", lat)

    with group("unaveraged-steady", "The unaveraged model in a steady state", G_U_STEADY):
        # 1. Steady lockstep, the device in the twin's role.
        run(args.exe, wd, "dvu_ss.in", base.format(root="dvuss",
            extra=DEV + '  run.fp32_check = "lockstep"\n'))
        s = summary(wd, "dvuss")
        for q in CEIL_U:
            ok(f"unaveraged lockstep steady worst_{q}", f"{s[q]:.3e}",
               f"<= {CEIL_U[q]:.1e}", s[q] <= CEIL_U[q],
               num=s[q], bound=CEIL_U[q], kind="max",
               why=U_LEVELS[q])
        ok("unaveraged lockstep steady guard [ticks]", f"{s['guard']:.3e}",
           f">= {GUARD_FLOOR_U:.0e}", s["guard"] >= GUARD_FLOOR_U,
           num=s["guard"], bound=GUARD_FLOOR_U, kind="min",
           why=U_GUARD)

        # 2. Read-only. The FP64 run here carries neither the device nor the instrument, so
        # what is compared is the CPU's own unaveraged step with the twin beside it and
        # without.
        run(args.exe, wd, "dvu_off.in", base.format(root="dvuoff", extra=""))
        same = (wd / "dvuss.diag.txt").read_bytes() == (wd / "dvuoff.diag.txt").read_bytes()
        ok("unaveraged FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=U_READONLY)
        same = (wd / "dvuss.ledger.txt").read_bytes() == (wd / "dvuoff.ledger.txt").read_bytes()
        ok("unaveraged FP64 ledger byte-identical, device twin on vs off", same, "True", same,
           why=U_READONLY)

        # 3. Falsifiable. The hook coarsens the uploaded lag accumulator by 65536 ticks
        # (9.6e-5 rad) and the residual angle the kick reads, and the rows those reach must
        # move. The transverse rows are not among them: gamma changes only in the kick, so a
        # phase perturbation reaches x and px only at second order.
        run(args.exe, wd, "dvu_mut.in", base.format(root="dvumut",
            extra=DEV + '  run.fp32_check = "lockstep"\n  run.fp32_mutate = T\n'))
        m = summary(wd, "dvumut")
        for q, factor in (("theta", 10), ("phasor", 50), ("field", 20)):
            ok(f"unaveraged mutation moves worst_{q}", f"{m[q]:.3e} vs {s[q]:.3e}",
               f">= {factor}x", m[q] >= factor * s[q],
               num=m[q], bound=factor * s[q], kind="min",
               why=U_MUTATE)

        # 4. The production role, against the CPU's own unaveraged run.
        run(args.exe, wd, "dvu_pr.in", base.format(root="dvupr", extra=DEV))
        pc = diag_power(wd, "dvuoff", 1)
        pd = diag_power(wd, "dvupr", 1)
        rel = abs(pd - pc) / pc
        ok("unaveraged production power vs CPU", f"{rel:.3e}", f"<= {U_E2E_CEIL:.1e}",
           rel <= U_E2E_CEIL,
           num=rel, bound=U_E2E_CEIL, kind="max",
           why=U_PRODUCTION)

    with group("unaveraged-frames", "Frames of an unaveraged run", G_U_FRAMES):
        # 4b. The frame series with the device resident in this mode. The comb's positions
        # are where the resident state comes back to the host, so a frame is written from
        # arrays the device refreshed rather than from stale ones. The chart is the thing to
        # check: a frame taken mid-segment carries the undulator quiver in px, and a
        # statistic that cannot see a common offset would pass with the quiver missing, so
        # the mean is compared and not the spread.
        frame_extra = '  run.comb_ds_save = 0.5\n  run.dump_at_comb = T\n'
        run(args.exe, wd, "dvu_fr.in", base.format(root="dvufr", extra=DEV + frame_extra))
        run(args.exe, wd, "dvu_froff.in", base.format(root="dvufroff", extra=frame_extra))
        fd = sorted(wd.glob("dvufr-[0-9]*.beam.h5"))
        fc = sorted(wd.glob("dvufroff-[0-9]*.beam.h5"))
        ok("unaveraged frames on the device, count against the CPU",
           f"{len(fd)} against {len(fc)}", "equal and nonzero",
           len(fd) == len(fc) and len(fd) > 0,
           num=len(fd), bound=len(fc), kind="equal",
           why=U_FRAME_COUNT)
        ok("unaveraged field frames on the device, count against the CPU",
           f"{len(sorted(wd.glob('dvufr-[0-9]*.wf.h5')))} against {len(fd)}", "equal",
           len(sorted(wd.glob("dvufr-[0-9]*.wf.h5"))) == len(fd),
           num=len(sorted(wd.glob("dvufr-[0-9]*.wf.h5"))), bound=len(fd), kind="equal",
           why=U_FRAME_COUNT)

        # The frames steer nothing. Inside the unaveraged segment the frame carries the
        # plane's field where the record holds the substep's midpoint field, so the writer
        # diffracts, and it does so on a copy: the same run with the same comb and no frames
        # ends in the same beam and field to the bit, on the device and on the CPU.
        comb_only = '  run.comb_ds_save = 0.5\n'
        run(args.exe, wd, "dvu_frnf.in", base.format(root="dvufrnf", extra=DEV + comb_only))
        run(args.exe, wd, "dvu_froffnf.in", base.format(root="dvufroffnf", extra=comb_only))
        for tag, a, b in (("device", "dvufr", "dvufrnf"), ("CPU", "dvufroff", "dvufroffnf")):
            same = all(dumps_identical(wd / f"{a}-final.{k}.h5", wd / f"{b}-final.{k}.h5")
                       for k in ("beam", "wf"))
            ok(f"unaveraged frames on against off, final beam and field identical ({tag})",
               same, "True", same,
               why=U_FRAME_NOSTEER)

        if fd and len(fd) == len(fc):
            def read(path):
                with h5py.File(path) as h:
                    it = list(h["data"])[0]
                    m = h["lucifer/frame"].attrs.get("felMethod")
                    m = np.ravel(m)[0] if m is not None else None
                    if isinstance(m, bytes):
                        m = m.decode()
                    return (float(np.ravel(h["lucifer/frame"].attrs["sPosition"])[0]), m,
                            float(np.mean(h[f"data/{it}/particles/electron/momentum/x"])))

            d = [read(f) for f in fd]
            c = [read(f) for f in fc]
            sdev = max(abs(a[0] - b[0]) for a, b in zip(d, c))
            ok("unaveraged frames on the device land at the CPU's own s", f"{sdev:.3e}",
               "<= 1e-9", sdev <= 1e-9,
               num=sdev, bound=1e-9, kind="max",
               why=U_FRAME_S)

            # A frame taken outside an FEL element carries no felMethod, which the frame at
            # the line's start is. Inside one, this mode's frames must name the chart they
            # hold, since the averaged physics and the Bmad seam read the two differently.
            inside = [a for a in d if a[1] is not None]
            m = sorted({a[1].lower() for a in inside})
            ok("unaveraged frames on the device name the chart they hold",
               f"{m} over {len(inside)} of {len(d)} frames", "['unaveraged'], some inside",
               m == ["unaveraged"] and len(inside) > 0,
               why=U_FRAME_CHART)

            # The quiver is a common offset of order aw/gamma, so the mean carries it and an
            # rms does not. It reaches 1e5 eV/c mid-segment against 1e2 in the averaged chart.
            quiver = max(abs(a[2]) for a in inside) if inside else 0.0
            ok("unaveraged frames on the device carry the quiver in px", f"{quiver:.3e}",
               "> 1e4", quiver > 1e4,
               num=quiver, bound=1e4, kind="min",
               why=U_FRAME_QUIVER)
            scale = max(max(abs(b[2]) for b in c), 1e-300)
            rel = max(abs(a[2] - b[2]) for a, b in zip(d, c)) / scale
            ok("unaveraged frame px mean, device against CPU", f"{rel:.3e}",
               f"<= {U_FRAME_CEIL:.1e}", rel <= U_FRAME_CEIL,
               num=rel, bound=U_FRAME_CEIL, kind="max",
               why=U_FRAME_MEAN)

    with group("unaveraged-window", "The unaveraged model on the time-dependent window", G_U_WINDOW):
        # 5. A time-dependent window: slippage rotates the resident record between record
        # steps and the ledger's banked terms cross the seam every record step.
        run(args.exe, wd, "dvu_td.in", base.format(root="dvutd",
            extra=DEV + TD_EXTRA + '  run.fp32_check = "lockstep"\n'))
        t = summary(wd, "dvutd")
        for q in CEIL_U:
            ok(f"unaveraged lockstep TD worst_{q}", f"{t[q]:.3e}",
               f"<= {CEIL_U[q]:.1e}", t[q] <= CEIL_U[q],
               num=t[q], bound=CEIL_U[q], kind="max",
               why=U_WINDOW_LEVELS)
        run(args.exe, wd, "dvu_tdoff.in", base.format(root="dvutdoff", extra=TD_EXTRA))
        same = (wd / "dvutd.diag.txt").read_bytes() == (wd / "dvutdoff.diag.txt").read_bytes()
        ok("unaveraged TD FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=U_READONLY)
        run(args.exe, wd, "dvu_tdpr.in", base.format(root="dvutdpr", extra=DEV + TD_EXTRA))
        pc = diag_power(wd, "dvutdoff", 8)
        pd = diag_power(wd, "dvutdpr", 8)
        rel = abs(pd - pc) / pc
        ok("unaveraged production TD window power vs CPU", f"{rel:.3e}",
           f"<= {U_E2E_CEIL:.1e}", rel <= U_E2E_CEIL,
           num=rel, bound=U_E2E_CEIL, kind="max",
           why=U_WINDOW_PRODUCTION)

        # 6. Two device runs of one unaveraged input file agree bit for bit. The deposit
        # accumulates in fixed point and the ledger's spontaneous term reduces without an
        # atomic, so no arrival order reaches either.
        run(args.exe, wd, "dvu_r1.in", base.format(root="dvur1", extra=DEV + TD_EXTRA))
        run(args.exe, wd, "dvu_r2.in", base.format(root="dvur2", extra=DEV + TD_EXTRA),
            threads="8")
        same = ((wd / "dvur1.diag.txt").read_bytes() == (wd / "dvur2.diag.txt").read_bytes()
                and (wd / "dvur1.ledger.txt").read_bytes() == (wd / "dvur2.ledger.txt").read_bytes())
        ok("two unaveraged device runs, diag and ledger identical", same, "True", same,
           why=U_TWO_RUNS)

    with group("pair-loss", "The energy lost in a pair of single-precision transforms", G_U_PAIR_LOSS):
        # 7. The transform pair's own energy loss, with no charge to feed the field. The
        # CPU's FP64 pair holds the energy to 1.6e-12 over the same 5340 applications. The
        # setup counts the pairs and projects the loss from the recorded rate, and the count
        # must be the input file's and the projection must sit near what the run measured.
        for root, extra, npair, nsub in (("dvu_darku", DEV, 89 * 60, 89 * 60),
                                         ("dvu_darka", DEV, 89, 0)):
            text = base.format(root=root, extra=extra)
            if root.endswith("a"):
                text = text.replace(lat, "aramis_1seg.bmad")
            r = run(args.exe, wd, f"{root}.in",
                    text.replace("beam.current = 3000", "beam.current = 2.99792458e-12"))
            p0 = diag_power(wd, root, 1)
            rows = [l.split() for l in (wd / f"{root}.diag.txt").read_text().splitlines()
                    if not l.startswith("#")]
            loss = (float(rows[0][2]) - p0) / float(rows[0][2]) / npair
            mode = "unaveraged" if root.endswith("u") else "averaged"
            good = PAIR_LOSS[0] <= loss <= PAIR_LOSS[1]
            ok(f"FP32 transform pair energy loss, {mode} input file", f"{loss:.3e} a pair",
               f"in [{PAIR_LOSS[0]:.0e}, {PAIR_LOSS[1]:.0e}]", good,
               num=loss, bound=list(PAIR_LOSS), kind="range",
               why=U_PAIR_LOSS)
            s = scalars(wd / f"{root}.stats.h5", "setup")
            counts = (s["n_fel_step"], s["n_unaveraged_substep"])
            ok(f"setup counts the transform pairs, {mode} input file", counts, f"== {(npair, nsub)}",
               counts == (npair, nsub),
               num=counts, bound=[npair, nsub], kind="equal",
               why=U_PAIR_COUNT)
            ratio = s["device_pair_loss"] / loss
            ok(f"setup's projection over measured loss, {mode} input file", f"{ratio:.3f}",
               f"in [{PROJ_BAND[0]}, {PROJ_BAND[1]}]", PROJ_BAND[0] <= ratio <= PROJ_BAND[1],
               num=ratio, bound=list(PROJ_BAND), kind="range",
               why=U_PAIR_PROJ)

    with group("unaveraged-two-planes", "The unaveraged model with two polarizations", G_U_TWO_PLANES):
        # 8. Two live polarizations. The mode needs no polarization vector: the two real
        # kinetic momenta work against and deposit into their own field components, so the
        # device's kick reads both planes and fills both source planes, and each plane meets
        # the diffraction with its own source. The crossed line is the input file for it, an x set
        # then a y set, so both planes carry power by the end.
        xb = base.replace('lattice = "' + lat + '"', 'lattice = "dvu_cross.bmad"')

        run(args.exe, wd, "dvu_2p.in", xb.format(root="dvu2p",
            extra=DEV + '  run.fp32_check = "lockstep"\n'))
        t = summary(wd, "dvu2p")
        for q in CEIL_U:
            ok(f"two-plane unaveraged lockstep worst_{q}", f"{t[q]:.3e}", f"<= {CEIL_U[q]:.1e}",
               t[q] <= CEIL_U[q],
               num=t[q], bound=CEIL_U[q], kind="max",
               why=U_2P_LEVELS)
        ok("two-plane unaveraged lockstep guard [ticks]", f"{t['guard']:.3e}",
           f">= {GUARD_FLOOR_2P:.0e}", t["guard"] >= GUARD_FLOOR_2P,
           num=t["guard"], bound=GUARD_FLOOR_2P, kind="min",
           why=U_2P_GUARD)

        run(args.exe, wd, "dvu_2poff.in", xb.format(root="dvu2poff", extra=""))
        same = (wd / "dvu2p.diag.txt").read_bytes() == (wd / "dvu2poff.diag.txt").read_bytes()
        ok("two-plane unaveraged FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=U_READONLY)
        same = (wd / "dvu2p.ledger.txt").read_bytes() == (wd / "dvu2poff.ledger.txt").read_bytes()
        ok("two-plane unaveraged FP64 ledger byte-identical, device twin on vs off", same, "True", same,
           why=U_READONLY)

        run(args.exe, wd, "dvu_2pm.in", xb.format(root="dvu2pm",
            extra=DEV + '  run.fp32_check = "lockstep"\n  run.fp32_mutate = T\n'))
        m = summary(wd, "dvu2pm")
        for q, factor in (("theta", 10), ("phasor", 50), ("field", 20)):
            ok(f"two-plane unaveraged mutation moves worst_{q}", f"{m[q]:.3e} vs {t[q]:.3e}",
               f">= {factor}x", m[q] >= factor * t[q],
               num=m[q], bound=factor * t[q], kind="min",
               why=U_MUTATE)

        # The production role. Each plane is compared against its own CPU power, since a
        # total would hide a plane that went dark. A propagator that asks for a member the
        # kernel buffer does not hold leaves its plane dark while the first plane and the
        # total stay close to the CPU's. The y plane of this line is the afterburner's
        # transfer and carries 1.3e-4 of the x plane. Its own relative agreement, 3.0e-2, is
        # what single precision does to a weak coherent transfer, where a plane that went
        # dark would read 1.
        run(args.exe, wd, "dvu_2ppr.in", xb.format(root="dvu2ppr", extra=DEV))
        for comp, ceil in (("x", U_E2E_CEIL), ("y", 1.0e-1)):
            pc = tp.dump_power(wd, "dvu2poff-final.wf.h5", comp)
            pd = tp.dump_power(wd, "dvu2ppr-final.wf.h5", comp)
            rel = abs(pd - pc) / max(pc, 1e-300)
            ok(f"two-plane unaveraged production power {comp} vs CPU", f"{rel:.3e}",
               f"<= {ceil:.1e}", pc > 0 and rel <= ceil,
               num=rel, bound=ceil, kind="max",
               why=U_2P_PRODUCTION)

        # And with both planes: frames inside the segment carry both planes back onto the
        # plane, on a copy, and the run with frames ends where the run without them does.
        run(args.exe, wd, "dvu_2pfr.in", xb.format(root="dvu2pfr",
            extra=DEV + '  run.comb_ds_save = 0.5\n  run.dump_at_comb = T\n'))
        run(args.exe, wd, "dvu_2pfrnf.in", xb.format(root="dvu2pfrnf",
            extra=DEV + '  run.comb_ds_save = 0.5\n'))
        same = all(dumps_identical(wd / f"dvu2pfr-final.{k}.h5", wd / f"dvu2pfrnf-final.{k}.h5")
                   for k in ("beam", "wf"))
        ok("two-plane unaveraged frames on against off, final beam and field identical (device)",
           same, "True", same,
           why=U_2P_FRAMES)

        # The transform pair's loss on two planes, with no charge to feed either. The loss is
        # each plane's own, so the pair costs the set the same fraction it costs one plane,
        # and the band is the one section 7 holds.
        r = run(args.exe, wd, "dvu_d2.in",
                xb.format(root="dvud2", extra=DEV + "  run.write_initial = T\n").replace(
                    "beam.current = 3000", "beam.current = 2.99792458e-12"))
        p0 = sum(tp.dump_power(wd, "dvud2-initial.wf.h5", c) for c in ("x", "y"))
        p1 = sum(tp.dump_power(wd, "dvud2-final.wf.h5", c) for c in ("x", "y"))
        npair = scalars(wd / "dvud2.stats.h5", "setup")["n_fel_step"]   # this line's own count, not the steady input file's
        loss = (p0 - p1) / p0 / npair
        good = PAIR_LOSS[0] <= loss <= PAIR_LOSS[1]
        ok("FP32 transform pair energy loss, two-plane input file", f"{loss:.3e} a pair",
           f"in [{PAIR_LOSS[0]:.0e}, {PAIR_LOSS[1]:.0e}]", good,
           num=loss, bound=list(PAIR_LOSS), kind="range",
           why=U_2P_PAIR_LOSS)

    # 9. The spectral propagator with the mode, on the sandwich probe of check_unaveraged.py:
    # an averaged segment, a pipe, an unaveraged segment, a pipe and an averaged segment
    # over 8 slices of one wavelength. The device's unaveraged record step runs the CPU's
    # form, the substeps and then the kernel's remainder and the ramp once a record step
    # on the resident record (fel_unavg_step, docs/spectral-field.md). The twin's rows are
    # read after the substeps, where the unaveraged twin reads them, since its record is
    # rebuilt from FP64 each record step. The rows sit at the sandwich's own levels under
    # either propagator, the source row at 3.5e-2 since the probe's short unaveraged
    # segment turns over little energy a record step, and the guard at 2.7e6 ticks.
    with group("unaveraged-spectral", "The unaveraged model under the spectral propagator", G_U_SPECTRAL):
        unavg_spectral(args, wd, exe)

    # 10. The handedness the mode selects, on the device. A helical element radiates one
    # circular polarization and couples to it, and which one is the electron's own. A
    # total power cannot tell the two apart, so the control is seeded:
    # a cold beam driven by a uniform seed as the scalar envelope and as each circular
    # pair of the same total intensity, and the rms energy modulation says which pair the
    # device couples to. The rows compare the device's runs with one another, and the CPU's
    # control is check_two_polarization's.
    with group("handedness", "The circular polarization to which a helical undulator couples", G_U_HANDEDNESS):
        unavg_handedness(args, wd, exe)


# The sandwich probe's own ceilings under the propagator, on the device: three times the
# CPU twin's recorded levels on the same input file under the propagator
# (check_unaveraged.py, docs/generated/validation-measured.md,
# val-levels-unaveraged-spectral), the rule the other device
# ceilings follow, over both builds. The CPU twin reads the transverse pair at 9.3e-7, the
# momentum pair at 5.9e-6, pz 1.9e-5, theta 3.6e-6, the phasor 6.7e-8, the ledger row
# 8.3e-2 and the field 7.7e-6, its field row after the remainder pass where the device's
# is read after the substeps. The ledger row and the guard are the probe's and not the
# mode's: on this dark-start window a slice can turn over almost nothing. The ledger on
# the device closes at 3.7e-4 of the turnover under the propagator and at 4.2e-4 under
# the slice propagator, the FP32 transform pairs' own loss (validation.md,
# val-device-unaveraged). The CPU's closure on this line is the row of check_unaveraged.py
# (val-levels-unaveraged-spectral).
USP_CEIL = {"x": 2.8e-6, "px": 1.8e-5, "y": 2.8e-6, "py": 1.8e-5, "pz": 5.7e-5,
            "theta": 1.1e-5, "phasor": 2.1e-7, "source": 2.5e-1, "field": 2.4e-5}
USP_GUARD_FLOOR = 9e5
USP_LEDGER_CEIL = 1.1e-3

USAND = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "unavg_sandwich.bmad"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 512
  beam.bunch_charge = 8.0e-15
  beam.z_distribution = "GRID"
  beam.z_min = -4e-10
  beam.z_max = 4e-10
  beam.sig_pz = 8.8045e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beamlet_size = 8
  seed_power = 1e4
  seed_waist_size = 30e-6
  grid_n_pts = 64
  grid_half_width = 2e-4
  window_length = 8e-10
  n_wavelength = 1
  shot_noise = T
  shot_noise_method = "first_order"
  beam.beamlet_min_electrons = 0
  ran_seed = 999
  write_diag = T
  field.propagator = "spectral"
  field.n_wavelength = 1
{extra}&end
"""


def ledger_closure(wd, root):
    """The unaveraged ledger's closure, max |d(E_beam + U_field + U_escaped - U_spont +
    E_rad)| over the energy the record steps turned over, as check_unaveraged.py reads it."""
    led = np.loadtxt(wd / f"{root}.ledger.txt")
    etot = led[:, 1] + led[:, 2] + led[:, 4] - led[:, 5] + led[:, 6]
    turn = np.abs(np.diff(led[:, 2])).sum() + abs(led[-1, 4]) + abs(led[-1, 5]) + abs(led[-1, 6])
    return float(np.abs(etot - etot[0]).max() / max(turn, 1e-300))


G_U_SPECTRAL = (
    "The line of `unavg_sandwich.bmad` consists of an undulator of the averaged model, a drift of "
    "0.21 m, an undulator of the unaveraged model, the same drift and a second undulator of the "
    "averaged model. Each undulator is helical and 0.6 m long with 40 periods, and a record step "
    "is one period. The line is run in a time-dependent window of 8 slices of one wavelength with "
    "a charge of 8 fC, which is a current of 2998 A, 512 macroparticles in a slice, a seed of 10 "
    "kW and shot noise, under `field.propagator = \"spectral\"` with `field.n_wavelength = 1` "
    "([](#spectral-unaveraged)), at 8 threads. In the unaveraged undulator the 20 substeps of a "
    "record step diffract each slice at $k_0$, and the remainder of the kernel and the ramp are "
    "applied once in a record step to the window and its pad. The runs are a lockstep run with the "
    "device in the role of the twin, the lockstep run with `run.fp32_mutate = true`, the same run "
    "on the CPU, a production run, and the production run repeated at 4 threads. The file "
    "`<out_root>.fp32.txt` of a lockstep run contains the 120 record steps of the three "
    "undulators, and in the 80 rows of the averaged undulators the device has the role of the twin "
    "of the averaged model ([](#val-levels-device-steady)). Each of the nine lockstep values of "
    "this part is the largest of a column over all 120 rows. In a production run the energy of the "
    "pad and the energy that the absorbing layer removes are formed from the field that the device "
    "holds, except at the last record step of the unaveraged undulator, where the host applies the "
    "remainder and the slip.")
U_SP_LEVELS = (
    "The value is one of the nine columns of the lockstep run of this part. In the 40 rows of the "
    "unaveraged undulator the columns are those of [](#val-levels-device-unaveraged-steady), "
    "formed after the substeps and before the pass of the remainder of the kernel, and in the "
    "other rows they are those of [](#val-levels-device-steady). Each bound is three times the "
    "level first measured for the twin of the CPU on the same line "
    "([](#val-levels-unaveraged-spectral)). The divisor of the column of the ledger, the sum of "
    "the absolute energies of the kicks of a slice in a record step, can be almost zero in a "
    "window that starts from noise.")
U_SP_GUARD = (
    "The value is the smallest guard over the 120 rows of the lockstep run, in ticks of "
    "$2\\pi/2^{32}$ rad. In the rows of the unaveraged undulator the guard is that of "
    "[](#val-levels-device-unaveraged-steady), and in the rows of the averaged undulators it is "
    "that of [](#val-levels-device-steady). The bound is $9\\times10^5$ ticks.")
U_SP_MUTATE = (
    "The value is the column of the phase, of the phasor or of the field of the lockstep run of "
    "this part with `run.fp32_mutate = true`, the largest over all 120 rows. It must reach a "
    "multiple of the level of the run without the mutation, which is 10 for the phase, 50 for the "
    "phasor and 20 for the field. The mutation of the unaveraged model is described in "
    "[](#val-levels-device-unaveraged-steady).")
U_SP_PRODUCTION = (
    "The value is the relative difference of the power of the window, which is the sum over the 8 "
    "slices of the last record of the diagnostic file, between the production run on the device "
    "and the run on the CPU, both under the spectral propagator. The bound of $5\\times10^{-3}$ is "
    "that of [](#val-levels-device-unaveraged-steady).")
U_SP_LEDGER = (
    "The value is the largest deviation of the sum of Eq. [](#eq-ledger) from its value in the "
    "first row of the ledger file of the production run, divided by the turnover, which is the sum "
    "of the absolute changes of $U$ between successive rows and of the final "
    "$|U_{\\mathrm{esc}}|$, $|U_{\\mathrm{sp}}|$ and $|E_{\\mathrm{rad}}|$. Under the spectral "
    "propagator $U$ includes the energy of the pad and $U_{\\mathrm{esc}}$ is the energy that the "
    "absorbing layer has removed ([](#sec-ledger)). The pairs of single-precision transforms "
    "remove energy that no term of the ledger contains ([](#val-levels-device-pair-loss)), so that "
    "the sum is not conserved to rounding as on the CPU. The bound is $1.1\\times10^{-3}$.")
U_SP_PLANES = (
    "The value is the number of planes of the dataset `data/1/meshes/electricField/x` of the pulse "
    "file `<out_root>-pulse.wf.h5` of the production run. It must equal the number of planes of "
    "the file of the run on the CPU, and it must exceed 8, the number of slices of the window, as "
    "it does where the file contains planes of the field that has left the window.")
U_SP_TWO_RUNS = (
    "The value is the number of datasets of the stats file of the production run at 8 threads "
    "whose bytes differ from those of the dataset of the same name of the production run at 4 "
    "threads. All the datasets are compared but those of the groups `params` and `timing` and the "
    "datasets `meta/input_echo` and `meta/timestamp`. The number must be zero, and the file must "
    "contain at least one dataset. A dataset that only the file of the run at 4 threads contains "
    "is not counted.")


def unavg_spectral(args, wd, exe):
    """The unaveraged mode under the spectral propagator on the device, on the sandwich."""
    print("--- the spectral propagator with the unaveraged mode, on the device:")
    (wd / "unavg_sandwich.bmad").write_bytes((pathlib.Path(args.latdir) / "unavg_sandwich.bmad").read_bytes())

    # The lockstep rows, the device in the twin's role, and the mutation.
    run(exe, wd, "dvus_ss.in", USAND.format(root="dvusss", extra=DEV + '  run.fp32_check = "lockstep"\n'), threads="8")
    s = summary(wd, "dvusss")
    for q in USP_CEIL:
        ceil = USP_CEIL[q]
        ok(f"unaveraged spectral lockstep worst_{q}", f"{s[q]:.3e}", f"<= {ceil:.1e}", s[q] <= ceil,
           num=s[q], bound=ceil, kind="max",
           why=U_SP_LEVELS)
    ok("unaveraged spectral lockstep guard [ticks]", f"{s['guard']:.3e}", f">= {USP_GUARD_FLOOR:.0e}",
       s["guard"] >= USP_GUARD_FLOOR, num=s["guard"], bound=USP_GUARD_FLOOR, kind="min",
       why=U_SP_GUARD)
    run(exe, wd, "dvus_mut.in", USAND.format(root="dvusmut",
        extra=DEV + '  run.fp32_check = "lockstep"\n  run.fp32_mutate = T\n'), threads="8")
    m = summary(wd, "dvusmut")
    for q, factor in (("theta", 10), ("phasor", 50), ("field", 20)):
        ok(f"unaveraged spectral mutation moves worst_{q}", f"{m[q]:.3e} vs {s[q]:.3e}", f">= {factor}x",
           m[q] >= factor * s[q], num=m[q], bound=factor * s[q], kind="min",
           why=U_SP_MUTATE)

    # Read-only, against the CPU's own unaveraged spectral run.
    run(exe, wd, "dvus_off.in", USAND.format(root="dvusoff", extra=""), threads="8")
    same = (wd / "dvusss.diag.txt").read_bytes() == (wd / "dvusoff.diag.txt").read_bytes()
    ok("unaveraged spectral FP64 diag byte-identical, device twin on vs off", same, "True", same,
       why=U_READONLY)
    same = (wd / "dvusss.ledger.txt").read_bytes() == (wd / "dvusoff.ledger.txt").read_bytes()
    ok("unaveraged spectral FP64 ledger byte-identical, device twin on vs off", same, "True", same,
       why=U_READONLY)

    # The production role: the exit power against the CPU's unaveraged spectral run, the
    # ledger's closure with the pad and the sponge counted on the device, and the pulse
    # file holding the CPU's planes.
    run(exe, wd, "dvus_pr.in", USAND.format(root="dvuspr", extra=DEV), threads="8")
    pc = diag_power(wd, "dvusoff", 8)
    pd = diag_power(wd, "dvuspr", 8)
    rel = abs(pd - pc) / pc
    ok("unaveraged spectral production exit power vs CPU", f"{rel:.3e}", f"<= {U_E2E_CEIL:.1e}",
       rel <= U_E2E_CEIL, num=rel, bound=U_E2E_CEIL, kind="max",
       why=U_SP_PRODUCTION)
    c = ledger_closure(wd, "dvuspr")
    ok("unaveraged spectral ledger on the device, closure over the turnover", f"{c:.3e}",
       f"<= {USP_LEDGER_CEIL:.1e}", c <= USP_LEDGER_CEIL, num=c, bound=USP_LEDGER_CEIL, kind="max",
       why=U_SP_LEDGER)
    planes = {}
    for key, root in (("cpu", "dvusoff"), ("dev", "dvuspr")):
        with h5py.File(wd / f"{root}-pulse.wf.h5") as h5:
            planes[key] = int(h5["data/1/meshes/electricField/x"].shape[0])
    ok("unaveraged spectral pulse planes, device against CPU", f"{planes['dev']} against {planes['cpu']}",
       "equal", planes["dev"] == planes["cpu"] and planes["dev"] > 8,
       num=planes["dev"], bound=planes["cpu"], kind="equal",
       why=U_SP_PLANES)

    # Two device runs of the input file, every array of the statistics file, at 4
    # threads against 8.
    run(exe, wd, "dvus_r2.in", USAND.format(root="dvusr2", extra=DEV), threads="4")
    a = stats_arrays(wd / "dvuspr.stats.h5")
    b = stats_arrays(wd / "dvusr2.stats.h5")
    diff = [k for k in a if a[k] != b.get(k)]
    ok("two unaveraged spectral device runs, every stats array identical", f"{len(diff)} of {len(a)} differ",
       "0", len(diff) == 0 and len(a) > 0, num=len(diff), bound=0, kind="equal",
       why=U_SP_TWO_RUNS)


G_U_HANDEDNESS = (
    "The helical undulator of `spont_probe.bmad`, 0.6 m long with 40 periods, is run with the "
    "unaveraged model in a steady state of one slice. The beam has a current of 3 A and a relative "
    "momentum spread of $10^{-12}$, and the seed has a power of 1 GW and a waist of 1 cm, which "
    "makes it uniform over the grid. A first run with `load_only = true` writes the beam and the "
    "field of the seed. Three production runs on the device then start from that beam with "
    "`load_mode = \"keep\"` and from one of three fields of the same intensity: the scalar "
    "envelope, and the fields of two components $(1, +i)/\\sqrt2$ and $(1, -i)/\\sqrt2$ times that "
    "envelope, which are the two circular polarizations. The rms energy spread at the exit is the "
    "modulation of the beam by the seed, and it distinguishes the two circular polarizations, "
    "which a total power does not. Both rows compare device runs with one another, and the same "
    "runs on the CPU are recorded in [](#val-levels-two-polarization-helical).")
U_HAND_PLUS = (
    "The value is the relative difference between the rms energy spread at the exit of the device "
    "run that is driven by the pair $(1, +i)/\\sqrt2$ and that of the device run that is driven by "
    "the scalar envelope, both read from the last record of the diagnostic file. The pair that "
    "rotates with the electron must drive the beam as the scalar envelope does. The bound is "
    "$10^{-5}$, where that of the same comparison on the CPU is $10^{-6}$.")
U_HAND_MINUS = (
    "The value is the ratio of the rms energy spread at the exit of the device run that is driven "
    "by the pair $(1, -i)/\\sqrt2$ to that of the device run that is driven by the scalar "
    "envelope. The pair that rotates against the electron acts on it at the beat of the two "
    "rotations, which averages to zero over whole periods, and the unaveraged model retains a "
    "remainder from the ramps at the ends of the undulator. The bound is $10^{-2}$, which is that "
    "of the same comparison on the CPU.")


def unavg_handedness(args, wd, exe):
    """The seeded handedness control of check_two_polarization, run on the device."""
    (wd / "dvu_hel.bmad").write_text(
        "call, file = spont_probe.bmad\nwiggler::*[FEL_METHOD] = unaveraged\n")
    cold = tp.ss(tp.NML).replace("seed_waist_size = 30e-6", "seed_waist_size = 1e-2").replace(
        "seed_power = 1e4", "seed_power = 1e9").replace(
        "beam.sig_pz = 8.804506566858e-05", "beam.sig_pz = 1e-12").replace(
        "beam.current = 3000", "beam.current = 3")
    run(args.exe, wd, "dvh_src.in", cold.format(lat="dvu_hel.bmad", root="dvhsrc",
        extra="  write_initial = T\n  load_only = T\n"))

    def circular(src, dst, sign):
        shutil.copy(wd / src, wd / dst)
        with h5py.File(wd / dst, "r+") as h5:
            m = h5["data"][sorted(h5["data"])[0]]["meshes/electricField"]
            x = m["x"][...] / np.sqrt(2.0)
            m["x"][...] = x
            y = m.create_dataset("y", data=sign * 1j * x)
            for k, v in m["x"].attrs.items():
                y.attrs[k] = v

    circular("dvhsrc-initial.wf.h5", "dvh_plus.wf.h5", +1)
    circular("dvhsrc-initial.wf.h5", "dvh_minus.wf.h5", -1)
    sig = {}
    for tag, ff in (("scalar", "dvhsrc-initial.wf.h5"), ("plus", "dvh_plus.wf.h5"),
                    ("minus", "dvh_minus.wf.h5")):
        run(args.exe, wd, f"dvh_{tag}.in", cold.format(lat="dvu_hel.bmad", root=f"dvh{tag}",
            extra=f'  beam.file = "dvhsrc-initial.beam.h5"\n  field.file = "{ff}"\n'
                  '  load_mode = "keep"\n' + DEV))
        sig[tag] = float(tp.diag(wd, f"dvh{tag}")[-1, 0, 7])
    rel = abs(sig["plus"] - sig["scalar"]) / sig["scalar"]
    ok("handedness on the device: (1, +i) reproduces the scalar seed's energy modulation",
       f"{rel:.3e} [{sig['plus']:.4f} vs {sig['scalar']:.4f} eV]", "<= 1.0e-5", rel <= 1.0e-5,
       num=rel, bound=1.0e-5, kind="max",
       why=U_HAND_PLUS)
    rel = sig["minus"] / sig["scalar"]
    ok("handedness on the device: (1, -i) leaves the beam unmodulated",
       f"{rel:.3e} [{sig['minus']:.3e} eV]", "<= 1.0e-2", rel <= 1.0e-2,
       num=rel, bound=1.0e-2, kind="max",
       why=U_HAND_MINUS)

G_SOURCE_FILTER = (
    "The time-dependent window of [](#val-levels-device-window) is run on a transverse grid of 256 "
    "points with `run.source_filter` on ([](#sec-source-filter)), on the device and on the CPU, "
    "and on the device with the filter off. The largest angle of the grid is 32 $\\mu$rad at 256 "
    "points and 7.9 $\\mu$rad at the 64 points of the other parts, so that the finer grid contains "
    "more of the emission at wide angles which the filter removes. The CPU multiplies the "
    "transform of the source by the filter inside the transform pair of the field solve. The "
    "device adds the source to the field in real space in the last pass of its solve, and it "
    "therefore filters the source in four passes of its own before the solve. A fourth run, on "
    "the grid of 64 points, requests `run.source_filter_mutate` with the device.")
W_SF_POWER = (
    "The value is the relative difference of the power of the window at the last record of the "
    "diagnostic file, summed over the 8 slices, between the run on the device and the run on the "
    "CPU, both with the filter on. The bound is $10^{-3}$.")
W_SF_REMOVES = (
    "The value is the ratio of the power of the window at the last record in the run on the "
    "device with the filter off to that in the run on the device with the filter on. A filter "
    "without effect on the device would give a ratio of one, and the check requires 1.5.")
W_SF_MUTATE = (
    "The assertion is that a run with the device, `run.source_filter = true` and "
    "`run.source_filter_mutate = true` ends with a nonzero status and a message that contains "
    "`DOES NOT COVER SOURCE_FILTER_MUTATE`. That key exists for the check of the filter on the "
    "CPU ([](#val-levels-source-filter)), and `fel_setup_mod` refuses it with the device.")


def source_filter(args, wd, exe):
    """
    The source filter on the device (manual sec-source-filter).

    The CPU adds the filtered source inside the field's own transform pair. The device's
    fused solve adds the source in real space in its last pass, so the source is filtered
    in place first by four passes of its own and the solve is left untouched. The two
    reach the same quantity by a different route, and this check compares them. The
    transcription itself is checked against Genesis4 on the CPU
    (check_source_filter.py), which the device cannot join: Genesis4's reference chain is
    a 255-point grid and the Metal solver takes powers of two.

    The mutation hook is the CPU check's own, so the device refuses it rather than
    carrying a second wrong solve.
    """
    # A 256-point grid rather than the 64 the rest of this file uses. The filter removes
    # emission at angles the grid carries beyond the edge, and a coarse grid carries
    # almost none. At 6.3 um cells the Nyquist angle is 7.9 urad against an edge near 3,
    # so there is nothing to remove, and the check could not see a filter that did nothing.
    nslice = 8
    for root, filt, extra in (("dev_sf", "  source_filter = T\n", DEV),
                              ("dev_sfoff", "  source_filter = F\n", DEV),
                              ("cpu_sf", "  source_filter = T\n", "")):
        text = BASE.format(root=root, extra=extra + TD_EXTRA + filt)
        run(args.exe, wd, f"{root}.in", text.replace("grid_n_pts = 64", "grid_n_pts = 256"))

    pd = diag_power(wd, "dev_sf", nslice)
    pc = diag_power(wd, "cpu_sf", nslice)
    pn = diag_power(wd, "dev_sfoff", nslice)
    ok("source filter, device vs CPU window power", f"{abs(pd - pc) / pc:.3e}",
       f"<= {SF_E2E_CEIL:.1e}", abs(pd - pc) / pc <= SF_E2E_CEIL,
       num=abs(pd - pc) / pc, bound=SF_E2E_CEIL, kind="max", why=W_SF_POWER)
    ok("source filter on the device removes wide-angle power", f"{pn / pd:.2f}x", "> 1.5",
       pn / pd > 1.5,
       num=pn / pd, bound=1.5, kind="min", why=W_SF_REMOVES)

    r = run(args.exe, wd, "dev_sfm.in",
            BASE.format(root="dev_sfm", extra=DEV + TD_EXTRA +
                        "  source_filter = T\n  source_filter_mutate = T\n"),
            expect_fail=True)  # refused before the grid matters
    refused = r.returncode != 0 and "DOES NOT COVER SOURCE_FILTER_MUTATE" in r.stdout
    ok("refused: source_filter_mutate on the device", refused, "True", refused,
       why=W_SF_MUTATE)


G_HARMONICS = (
    "The lattice is a planar undulator of 1.98 m with a period of 15 mm and an rms undulator "
    "parameter of 0.84853, traversed in 44 steps of three periods, and the field set has the "
    "members 1 and 3. A steady state of 3000 A with 8192 macroparticles and a seed of 1 GW bunches "
    "the beam over that length, so that its bunching at the third harmonic is far above rounding. "
    "The run is made five times: in lockstep with the device in the role of the twin, with "
    "neither the device nor the twin, with `run.fp32_mutate = true`, in the freerun mode, and "
    "with the device and no twin. A sixth run, on the device, tracks the beam at the exit of the "
    "run on the CPU for one step of three periods from the final field of that run with its "
    "values set to zero.")
G_HARMONICS_WINDOW = (
    "The planar undulator of [](#val-levels-device-harmonics) has a length of 3.96 m here. The "
    "window contains 8 slices of one wavelength with 2048 macroparticles per slice and a charge "
    'of 8 fC, a seed of 10 kW and shot noise by the method `"first_order"`, and the field set has '
    "the members 1 and 3. A step of three periods slips the field by three slices, and "
    "`run.step_slip_max` is set to 0, which admits such a step. Three runs are made at 8 threads: "
    "in lockstep with the device in the role of the twin, with neither the device nor the twin, "
    "and with the device and no twin. A run on the device under the slice propagator keeps no "
    "bank ([](#val-levels-device-refusals)), and it records the energy that leaves the window in "
    "each member.")
G_HARMONIC_FLOOR = (
    "A steady state of 3000 A with 2048 macroparticles and a seed of 5 kW is run on the planar "
    "undulator of 3.96 m with the members 1 and 3 of the field set and without shot noise, on "
    "the CPU and on the device. The check is of the fundamental alone. In a load without shot "
    "noise the bunching at the third harmonic arises from the response of the beam to the seed "
    "alone, and in this run it is far below the single-precision error of the phasor of the "
    "harmonic on the device, which [](#val-levels-device-harmonics) bounds for one step. The power "
    "of the third harmonic on the device is then that of this error and not that of the run on "
    "the CPU. The script prints the ratio of the two powers and does not check it.")
G_TWO_PLANES = (
    "The crossed line of `tests/scripts/check_two_polarization.py` "
    "([](#val-levels-two-polarization-crossed)) consists of a planar undulator of 0.60 m, a drift "
    "of 0.20 m and the same undulator at a `tilt` of $\\pi/2$, and is traversed in steps of one "
    "undulator period. A steady state of 3000 A with 2048 macroparticles and a seed of 10 kW that "
    "is polarized in $x$ is run in the averaged model, with the components $\\hat E_x$ and "
    "$\\hat E_y$ of the field on the device. Four runs are made: in lockstep with the device in "
    "the role of the twin, with neither the device nor the twin, with `run.fp32_mutate = true`, "
    "and with the device and no twin. A fifth run, on the device, is of the line in which a drift "
    "of 0.60 m replaces the tilted undulator.")
G_TWO_PLANES_WINDOW = (
    "The crossed line of [](#val-levels-device-two-polarization) is run on a window of 8 slices "
    "of one wavelength with 2048 macroparticles per slice, a charge of 8 fC, a seed of 10 kW and "
    'shot noise by the method `"first_order"`. A step of one undulator period slips the two '
    "components of the field by one slice. Three runs are made at 8 threads: in lockstep with the "
    "device in the role of the twin, with neither the device nor the twin, and with the device "
    "and no twin.")
G_HARMONICS_TWO_PLANES = (
    "The steady state of the crossed line of [](#val-levels-device-two-polarization) is requested "
    "on the device with the members 1 and 3 of the field set.")

W_H_MEMBER = (
    "The value is the level of the phasor, of the source or of the field of the third harmonic alone "
    "in the lockstep run of this part. For a field set of more than one member the program writes the "
    "levels of each member to `<out_root>.fp32.txt` after those of the run. The phasor of the "
    "harmonic is evaluated at $3\\theta_j$ and divided by $\\sum_j w_j f_j$. Its source and its field "
    "are divided by the norm of the double-precision field of the fundamental, since the "
    "double-precision field of a harmonic that the beam does not yet radiate is of the order of "
    "rounding and provides no scale. The ceilings are three times the first levels on the "
    "time-dependent window of [](#val-levels-device-harmonics-window), where they were larger than in "
    "the steady state.")
W_H_FOOTER = (
    "The assertion is that the lines of the members in `<out_root>.fp32.txt` contain the line "
    "`worst_phasor_h1`. The program writes the levels of every member of the set, the fundamental "
    "included.")
W_H_MUTATION = (
    "The value is the worst difference of the phase, or of the source of the third harmonic, in the "
    "run with `run.fp32_mutate = true`, which [](#val-levels-device-steady) describes. It must reach "
    "ten times the level of the run without the mutation for the phase, and five times that level for "
    "the source of the harmonic. It is not required to exceed its ceiling.")
W_H_POWER = (
    "The value is the relative difference of the power of a member of the field set at the exit, "
    "`field/total/power` or `field/harm3/total/power` of the stats file, between the run that the "
    "device executes without a twin and the run on the CPU. The bound of the fundamental is the "
    "upper bound of the end-to-end rows of [](#val-levels-device-steady). The bound of the third "
    "harmonic is three times the first measurement of its difference on this beam.")
W_H_BESSEL = (
    "The value is the relative difference between the ratio $P_3/P_1$ of the powers of the two "
    "members after one integration step of the device from a field of zero and the same ratio "
    "computed from the particles of the final dump of that run, as in "
    "[](#val-levels-harmonics-deposit). A field of zero remains zero under diffraction, so that "
    "the field after the step is the deposit alone. On the CPU the difference is rounding in "
    "double precision, and on the device it is the error of the single-precision deposit of the "
    "two members. The bound is three times the first measurement.")
W_HW_RECORDED = (
    "The assertion is that the group `run` of the stats file of the run that the row names, on "
    "the CPU or on the device, contains `escaped_energy_h1` and `escaped_energy_h3`, the energy "
    "that the slippage carried out of the window in each member.")
W_HW_ESCAPED = (
    "The value is the relative difference of the escaped energy of a member, "
    "`run/escaped_energy_h<h>` of the stats file, between the run on the device and the run on the "
    "CPU. The energy of a plane that leaves the window is its power multiplied by the light time of "
    "one slice spacing, a spacing that is counted in wavelengths of the fundamental for every member. "
    "A light time formed from the wavelength of the member would give a third of the energy of the "
    "third harmonic. The energy of the run on the CPU must also be positive. The bounds are "
    "those of the powers of the two members in [](#val-levels-device-harmonics).")
W_HW_POWER = (
    "The value is the relative difference of the power of a member of the field set at the last "
    "record of the stats file, summed over the 8 slices of the window, between the run on the "
    "device and the run on the CPU. With shot noise the bunching at the third harmonic is of the "
    "order of $1/\\sqrt{N}$ for $N$ electrons in a slice, which is far above the ceiling of the "
    "phasor of the harmonic, so that the power of the harmonic is compared where the device "
    "resolves its bunching. The bounds are those of the powers of the two members in "
    "[](#val-levels-device-harmonics).")
W_FLOOR_P1 = (
    "The value is the relative difference of the power of the fundamental at the exit, "
    "`field/total/power` of the stats file, between the run on the device and the run on the "
    "CPU. The bound is the upper bound of the end-to-end rows of [](#val-levels-device-steady).")
W_TP_POWER = (
    "The value is the relative difference of the power of one component of the field in the final "
    "dump, $\\hat E_x$ or $\\hat E_y$ as the row names it, between the run that the device "
    "executes without a twin and the run on the CPU. The bound of $\\hat E_x$ is the upper bound "
    "of the end-to-end rows of [](#val-levels-device-steady). The bound of $\\hat E_y$ is three "
    "times the first measurement of its difference.")
W_TP_ISOLATION = (
    "The value is $|\\ln(P_x/P_{\\mathrm{drift}})|$ on the device, where $P_x$ is the power of the "
    "component $\\hat E_x$ in the final dump of the crossed line and $P_{\\mathrm{drift}}$ is the "
    "power in the final dump of the line in which a drift of 0.60 m replaces the tilted "
    "undulator. The tilted undulator must not couple to $\\hat E_x$, so that the two powers "
    "differ by the rounding of the single-precision step alone. The bound is three times the "
    "first measurement.")
W_TP_FLOOR = (
    "The value is the ratio $P_y/P_x$ of the powers of the two components in the final dump of "
    "the crossed line on the device. The component $\\hat E_y$ is radiated in the tilted "
    "undulator by the bunching that the seed produced in the first, and a component without "
    "power gives a ratio of zero. The bound is the reciprocal of the bound of the same check on "
    "the CPU, $1.28\\times10^{4}$ ([](#val-levels-two-polarization-crossed)).")
W_TPW_POWER = (
    "The value is the relative difference of the power of one component of the field in the final "
    "dump, summed over the slices of the window, between the run that the device executes "
    "without a twin and the run on the CPU. The bound of both components is the upper bound of "
    "the end-to-end rows of [](#val-levels-device-steady).")
W_REFUSED_SET = (
    "The assertion is that the run ends with a nonzero status and a message that contains "
    "`TWO LIVE POLARIZATIONS`. The program refuses harmonic members together with two "
    "polarizations on the CPU and on the device alike (`fel_refuse_two_pol_combinations`).")


def field_set(args, wd, exe):
    """The field set on the device: harmonic members, then two polarization planes."""
    (wd / "dev_planar.bmad").write_text(PLANAR_LAT.format(length="3.96"))
    (wd / "dev_planar_mid.bmad").write_text(PLANAR_LAT.format(length="1.98"))
    (wd / "dev_planar_short.bmad").write_text(PLANAR_LAT.format(length="0.045"))

    with group("harmonics", "A third harmonic on a bunched beam", G_HARMONICS):
        # 7a. Harmonics on a strongly bunched beam: check_harmonics' buncher (1 GW over
        # 1.98 m drives the pendulum nonlinear, so b3 is real and far above the device's
        # floor). Lockstep rows and the per-member footer, read-only, mutation, freerun,
        # and the production run against the CPU on P1 and P3.
        print("== the field set: harmonics 1 and 3 on the device ==")
        hb = HARM_BASE.replace('lattice = "{lat}"', 'lattice = "dev_planar_mid.bmad"')
        run(args.exe, wd, "devh_ss.in", hb.format(root="devhss", extra=DEV + '  run.fp32_check = "lockstep"\n'))
        s = summary(wd, "devhss")
        for q in CEIL:
            ok(f"harmonic lockstep worst_{q}", f"{s[q]:.3e}", f"<= {CEIL[q]:.1e}", s[q] <= CEIL[q],
               num=s[q], bound=CEIL[q], kind="max", why=W_SAME_LEVELS)
        for q in CEIL_H:
            ok(f"harmonic lockstep worst_{q} (per-member footer)", f"{s.get(q, float('nan')):.3e}",
               f"<= {CEIL_H[q]:.1e}", q in s and s[q] <= CEIL_H[q],
               num=s.get(q), bound=CEIL_H[q], kind="max", why=W_H_MEMBER)
        ok("harmonic footer carries the fundamental too", "phasor_h1" in s, "True", "phasor_h1" in s,
           why=W_H_FOOTER)
        run(args.exe, wd, "devh_off.in", hb.format(root="devhoff", extra=""))
        same = (wd / "devhss.diag.txt").read_bytes() == (wd / "devhoff.diag.txt").read_bytes()
        ok("harmonic FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=W_READONLY)
        run(args.exe, wd, "devh_mut.in", hb.format(root="devhmut",
            extra=DEV + '  run.fp32_check = "lockstep"\n  run.fp32_mutate = T\n'))
        m = summary(wd, "devhmut")
        ok("harmonic mutation moves worst_theta", f"{m['theta']:.3e} vs {s['theta']:.3e}",
           ">= 10x", m["theta"] >= 10 * s["theta"],
           num=m["theta"], bound=10 * s["theta"], kind="min", why=W_H_MUTATION)
        ok("harmonic mutation moves worst_source_h3", f"{m['source_h3']:.3e} vs {s['source_h3']:.3e}",
           ">= 5x", m["source_h3"] >= 5 * s["source_h3"],
           num=m["source_h3"], bound=5 * s["source_h3"], kind="min", why=W_H_MUTATION)
        run(args.exe, wd, "devh_fr.in", hb.format(root="devhfr", extra=DEV + '  run.fp32_check = "freerun"\n'))
        f = summary(wd, "devhfr")
        ok("harmonic freerun compounds past lockstep (phasor)", f"{f['phasor']:.3e} vs {s['phasor']:.3e}",
           "> 1x", f["phasor"] > s["phasor"],
           num=f["phasor"], bound=s["phasor"], kind="min", why=W_FREERUN)
        run(args.exe, wd, "devh_pr.in", hb.format(root="devhpr", extra=DEV))
        c1, c3 = harm_powers(wd, "devhoff")
        d1, d3 = harm_powers(wd, "devhpr")
        ok("harmonic production P1 vs CPU (bunched beam)", f"{abs(d1-c1)/c1:.3e}", f"<= {E2E_CEIL:.1e}",
           abs(d1 - c1) / c1 <= E2E_CEIL,
           num=abs(d1 - c1) / c1, bound=E2E_CEIL, kind="max", why=W_H_POWER)
        ok("harmonic production P3 vs CPU (bunched beam)", f"{abs(d3-c3)/c3:.3e}", f"<= {H_E2E_CEIL:.1e}",
           abs(d3 - c3) / c3 <= H_E2E_CEIL,
           num=abs(d3 - c3) / c3, bound=H_E2E_CEIL, kind="max", why=W_H_POWER)

        # 7b. The Bessel identity in FP32: a one-step dark restart from the CPU buncher's
        # exit beam, P3/P1 against the closed form from the dumped particles.
        shutil.copy(wd / "devhoff-final.wf.h5", wd / "devh_dark.wf.h5")
        with h5py.File(wd / "devh_dark.wf.h5", "r+") as h5:
            h5[fieldio.MESH_PATH + "/x"][...] = 0.0
        dep = ch.NML_IMPORT.format(lat="dev_planar_short.bmad", root="devhdep", beam="devhoff-final.beam.h5",
                                   field="devh_dark.wf.h5", extra='  transport_model = "bmad"\n' + DEV)
        (wd / "devh_dep.in").write_text(to_groups(dep))
        r = subprocess.run([str(exe), "devh_dep.in"], cwd=wd, capture_output=True, text=True,
                           env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        if r.returncode != 0:
            print(f"FAIL: devh_dep.in exited {r.returncode}:\n{r.stdout[-3000:]}")
            sys.exit(1)
        expect = ch.bessel_p3_over_p1(wd / "devhdep-final.beam.h5", wd / "devh_dark.wf.h5")
        p1, p3 = harm_powers(wd, "devhdep")
        dv = abs(p3 / p1 / expect - 1)
        ok("device one-step deposit P3/P1 vs the Bessel closed form", f"{dv:.3e}", f"<= {BESSEL_CEIL:.1e}",
           dv <= BESSEL_CEIL,
           num=dv, bound=BESSEL_CEIL, kind="max", why=W_H_BESSEL)

    with group("harmonics-window", "A third harmonic on a time-dependent window", G_HARMONICS_WINDOW):
        # 7c. Time dependence with the set: the harmonics check's time-dependent input file (8
        # slices, shot noise, dark third harmonic) at the device's grid, slippage rotating
        # every plane. Shot noise puts b3 at ~1/sqrt(N), far above the floor, so P3 is a real
        # comparison.
        td = ch.NML_TD.replace("grid_n_pts = 63", "grid_n_pts = 64").replace('transport_model = "genesis"',
                                                                                'transport_model = "bmad"')
        run(args.exe, wd, "devh_td.in", td.format(lat="dev_planar.bmad", root="devhtd",
            extra=DEV + '  run.fp32_check = "lockstep"\n'), threads="8")
        t = summary(wd, "devhtd")
        for q in CEIL:
            ok(f"harmonic lockstep TD worst_{q}", f"{t[q]:.3e}", f"<= {CEIL[q]:.1e}", t[q] <= CEIL[q],
               num=t[q], bound=CEIL[q], kind="max", why=W_SAME_LEVELS)
        for q in CEIL_H:
            ok(f"harmonic lockstep TD worst_{q}", f"{t.get(q, float('nan')):.3e}", f"<= {CEIL_H[q]:.1e}",
               q in t and t[q] <= CEIL_H[q],
               num=t.get(q), bound=CEIL_H[q], kind="max", why=W_H_MEMBER)
        r_off = run(args.exe, wd, "devh_tdoff.in", td.format(lat="dev_planar.bmad", root="devhtdoff", extra=""), threads="8")
        same = (wd / "devhtd.diag.txt").read_bytes() == (wd / "devhtdoff.diag.txt").read_bytes()
        ok("harmonic TD FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=W_READONLY)
        r_pr = run(args.exe, wd, "devh_tdpr.in", td.format(lat="dev_planar.bmad", root="devhtdpr", extra=DEV), threads="8")

        # The energy slippage transmitted out of the window, per member. Bookkeeping that
        # formed the transmitted slice's light time from the harmonic's wavelength alone
        # would give a third harmonic's escaped energy as a third of what left the record,
        # while the surviving field and the window power stayed right (validation.md,
        # val-device).
        e_off, e_pr = scalars(wd / "devhtdoff.stats.h5", "run"), scalars(wd / "devhtdpr.stats.h5", "run")
        for name, m in (("CPU", e_off), ("device", e_pr)):
            has = "escaped_energy_h1" in m and "escaped_energy_h3" in m
            ok(f"harmonic TD run records the escaped energy ({name})", has, "True", has,
               why=W_HW_RECORDED)
        if "escaped_energy_h3" in e_off and "escaped_energy_h3" in e_pr:
            for label, ceil in (("h1", E2E_CEIL), ("h3", H_E2E_CEIL)):
                c, d = e_off[f"escaped_energy_{label}"], e_pr[f"escaped_energy_{label}"]
                ok(f"harmonic production TD escaped energy {label} vs CPU",
                   f"{abs(d-c)/c:.3e} [{d:.4e} vs {c:.4e} J]", f"<= {ceil:.1e}",
                   c > 0 and abs(d - c) / c <= ceil,
                   num=abs(d - c) / c, bound=ceil, kind="max", why=W_HW_ESCAPED)
        c1, c3 = harm_powers(wd, "devhtdoff", window=True)
        d1, d3 = harm_powers(wd, "devhtdpr", window=True)
        ok("harmonic production TD window P1 vs CPU", f"{abs(d1-c1)/c1:.3e}", f"<= {E2E_CEIL:.1e}",
           abs(d1 - c1) / c1 <= E2E_CEIL,
           num=abs(d1 - c1) / c1, bound=E2E_CEIL, kind="max", why=W_HW_POWER)
        ok("harmonic production TD window P3 vs CPU (shot-noise b3)", f"{abs(d3-c3)/c3:.3e}",
           f"<= {H_E2E_CEIL:.1e}", abs(d3 - c3) / c3 <= H_E2E_CEIL,
           num=abs(d3 - c3) / c3, bound=H_E2E_CEIL, kind="max", why=W_HW_POWER)

    # 7d. One Genesis reference for both: check_harmonics' planar input file made time
    # dependent (8 slices, shot noise on, so the third harmonic's bunching is real on
    # every side) at the device's grid, its starting state imported by the CPU and the
    # device alike. The CPU's level is printed beside the device's and is not checked.
    with group("genesis-harmonics", "A third harmonic on a time-dependent window, compared with Genesis4", G_GENESIS):
        genesis_harmonics(args, wd, exe)

    # 7d'. The element attributes on the device, against the CPU.
    with group("element-offsets", "The offsets and kicks of an undulator element", G_OFFSETS):
        element_offsets(args, wd, exe)

    with group("harmonic-floor", "The fundamental with a third harmonic and no shot noise", G_HARMONIC_FLOOR):
        # 7e. The quiet-start floor, printed: the planar steady-state tier input file at grid 64,
        # dark third harmonic, no shot noise. The fundamental holds its band. The harmonic's
        # true bunching is ~1e-8 of the charge, below the device's FP32 phase floor, so its
        # P3 is the floor radiating and is printed, not asserted.
        qs = ch.NML_TD.replace("grid_n_pts = 63", "grid_n_pts = 64").replace('transport_model = "genesis"',
                                                                                'transport_model = "bmad"')
        qs = tp.ss(qs)
        qs = qs.replace("seed_power = 1e4", "seed_power = 5e3")
        run(args.exe, wd, "devh_qs.in", qs.format(lat="dev_planar.bmad", root="devhqs", extra=""))
        run(args.exe, wd, "devh_qsdev.in", qs.format(lat="dev_planar.bmad", root="devhqsdev", extra=DEV))
        c1, c3 = harm_powers(wd, "devhqs")
        d1, d3 = harm_powers(wd, "devhqsdev")
        ok("quiet-start dark harmonic: fundamental P1 vs CPU", f"{abs(d1-c1)/c1:.3e}", f"<= {E2E_CEIL:.1e}",
           abs(d1 - c1) / c1 <= E2E_CEIL,
           num=abs(d1 - c1) / c1, bound=E2E_CEIL, kind="max", why=W_FLOOR_P1)
        print(f"--- quiet-start dark harmonic: device P3 / CPU P3 = {d3/c3:.3e} "
              f"(CPU {c3:.3e} W, device {d3:.3e} W): the FP32 floor radiating, recorded")

    with group("two-polarization", "Two polarizations in a steady state", G_TWO_PLANES):
        # 7f. Two polarizations: the crossed undulator of check_two_polarization, steady
        # state and time dependent, on its own input file at the device's grid.
        print("== the field set: two polarization planes on the device ==")
        (wd / "crossed_probe.bmad").write_bytes((pathlib.Path(args.latdir) / "crossed_probe.bmad").read_bytes())
        (wd / "devp_c.bmad").write_text("call, file = crossed_probe.bmad\nuse, CROSSED\n")
        (wd / "devp_xd.bmad").write_text("call, file = crossed_probe.bmad\nDEQ: pipe, l = 0.60\n"
                                         "XDRIFT: line = (UNDX, D1, DEQ)\nuse, XDRIFT\n")
        pn = tp.ss(tp.NML)
        run(args.exe, wd, "devp_ss.in", pn.format(lat="devp_c.bmad", root="devpss",
            extra=DEV + '  run.fp32_check = "lockstep"\n'))
        s = summary(wd, "devpss")
        for q in CEIL:
            ok(f"two-plane lockstep worst_{q}", f"{s[q]:.3e}", f"<= {CEIL[q]:.1e}", s[q] <= CEIL[q],
               num=s[q], bound=CEIL[q], kind="max", why=W_SAME_LEVELS)
        run(args.exe, wd, "devp_off.in", pn.format(lat="devp_c.bmad", root="devpoff", extra=""))
        same = (wd / "devpss.diag.txt").read_bytes() == (wd / "devpoff.diag.txt").read_bytes()
        ok("two-plane FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=W_READONLY)
        run(args.exe, wd, "devp_mut.in", pn.format(lat="devp_c.bmad", root="devpmut",
            extra=DEV + '  run.fp32_check = "lockstep"\n  run.fp32_mutate = T\n'))
        m = summary(wd, "devpmut")
        ok("two-plane mutation moves worst_theta", f"{m['theta']:.3e} vs {s['theta']:.3e}",
           ">= 10x", m["theta"] >= 10 * s["theta"],
           num=m["theta"], bound=10 * s["theta"], kind="min", why=W_MUTATION)
        ok("two-plane mutation moves worst_source", f"{m['source']:.3e} vs {s['source']:.3e}",
           ">= 5x", m["source"] >= 5 * s["source"],
           num=m["source"], bound=5 * s["source"], kind="min", why=W_MUTATION)
        run(args.exe, wd, "devp_pr.in", pn.format(lat="devp_c.bmad", root="devppr", extra=DEV))
        run(args.exe, wd, "devp_dr.in", pn.format(lat="devp_xd.bmad", root="devpdr", extra=DEV))
        px_c = tp.dump_power(wd, "devpoff-final.wf.h5", "x")
        py_c = tp.dump_power(wd, "devpoff-final.wf.h5", "y")
        px_d = tp.dump_power(wd, "devppr-final.wf.h5", "x")
        py_d = tp.dump_power(wd, "devppr-final.wf.h5", "y")
        p_drift = tp.dump_power(wd, "devpdr-final.wf.h5", "x")
        ok("crossed production Px vs CPU", f"{abs(px_d-px_c)/px_c:.3e}", f"<= {E2E_CEIL:.1e}",
           abs(px_d - px_c) / px_c <= E2E_CEIL,
           num=abs(px_d - px_c) / px_c, bound=E2E_CEIL, kind="max", why=W_TP_POWER)
        ok("crossed production Py vs CPU", f"{abs(py_d-py_c)/py_c:.3e}", f"<= {PY_E2E_CEIL:.1e}",
           abs(py_d - py_c) / py_c <= PY_E2E_CEIL,
           num=abs(py_d - py_c) / py_c, bound=PY_E2E_CEIL, kind="max", why=W_TP_POWER)
        iso = abs(np.log(px_d / p_drift))
        ok("crossed device: x-field isolation through the y set, |ln(Px/P_drift)|", f"{iso:.3e}",
           f"<= {ISO_CEIL:.1e}", iso <= ISO_CEIL,
           num=iso, bound=ISO_CEIL, kind="max", why=W_TP_ISOLATION)
        ok("crossed device: afterburner floor, Py/Px", f"{py_d/px_d:.3e}", f">= {PYPX_FLOOR:.0e}",
           py_d / px_d >= PYPX_FLOOR,
           num=py_d / px_d, bound=PYPX_FLOOR, kind="min", why=W_TP_FLOOR)
    with group("two-polarization-window", "Two polarizations on a time-dependent window", G_TWO_PLANES_WINDOW):
        tdn = tp.NML
        run(args.exe, wd, "devp_td.in", tdn.format(lat="devp_c.bmad", root="devptd",
            extra=DEV + '  run.fp32_check = "lockstep"\n'), threads="8")
        t = summary(wd, "devptd")
        for q in CEIL:
            ok(f"two-plane lockstep TD worst_{q}", f"{t[q]:.3e}", f"<= {CEIL[q]:.1e}", t[q] <= CEIL[q],
               num=t[q], bound=CEIL[q], kind="max", why=W_SAME_LEVELS)
        run(args.exe, wd, "devp_tdoff.in", tdn.format(lat="devp_c.bmad", root="devptdoff", extra=""), threads="8")
        same = (wd / "devptd.diag.txt").read_bytes() == (wd / "devptdoff.diag.txt").read_bytes()
        ok("two-plane TD FP64 diag byte-identical, device twin on vs off", same, "True", same,
           why=W_READONLY)
        run(args.exe, wd, "devp_tdpr.in", tdn.format(lat="devp_c.bmad", root="devptdpr", extra=DEV), threads="8")
        for comp, band in (("x", E2E_CEIL), ("y", E2E_CEIL)):
            pc = tp.dump_power(wd, "devptdoff-final.wf.h5", comp)
            pd = tp.dump_power(wd, "devptdpr-final.wf.h5", comp)
            ok(f"crossed TD production P{comp} vs CPU (slippage live)", f"{abs(pd-pc)/pc:.3e}",
               f"<= {band:.1e}", abs(pd - pc) / pc <= band,
               num=abs(pd - pc) / pc, bound=band, kind="max", why=W_TPW_POWER)

    with group("migration", "Slice migration", G_MIGRATION):
        migration(args, wd, exe)
    with group("two-runs", "Two runs of one input file", G_TWO_RUNS):
        reproducible(args, wd, exe)
    with group("deposit-accuracy", "The accuracy of the fixed-point deposit", G_DEPOSIT_ACCURACY):
        precision(args, wd, exe)
    with group("deposit-quantum", "The quantum of the deposit", G_DEPOSIT_QUANTUM):
        quantization(args, wd, exe)

    with group("harmonics-two-planes", "Harmonics with two polarizations", G_HARMONICS_TWO_PLANES):
        # 7g. The combination is refused for the device as for the CPU.
        r = run(args.exe, wd, "devp_rh.in", pn.format(lat="devp_c.bmad", root="devprh",
                extra=DEV + '  harmonics = 1, 3\n'), expect_fail=True)
        refused = r.returncode != 0 and "TWO LIVE POLARIZATIONS" in r.stdout
        ok("refused: harmonics together with two live polarizations", refused, "True", refused,
           why=W_REFUSED_SET)


# Four groups of datasets cannot match and none of them is physics. The resolved parameters
# and the echoed input carry the out_root, which differs by construction, the timestamp is
# the wall clock, which differs whenever two runs start in different seconds, and the timers
# are wall clocks too. Everything else is compared, the field and beam records among them,
# and the Bmad versions and the lattice source are compared and do match.
REPRO_SKIP = ("params", "meta/input_echo", "meta/timestamp", "timing")


# The four configurations the recorded ceilings do not isolate, each read as the
# lockstep source row: the device's deposit against the same deposit in FP64. The
# fixed-point accumulator has to be no worse than the float one it replaced on every
# one, and the numbers beside them are the float deposit's on these same input files.
# Cancelling phases come first because a quiet start leaves the slice phasor at
# roundoff, which is where a coarse quantum would show before anywhere else.

PRECISION_CASES = (
    ("cancelling phases", "  beamlet_size = 8\n", 1.464e-05),
    ("unequal weights", "  beamlet_size = 8\n  split_weights = T\n", 1.465e-05),
    ("charge in few cells", "  beamlet_size = 8\n  beam.a_norm_emit = 4e-9\n"
                            "  beam.b_norm_emit = 4e-9\n", 6.889e-06),
    ("the largest load", "  beamlet_size = 8\n  beam.n_particle = 32768\n", 2.507e-06),
    # The load at which performance.md gives the deposit's cost. It carries no
    # float-deposit number, since the float deposit was not run at this load and no
    # longer exists to run, so it is held to the recorded ceiling and to the headroom
    # instead. It makes the accuracy cases reach the load the cost table uses.
    ("the performance load", "  beamlet_size = 8\n  beam.n_particle = 131072\n", None),
)

# The float deposit is not reproducible, so its numbers above carry their own scatter and
# the comparison allows five percent over them. The fixed-point accumulator gives
# 1.462e-05, 1.462e-05, 6.948e-06 and 2.506e-06: the same levels, two of them slightly
# better and one nine parts in a thousand worse (validation.md, val-device).
PRECISION_MARGIN = 1.05

# The quantum has to sit this far below the FP32 spacing of the deposit's own bound, in
# bits, on every input file the precision cases run. The scale is derived per run and the run
# records the headroom it reached, so this is read back rather than assumed. The program's
# refusal, at the first step, requires only 8, which is where fixed point stops beating the
# float accumulation it replaced. The derivation delivers 37 bits. Holding the checks to 24
# means a derivation that quietly lost precision is caught here rather than passing on
# a combined source row.
PRECISION_BITS_MIN = 24

# What the quantum costs, measured rather than bounded (validation.md, val-device).
# run.device_dep_mutate shifts the derived scale by whole bits and touches nothing
# else, so coarsening the quantum by a known factor and watching the source row separates
# the quantization from the phase and arithmetic error beside it. On the cancelling-phase
# input file the row is 1.4695e-05 at the derived scale and the same to every digit 20 bits
# coarser. It first moves at 22 (0.9998x), reads 1.0011x at 24 and 1.0057x at 26, and
# reaches 1.0555x at 29, which is the last
# shift the headroom refusal allows. So the 8-bit floor sits where quantization starts to
# cost a few percent, and at the 37 bits the derivation delivers it costs nothing that
# the row can see.
QUANT_SHIFT = -20          # a million times the quantum, where the row does not move
QUANT_UNMOVED = 1.001      # the row may not move by even a part in a thousand there
QUANT_REFUSED = -30        # one bit past the floor, where the run must be refused


# The paragraph of the part and the statements of the checks of precision(), for the page of
# levels (checkrec.group, checkrec.record).

G_DEPOSIT_ACCURACY = (
    'The device accumulates the source of a slice in fixed-point numbers of 64 bits, whose scale '
    'is a power of two chosen from a bound on the sum in one cell of the grid '
    '(`fel_device_dep_scale`). The part measures the error of that deposit in five steady states '
    'on the segment of [](#val-levels-device-steady), each with `beam.beamlet_size = 8` and with '
    'the device as the single-precision twin under `run.fp32_check = "lockstep"` at 4 threads. The '
    'first is the beam of that part, a quiet start in which the phasors of the 8 macroparticles of '
    'each beamlet sum to zero at the load. The second adds `beam.split_weights`, which replaces '
    'each macroparticle by two coincident copies with one third and two thirds of its weight. The '
    'third has normalized emittances of 4 nm, so that the charge falls in few cells of the grid. '
    'The fourth has 32768 macroparticles. The fifth has 131072, the largest load at which '
    '`docs/performance.md` gives the time of each pass of the device.')
W_ACCURACY = (
    'The value is the level of the source of the lockstep comparison '
    '([](#val-levels-device-steady)): the norm, over the grid, of the difference between the '
    'source that the device accumulated in fixed point and the source of the double-precision '
    'step from the same state, relative to the norm of the field. The bound is the smaller of the '
    'ceiling of the source in that part and 1.05 times the level recorded on the same input file '
    'for the former deposit of the device, which accumulated in single precision. The sum of that '
    'deposit depended on the order of the threads, and the factor 1.05 admits the variation of its '
    'level between runs.')
W_ACCURACY_LOAD = (
    'The value is the level of the source of the lockstep comparison, as in the rows of the other '
    'four beams, for the beam of 131072 macroparticles. No level of the former deposit was recorded '
    'at this load, and the bound is the ceiling of the source of [](#val-levels-device-steady).')
W_HEADROOM = (
    'The value is `run/device_deposit_bits` of the statistics file: the number of bits by which '
    'the quantum of the fixed-point deposit lies below the spacing of single-precision numbers at '
    'the bound on the sum of one cell, as `fel_device_dep_scale` evaluates it for the run. The '
    'program refuses a run in which the value is below 8, and the check requires 24. The scale and '
    'the value are evaluated from the same bound, so that the value is the same in every run that '
    'does not set `run.device_dep_mutate`.')


# The moments of a stats record from the device against the host's from a readback
# (section 17). Each entry of an array is taken over the largest of its kind along the
# line, and an entry of a covariance over the two rms values it couples. The bounds are
# three times the largest level measured over the input files and over both builds, on an
# Apple M3 Max.

MOMENT_CEIL = 1.5e-5
MOMENT_BUNCHING_CEIL = 1.7e-7
MOMENT_PHASE_CEIL = 4.1e-7
MOMENT_ROWS = ("beam/slice/", "field/")

G_MOMENTS = (
    "The records of the stats file inside an FEL element are formed from the moments of the "
    "particles and of the field. On the device they are reduced in single precision "
    '(`run.device_stats = "device"`), or in double precision on the host after the state has been '
    'read back (`"host"`). The part makes eight input files run under both values, at 8 threads '
    "and with a record at every step, and compares the two stats files and the final dumps. The "
    "window with unequal weights is "
    'that of [](#val-levels-device-window) under `beam.shot_noise_method = "weight"`, whose '
    "weights differ from one macroparticle to the next. The harmonics 1 and 3 are radiated by the "
    "bunched beam of [](#val-levels-device-harmonics) in a planar segment of 1.98 m. The two "
    "planes of polarization are those of [](#val-levels-device-two-polarization). The window of "
    'the first case is also loaded with `beam.load_mode = "electrons"`, one particle for each '
    "electron, and is run with the chamber wake of [](#val-levels-device-wake). The migrating "
    "window is that of [](#val-levels-device-migration), on the whole of the Aramis line. The last "
    'two cases have `field.propagator = "spectral"`, with one slice in a plane of the field on the '
    "window of the first case and with several on that of [](#val-levels-device-spectral-coarse). "
    "In the last case the state is read back at every record under both values. The function is "
    "`record_moments` of `tests/scripts/check_device.py`.")
W_MOMENT_FINALS = (
    "The final dumps of the beam and of the field, or of the field alone where the run writes no "
    "beam, must be identical in every array, bit for bit, in the two runs. A record observes the "
    "state and must not change it.")
W_MOMENT_STRAY = (
    "The value is the number of arrays of the stats file outside the groups `beam/slice` and "
    "`field` that differ in any bit between the two runs, with the exception of the resolved "
    "parameters, the copy of the input, the time of the run and the timers. It must be zero. The "
    "arrays of the end of an element are among those compared, since its record is formed on the "
    "host in both runs.")
W_MOMENT_TAKEN = (
    "The value is the number of arrays of the groups `beam/slice` and `field` that differ in any "
    "bit between the two runs. It must be at least one. If none differed, the moments of the "
    "device would not have been taken, and the other rows of the case would compare two runs of "
    "one kind.")
W_MOMENT_READ_BACK = (
    "The value is the number of arrays that differ in any bit between the two runs, and it must "
    "be zero. A slice between two planes of the field reads an interpolation of them, which the "
    "kernel of the field does not form, and the state is read back at every record under both "
    "values of the key.")
W_MOMENT_LEVEL = (
    "The value is the largest difference between the two runs over every array of the groups "
    "`beam/slice` and `field` other than the bunching, each divided by the largest magnitude of "
    "its kind along the line. An entry of a covariance is divided by the product of the largest "
    "rms values of its two coordinates, and an entry of a centroid or of an extreme by at least "
    "$10^{-6}$ in its own unit, since a centroid can vanish by symmetry. The bound is three times "
    "the largest value first measured over the cases.")
W_MOMENT_BUNCHING = (
    "The value is the largest modulus of the difference between the complex bunching factors "
    "$b\\,e^{i\\phi}$ of the two runs, formed from `beam/slice/bunching` and "
    "`beam/slice/bunching_phase`. It is not divided by the bunching, since the error of a sum of "
    "cosines in single precision does not decrease with the sum. The bound is three times the "
    "largest value first measured over the cases.")
W_MOMENT_PHASE = (
    "The value is the largest difference between the extremes of $z$ about the centroid of a "
    "slice in the two runs, divided by the largest magnitude of such an extreme along the line. "
    "The error of the device is about two spacings of single-precision numbers at that extent. "
    "The phase of a slice drifts by many radians along a segment, and a kernel that rounded the "
    "whole phase to single precision would exceed the bound, which is three times the largest "
    "value first measured over the cases.")
W_MOMENT_MOVES = (
    "The value is the number of particles that the run with the moments of the device moved from "
    "one slice to another. The kernel of the beam reads the number of particles of each slice, "
    "which changes at every pass of the migration.")


def moment_level(name, a, b):
    """The largest difference of two arrays of a stats file, each entry over its own kind."""
    if not np.array_equal(np.isnan(a), np.isnan(b)):
        return float("inf")
    if name.endswith("/sigma") and a.shape[-1] in (16, 36):
        m = int(round(a.shape[-1] ** 0.5))
        rms = np.sqrt(np.nanmax(np.abs(a.reshape(-1, m, m)[:, range(m), range(m)]), axis=0, initial=0))
        scale = np.outer(rms, rms).ravel()
    elif name.endswith(("/centroid", "/rel_max", "/rel_min")):
        scale = np.nanmax(np.abs(a).reshape(-1, a.shape[-1]), axis=0, initial=0)
        # A centroid that symmetry holds at zero is judged by the beam's or the mode's extent.
        scale = np.maximum(scale, 1e-6)
    else:
        scale = np.nanmax(np.abs(a), initial=0)
    d = np.where(np.isnan(a), 0, np.abs(a - b))
    return float(np.max(np.divide(d, scale, out=np.zeros_like(d), where=np.broadcast_to(scale, d.shape) > 0)))


def record_moments(args, wd, exe):
    """
    The rows of a stats record from the device's moments against the host's.

    The weights of the first input file are those the noise method `weight` draws, which
    differ from particle to particle. split_weights would not do. The parts of a split
    particle share its coordinates, so no moment moves where the weights are ignored.
    """
    print("== 17. the moments of a stats record on the device ==")
    td = BASE.replace("{extra}", "{case}" + DEV + "{{extra}}")
    weight = TD_EXTRA.replace('"first_order"', '"weight"')
    drop = ("beam.n_particle", "beamlet_size", "shot_noise", "beam.beamlet_min_electrons")
    electrons = "".join(line for line in td.format(root="{root}", case=TD_EXTRA).splitlines(True)
                        if not line.split("=")[0].strip().startswith(drop))
    electrons = electrons.replace("{extra}", '  beam.load_mode = "electrons"\n{extra}')
    migrating = cm.BASE.replace("&end\n", DEV + "{extra}&end\n").format(
        lat="aramis.bmad", root="{root}", npart=1024, q="4.803322970853e-14", half="2.4e-9",
        sig_pz="5.282703940115e-03", emit="4e-7", slen="4.8e-9", mig="T", extra="{extra}").replace(
        "shot_noise = F\n  seed_power = 0\n", "seed_power = 1e4\n  seed_waist_size = 30e-6\n  shot_noise = T\n"
        "  shot_noise_method = \"first_order\"\n  beam.beamlet_min_electrons = 0\n")
    harmonics = HARM_BASE.format(lat="dev_planar_mid.bmad", root="{root}", extra=DEV + "{extra}")
    planes = tp.ss(tp.NML).format(lat="devp_c.bmad", root="{root}", extra=DEV + "{extra}")
    window = lambda case: td.format(root="{root}", case=case)
    cases = (
        ("a window with unequal weights", "devmw", window(weight)),
        ("harmonics 1 and 3", "devmh", harmonics),
        ("two planes of polarization", "devmp", planes),
        ("the electrons load", "devme", electrons),
        ("the chamber wake", "devmk", window(TD_EXTRA + WAKE)),
        ("a migrating window", "devmg", migrating),
        ("the spectral propagator, one slice a plane", "devms", window(TD_EXTRA + SPECTRAL + SP_PLANE)),
        ("the spectral propagator, several slices a plane", "devmc", window(SP_COARSE_EXTRA + SPECTRAL)),
    )
    for what, stem, text in cases:
        for stats in ("host", "device"):
            run(exe, wd, f"{stem}_{stats}.in", text.format(root=f"{stem}_{stats}",
                extra=f'  run.device_stats = "{stats}"\n'), threads="8",
                beamlets=stem != "devme")

        finals = sorted(p.name.replace(f"{stem}_host", "") for p in wd.glob(f"{stem}_host-final*.h5"))
        same = len(finals) >= 1 and all(file_arrays(wd / f"{stem}_host{f}") == file_arrays(wd / f"{stem}_device{f}")
                                        for f in finals)
        ok(f"record moments, {what}: final dumps, {len(finals)}", "identical" if same else "differ",
           "every array identical", same, why=W_MOMENT_FINALS)

        with h5py.File(wd / f"{stem}_host.stats.h5") as h, h5py.File(wd / f"{stem}_device.stats.h5") as d:
            arrays = {}
            h.visititems(lambda n, o: arrays.__setitem__(n, (o[()], d[n][()]))
                         if isinstance(o, h5py.Dataset) and not n.startswith(REPRO_SKIP) else None)
        differ = {n for n, (a, b) in arrays.items() if np.asarray(a).tobytes() != np.asarray(b).tobytes()}
        if stem == "devmc":
            ok(f"record moments, {what}: arrays that differ", len(differ), "0", not differ,
               num=len(differ), bound=0, kind="max", why=W_MOMENT_READ_BACK)
            continue
        stray = sorted(n for n in differ if not n.startswith(MOMENT_ROWS))
        ok(f"record moments, {what}: arrays outside the rows that differ", len(stray), "0", not stray,
           num=len(stray), bound=0, kind="max", why=W_MOMENT_STRAY)
        ok(f"record moments, {what}: arrays of the rows that differ", len(differ) - len(stray), ">= 1",
           len(differ) > len(stray), num=len(differ) - len(stray), bound=1, kind="min", why=W_MOMENT_TAKEN)

        levels = {n: moment_level(n, *(np.asarray(v, float) for v in arrays[n])) for n in differ
                  if n not in stray and "bunching" not in n}
        worst = max(levels, key=levels.get, default="none")
        level = levels.get(worst, 0.0)
        print(f"--- the largest difference is in {worst}")
        ok(f"record moments, {what}: largest difference of a row", f"{level:.3e}",
           f"<= {MOMENT_CEIL:.1e}", level <= MOMENT_CEIL, num=level, bound=MOMENT_CEIL, kind="max",
           why=W_MOMENT_LEVEL)
        a, b = (arrays["beam/slice/bunching"][i] * np.exp(1j * arrays["beam/slice/bunching_phase"][i])
                for i in (0, 1))
        level = float(np.max(np.abs(a - b)))
        ok(f"record moments, {what}: complex bunching factor", f"{level:.3e}", f"<= {MOMENT_BUNCHING_CEIL:.1e}",
           level <= MOMENT_BUNCHING_CEIL, num=level, bound=MOMENT_BUNCHING_CEIL, kind="max",
           why=W_MOMENT_BUNCHING)
        pairs = [[x[..., 4] for x in arrays[f"beam/slice/{n}"]] for n in ("rel_max", "rel_min")]
        extent = max(float(np.nanmax(np.abs(a))) for a, _ in pairs)
        level = max(float(np.nanmax(np.abs(a - b))) for a, b in pairs) / extent
        ok(f"record moments, {what}: extremes of z, relative to the extent", f"{level:.3e}",
           f"<= {MOMENT_PHASE_CEIL:.1e}", level <= MOMENT_PHASE_CEIL, num=level, bound=MOMENT_PHASE_CEIL,
           kind="max", why=W_MOMENT_PHASE)
        if stem == "devmg":
            moved = cm.read_migration_file(wd, "devmg_device")[0]
            ok(f"record moments, {what}: particles moved", moved, "> 10000", moved > 10000,
               num=moved, bound=10000, kind="min", why=W_MOMENT_MOVES)


def file_arrays(path):
    """Every dataset of an HDF5 file, by path, as raw bytes."""
    out = {}
    with h5py.File(path) as h:
        h.visititems(lambda n, o: out.__setitem__(n, np.asarray(o[()]).tobytes()) if isinstance(o, h5py.Dataset) else None)
    return out


def precision(args, wd, exe):
    """
    What the fixed-point deposit costs in accuracy, which is nothing.

    The lockstep source row is the device's deposit against the same deposit carried in
    FP64 on the host, so it measures the accumulator directly rather than through a
    power. Each case is asserted twice: under the recorded source ceiling, and no worse
    than the float accumulator on the same input file, which is the number carried beside it.

    A fixed-point accumulator can be reproducible and still be worse, by taking a scale
    that keeps the bound but quantizes away what matters. Thirty-two bits do exactly that
    here and lose to the float deposit by a factor of seven. These cases show that
    the sixty-four-bit accumulator does not.

    The source row is a combined number, carrying the FP32 arithmetic and the phase error
    along with the quantization, so on its own it cannot say which of the three moved. The
    quantization is separated here by asserting the property it depends on directly, per
    input file: the run derives its own scale and prints how far the quantum sits below the FP32
    spacing of the bound it was chosen against, and that headroom is read back and required
    to be at least PRECISION_BITS_MIN. A quantum that far under the spacing cannot be what
    a source row of 1e-5 is made of. The two together are the separation: the headroom
    bounds the quantization per input file, and the source row measures everything at once.
    """
    print("== 10. the deposit's accuracy against the CPU's FP64 deposit ==")
    for name, extra, before in PRECISION_CASES:
        root = "devprec" + name.split()[0][:4]
        r = run(exe, wd, f"{root}.in", BASE.format(
            root=root, extra=DEV + '  run.fp32_check = "lockstep"\n' + extra))
        if r.returncode != 0:
            ok(f"deposit accuracy, {name}", "run failed", "exit 0", False,
               why=W_ACCURACY_LOAD if before is None else W_ACCURACY)
            continue
        v = summary(wd, root)["source"]
        if before is None:
            ok(f"deposit accuracy, {name}", f"{v:.3e}",
               f"<= {CEIL['source']:.1e}", v <= CEIL["source"],
               num=v, bound=CEIL["source"], kind="max", why=W_ACCURACY_LOAD)
        else:
            ok(f"deposit accuracy, {name}", f"{v:.3e}",
               f"<= {CEIL['source']:.1e} and <= the float deposit's {before:.2e}",
               v <= CEIL["source"] and v <= before * PRECISION_MARGIN,
               num=v, bound=min(CEIL["source"], before * PRECISION_MARGIN), kind="max",
               why=W_ACCURACY)
        bits = scalars(wd / f"{root}.stats.h5", "run").get("device_deposit_bits", -1)
        ok(f"deposit quantum below the FP32 spacing of its bound, {name}",
           f"{bits} bits" if bits >= 0 else "the run recorded no headroom",
           f">= {PRECISION_BITS_MIN} bits", bits >= PRECISION_BITS_MIN,
           num=bits, bound=PRECISION_BITS_MIN, kind="min",
           why=W_HEADROOM)


# The paragraph of the part and the statements of the checks of quantization().

G_DEPOSIT_QUANTUM = (
    'The level of the source of the lockstep comparison contains the error of the phase, that of '
    'the single-precision arithmetic and the quantization of the fixed-point deposit together. The '
    'key `run.device_dep_mutate` shifts the scale of the deposit by a whole number of bits and '
    'changes nothing else, so that it changes the quantization alone. The first beam of '
    '[](#val-levels-device-deposit-accuracy) is run with the device as twin under '
    '`run.fp32_check = "lockstep"` at 4 threads, at the derived scale, with the quantum coarser by '
    '20 bits, and with the quantum coarser by 30 bits.')
W_QUANTUM_UNMOVED = (
    'The value is the level of the source in the run with `run.device_dep_mutate = -20`, in which '
    'the quantum of the deposit is $2^{20}$ times that of the derived scale. It must not exceed '
    '1.001 times the level of the run at the derived scale. A level that the quantization '
    'determined would rise with the quantum. The comparison is one-sided, and a level below that '
    'of the derived scale passes.')
W_QUANTUM_REFUSED = (
    'The run with `run.device_dep_mutate = -30` must end with an error whose message contains '
    '`CANNOT CARRY ITS BOUND AND ITS PRECISION`. `fel_device_dep_scale` refuses a scale whose '
    'quantum lies fewer than 8 bits below the spacing of single-precision numbers at the bound of '
    'the deposit. A shift of 29 bits leaves 8 such bits and a shift of 30 leaves 7.')


def quantization(args, wd, exe):
    """
    What the quantum contributes to the measured deposit error, which is nothing.

    The source row carries the phase error, the FP32 arithmetic and the quantization
    together, so on its own it cannot say which of the three it is made of. Shifting the
    deposit's scale moves one of them and leaves the other two alone. The row does not
    move at all with a quantum a million times coarser, so the level the precision cases
    record is not quantization, and the accumulator could be far coarser than it is before
    the deposit noticed.

    The other end is checked too. One bit past the headroom floor the run is refused, so
    the guard that keeps the quantum out of the answer is demonstrated rather than assumed.
    """
    print("== 11. what the deposit's quantum contributes ==")
    base = None
    for shift in (0, QUANT_SHIFT):
        root = f"devq{abs(shift)}"
        extra = DEV + '  run.fp32_check = "lockstep"\n  beamlet_size = 8\n'
        if shift:
            extra += f"  run.device_dep_mutate = {shift}\n"
        r = run(exe, wd, f"{root}.in", BASE.format(root=root, extra=extra))
        if r.returncode != 0:
            ok(f"quantum shifted {shift} bits", "run failed", "exit 0", False, why=W_QUANTUM_UNMOVED)
            return
        v = summary(wd, root)["source"]
        if shift == 0:
            base = v
            continue
        ok(f"the source row with the quantum {abs(shift)} bits coarser",
           f"{v:.4e} against {base:.4e}, {v/base:.4f}x",
           f"unmoved to {QUANT_UNMOVED:.3f}x, so the row is not quantization",
           v <= base * QUANT_UNMOVED,
           num=v, bound=base * QUANT_UNMOVED, kind="max",
           why=W_QUANTUM_UNMOVED)

    root = "devqref"
    extra = (DEV + '  run.fp32_check = "lockstep"\n  beamlet_size = 8\n'
             f"  run.device_dep_mutate = {QUANT_REFUSED}\n")
    r = run(exe, wd, f"{root}.in", BASE.format(root=root, extra=extra), expect_fail=True)
    refused = r.returncode != 0 and "CANNOT CARRY ITS BOUND AND ITS PRECISION" in r.stdout
    ok(f"refused: a quantum {abs(QUANT_REFUSED)} bits coarser, one past the floor",
       refused, "True", refused,
       why=W_QUANTUM_REFUSED)


def stats_arrays(path, skip=REPRO_SKIP):
    """Every dataset of a statistics file, by path, as raw bytes."""
    out = {}
    with h5py.File(path) as h:
        def walk(name, obj):
            if isinstance(obj, h5py.Dataset) and not name.startswith(skip):
                out[name] = np.asarray(obj[()]).tobytes()
        h.visititems(walk)
    return out


# The paragraph of the part and the statement of the checks of reproducible().

G_TWO_RUNS = (
    'The time-dependent window of [](#val-levels-device-window), 8 slices of 1024 macroparticles '
    'with shot noise and slippage, is run twice with the device as the run, at 8 threads, with '
    '`run.source_filter` on and again with it off. The device accumulates the source in a '
    'fixed-point number of 64 bits. A sum of integers does not depend on the order in which the '
    'threads of the device reach a cell of the grid, whereas a sum of floating-point numbers does. '
    'The two settings of the filter differ in the pass that converts the accumulated source to a '
    'floating-point number: the first pass of the filter over the source where the filter is on, '
    'and the last pass of the field solve where it is off.')
W_TWO_RUNS = (
    'The value is the number of arrays of the statistics file that differ, as bytes, between the '
    'two runs of one input file. Every dataset is compared except the resolved parameters, the '
    'copy of the input, the time of the run and the timers, and the name of the row gives the '
    'number of arrays compared. The value must be zero, and the two files must contain the same '
    'arrays.')


def reproducible(args, wd, exe):
    """
    Two runs of one input file, bit for bit.

    The deposit accumulates in fixed point so that this holds. Integer addition is
    associative and commutative where float addition is neither, so the order in which
    threads reach a cell cannot reach the answer. This input file is the time-dependent window
    with shot noise, whose eight slices of 1024 macroparticles contend for cells on every
    step. With the float deposit that this one replaced, 54 of the 127 arrays that the file
    then held differed with the filter on and 54 with it off, the field power by 2.0e-07 and
    1.5e-07 and the exit power by 1.6e-08 and 2.2e-08 (validation.md, val-device). The level
    below is exact equality, asserted rather than toleranced.

    A small dark input file is no test, since two runs of a float deposit can already agree
    on one. This input file carries charge, noise and slippage.

    Both filter settings run. They read the source at different points, since with the
    filter on the first of its four source passes converts the accumulator and with it
    off nothing transforms the source and the solve's last pass converts as it reads.
    """
    print("== 9. two runs of one input file, bit for bit ==")
    for on, what in (("T", "the filter on"), ("F", "the filter off")):
        roots = []
        for i in (1, 2):
            root = f"devrep{on}{i}"
            extra = TD_EXTRA + DEV + f"  source_filter = {on}\n"
            r = run(exe, wd, f"{root}.in", BASE.format(root=root, extra=extra), threads="8")
            if r.returncode != 0:
                print(f"FAIL: {root} exited {r.returncode}:\n{r.stdout[-2000:]}")
                ok(f"two runs bit for bit, {what}", "run failed", "exit 0", False, why=W_TWO_RUNS)
                return
            roots.append(root)
        a = stats_arrays(wd / f"{roots[0]}.stats.h5")
        b = stats_arrays(wd / f"{roots[1]}.stats.h5")
        same_keys = sorted(a) == sorted(b)
        differ = [k for k in sorted(a) if same_keys and a[k] != b[k]]
        ok(f"two runs bit for bit, {what}: {len(a)} arrays compared",
           "identical" if same_keys and not differ else f"{len(differ)} differ: {differ[:3]}",
           "every array identical", same_keys and not differ,
           num=len(differ) if same_keys else None, bound=0, kind="max",
           why=W_TWO_RUNS)


# The paragraph of the part and the statements of the checks of migration().

G_MIGRATION = (
    'Slice migration, `run.migrate` ([](#sec-migration)), is a pass on the host at the last step '
    'of an FEL element. Where the beam is resident on the device, the beam and the field are read '
    'back before the pass and the device is released, and the next element uploads the beam as the '
    'pass left it (`fel_device_release`). The first run is the run of large energy spread of '
    '[](#val-levels-migration): a beam with an rms energy spread of 60 in $\\gamma$ through the '
    'line of `tests/bmad/aramis.bmad`, in 16 slices of 3 wavelengths with 1024 macroparticles per '
    'slice and `run.migrate_check` on. Here it has a seed of 10 kW and shot noise by the method '
    '`"first_order"`, so that no slice contains a field at the level of rounding, by whose norm '
    'the lockstep comparison would divide. It is made at 8 threads on the CPU, with the device as '
    'the run, and with the device as the single-precision twin under '
    '`run.fp32_check = "lockstep"`. The last three runs are of a beam of which no particle leaves '
    'its slice, with a relative energy spread of $9 \\times 10^{-8}$, normalized emittances of '
    '$10^{-13}$ m, no seed and no shot noise, through the segment of `tests/bmad/aramis_1seg.bmad` '
    'in 4 slices of 256 macroparticles: two runs on the device with `run.migrate` off and one '
    'with it on.')
W_M_MOVES = (
    'The value is the number of moves of a particle to another slice over the run on the device, '
    'from `<out_root>.migration.txt`. It must exceed 10000, and the charge of the particles that '
    'left the ends of the window must be greater than zero, so that the rows of this run are '
    'measured on a beam that migrates and loses charge.')
W_M_CHARGE = (
    'The value is the largest relative difference, over the diagnostic records of the run on the '
    'device, between the initial charge and the sum of the charge in the window and the charge '
    'dropped before the record, as in the row of conservation of [](#val-levels-migration). The '
    'pass is made on the host in double precision, on the beam that was read back from the device, '
    'so that the difference is the rounding of the sums, and the bound is that of the run on the '
    'CPU.')
W_M_PHASE = (
    'The value is the largest deviation, over the passes of the same run, of the weighted phasor '
    'of the whole beam, $S = \\sum w\\,e^{i\\theta}$, from $S_\\text{before} = S_\\text{after} + '
    'S_\\text{dropped}$, divided by the sum of the weights, as `run.migrate_check` reports it. A '
    'move changes the phase of its particle by a multiple of $2\\pi$ times the number of '
    'wavelengths of a slice, and a drop removes its own term, so that the deviation is rounding on '
    'the device run as on the CPU, and the bound is that of the run on the CPU.')
W_M_WINDOW = (
    'The value is the number of particles of the final dump of the run on the device whose phase '
    'lies outside the window of their slice, $[0, 2\\pi n)$ for a slice of $n = 3$ wavelengths. The '
    'dump is written after the last pass, which must leave every particle inside its slice.')
W_M_POWER = (
    'The value is the relative difference of the power of the window at the last record of the '
    'diagnostic file, the sum over the 16 slices, between the run on the device and the run on the '
    'CPU.')
W_M_GROWN = (
    'The statistics file of the run on the device must contain `run/device_particle_capacity`. '
    'The buffers of the particles on the device are allocated at setup for the largest number of '
    'particles in a slice, and the program records that quantity only where a slice has come to '
    'contain more particles and the buffers were enlarged (`fel_device_ensure_capacity`). The row '
    'shows that the run passes through the enlargement.')
W_M_LEVELS = (
    'The value is the level of the lockstep comparison in the quantity that the row names '
    '([](#val-levels-device-steady)), on the migrating window with the device as twin. The state of '
    'the twin is uploaded before every step from the slices as the last pass left them, and its '
    'buffers are enlarged where a slice has grown. The bounds are those of that part.')
W_M_READONLY = (
    'The diagnostic file `<out_root>.diag.txt` of the run with the device as twin must be '
    'identical, byte for byte, to that of the run on the CPU without a twin. The twin reads the '
    'state of the double-precision run and writes none of it, on a window that migrates as on '
    'one that does not.')
W_M_NOOP_MOVES = (
    'The value is the number of moves in the run on the device with `run.migrate` on of the beam '
    'of small energy spread. The pass must move no particle of that beam.')
W_M_NOOP_TWO = (
    'The longitudinal positions $ct$ of the particles of the final dumps of the two runs on the '
    'device with `run.migrate` off must be identical, particle by particle. The deposit of the '
    'device accumulates in integers, so that two runs of one input file give the same beam, and '
    'the row that follows can require identity.')
W_M_NOOP_SAME = (
    'The longitudinal positions $ct$ of the particles of the final dump of the run with '
    '`run.migrate` on must be identical, particle by particle, to those of the run with it off. '
    'With the key on, the beam is read back and the device is released before the pass at the last '
    'step of the element, and a pass that moves no particle must leave that beam unchanged.')


def migration(args, wd, exe):
    """Slice migration with the device, on check_migration's input files at grid 64."""
    print("== slice migration with the device ==")
    base = cm.BASE.replace("&end\n", "{extra}&end\n")
    # check_migration's heavy input file is a dark quiet start, which suits its accounting and
    # not the instrument. A slice whose field sits at FP64 roundoff normalizes the source
    # and field rows to nothing (validation.md, val-device), and every slippage feeds the
    # tail slice exactly such a field. A seed fills the window and shot noise fills each
    # fresh tail slice, as the time-dependent lockstep input file above does, and the 60 m_e c^2
    # energy spread migrates just as heavily.
    heavy_base = base.replace("shot_noise = F\n  seed_power = 0\n",
                              "seed_power = 1e4\n  seed_waist_size = 30e-6\n  shot_noise = T\n"
                              "  shot_noise_method = \"first_order\"\n  beam.beamlet_min_electrons = 0\n")
    heavy = dict(lat="aramis.bmad", sig_pz="5.282703940115e-03", emit="4e-7", npart=1024,
                 slen="4.8e-9", q="4.803322970853e-14", half="2.4e-9")
    frozen = dict(lat="aramis_1seg.bmad", sig_pz="8.804506566858e-08", emit="1e-13", npart=256,
                  slen="1.2e-9", q="1.200830742713e-14", half="6e-10")

    # 8a. Heavy migration on the device: conservation, phase continuity and window
    # residency by check_migration's own readers, the production band against the CPU,
    # and the enlarged capacity, which the run records in its statistics file.
    run(args.exe, wd, "devm_c.in", heavy_base.format(root="devmc", mig="T", extra="", **heavy), threads="8")
    r = run(args.exe, wd, "devm_d.in", heavy_base.format(root="devmd", mig="T", extra=DEV, **heavy),
            threads="8")
    moved, bdev, drops = cm.read_migration_file(wd, "devmd")
    z, q_win = cm.in_window_charge(wd / "devmd.diag.txt")
    q0 = q_win[0]
    worst = max(abs(q_win[i] + sum(q for zd, q in drops if zd <= zr + 1e-9) - q0) / q0
                for i, zr in enumerate(z))
    ok("migration on the device bites", f"{moved} moves, {sum(q for _, q in drops):.3e} C dropped",
       "> 10000 moves and drops", moved > 10000 and sum(q for _, q in drops) > 0,
       num=moved, bound=10000, kind="min",
       why=W_M_MOVES)
    ok("migration conservation on the device, worst violation", f"{worst:.2e}", "< 1e-10", worst < 1e-10,
       num=worst, bound=1e-10, kind="max",
       why=W_M_CHARGE)
    ok("migration phase continuity on the device, worst deviation", f"{bdev:.2e}", "< 1e-10", bdev < 1e-10,
       num=bdev, bound=1e-10, kind="max",
       why=W_M_PHASE)
    slen = 2 * np.pi * 3
    n_out = sum(int(np.sum((sl["theta"] < -1e-9) | (sl["theta"] >= slen + 1e-9)))
                for sl in beamio.read_slices(wd / "devmd-final.beam.h5", 1e-10, 3e-10))
    ok("migration window residency on the device", f"{n_out} outside", "0", n_out == 0,
       num=n_out, bound=0, kind="max",
       why=W_M_WINDOW)
    nslice = 16
    pc = diag_power(wd, "devmc", nslice)
    pd = diag_power(wd, "devmd", nslice)
    ok("heavy-migration window power, device vs CPU", f"{abs(pd-pc)/pc:.3e}", f"<= {MIG_E2E_CEIL:.1e}",
       abs(pd - pc) / pc <= MIG_E2E_CEIL,
       num=abs(pd - pc) / pc, bound=MIG_E2E_CEIL, kind="max",
       why=W_M_POWER)
    grown = "device_particle_capacity" in scalars(wd / "devmd.stats.h5", "run")
    ok("a migrated slice outgrew the rectangle and the seam grew it", grown, "True", grown,
       why=W_M_GROWN)

    # 8b. Lockstep across migration: the twin re-stages every step over the changed
    # fills, inside the ceilings, and the FP64 path is untouched.
    run(args.exe, wd, "devm_l.in", heavy_base.format(root="devml", mig="T",
        extra=DEV + '  run.fp32_check = "lockstep"\n', **heavy), threads="8")
    s = summary(wd, "devml")
    for q in CEIL:
        ok(f"migrating lockstep worst_{q}", f"{s[q]:.3e}", f"<= {CEIL[q]:.1e}", s[q] <= CEIL[q],
           num=s[q], bound=CEIL[q], kind="max",
           why=W_M_LEVELS)
    same = (wd / "devml.diag.txt").read_bytes() == (wd / "devmc.diag.txt").read_bytes()
    ok("migrating FP64 diag byte-identical, device twin on vs off", same, "True", same,
       why=W_M_READONLY)

    # 8c. The no-op, exact. The frozen input file is dark, so its power is FP32 noise and says
    # nothing. The read-back beam is what carries the check. With zero moves the
    # migrate = T run differs from migrate = F only in where the readback happened, so the
    # final beam dumps must agree exactly. The fixed-point deposit leaves two migrate = F
    # runs of this input file identical, so both comparisons below are equality.
    run(args.exe, wd, "devm_f1.in", base.format(root="devmf1", mig="F", extra=DEV, **frozen), threads="8")
    run(args.exe, wd, "devm_f2.in", base.format(root="devmf2", mig="F", extra=DEV, **frozen), threads="8")
    run(args.exe, wd, "devm_t.in", base.format(root="devmt", mig="T", extra=DEV, **frozen), threads="8")
    moved = cm.read_migration_file(wd, "devmt")[0]
    z1 = beam_z(wd / "devmf1-final.beam.h5")
    z2 = beam_z(wd / "devmf2-final.beam.h5")
    zt = beam_z(wd / "devmt-final.beam.h5")
    ok("migration no-op on the device: moves", moved, "0", moved == 0,
       num=moved, bound=0, kind="max",
       why=W_M_NOOP_MOVES)
    ok("two migrate = F device runs, final beam z", "identical" if np.array_equal(z1, z2)
       else f"{float(np.max(np.abs(z1 - z2))) / 3e-10:.2e} spacings",
       "identical", np.array_equal(z1, z2),
       why=W_M_NOOP_TWO)
    ok("migration no-op on the device: migrate T vs F final beam z",
       "identical" if np.array_equal(zt, z1)
       else f"{float(np.max(np.abs(zt - z1))) / 3e-10:.2e} spacings",
       "identical", np.array_equal(zt, z1),
       why=W_M_NOOP_SAME)


def beam_z(path):
    """Every particle's longitudinal position c*t [m] from an openPMD beam dump, in the
    file's own order. Bmad's dumps hold z as a constant and the coordinate in time."""
    with h5py.File(path) as h5:
        rec = h5["data"][list(h5["data"].keys())[0]]["particles"]
        name = list(rec.keys())[0]
        return 2.99792458e8 * np.asarray(rec[name]["time"][...], dtype=float)


def dumps_identical(fa, fb):
    """Whether two openPMD dumps hold the same datasets to the bit, meta excluded."""
    with h5py.File(fa) as a, h5py.File(fb) as b:
        names = []
        a.visititems(lambda n, o: names.append(n)
                     if isinstance(o, h5py.Dataset) and not n.startswith(("meta/", "timing/")) else None)
        return all(n in b and np.array_equal(a[n][()], b[n][()]) for n in names)


def harm_powers(wd, root, window=False):
    """Exit power of the fundamental and the third harmonic from the stats file, the
    window's sum when time dependent."""
    with read_stats(wd / f"{root}.stats.h5") as st:
        p1 = st["field/total/power"][-1]
        p3 = st["field/harm3/total/power"][-1]
    if window:
        return float(np.sum(p1)), float(np.sum(p3))
    return float(p1[0]), float(p3[0])


G_OFFSETS = (
    "The lattice is the planar undulator of 40 periods of `tests/scripts/check_element_offsets.py` "
    "([](#val-levels-element-offsets)) with an `x_offset`, a `y_offset`, a `kx`, an `hkick` and a "
    "`vkick` set on the element together. A beam of 256 macroparticles in beamlets of 4, without "
    "a seed and without shot noise, is tracked in the averaged model on a grid of 64 points, on "
    "the CPU and on the device.")
W_OFFSETS = (
    "The value is the largest difference of a transverse position of a particle in the final dump "
    "between the run on the device and the run on the CPU, divided by the largest magnitude of a "
    "position in the run on the CPU, or the same ratio of the transverse momenta where that is "
    "the larger. The device applies the offsets, the focusing of `kx` and the kicks in its "
    "single-precision transverse maps. The bound is $5\\times10^{-5}$.")


def element_offsets(args, wd, exe):
    """The offset probe of check_element_offsets.py with every attribute set, an
    x_offset and y_offset, a kx and a kick, run on the device and on the CPU, averaged
    mode, radiation off: the exit orbits agree at the device's single precision."""
    import check_element_offsets as eo
    (wd / "offset_probe.bmad").write_bytes((pathlib.Path(args.latdir) / "offset_probe.bmad").read_bytes())
    (wd / "dev_offset_all.bmad").write_text("call, file = offset_probe.bmad\n" + eo.CASES["all"])
    orbit = {}
    for tag, extra in (("cpu", ""), ("dev", DEV)):
        name = f"devoff_{tag}"
        run(exe, wd, name + ".toml", eo.NML.replace("grid_n_pts = 33", "grid_n_pts = 64")
            .format(lat="dev_offset_all.bmad", root=name, extra=extra))
        orbit[tag] = eo.exit_orbit(wd, name)
    diff = 0.0
    for rows in ((0, 1), (2, 3)):
        num = np.abs(orbit["dev"][rows, :] - orbit["cpu"][rows, :]).max()
        den = np.abs(orbit["cpu"][rows, :]).max()
        diff = max(diff, num / den)
    ok("device vs CPU, exit orbit with an x_offset, y_offset, kx and kick (all)", f"{diff:.3e}",
       f"<= {OFFSET_CEIL:.1e}", diff <= OFFSET_CEIL, num=diff, bound=OFFSET_CEIL, kind="max", why=W_OFFSETS)


G_UNDULATOR = (
    'One slice radiates in 55 periods of the planar undulator of FLASH1, the line `SEG55` of '
    '`tests/bmad/und_flash1.bmad`, at a wavelength of 13.7 nm. The slice has 62 electrons in 512 '
    'macroparticles with shot noise, a normalized emittance of $10^{-14}$ m and a relative energy '
    'spread of $10^{-6}$. The window is of 129 wavelengths, which contains the whole pulse, on a '
    'transverse grid of 128 points with the source filter off. The run is made on the device and '
    'on the CPU at 4 threads. It is the run of 55 periods of '
    '[](#val-levels-undulator-spectrum-one-slice) in a longer window, and '
    '[](#val-levels-undulator-spectrum) defines the on-axis spectrum, the width, $N$ and $S_j$ of '
    'the notes. The first six rows are the rows of the on-axis spectrum of that part, evaluated on '
    'the pulse of the device, which is computed in single precision. The run has '
    '`run.device_stats = "host"`, so that the bunching of the notes is reduced in double '
    'precision. The last row compares the '
    'planes of the pulse of the device with those of the pulse of the CPU. The rows are recorded '
    'by `on_device` of `tests/scripts/check_undulator_spectrum.py`.')


def undulator_spectrum(args, wd, exe):
    """The 55-period FLASH1 undulator of check_undulator_spectrum.py on the device: its
    on_device() runs the emitter on the device and on the CPU and holds the rows."""
    global FAILED
    import check_undulator_spectrum as us
    (wd / "und_flash1.bmad").write_bytes((pathlib.Path(args.latdir) / "und_flash1.bmad").read_bytes())
    if not us.on_device(exe, wd):
        FAILED = True


G_GENESIS = (
    "Genesis4 runs the planar undulator of 3.96 m of [](#val-levels-device-harmonics-window) on a "
    "window of 8 slices of one wavelength, with shot noise, a current of 3000 A, a seed of 5 kW, "
    "a third harmonic without a seed and a transverse grid of 64 points. Its initial particles and "
    "its initial field are converted to openPMD and are the start of a run on the CPU and of a "
    "run on the device, at 8 threads, with the members 1 and 3 of the field set. A step of "
    "Genesis4 slips the field by three slices on this window, and `run.step_slip_max` is set to 0, "
    "which admits such a step. The power of each member, summed over the slices, is compared "
    "along the undulator with that of Genesis4. The device run has `run.device_stats = "
    "\"host\"`, so that these powers are reduced in double precision. The script prints the two "
    "differences of the run on the CPU and does not check them.")
W_GENESIS = (
    "The value is the largest difference along the undulator between the power of a member in "
    "the run on the device and in the run of Genesis4, each summed over the slices of the "
    "window, divided by the largest power of that member in the run of Genesis4. For the third "
    "harmonic the first eighth of the records is omitted. The bounds are those of the comparison "
    "of the device with the CPU in [](#val-levels-device-harmonics), and no bound was derived for "
    "the comparison with Genesis4.")


def genesis_harmonics(args, wd, exe):
    """check_harmonics' planar input file made time dependent, with shot noise, at grid 64: one
    Genesis reference, its starting state imported by the CPU and the device."""
    (wd / "devg_planar.lat").write_text(ch.GENESIS_LAT)
    genesis_input = ch.GENESIS_INPUT.replace("ngrid=256", "ngrid=64").replace("shotnoise=0\n", "shotnoise=true\n")
    genesis_input = genesis_input.replace("lattice=planar.lat", "lattice=devg_planar.lat").replace("rootname=H3", "rootname=DEVG")
    genesis_input = genesis_input.replace("&field\npower=5e3", "&time\nslen=8e-10\nsample=1\n&end\n\n&field\npower=5e3")
    genesis_input = genesis_input.replace("H3-initial", "DEVG-initial").replace("H3-final", "DEVG-final")
    (wd / "DEVG.in").write_text(genesis_input)
    r = subprocess.run([args.genesis, "DEVG.in"], cwd=wd, capture_output=True, text=True,
                       env=dict(os.environ, FI_PROVIDER="tcp"))
    if r.returncode != 0:
        print(f"FAIL: genesis exited {r.returncode}:\n{r.stdout[-2000:]}\n{r.stderr[-500:]}")
        sys.exit(1)
    for src, dst in (("DEVG-initial.par.h5", "DEVG-initial.beam.h5"),
                     ("DEVG-initial.fld.h5", "DEVG-initial.wf.h5")):
        convert_genesis.to_openpmd(wd / src, wd / dst)
    # Genesis4's own run slips the field three slices a step here, and the comparison is of
    # the two codes on that input. run.step_slip_max refuses it for a loaded beam, so the
    # key is at 0.
    imp = ch.NML_IMPORT.replace('transport_model = "genesis"', 'transport_model = "bmad"').replace(
        "{extra}&end", "  step_slip_max = 0\n{extra}&end")
    curves = {}
    # The levels were recorded with the powers of the device run reduced in double precision.
    for tag, extra in (("cpu", ""), ("dev", DEV + '  run.device_stats = "host"\n')):
        name = f"devg_{tag}"
        (wd / (name + ".toml")).write_text(to_groups(imp.format(lat="dev_planar.bmad", root=name,
            beam="DEVG-initial.beam.h5", field="DEVG-initial.wf.h5", extra=extra)))
        r = subprocess.run([str(exe), name + ".toml"], cwd=wd, capture_output=True, text=True,
                           env={"OMP_NUM_THREADS": "8", "PATH": "/usr/bin:/bin"})
        if r.returncode != 0:
            print(f"FAIL: {name} exited {r.returncode}:\n{r.stdout[-3000:]}")
            sys.exit(1)
        with read_stats(wd / f"{name}.stats.h5") as st:
            curves[tag] = (st["field/total/power"][:].sum(axis=1), st["field/harm3/total/power"][:].sum(axis=1))
    with h5py.File(wd / "DEVG.out.h5") as h5:
        p1g = h5["Field/power"][:].sum(axis=1)
        p3g = h5["Field3/power"][:].sum(axis=1)

    def level(p1b, p3b):
        n = min(len(p1g), len(p1b))
        lo = n // 8
        return (float(np.max(np.abs(p1b[:n] - p1g[:n])) / np.max(p1g[:n])),
                float(np.max(np.abs(p3b[lo:n] - p3g[lo:n])) / np.max(p3g[:n])))

    c1, c3 = level(*curves["cpu"])
    d1, d3 = level(*curves["dev"])
    print(f"--- Genesis TD harmonic reference at grid 64: CPU P1 {c1:.3e} P3 {c3:.3e} (the anchor)")
    ok("device vs Genesis, TD planar with shot noise, P1", f"{d1:.3e}", f"<= {E2E_CEIL:.1e}", d1 <= E2E_CEIL,
       num=d1, bound=E2E_CEIL, kind="max", why=W_GENESIS)
    ok("device vs Genesis, TD planar with shot noise, P3", f"{d3:.3e}", f"<= {H_E2E_CEIL:.1e}", d3 <= H_E2E_CEIL,
       num=d3, bound=H_E2E_CEIL, kind="max", why=W_GENESIS)


if __name__ == "__main__":
    sys.exit(main())
