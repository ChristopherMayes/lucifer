#!/usr/bin/env python3
"""
Phasing checks (manual sec-phasing): how the phase between beam and field
behaves between undulator segments, held by symmetries, closed forms and Genesis itself.

  1. Re-anchor baseline, in relative mode, the default. Scanning an inter-segment gap
     by fractions of 2 gamma^2 lambda leaves the bunching phase entering the next
     segment flat. This is the transcription of Genesis's drift autophasing, and
     Genesis is flat under the same scan. The residual is a slow adiabatic trend.
  2. The z_offset knob. Displacing the downstream wiggler by delta, a standard Bmad
     misalignment anchored at the nominal position, shifts that phase by exactly
     -2 pi delta / (2 gamma^2 lambda). That is the analytic drift slip rate, with no fit.
  3. Cross-mode identity. In absolute mode, bmad_com[absolute_time_tracking] = T in the
     lattice and honored through Bmad's own resolver, the same phase arrives through the
     real gap length instead. The absolute-mode gap scan must reproduce the
     relative-mode knob scan point by point.
  4. Phase-shifter parity against Genesis4. Genesis scans the PHASESHIFTER phi. The
     PHASESHIFTER needs a finite length to register, since a zero-length one silently
     does nothing. Lucifer scans z_offset with delta = phi * 2 gamma^2 lambda / (2 pi).
     The physical scan is the same, and the bunching-phase curves must agree point by
     point. This anchors the sign convention, "delay goes backwards", against
     Genesis's own element.
  5. Chicane. A four-bend closed bump sits between segments. The Bmad seam tracks the
     beam, and the radiation drifts the chord taken from ele%floor. Relative mode drops
     the geometric fraction, as in Genesis, where a chicane is always autophasing.
     Absolute mode ramps with the bend angle at the slope of d(arc - chord)/d(angle)
     from an independent geometric computation. That computation is checked in turn
     against the textbook small-angle path lengthening theta^2 (2 L_bend/3 + L_drift).
     The unaveraged ledger closes across a chicane sandwich.
  6. Time-dependent chicane: the window rotations that the geometric delay produces.
     The steady-state sections above never exercise them, since slippage does nothing
     with one slice. A delay of a few wavelengths must bank exactly floor(delay/lambda)
     more escaped slices than the straight-line twin of the same arc length. The run
     must be byte-identical at 4 and 8 threads.
  7. Refusals. A break that is not a closed bump. A bend under the genesis-model
     interludes. A z_offset exceeding its upstream break. A z_offset on the first
     element, which has no break to displace into.

Run by the validation suite. Exits nonzero on failure. Needs genesis4 for section 4.
"""

from __future__ import annotations

import os
import argparse
import pathlib
import subprocess
import sys

import h5py
import numpy as np

import convert_genesis
from checkrec import group, purpose, record
from lucifer.flat import to_toml as to_groups

import pool

FAILED = False

TWO_G2L = 2 * 11357.82**2 * 1e-10       # 2 gamma^2 lambda: one full turn of gap phase.
LAM = 1e-10

# Each comment gives the level the check reads. docs/validation.md
# (val-phasing-between-segments-measured) records the levels.
TOL_FLAT = 5e-3          # The adiabatic trend of the re-anchor baseline spans 1.5e-3.
TOL_KNOB = 5e-3          # Knob ramp against the exact analytic slope: 1.5e-3.
TOL_XMODE = 5e-3         # Absolute gap scan against relative knob scan: 1.2e-3.
TOL_PARITY = 1e-6        # Knob curve against PHASESHIFTER, from shared dumps: 2.4e-8.
TOL_CHIC_SLOPE = 2e-3    # Absolute chicane ramp against the geometric slope: 6.8e-4,
                         #   with 583 wavelengths of delay at the base angle.
TOL_LEDGER = 1e-4        # Unaveraged ledger closure across the chicane: 1.5e-13.
TOL_CF = 1e-6            # The 2D trace against the small-angle closed form: 6.4e-8.
TOL_POWER = 1e-6         # Exit power against phi, the knob against Genesis's shifter, from
                         #   shared dumps: 1.3e-8. Independently loaded beams read 1.4e-4,
                         #   which measures the loaders, so this check shares the start.

# The paragraphs and the statements that the page of levels prints for this section.

PURPOSE = (
    "The section checks the phase of the beam relative to the field between two undulator "
    "segments ([](#sec-phasing)): its dependence on the gap between the segments, on the "
    "displacement `z_offset` of the second undulator and on the mode of time tracking of Bmad, "
    "and the delay of a chicane. The line is two helical undulators of 30 periods of 15 mm at the "
    "energy and the wavelength of the Benchmark1-SASE line, in a steady state with a seed of "
    "10 MW unless a part states otherwise. The quantity that is compared is the bunching phase of "
    "the diagnostic file at a record of the second undulator. Genesis4 is run for the comparison "
    "with its `PHASESHIFTER` element. The script is `tests/scripts/check_phasing.py`.")

G_SCAN = (
    "Three scans of six points are made under the interlude model of Genesis4, with "
    "`run.transport_model = \"genesis\"`. In the first the gap of 0.30 m is lengthened by $k/8$ of "
    "$2\\gamma^2\\lambda$, $k = 0, \\dots, 5$, in the relative mode of time tracking. In the "
    "second the gap is fixed and the second undulator is displaced by the same lengths through "
    "its `z_offset`. The third repeats the first with `bmad_com[absolute_time_tracking] = T` in "
    "the lattice. The bunching phase is read at the first record at or beyond $z = 0.76$ m, and "
    "each scan is reduced to the differences from its first point. In the scan of `z_offset` that "
    "record is the end of the first integration step of the second undulator. In the two scans "
    "of the gap it is the end of that step for $k \\le 3$ and the end of the gap, at the entrance "
    "of the second undulator, for $k = 4$ and 5, whose gap ends beyond 0.76 m.")
BASELINE = (
    "The value is the range, in radians, of the bunching phase over the scan of the gap in the "
    "relative mode. In that mode each segment begins at the phase of resonance, so that the phase "
    "does not follow the gap. The range contains a slow trend with the length of the gap and the "
    "change of the record at which the phase is read.")
KNOB = (
    "The value is the largest deviation, in radians, of the bunching phase over the scan of "
    "`z_offset` from $-2\\pi\\delta/(2\\gamma^2\\lambda)$, where $\\delta$ is the displacement, "
    "after the differences of the scan of the gap in the relative mode have been subtracted point "
    "by point. The slope is the rate at which a drift slips the beam relative to the light, and "
    "no parameter is fitted.")
CROSS_MODE = (
    "The value is the largest difference, in radians, between the bunching phase of the scan of "
    "the gap in the absolute mode and that of the scan of `z_offset` in the relative mode, point "
    "by point. In the absolute mode the phase of the carrier is retained across the break, so "
    "that a longer gap must shift the phase as the displacement of the undulator by the same "
    "length does.")

G_SHIFTER = (
    "Genesis4 writes the initial beam and the initial field of the line once, and both codes begin "
    "from these dumps, which `tests/scripts/convert_genesis.py` converts to openPMD for Lucifer. "
    "Genesis4 then scans the phase $\\phi = 2\\pi k/8$, $k = 0, \\dots, 5$, of a `PHASESHIFTER` "
    "element of length 15 mm at the middle of the break, and Lucifer scans `z_offset` at "
    "$\\delta = \\phi\\,2\\gamma^2\\lambda/2\\pi$. The element has a finite length because Genesis4 "
    "applies no phase for an element of zero length. The start is shared because beams that the "
    "two codes load independently differ by their loads, which would then be what the rows "
    "measure.")
PARITY = (
    "The value is the largest difference, in radians, between the bunching phase of Lucifer and "
    "that of Genesis4 over the six points, each as its difference from the first point and each "
    "one integration step into the second undulator. The row thereby compares the sign of the "
    "displacement with that of the element of Genesis4, $\\theta \\to \\theta - \\phi$.")
POWER = (
    "The value is the largest relative difference, over the six points, between the power at the "
    "exit of the line in Lucifer and in Genesis4. The exit power depends on the phase at which "
    "the beam enters the second undulator, so that the row shows that the displacement acts on "
    "the interaction as the phase shifter of Genesis4 does, and not on the recorded phase alone.")

G_CHICANE = (
    "A closed bump of four sector bends of 50 mm, with drifts of 25 mm between them, stands "
    "between the two undulators and is tracked by Bmad. The bend angle is scanned over six values "
    "from 1 mrad, in steps that lengthen the path of the beam by about an eighth of a wavelength. "
    "The delay of the beam relative to the light, which is the arc less the chord, is computed by "
    "the script from a trace of the reference orbit in two dimensions, independently of the floor "
    "coordinates that the program uses. The bunching phase is read at the first record at or "
    "beyond $z = 0.83$ m, inside the second undulator.")
CHICANE_RELATIVE = (
    "The value is the range, in radians, of the bunching phase over the scan of the bend angle in "
    "the relative mode. In that mode the fraction of a wavelength of the delay is omitted, so "
    "that the phase does not follow the angle. The bound is that of the scan of the gap.")
CHICANE_ABSOLUTE = (
    "The value is the largest difference, in radians, between the bunching phase over the scan in "
    "the absolute mode and $-2\\pi$ times the delay of the trace in wavelengths, each as its "
    "difference from the first point. The delay at the first angle is 583 wavelengths, and the "
    "row compares its change over the scan.")
SMALL_ANGLE = (
    "The value is the largest relative difference, over the six angles, between the delay of the "
    "trace and the small-angle form $\\theta^2(2L_b/3 + L_d)$, where $L_b$ is the length of a bend "
    "and $L_d$ that of a drift between two bends. The two are independent derivations of one "
    "delay. The small-angle form is the term of lowest order in the angle, its relative error is "
    "of second order, and $\\theta^2$ is $10^{-6}$ at these angles, which is the bound.")
LEDGER = (
    "The value is the largest change, over the records of a run in which both undulators are "
    "unaveraged and the chicane is at its first angle, of the sum $E_{\\mathrm{beam}} + U + "
    "U_{\\mathrm{esc}} - U_{\\mathrm{sp}} + E_{\\mathrm{rad}}$ of the energy ledger "
    "([](#sec-ledger)), relative to the sum of the largest magnitudes of $E_{\\mathrm{beam}}$ and "
    "of $U$. The ledger has a row for each record inside an unaveraged element, so that the check "
    "shows that the sum is the same after the chicane as before it.")

G_SLICES = (
    "The chicane is run time-dependent in the relative mode, in a window of 16 slices of one "
    "wavelength with a seed of 1 MW and `run.keep_escaped_field` on, at bend angles whose delay "
    "by the small-angle form is 3.5, 6.5 and 10.5 wavelengths. A second lattice replaces the bump "
    "by a straight pipe of the same arc length, so that the two runs differ in the delay alone. "
    "Each delay lies at the middle of the interval between two integers, because at an integer "
    "the difference between the trace and the small-angle form would decide the count.")
SLICE_COUNT = (
    "The value is the largest difference, over the three angles, between the number of slices "
    "that the run with the chicane sends to the bank in excess of the run with the straight pipe "
    "and $\\lfloor \\mathrm{delay}/\\lambda \\rfloor$ of the trace. The number of banked slices "
    "is the number of rows of the group `lucifer/pulse` of the pulse file. The bound of 0.5 "
    "admits the equality alone.")
SLICE_THREADS = (
    "The value is 0 where the run at 3.5 wavelengths of delay gives, with 4 threads and with 8 "
    "threads, diagnostic files that are identical byte for byte and final fields whose every "
    "dataset is equal value for value, and 1 otherwise. The name of the row states one thread "
    "where the script runs four. The bound of 0.5 admits the identity alone.")

G_REFUSE = (
    "Each row is a run that must end with a nonzero exit status and with the named words in its "
    "output ([](#sec-phasing)).")
R_OPEN = (
    "A break of three of the four bends, which is not a closed bump, must be refused with the "
    "words `NOT A CLOSED BUMP`, since the light would leave the axis of the next undulator.")
R_GENESIS_BEND = (
    "The chicane under `run.interlude_model = \"genesis\"` must be refused with the words "
    "`GENESIS-MODEL INTERLUDE`, since the drifts and the quadrupoles of that model cannot "
    "represent a bend.")
R_OFFSET_LARGE = (
    "A `z_offset` of 0.35 m on the second undulator, behind a break of 0.30 m, must be refused "
    "with the words `EXCEEDS ITS UPSTREAM BREAK`.")
R_OFFSET_FIRST = (
    "A `z_offset` on the first undulator of the line, which has no break upstream of it, must be "
    "refused with the words `NO UPSTREAM BREAK`.")

LAT2SEG = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 15
beginning[beta_b] = 15
{absline}
UND: wiggler, l = 0.45, l_period = 0.015, field_calc = helical_model, &
      b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light, &
      fel_method = averaged, ds_step = 0.015
UND2: UND, z_offset = {zoff}
D: pipe, l = {gap}
SEG: line = (UND, D, UND2)
use, SEG
{modeline}
"""

# The grids here are powers of two, as in check_harmonics and for the same reason. This
# check compares a phase curve and the exit power against Genesis at 1e-6, and until
# release 4.6.16 Genesis propagated the field half a wavenumber out when ngrid was even,
# so the scans ran at 151 and 63: against 4.6.15 at 128 and 64 the two Genesis checks
# read 1.0e-6 and 1.0e-5. Against 4.6.16 at 128 they read 2.4e-8 and 1.3e-8.
# docs/validation.md (val-the-transverse-grid) has the account.

LATCHIC = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 15
beginning[beta_b] = 15
{absline}
UND: wiggler, l = 0.45, l_period = 0.015, field_calc = helical_model, &
      b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light, &
      fel_method = averaged, ds_step = 0.015
ANG = {ang}
B1: sbend, l = 0.05, g =  ANG / 0.05
B2: sbend, l = 0.05, g = -ANG / 0.05
B3: sbend, l = 0.05, g = -ANG / 0.05
B4: sbend, l = 0.05, g =  ANG / 0.05
DD: pipe, l = 0.025
SEG: line = (UND, DD, {mid}, DD, UND)
use, SEG
{modeline}
"""
CHIC_MID = "B1, DD, B2, DD, B3, DD, B4"
OPEN_MID = "B1, DD, B2, DD, B3"          # Three bends: NOT a closed bump.

UNAVG = "wiggler::*[FEL_METHOD] = unaveraged"

NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{tag}.bmad"
  out_root = "{tag}"
  source_filter = F
  lambda0 = 1e-10
  interlude_model = '{imodel}'
  transport_model = '{transport}'
  beam.n_particle = 8192
  beamlet_size = 8
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  seed_power = 1e7
  seed_waist_size = 30e-6
  grid_n_pts = 128
  grid_half_width = 2e-4
  ran_seed = 777
  write_diag = T
/
"""

LATSTRAIGHT = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 15
beginning[beta_b] = 15
{absline}
UND: wiggler, l = 0.45, l_period = 0.015, field_calc = helical_model, &
      b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light, &
      fel_method = averaged, ds_step = 0.015
DD: pipe, l = 0.025
STR: pipe, l = 0.275               ! ARC-MATCHED to the bump (5*0.025 + 4*0.05 = 0.325
                                   ! total with the flanking DDs), so the two runs share
                                   ! the autophase term and only the geometric delay differs.
SEG: line = (UND, DD, STR, DD, UND)
use, SEG
{modeline}
"""

NML_TD = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{tag}.bmad"
  out_root = "{tag}"
  source_filter = F
  lambda0 = 1e-10
  interlude_model = 'bmad'
  transport_model = '{transport}'
  beam.n_particle = 2048
  beam.bunch_charge = 1.6e-14
  beam.z_distribution = "GRID"
  beam.z_min = -8e-10
  beam.z_max = 8e-10
  beam.sig_pz = 8.804506566858e-05
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beamlet_size = 8
  shot_noise = F
  seed_power = 1e6
  seed_waist_size = 30e-6
  grid_n_pts = 64
  grid_half_width = 2e-4
  window_length = 1.6e-9
  n_wavelength = 1
  ran_seed = 777
  keep_escaped_field = T
  write_diag = T
/
"""

GEN_INPUT = """&setup
rootname={root}
lattice={lat}
beamline=SEG
lambda0=1e-10
gamma0=11357.82
delz=0.015
shotnoise=0
nbins = 8
field_global_stat = true
&end

&field
power=1e7
dgrid=2.000000e-04
ngrid=128
waist_size=30e-6
&end

&beam
current=3000
delgam=1.000000
ex=4.000000e-07
ey=4.000000e-07
betax=15
betay=15
&end

&track
fft_fieldsolver = true
&end
"""

GEN_PREP = """&setup
rootname=psp
lattice=ps0.lat
beamline=SEG
lambda0=1e-10
gamma0=11357.82
delz=0.015
shotnoise=0
nbins = 8
&end

&field
power=1e7
dgrid=2.000000e-04
ngrid=128
waist_size=30e-6
&end

&beam
current=3000
delgam=1.000000
ex=4.000000e-07
ey=4.000000e-07
betax=15
betay=15
&end

&write
field = PSP-initial
beam = PSP-initial
&end
"""

GEN_IMPORT = """&setup
rootname={root}
lattice={lat}
beamline=SEG
lambda0=1e-10
gamma0=11357.82
delz=0.015
shotnoise=0
nbins = 8
field_global_stat = true
&end

&importfield
file = PSP-initial.fld.h5
&end

&importbeam
file = PSP-initial.par.h5
&end

&track
fft_fieldsolver = true
&end
"""

# lambda0 and beamlet_size come from this namelist. An openPMD beam file carries the slice
# partition and not the radiation it was sliced on. Both match GEN_PREP, which writes the
# shared dumps.
NML_IMP = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{tag}.bmad"
  out_root = "{tag}"
  source_filter = F
  beam.file = "PSP-initial.beam.h5"
  field.file = "PSP-initial.wf.h5"
  lambda0 = 1e-10
  beamlet_size = 8
  interlude_model = '{imodel}'
  transport_model = '{transport}'
  write_diag = T
/
"""

GEN_LAT_PS = """UND: undulator = {{ lambdau=0.015000, nwig=30, aw=0.84853, helical=True}};
D1: drift = {{ l = 0.1425 }};
PS: PHASESHIFTER = {{ l = 0.015, phi = {phi} }};
D2: drift = {{ l = 0.1425 }};
SEG: line={{UND,D1,PS,D2,UND}};
"""


def check(name, value, tol, note="", why=None):
    global FAILED
    ok = value <= tol
    print(f"--- {name}: {value:.3e} (check {tol:.0e}) {note} {'ok' if ok else '** FAIL **'}")
    record(name, value, tol, "max", ok, why=why)
    if not ok:
        FAILED = True


def wrap(dp):
    return (np.asarray(dp) + np.pi) % (2 * np.pi) - np.pi


def run(exe, wd, tag, lat_text, imodel="bmad", extra="", nml_t=None, threads="4",
        transport="bmad"):
    (wd / f"{tag}.bmad").write_text(lat_text)
    nml = (nml_t or NML).format(tag=tag, imodel=imodel, transport=transport)
    if extra:
        nml = nml.replace("/\n", extra + "/\n")
    (wd / f"{tag}.toml").write_text(to_groups(nml))
    r = subprocess.run([str(exe), f"{tag}.toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})
    if r.returncode != 0:
        print(f"FAIL: {tag} exited {r.returncode}:\n{r.stdout[-2000:]}")
        sys.exit(1)


def refuse(exe, wd, tag, lat_text, fragment, imodel="bmad", transport="bmad"):
    (wd / f"{tag}.bmad").write_text(lat_text)
    (wd / f"{tag}.toml").write_text(to_groups(NML.format(tag=tag, imodel=imodel,
                                                       transport=transport)))
    r = subprocess.run([str(exe), f"{tag}.toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
    return r.returncode != 0 and fragment in (r.stdout + r.stderr)


def bphase(wd, tag, z_probe):
    d = np.loadtxt(wd / f"{tag}.diag.txt").reshape(-1, 1, 12)
    z = d[:, 0, 0]
    return float(d[np.searchsorted(z, z_probe), 0, 5])


def exit_power(wd, tag):
    d = np.loadtxt(wd / f"{tag}.diag.txt").reshape(-1, 1, 12)
    return float(d[-1, 0, 2])


def escaped_count(wd, tag):
    """How many slices the run banked: the rows of the pulse's lucifer/pulse group, one
    per banked plane, as the escaped file has one plane per banked slice."""
    with h5py.File(wd / f"{tag}-pulse.wf.h5") as h5:
        return h5["lucifer/pulse/zTransmit"].shape[0]


def chicane_delay(ang):
    """arc - chord of the four-bend closed bump, from exact 2D geometry and independent
    of the walk's floor arithmetic. The bends have arc length lb and bend angles +a, -a,
    -a, +a, with drifts ld between. The outer DD pieces add straight length only."""
    lb, ld = 0.05, 0.025
    # Trace the reference as (x, z, angle). A bend of angle a is a chord of
    # lb*sin(a/2)/(a/2) at heading (angle_in + a/2). A drift is ld at the current heading.
    x = z = th = 0.0
    arc = 0.0
    for piece, a in (("b", ang), ("d", 0), ("b", -ang), ("d", 0), ("b", -ang), ("d", 0), ("b", ang)):
        if piece == "b":
            c = lb * np.sin(a / 2) / (a / 2)
            x += c * np.sin(th + a / 2)
            z += c * np.cos(th + a / 2)
            th += a
            arc += lb
        else:
            x += ld * np.sin(th)
            z += ld * np.cos(th)
            arc += ld
    # The outer DD pieces are straight and cancel in arc - chord.
    chord = np.hypot(x, z)
    return arc - chord


def main():
    global FAILED
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir")
    ap.add_argument("--exe", required=True)
    ap.add_argument("--genesis", required=True)
    args = ap.parse_args()
    wd = pathlib.Path(args.workdir)
    wd.mkdir(parents=True, exist_ok=True)
    exe = pathlib.Path(args.exe).resolve()

    NSCAN = 6
    ABS = "bmad_com[absolute_time_tracking] = T"
    purpose(PURPOSE)

    # ------------------------------------------------------------------
    with group("scan", "The gap and the displacement of the second undulator", G_SCAN):
        print("== re-anchor baseline + z_offset knob + cross-mode identity ==")

        # The scan points are independent processes. The pool runs them a few at a time,
        # with the same configurations, thread counts and tolerances.
        jobs = []
        for k in range(NSCAN):
            f = k / 8
            jobs.append(lambda k=k, f=f: run(exe, wd, f"pb{k}", LAT2SEG.format(absline="",
                zoff="0", gap=f"{0.30 + f * TWO_G2L:.12e}", modeline=""), imodel="genesis", transport="genesis"))
            jobs.append(lambda k=k, f=f: run(exe, wd, f"pk{k}", LAT2SEG.format(absline="",
                zoff=f"{f * TWO_G2L:.12e}", gap="0.30", modeline=""), imodel="genesis", transport="genesis"))
            jobs.append(lambda k=k, f=f: run(exe, wd, f"px{k}", LAT2SEG.format(absline=ABS,
                zoff="0", gap=f"{0.30 + f * TWO_G2L:.12e}", modeline=""), imodel="genesis", transport="genesis"))
        pool.run_all(jobs, threads_per_job=4)
        base_bp = [bphase(wd, f"pb{k}", 0.76) for k in range(NSCAN)]
        knob_bp = [bphase(wd, f"pk{k}", 0.76) for k in range(NSCAN)]
        xmode_bp = [bphase(wd, f"px{k}", 0.76) for k in range(NSCAN)]

        d_base = wrap(np.array(base_bp) - base_bp[0])
        check("re-anchor baseline: gap scan flat (rad, span)", float(np.ptp(d_base)), TOL_FLAT,
              why=BASELINE)

        d_knob = wrap(np.array(knob_bp) - knob_bp[0])
        expect = wrap(-2 * np.pi * np.arange(NSCAN) / 8)
        resid = float(np.max(np.abs(wrap(d_knob - expect - d_base))))   # trend-corrected
        check("z_offset knob vs -2pi delta/(2 gamma^2 lambda)", resid, TOL_KNOB, why=KNOB)

        d_x = wrap(np.array(xmode_bp) - xmode_bp[0])
        check("cross-mode identity: absolute gap scan == knob scan",
              float(np.max(np.abs(wrap(d_x - d_knob)))), TOL_XMODE, why=CROSS_MODE)

    # ------------------------------------------------------------------
    with group("phase-shifter", "The phase shifter of Genesis4", G_SHIFTER):
        print("== phase-shifter parity vs Genesis4 (SHARED initial dumps) ==")

        # Both codes start from the same particles and field, from dumps Genesis writes once.
        # The two loaders are written independently. Power compared on independently
        # generated beams measures the loaders rather than the phasing, at 1.4e-4 against a
        # 2.2e-2 power swing.

        (wd / "ps0.lat").write_text(GEN_LAT_PS.format(phi="0"))
        (wd / "psp.in").write_text(GEN_PREP)
        r = subprocess.run([args.genesis, "psp.in"], cwd=wd, capture_output=True, text=True,
                           env=dict(os.environ, FI_PROVIDER="tcp"))
        if r.returncode != 0:
            print(f"FAIL: genesis prep run:\n{r.stdout[-800:]}")
            sys.exit(1)

        # The tracker reads openPMD only, so the shared dumps convert once here. Genesis keeps
        # reading its own, so both codes still start from the same particles and field.
        for src, dst in (("PSP-initial.par.h5", "PSP-initial.beam.h5"),
                         ("PSP-initial.fld.h5", "PSP-initial.wf.h5")):
            convert_genesis.to_openpmd(wd / src, wd / dst)

        def gen_ps(k):
            (wd / f"ps{k}.lat").write_text(GEN_LAT_PS.format(phi=f"{2 * np.pi * k / 8:.12e}"))
            (wd / f"ps{k}.in").write_text(GEN_IMPORT.format(root=f"PS{k}", lat=f"ps{k}.lat"))
            r = subprocess.run([args.genesis, f"ps{k}.in"], cwd=wd, capture_output=True, text=True,
                               env=dict(os.environ, FI_PROVIDER="tcp"))
            if r.returncode != 0:
                print(f"FAIL: genesis ps{k}:\n{r.stdout[-800:]}")
                sys.exit(1)

        jobs = []
        for k in range(NSCAN):
            jobs.append(lambda k=k: run(exe, wd, f"pi{k}", LAT2SEG.format(absline="",
                zoff=f"{k / 8 * TWO_G2L:.12e}", gap="0.30", modeline=""),
                imodel="genesis", transport="genesis", nml_t=NML_IMP))
            jobs.append(lambda k=k: gen_ps(k))
        pool.run_all(jobs, threads_per_job=4)

        knob_bp2, knob_pw2 = [], []
        gen_bp, gen_pw = [], []
        for k in range(NSCAN):
            knob_bp2.append(bphase(wd, f"pi{k}", 0.76))
            knob_pw2.append(exit_power(wd, f"pi{k}"))
            with h5py.File(wd / f"PS{k}.out.h5") as h5:
                z = h5["Lattice/zplot"][:].ravel()
                aw = h5["Lattice/aw"][:].ravel()
                bp = h5["Beam/bunchingphase"][:].ravel()
                pw = h5["Field/power"][:].ravel()
            n = min(len(z), len(aw), len(bp))
            i2 = np.where((aw[:n] > 0) & (z[:n] > 0.5))[0][0] + 1
            gen_bp.append(float(bp[i2]))
            gen_pw.append(float(pw[-1]))
        d_gen = wrap(np.array(gen_bp) - gen_bp[0])
        d_knob2 = wrap(np.array(knob_bp2) - knob_bp2[0])
        check("our z_offset curve == Genesis PHASESHIFTER curve",
              float(np.max(np.abs(wrap(d_knob2 - d_gen)))), TOL_PARITY,
              note="[delta = phi 2 gamma^2 lambda / 2pi]", why=PARITY)

        # The phase must reach the physics identically, and not just the bookkeeping: exit
        # power against phi, code against code, from the shared start.

        gp = np.array(gen_pw);  kp = np.array(knob_pw2)
        check("exit power vs phi: our knob == Genesis shifter (max rel)",
              float(np.max(np.abs(kp - gp) / gp)), TOL_POWER,
              note=f"[power swing over the scan {np.ptp(gp)/gp.mean():.2e}]", why=POWER)

    # ------------------------------------------------------------------
    with group("chicane", "A chicane between the segments", G_CHICANE):
        print("== chicane: relative flat, absolute at the geometric slope, ledger ==")
        a0 = 1e-3
        da = LAM / 8 / (2 * a0 * 0.058)     # About lam/8 of delay a step, L_eff = 2 L_b/3 + L_d.
        jobs = []
        for k in range(NSCAN):
            a = a0 + k * da
            jobs.append(lambda k=k, a=a: run(exe, wd, f"cr{k}", LATCHIC.format(absline="",
                ang=f"{a:.12e}", mid=CHIC_MID, modeline=""), transport="genesis"))
            jobs.append(lambda k=k, a=a: run(exe, wd, f"ca{k}", LATCHIC.format(absline=ABS,
                ang=f"{a:.12e}", mid=CHIC_MID, modeline=""), transport="genesis"))
        jobs.append(lambda: run(exe, wd, "cled", LATCHIC.format(absline="", ang=f"{a0:.12e}",
            mid=CHIC_MID, modeline=UNAVG)))
        pool.run_all(jobs, threads_per_job=4)
        rel_bp = [bphase(wd, f"cr{k}", 0.83) for k in range(NSCAN)]
        abs_bp = [bphase(wd, f"ca{k}", 0.83) for k in range(NSCAN)]
        delays = [chicane_delay(a0 + k * da) for k in range(NSCAN)]

        check("chicane, relative mode: geometric fraction dropped (flat, rad span)",
              float(np.ptp(wrap(np.array(rel_bp) - rel_bp[0]))), TOL_FLAT, why=CHICANE_RELATIVE)

        d_abs = wrap(np.array(abs_bp) - abs_bp[0])
        d_pred = wrap(-2 * np.pi * (np.array(delays) - delays[0]) / LAM)
        check("chicane, absolute mode vs independent geometry (rad)",
              float(np.max(np.abs(wrap(d_abs - d_pred)))), TOL_CHIC_SLOPE,
              note=f"[delay(a0) = {delays[0]:.3e} m = {delays[0]/LAM:.0f} wavelengths]",
              why=CHICANE_ABSOLUTE)

        # The 2D trace itself against the textbook small-angle path lengthening
        # theta^2 (2 L_bend/3 + L_drift). These are two independent derivations of one delay.

        cf = np.array([a0 + k * da for k in range(NSCAN)]) ** 2 * (2 * 0.05 / 3 + 0.025)
        check("2D trace vs the small-angle closed form", float(np.max(np.abs(np.array(delays) / cf - 1))),
              TOL_CF, why=SMALL_ANGLE)

        # The unaveraged ledger closes across a chicane sandwich. The energy bookkeeping
        # survives the seam detour, and the ledger's columns cover the unaveraged segments.
        # The cled run itself went through the pool above.
        led = np.loadtxt(wd / "cled.ledger.txt")
        closure = led[:, 1] + led[:, 2] + led[:, 4] - led[:, 5] + led[:, 6]
        turnover = np.max(np.abs(led[:, 1])) + np.max(np.abs(led[:, 2]))
        check("unaveraged ledger closure across the chicane",
              float(np.max(np.abs(closure - closure[0])) / turnover), TOL_LEDGER, why=LEDGER)

    # ------------------------------------------------------------------
    # The window rotations that the geometric delay produces. Steady state never
    # exercises them, since slippage does nothing with one slice. This runs time
    # dependent with a bend angle tuned for a few wavelengths of delay. The chicane must
    # bank exactly floor(delay/lambda) more escaped slices than its straight-line twin of
    # the same arc length, and the run must not depend on the thread count.

    with group("chicane-slices", "The slices that a chicane sends to the bank", G_SLICES):
        print("== time-dependent chicane: window rotations and threads ==")

        # The delays sit mid-interval, at x.5 wavelengths, never on an integer. A target of
        # exactly 3.000 lambda sits on the floor boundary, where the 6e-8 difference between
        # the exact trace and the small-angle form decides between 2 and 3. validation.md
        # (val-phasing-between-segments-measured) records where that boundary falls.

        a_td = float(np.sqrt(3.5 * LAM / (2 * 0.05 / 3 + 0.025)))
        jobs = [lambda: run(exe, wd, "tds", LATSTRAIGHT.format(absline="", modeline=""),
                            nml_t=NML_TD, transport="genesis"),
                lambda: run(exe, wd, "tdc", LATCHIC.format(absline="", ang=f"{a_td:.12e}",
                            mid=CHIC_MID, modeline=""), nml_t=NML_TD, transport="genesis"),
                lambda: run(exe, wd, "tdc8", LATCHIC.format(absline="", ang=f"{a_td:.12e}",
                            mid=CHIC_MID, modeline=""), nml_t=NML_TD, transport="genesis", threads="8")]
        for target in (3.5, 6.5, 10.5):
            a = float(np.sqrt(target * LAM / (2 * 0.05 / 3 + 0.025)))
            jobs.append(lambda a=a, tag=f"tdc{int(target)}": run(exe, wd, tag,
                LATCHIC.format(absline="", ang=f"{a:.12e}", mid=CHIC_MID,
                               modeline=""), nml_t=NML_TD, transport="genesis"))
        pool.run_all(jobs, threads_per_job=4)

        n_str = escaped_count(wd, "tds")
        worst, detail = 0.0, []
        for target in (3.5, 6.5, 10.5):
            a = float(np.sqrt(target * LAM / (2 * 0.05 / 3 + 0.025)))
            n_expect = int(np.floor(chicane_delay(a) / LAM))
            got = escaped_count(wd, f"tdc{int(target)}") - n_str
            worst = max(worst, abs(got - n_expect))
            detail.append(f"{n_expect}:{got}")
        check("extra banked slices == floor(delay/lambda), three delays", float(worst), 0.5,
              note="[expected:got " + " ".join(detail) + "]", why=SLICE_COUNT)
        same = (wd / "tdc.diag.txt").read_bytes() == (wd / "tdc8.diag.txt").read_bytes()
        with h5py.File(wd / "tdc-final.wf.h5") as a, h5py.File(wd / "tdc8-final.wf.h5") as b:
            names = []
            a.visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) else None)
            same = same and bool(names)
            for n in names:
                same = same and bool(np.array_equal(a[n][...], b[n][...]))
        check("TD chicane 1 vs 8 threads byte/dataset-identical", 0.0 if same else 1.0, 0.5,
              why=SLICE_THREADS)

    # ------------------------------------------------------------------
    with group("refusals", "The lattices that are refused", G_REFUSE):
        print("== refusals ==")
        first = LAT2SEG.format(absline="", zoff="0", gap="0.30", modeline="")
        first = first.replace("SEG: line = (UND, D, UND2)", "SEG: line = (UND2, D, UND)")
        first = first.replace("UND2: UND, z_offset = 0", "UND2: UND, z_offset = 0.01")
        oks = pool.run_all([
            lambda: refuse(exe, wd, "rf_open", LATCHIC.format(absline="", ang="1e-3",
                           mid=OPEN_MID, modeline=""), "NOT A CLOSED BUMP",
                           transport="genesis"),
            lambda: refuse(exe, wd, "rf_genb", LATCHIC.format(absline="", ang="1e-3",
                           mid=CHIC_MID, modeline=""),
                           "GENESIS-MODEL INTERLUDE", imodel="genesis", transport="genesis"),
            lambda: refuse(exe, wd, "rf_zbig", LAT2SEG.format(absline="", zoff="0.35",
                           gap="0.30", modeline=""), "EXCEEDS ITS UPSTREAM BREAK",
                           transport="genesis"),
            lambda: refuse(exe, wd, "rf_zfirst", first, "NO UPSTREAM BREAK"),
        ], threads_per_job=4)
        for name, ok, why in zip(("non-closed-bump break", "bend under genesis-model interludes",
                                  "z_offset exceeding the break", "z_offset on the first element"), oks,
                                 (R_OPEN, R_GENESIS_BEND, R_OFFSET_LARGE, R_OFFSET_FIRST)):
            print(f"--- refusal {name}: {'ok' if ok else '** FAIL **'}")
            record(f"refusal {name}", None, None, "bool", ok, why=why)
            FAILED = FAILED or not ok

    print("checks: " + ("FAIL" if FAILED else "PASS"))
    sys.exit(1 if FAILED else 0)


if __name__ == "__main__":
    main()
