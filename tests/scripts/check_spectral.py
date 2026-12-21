#!/usr/bin/env python3
"""
Check the spectral field propagator, field.propagator = "spectral", against the slice
propagator (docs/spectral-field.md).

The spectral propagator diffracts each mode of the window at its own wavenumber and
slips the field by a continuous phase ramp, where the slice propagator takes one
wavenumber and whole slices. On a steady-state window the two are the same operator, and
on a SASE run with the source filter on they differ by the wide-angle light the filter
leaves, which docs/spectral-field.md measures. Six checks:

  steady      the steady-state tier under spectral against the validation pass's own
              slice run: the power, the bunching, the energy and the sizes along s. The
              two propagators are one transform pair apart here, so the level is rounding.
  sase        the SASE tier with the source filter on under both propagators, Lucifer
              against Lucifer, the spectral run at one plane a slice: the exit power
              across the window. The tolerance is the measured level with its margin.
              The SASE runs stop at the second undulator, a FODO cell with one interlude
              between its two undulators. The tier's window of 32 slices holds the
              start-up light alone: its power does not grow along the twelve undulators,
              since the light slips out of the window faster than the gain builds, and
              the propagators' level at the undulators' ends sits between 5.8e-3 and
              9.6e-3 over the line, 5.8e-3 at the second and 8.7e-3 at the last. A run
              over the line measures what the run to the second undulator does, at six
              times the steps. The coarse run, below, is the run that must fail this
              comparison, and its level against the slice run is recorded.
  one slice   a Gaussian pulse through a pipe whose slippage is one slice, with no beam,
              under both propagators: the ramp by one slice is the rotation by one slice
              to rounding, since a shift by a whole slot is exact in the transform.
  coarse      the SASE tier under spectral with field.n_wavelength left to derive, so the
              field is sampled coarser than the beam's slices as far as the tier's window
              of 32 slices allows, against the same tier at one plane a slice: the exit
              power per beam slice, which the stats take from the plane each slice reads.
              The bound is the sweep's (docs/spectral-field.md). The run stops where the
              SASE runs stop. Its level at the undulators' ends ranges from 5e-2 to 2e-1
              over the line, 8.3e-2 at the second undulator and 8.0e-2 at the last, so
              the bound holds the sampling at a few times rounding of that spread and
              not at a converged number. No stated sampling coarser than the derived one
              is accepted on this window, since the derived 12 wavelengths is the floor
              of 8 planes over 32 slices, so the check's sensitivity is shown from the
              finer side: the field at two slices a plane, half the derived sampling,
              differs by half as much, and both that level and the ratio of the two are
              recorded.
  cliff       the SASE tier set up alone, run.load_only, with the window's slice raised to
              192 wavelengths, which puts it at 0.31 of the cooperation length, above the
              cliff at a quarter: a stated field.n_wavelength equal to the slice runs and
              says where the slice sits, the key left unset derives the same value, and a
              stated value of twice the slice is refused with the cliff's message. The loaded
              beam keeps its 32 slices and stretches with the slice, so its current and its
              rho fall as the slice grows.
  bank        the same pulse placed so that it crosses the head over a pipe of 41 slices
              of slippage: the window's energy at the exit plus the escaped energy equals
              the energy that entered, the pulse file holds the 41 planes the header
              states, and the tail slice stays dark, so nothing the ramp carries past the
              head comes round to the tail. The ledger closes to rounding under the
              rotation and to 1e-6 under the ramp: the frequency-dependent kernel moves
              light along tau across the head on its own, by the group delay of the
              wide angles, and the bank samples the ramp's crossings alone.

The steady and SASE checks need the tier inputs and the imported dumps of a validation
pass in the work directory, which the validation suite copies in. The pulse checks need
the tracker alone.

Usage:

  check_spectral.py --exe <lucifer> --workdir <dir> [--threads N] [--sase-tol <rel>]
"""

from __future__ import annotations

import argparse
import os
import pathlib
import re
import subprocess
import sys

import h5py
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from checkrec import purpose, record  # noqa: E402
from convert_genesis import write_openpmd_beam  # noqa: E402
from lucifer.compare import differences, read_curves  # noqa: E402
from lucifer.field import read_field  # noqa: E402
from lucifer.flat import to_toml  # noqa: E402
from lucifer.stats import scalars  # noqa: E402

STEADY_TOL = 1e-11      # The steady state: one transform pair apart, 1e-12 measured.
COARSE_TOL = 1.5e-1     # The derived coarse field against one plane a slice on the SASE tier, 8.3e-2
                        #   measured at the second undulator and 8.0e-2 at the line's end, on a window
                        #   of 32 slices (docs/spectral-field.md).
SASE_END = "UND##2"     # Where the SASE runs stop: the second undulator, with one interlude before it.
FINE_N_WAVELENGTH = 6   # Two slices a plane, half the derived sampling, 4.3e-2 measured against 8.3e-2 at four.
ONE_SLICE_TOL = 1e-8    # The ramp by a whole slice against the rotation, over the pulse's peak, 1e-9 measured.
BANK_TOL = {"slices": 1e-9, "spectral": 1e-5}   # The ledger's closure, relative to the energy that
                                                 #   entered: rounding under the rotation, and 1e-6 under
                                                 #   the ramp, the kernel's own transport along tau across
                                                 #   the head, which the crossings do not sample.
TAIL_TOL = 1e-9         # The tail slice's share of the exit energy.

# What the section checks, for the page of levels (checkrec.purpose).

PURPOSE = (
    'The section compares the spectral propagator, `field.propagator = "spectral"` '
    '([](#spectral-what-changes)), with the slice propagator. Genesis4 has the slice propagator '
    'alone, so that the comparisons are of Lucifer with Lucifer on the steady-state tier and on the '
    'SASE tier, and of a Gaussian pulse in a pipe with the result that the transform along $\\tau$ '
    'gives exactly. The SASE runs have the source filter on. The window of the SASE tier, 32 slices, '
    'holds the start-up light alone, and the difference of the two propagators was measured to '
    'remain at one level along the line, so that the runs end at the second undulator, '
    '`run.track_end = "UND##2"`. Each difference of two SASE runs is the largest difference of the '
    'exit power across the window, as a fraction of the peak of the run named second. The pulse has '
    'a wavelength of 1 nm on a window of 1024 slices, with no beam of consequence. The script is '
    '`tests/scripts/check_spectral.py`.')
Z0 = 376.730313668
C_LIGHT = 299792458.0

# The pulse's line (the vacuum test of spectral_field.py): one short undulator, so the
# lattice has an FEL element, and the pipe the pulse drifts through. The energy sets the
# pipe's slippage, floor(L / 2 gamma^2 lambda) + 1 wavelengths, one slice each at
# n_wavelength = 1.

PULSE_LATTICE = """! The spectral propagator's pulse line (check_spectral.py).
no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = {e_tot}

beginning[beta_a] = 10
beginning[beta_b] = 10

UND: wiggler, l = 0.03, l_period = 0.015, field_calc = planar_model, &
     b_max = 0.5 * sqrt(2) * (twopi / 0.015) * m_electron / c_light, &
     fel_method = averaged, ds_step = 0.015
DRIFT1: pipe, l = {length}

PULSE: line = (UND, DRIFT1)

use, PULSE
"""

PULSE_INPUT = """lattice = "{lattice}"
track_start = "DRIFT1"
track_end = "DRIFT1"
source_filter = F
keep_escaped_field = T
n_wavelength = 1
beam.file = "{beam}"
field.file = "{field}"
lambda0 = {wavelength}
"""

WAVELENGTH = 1e-9
NZ, NGRID = 1024, 128
SIGMA_SLICES = 50
WAIST = 20e-6
HALF = 200e-6


class _Patch:
    """One slice's particles in the form write_openpmd_beam reads."""

    def __init__(self, n, k, spacing, pz, weight):
        self.n_particle = n
        self.x = np.zeros(n)
        self.y = np.zeros(n)
        self.px = np.zeros(n)
        self.py = np.zeros(n)
        self.pz = np.full(n, pz)
        self.z = k * spacing + spacing * (np.arange(n) + 0.5) / n
        self.weight = np.full(n, weight)


def run(exe, wd, toml, root, overrides, threads):
    """Run the tracker on toml with the overrides into root and return its log's text,
    or None after printing the log's tail when it fails."""
    cmd = [str(exe), toml, f"run.out_root={root}"] + list(overrides)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    p = subprocess.run(cmd, cwd=str(wd), env=env, capture_output=True, text=True)
    text = p.stdout + p.stderr
    (wd / f"{root}.log").write_text(text)
    if p.returncode != 0:
        print(text[-3000:], file=sys.stderr)
        print(f"FAIL: {root} returned {p.returncode}", file=sys.stderr)
        return None
    return text


def worst_of(d, keys=None):
    """The largest absolute difference over the keys of a differences() result."""
    out = {}
    for k, v in d.items():
        if keys is None or k in keys:
            out[k] = float(np.abs(np.asarray(v.values)).max())
    return out


def escaped_energy(stats_file):
    """The fundamental's escaped energy, run/escaped_energy_h1 of a stats file [J]."""
    return scalars(stats_file, "run").get("escaped_energy_h1", 0.0)


def field_energy(f):
    """A field's energy [J] as the tracker sums it: |E|^2 over the grid times dx^2 / 2 Z0 is
    a slice's power, times the slice's light time its energy."""
    return float((np.abs(f["u"])**2).sum() * f["dx"]**2 / (2 * Z0) * f["dz"] / C_LIGHT)


def write_pulse(wd, tag, center_slice, e_tot, length):
    """The Gaussian pulse at center_slice, its beam of no consequence, the line and the
    input file, as the vacuum test writes them."""
    from beamphysics.wavefront import Wavefront

    dtau = WAVELENGTH
    dx = 2 * HALF / (NGRID - 1)
    x = (np.arange(NGRID) - (NGRID - 1) / 2) * dx
    r2 = x[:, None]**2 + x[None, :]**2
    tau = np.arange(NZ) * dtau
    sigma = SIGMA_SLICES * dtau
    env = np.exp(-(tau - center_slice * dtau)**2 / (4 * sigma**2))
    ex = np.exp(-r2 / WAIST**2)[:, :, None] * env[None, None, :]
    Wavefront(Ex=ex.astype(np.complex128), dx=dx, dy=dx, dz=dtau,
              wavelength=WAVELENGTH).write_openpmd(str(wd / f"{tag}-initial.wf.h5"))
    write_openpmd_beam(wd / f"{tag}-initial.beam.h5", [_Patch(4, k, dtau, e_tot, 1e-21) for k in range(NZ)], dtau)
    (wd / f"{tag}.bmad").write_text(PULSE_LATTICE.format(e_tot=repr(e_tot), length=repr(length)))
    (wd / f"{tag}.toml").write_text(to_toml(PULSE_INPUT.format(
        lattice=f"{tag}.bmad", beam=f"{tag}-initial.beam.h5", field=f"{tag}-initial.wf.h5",
        wavelength=repr(WAVELENGTH))))
    return float((np.abs(ex)**2).sum())


def steady(exe, wd, threads):
    text = run(exe, wd, "tier1.toml", "spec_tier1", ["field.propagator=spectral"], threads)
    if text is None:
        return False
    d = worst_of(differences(read_curves(wd / "spec_tier1.stats.h5"), read_curves(wd / "tier1.stats.h5")))
    worst = max(d.values())
    good = worst <= STEADY_TOL
    print(f"  steady state, spectral against the slice run: " +
          ", ".join(f"{k} {v:.2e}" for k, v in d.items()) + f", worst {worst:.2e} (tolerance {STEADY_TOL:.0e})")
    record("steady state, spectral against the slice run", worst, STEADY_TOL, "max", good,
           why="The value is the largest relative difference along the line of the power, the bunching, "
               "the change of energy and the two beam sizes of the tier `tier1`, between the spectral "
               "run and the slice run. On a window of one slice the transform along $\\tau$ is the "
               "identity and the two propagators differ by one pair of transforms, so that the bound is "
               "a floor of rounding, 10 times the level first measured.")
    if not good:
        print(f"FAIL: the steady state differs by {worst:.2e}", file=sys.stderr)
    return good


def window_n_wavelength(wd, toml):
    """window.n_wavelength of an input file, so a spectral run can be held to one plane a slice."""
    import tomllib
    with open(wd / toml, "rb") as fh:
        return int(tomllib.load(fh)["window"]["n_wavelength"])


def sase(exe, wd, threads, tol):
    # The spectral run at one plane a slice: field.n_wavelength would otherwise derive a
    # coarser field, which the coarse step measures on its own.
    n_wl = window_n_wavelength(wd, "tdsase.toml")
    roots = {}
    for key, more in (("slices", []), ("spectral", ["field.propagator=spectral", f"field.n_wavelength={n_wl}"])):
        root = f"spec_tdsase_{key}"
        if run(exe, wd, "tdsase.toml", root, ["run.source_filter=true", f"run.track_end={SASE_END}"] + more,
               threads) is None:
            return False
        roots[key] = root
    d = worst_of(differences(read_curves(wd / f"{roots['spectral']}.stats.h5"),
                             read_curves(wd / f"{roots['slices']}.stats.h5")), ("exit_power",))
    worst = max(d.values())
    good = worst <= tol
    print(f"  SASE tier to {SASE_END}, source filter on, spectral against slices: " +
          ", ".join(f"{k} {v:.2e}" for k, v in d.items()) + f", worst {worst:.2e} (tolerance {tol:.1e})")
    record("SASE tier with the source filter on, spectral against slices", worst, tol, "max", good,
           why="The value is the difference between the spectral run, at one plane of the field for "
               "each slice, and the slice run. With the source filter on the two runs differ by the "
               "form of the slippage alone, which is continuous in the first and by whole slices in the "
               "second ([](#spectral-null)). The bound is 2.6 times the level first measured.")
    if not good:
        print(f"FAIL: the SASE tier differs by {worst:.2e} between the propagators", file=sys.stderr)
    return good


def exit_power_level(wd, root, ref):
    """The largest difference of the exit power across the window between two runs' stats
    files, relative to the reference's peak."""
    d = worst_of(differences(read_curves(wd / f"{root}.stats.h5"), read_curves(wd / f"{ref}.stats.h5")),
                 ("exit_power",))
    return max(d.values())


def coarse(exe, wd, threads, sase_tol):
    base = ["run.source_filter=true", f"run.track_end={SASE_END}", "field.propagator=spectral"]
    root = "spec_tdsase_coarse"
    text = run(exe, wd, "tdsase.toml", root, base, threads)
    if text is None:
        return False
    s = scalars(wd / f"{root}.stats.h5", "setup")
    planes, n_wl, n_per = s["n_field_plane"], s["field_n_wavelength"], s["slices_per_plane"]
    worst = exit_power_level(wd, root, "spec_tdsase_spectral")
    good = worst <= COARSE_TOL and n_per > 1
    print(f"  coarse field, {planes} planes of {n_wl} wavelengths, {n_per} slices a plane, against one a slice: "
          f"exit power {worst:.2e} (tolerance {COARSE_TOL:.1e})")
    record("the derived coarse field against one plane a slice, SASE tier", worst, COARSE_TOL, "max", good,
           why="The value is the difference between the spectral run with `field.n_wavelength` unset, "
               "whose derived field is coarser than the slices, and the spectral run at one plane for "
               "each slice. The bound lies inside the spread of that level along the line "
               "([](#spectral-sweep)), so that the row detects a sampling that fails and states no "
               "converged error.")
    record("the derived coarse field's slices a plane, SASE tier", n_per, 1, "min", n_per > 1,
           why="The value is the number of slices in one plane of the derived field, from the "
               "statistics file. The row passes where the number exceeds one, so that a derivation "
               "that returned the slice itself would fail.")
    if not good:
        print(f"FAIL: the coarse field differs by {worst:.2e}, or was not coarser ({n_per} slices a plane)",
              file=sys.stderr)

    # The coarse run is the run the SASE comparison must fail: a field sampled coarser
    # than the slices, against the slice run, sits above that comparison's tolerance.
    against_slices = exit_power_level(wd, root, "spec_tdsase_slices")
    good_s = against_slices > sase_tol
    print(f"  the coarse field against the slice run: exit power {against_slices:.2e}, "
          f"{'above' if good_s else 'INSIDE'} the SASE comparison's tolerance {sase_tol:.1e}")
    record("the derived coarse field against the slice run, SASE tier", against_slices, sase_tol, "min", good_s,
           why="The value is the difference between the run with the derived field and the slice run. "
               "It must exceed the bound of the SASE row, which shows that the SASE row would fail for "
               "a field coarser than the slices.")
    if not good_s:
        print(f"FAIL: the coarse field sits inside the SASE comparison's tolerance, {against_slices:.2e}, "
              f"so that comparison cannot see a coarser field", file=sys.stderr)

    # The sensitivity from the finer side, since no coarser sampling is accepted on this
    # window: at two slices a plane, half the derived sampling, the level is about half.
    fine = "spec_tdsase_fine"
    if run(exe, wd, "tdsase.toml", fine, base + [f"field.n_wavelength={FINE_N_WAVELENGTH}"], threads) is None:
        return False
    fine_level = exit_power_level(wd, fine, "spec_tdsase_spectral")
    ratio = fine_level / worst if worst > 0 else float("inf")
    good_f = fine_level <= COARSE_TOL and ratio <= 1
    print(f"  the field at two slices a plane against one a slice: exit power {fine_level:.2e}, "
          f"{ratio:.2f} of the level at four")
    record("the field at two slices a plane against one a slice, SASE tier", fine_level, COARSE_TOL, "max",
           fine_level <= COARSE_TOL,
           why="The value is the difference between a spectral run at two slices in a plane, "
               "`field.n_wavelength = 6`, and the spectral run at one plane for each slice. The window "
               "admits no sampling coarser than the derived 12 wavelengths, at which its 32 slices are "
               "the least number of planes, 8, that a window must hold. The dependence of the level on "
               "the sampling is therefore shown from the finer side, under the bound of the derived "
               "field.")
    record("two slices a plane over four, the ratio of the levels, SASE tier", ratio, 1, "max", ratio <= 1,
           why="The value is the ratio of the level at two slices in a plane to the level at four. It "
               "must not exceed one, since the level decreases as the sampling becomes finer.")
    if not good_f:
        print(f"FAIL: the field at two slices a plane differs by {fine_level:.2e}, {ratio:.2f} of the level at four",
              file=sys.stderr)
    return good and good_s and good_f


CLIFF_N_WAVELENGTH = 192   # The tier's slice raised above the cliff, 0.31 of the cooperation length.
COOP_CLIFF = 0.25          # fel_field_coop_cliff$ (fel_spectral_mod).


def cliff(exe, wd, threads):
    # The setup alone of the SASE tier with its slice raised above the cliff, the key
    # stated at the slice, left unset, and stated at twice the slice.
    base = ["run.load_only=true", "field.propagator=spectral", f"window.n_wavelength={CLIFF_N_WAVELENGTH}"]
    out = {}
    for key, more in (("stated", [f"field.n_wavelength={CLIFF_N_WAVELENGTH}"]), ("unset", []),
                      ("coarser", [f"field.n_wavelength={2 * CLIFF_N_WAVELENGTH}"])):
        root = f"spec_cliff_{key}"
        cmd = [str(exe), "tdsase.toml", f"run.out_root={root}"] + base + more
        p = subprocess.run(cmd, cwd=str(wd), env=dict(os.environ, OMP_NUM_THREADS=str(threads)),
                           capture_output=True, text=True)
        out[key] = (p.returncode, p.stdout + p.stderr)
        (wd / f"{root}.log").write_text(out[key][1])

    rc, text = out["stated"]
    s = scalars(wd / "spec_cliff_stated.stats.h5", "setup") if rc == 0 else {}
    frac = scalars(wd / "spec_cliff_stated.stats.h5", "run")["slice_spacing"] / s["cooperation_length"] if s else 0.0
    good_s = rc == 0 and s["field_n_wavelength"] == CLIFF_N_WAVELENGTH and frac > COOP_CLIFF
    print(f"  cliff, the slice stated: exit {rc}, the slice {frac:.2f} of the cooperation length "
          f"(above {COOP_CLIFF})")
    record("a stated sampling equal to a slice above the cliff runs, the slice over the cooperation length",
           frac, COOP_CLIFF, "min", good_s,
           why="The setup of the SASE tier is run alone, `run.load_only`, with the slice raised to 192 "
               "wavelengths and `field.n_wavelength` stated equal to it. The run must be accepted. The "
               "value is the slice as a fraction of the cooperation length, which must exceed the limit "
               "of one quarter so that this row and the two that follow lie beyond the limit "
               "([](#spectral-coarse)).")

    rc, text = out["unset"]
    n_derived = 0
    if rc == 0:
        with h5py.File(wd / "spec_cliff_unset.stats.h5", "r") as f:
            if f["params/field/n_wavelength"].attrs["origin"].decode() == "derived":
                n_derived = int(f["setup/field_n_wavelength"][()])
    good_u = rc == 0 and n_derived == CLIFF_N_WAVELENGTH
    print(f"  cliff, the key unset: exit {rc}, derived {n_derived} wavelengths")
    record("the key unset derives the same slice above the cliff", n_derived, CLIFF_N_WAVELENGTH, "equal", good_u,
           why="With the key unset on the same window, the value is the derived `field.n_wavelength`, "
               "whose origin the statistics file must state as derived. Beyond the limit the "
               "derivation returns the slice, 192 wavelengths.")

    rc, text = out["coarser"]
    good_c = rc != 0 and "IS ABOVE" in text and "OF THE COOPERATION" in text
    print(f"  cliff, twice the slice stated: exit {rc}, refused with the cliff's message {good_c}")
    record("a stated sampling coarser than a slice above the cliff is refused", None, None, "bool", good_c,
           why="On the same window a stated `field.n_wavelength` of twice the slice must end with an "
               "error whose message contains `IS ABOVE` and `OF THE COOPERATION`. A sampling coarser "
               "than the slice is refused beyond a quarter of the cooperation length.")

    if not (good_s and good_u and good_c):
        print("FAIL: the stated sampling at a slice above the cliff", file=sys.stderr)
    return good_s and good_u and good_c


def one_slice(exe, wd, threads):
    # 100 GeV: the pipe's slippage is the floor's one wavelength, one slice.
    write_pulse(wd, "spec_one", NZ // 2, 100e9, 1e-6)
    fields = {}
    for key, more in (("slices", []), ("spectral", ["field.propagator=spectral"])):
        if run(exe, wd, "spec_one.toml", f"spec_one_{key}", more, threads) is None:
            return False
        fields[key] = read_field(wd / f"spec_one_{key}-final.wf.h5")["u"]
    diff = float(np.abs(fields["spectral"] - fields["slices"]).max() / np.abs(fields["slices"]).max())
    good = diff <= ONE_SLICE_TOL
    print(f"  one slice by the ramp against one by the rotation: {diff:.2e} of the peak (tolerance {ONE_SLICE_TOL:.0e})")
    record("one slice by the ramp against one by the rotation", diff, ONE_SLICE_TOL, "max", good,
           why="The pulse is tracked through a pipe of 1 µm at 100 GeV, whose slippage is one slice, "
               "under both propagators. The value is the largest difference of the complex fields at "
               "the exit, as a fraction of the peak amplitude. A displacement by a whole slot is exact "
               "in the transform, so that the ramp by one slice equals the rotation by one slice, and "
               "the bound is 10 times the level first measured.")
    if not good:
        print(f"FAIL: the ramp by one slice differs from the rotation by {diff:.2e}", file=sys.stderr)
    return good


def bank(exe, wd, threads):
    # 1.14 GeV over 0.4 m: 41 wavelengths of slippage, and the pulse's center 100 slices
    # from the head, so most of it crosses.
    e_tot = 1.14e9
    gamma = e_tot / 0.51099895e6
    length = 0.4
    n_slip = int(np.floor(length / (2 * gamma**2 * WAVELENGTH))) + 1
    write_pulse(wd, "spec_bank", NZ - 100, e_tot, length)
    ok = True
    # A step of this run slips the field by 1.9 slices, which run.step_slip_max refuses for a
    # loaded beam. The rows hold the bank's bookkeeping and not a level, so the key is at 0.
    for key, more in (("slices", ["run.step_slip_max=0"]),
                      ("spectral", ["field.propagator=spectral", "run.step_slip_max=0"])):
        root = f"spec_bank_{key}"
        text = run(exe, wd, "spec_bank.toml", root, more, threads)
        if text is None:
            return False
        escaped = escaped_energy(wd / f"{root}.stats.h5")
        f0 = read_field(wd / "spec_bank-initial.wf.h5")
        f1 = read_field(wd / f"{root}-final.wf.h5")
        e0, window = field_energy(f0), field_energy(f1)
        # The ledger: the window's energy at the exit plus the escaped energy, against
        # the energy that entered, a drift being unitary.
        closure = abs((window + escaped) / e0 - 1)
        tail = float((np.abs(f1["u"][0])**2).sum() / max((np.abs(f1["u"])**2).sum(), 1e-300))
        with h5py.File(wd / f"{root}-pulse.wf.h5") as h:
            planes = int(h["data/1/meshes/electricField/x"].shape[0]) - NZ
        good_c = closure <= BANK_TOL[key]
        good_t = tail <= TAIL_TOL
        good_p = planes == n_slip
        print(f"  bank, {key}: window {window:.6e} J, escaped {escaped:.6e} J, closure {closure:.2e} "
              f"(tolerance {BANK_TOL[key]:.0e}), tail slice {tail:.2e} of the exit energy, pulse file {planes} planes "
              f"of {n_slip} slipped")
        record(f"the ledger closes, {key}", closure, BANK_TOL[key], "max", good_c,
               why="The pulse, centered 100 slices behind the head, is tracked through a pipe of 0.4 m "
                   "at 1.14 GeV, whose slippage is 41 slices, with the escaped field kept. The value is "
                   "the relative difference between the energy that entered and the sum of the energy "
                   "of the window at the exit and of the escaped energy, which a drift conserves. Under "
                   "the slice propagator the bound is a floor of rounding. Under the spectral "
                   "propagator the kernel also transports light across the head, through the group "
                   "delay of the wide angles, which the bank does not sample "
                   "([](#spectral-bank-measured)), and the bound is about 10 times the level first "
                   "measured.")
        record(f"the tail slice stays dark, {key}", tail, TAIL_TOL, "max", good_t,
               why="The value is the fraction of the energy of the field at the exit of the same run "
                   "that the slice at the tail holds. The transform along $\\tau$ is periodic, and "
                   "light that was carried past the head and not removed would appear in that slice.")
        record(f"the pulse file holds the planes slipped, {key}", planes, n_slip, "equal", good_p,
               why="The value is the number of planes that the pulse file of the same run holds beyond "
                   "the 1024 of the window. It must equal the slippage of the pipe in slices, "
                   "$\\lfloor L/(2\\gamma^2\\lambda)\\rfloor + 1 = 41$.")
        if not (good_c and good_t and good_p):
            print(f"FAIL: bank under {key}: closure {closure:.2e}, tail {tail:.2e}, planes {planes} of {n_slip}",
                  file=sys.stderr)
            ok = False
    return ok


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--exe", required=True)
    p.add_argument("--workdir", required=True)
    p.add_argument("--threads", type=int, default=int(os.environ.get("LUCIFER_CPU_BUDGET", "4") or 4))
    p.add_argument("--sase-tol", type=float, default=1.5e-2,
                   help="the bound on the SASE tier's exit power between the propagators to the second "
                        "undulator, 5.8e-3 measured, 8.7e-3 at the line's end")
    a = p.parse_args()
    wd = pathlib.Path(a.workdir).resolve()
    exe = pathlib.Path(a.exe).resolve()

    for f in ("tier1.toml", "tier1.stats.h5", "tdsase.toml"):
        if not (wd / f).exists():
            print(f"FAIL: the work directory lacks {f} from a validation pass", file=sys.stderr)
            return 1

    purpose(PURPOSE)
    ok = steady(exe, wd, a.threads)
    ok = sase(exe, wd, a.threads, a.sase_tol) and ok
    ok = coarse(exe, wd, a.threads, a.sase_tol) and ok
    ok = cliff(exe, wd, a.threads) and ok
    ok = one_slice(exe, wd, a.threads) and ok
    ok = bank(exe, wd, a.threads) and ok
    print("  spectral checks: PASS" if ok else "  spectral checks: FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
