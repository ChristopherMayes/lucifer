#!/usr/bin/env python3
"""
Checks of the unaveraged mode (manual sec-unaveraged, and validation.md,
val-the-unaveraged-mode-fc). The checks are self-referenced where the point is
self-consistency (the energy ledger, ballistic conservation) and closed-form where the
point is measuring the inputs of the averaged mode (the coupling factor fc).

1. Energy ledger (check zero). A strong-seed helical probe: at every record,
   E_beam + U_field must be conserved. The radiation kick and the source deposit are
   independent transcriptions of one wave equation, and only their consistency makes
   this hold. Check: max |d(E+U)| over the cumulative field-energy turnover. E + U
   alone is conserved to the deposit's own energy, the ledger's column U_spont, which
   is first order in the substep. With that column and the other two the sum is
   conserved to rounding, which is checked at a seed of 100 MW and of 10 kW, and at
   10 kW with radiation damping on. A 100 um seed, which diffracts within a substep,
   must close the same ledger at 20 and 40 substeps a period, and the split must be
   second order on a fixed grid.

2. Ballistic. A dark run's magnetic push does no work, exactly, since gamma changes only
   in the radiation kick. The emittance survives the RK4 push through the ramps. This
   also checks the handoff. With the sin^2 ramps the quiver vanishes at the segment
   ends, so the exit emittance equals the entry emittance and the orbit is unchanged.
   A hard-edge entry (unaveraged_ramp_periods = -1, the explicit sentinel) fails the
   orbit check. The same dark run with the ramp set to 0 takes the default of 2 periods
   and gives a byte-identical diag, so a hard edge is never the result of a 0.

3. fc measured, both limits. Paired probes (12 and 20 periods, identical 2-period
   ramps): the difference of the two energy-modulation phasors
       F = (2/N) sum dgamma_j exp(+i theta0_j)
   isolates the flat region (ramps and their detuning cancel exactly), and
       fc_meas = |F_B - F_A| * beta0*gamma0*sqrt(2)*m_e / (|E0| * dL * sinc)
   must match the closed forms at 5e-3: planar fc = aw*(J0(xi)-J1(xi)), with
   xi = aw^2/(2(1+aw^2)), and helical fc = aw. |E0| = sqrt(4 Z0 P / (pi w0^2)) is the
   Gaussian seed's on-axis envelope. sinc corrects the small off-resonance detuning.

4. h = 3: the same planar pair run with lambda0 = lambda1/3 measures the third-harmonic
   coupling against fc3 = aw*|J1(xi3)-J2(xi3)|, xi3 = (3/2) aw^2/(1+aw^2). The load is
   quiet at h = 3 because the beamlet quiet start cancels every harmonic below nbins
   (beamlet_size = 8 here). That is why no quadrature load is needed for this.

5. Convergence: fc at 10, 20 and 30 steps per period, tabulated, with fc(30) within
   5e-4 of fc(20). The floor of 10 steps per period rests on this.

6. Gain curve: the Benchmark1-SASE single segment, seeded steady state, unaveraged against
   averaged from the same generated start. The exit ln power ratio is the difference
   in integrator structure (ramps, split, quiver diagnostics), bounded at 0.2.

7. Mixed line: an averaged, unaveraged, averaged sandwich with pipe interludes. The
   ledger must be confined to and conserved over the unaveraged segment, frames written
   inside it must leave the run unchanged to the bit, a wake on it must be refused,
   and the exit power is compared with the all-averaged twin at 5e-2.

8. Threads: a time-dependent unaveraged run gives a byte-identical diag and ledger at
   1 and 8 threads.

9. The time-dependent ledger of that run closes over an open window, at 1e-3.

10. The single-precision twin: its rows within their tolerances, and the FP64 stream
    and the ledger byte-identical with the twin on and off.

11. The spectral propagator (docs/spectral-field.md): the sandwich of check 7 again on the
    time-dependent window of check 8 under field.propagator = "spectral", where the
    unaveraged record step's substeps diffract at k0 as they do and the kernel's
    remainder at k0 + kappa and the ramp run once a record step over the window and its
    pad. The ledger closes with the pad's planes in its field column and the sponge's
    removal in its escaped column, since light between the window's head and its next
    crossing sits in neither, and the exit power is compared with the slice propagator's
    unaveraged run. A field coarser than the slice is refused with the mode. The
    single-precision twin of check 10 runs under the propagator too: its record takes
    the kernel's remainder in single precision after the substeps, its field row is
    read after the FP64 remainder pass and before the slip, its rows hold the
    tolerances of check 10 except the ledger row, which is held at 2.5e-1 on this
    window, and the FP64 stream and the ledger are byte-identical with the twin on
    against off. The worst of a column is taken over the rows of all three segments,
    and the rows of the two averaged segments are the averaged twin's.

12. The exit power follows the current. The segment of check 6 runs at 3000 A and at that
    current changed by relative steps eps of 1e-12 to 1e-6, of both signs. The response
    is the central difference (P(+eps) - P(-eps)) / (2 P eps), and the step of 1e-6
    gives its reference. At steps of 1e-9 to 1e-7 the response must equal the
    reference. At 1e-12 to 1e-10 the change of the power is within two orders of the
    rounding that remains in a run, 1e-12 of the power on the debug build and 1e-13 on
    the production build, and the change must be the reference times eps to an absolute
    bound of ten times the larger. A rate of the lag formed as gamma/u_s - 1/beta0
    fails both rows by five orders: its rounding is redrawn at every change of gamma in
    its last digit, and the power then moves by 1e-7 to 1e-6 of itself whatever the step.
    The averaged run of check 6 is held by the same two rows. Its rate of theta formed
    as ks*(1 - 1/beta_z) + ku fails the first row by two orders.

Usage: check_unaveraged.py --exe <lucifer> --latdir <tests/bmad> --workdir <dir>
"""

from __future__ import annotations

import argparse
import math
import pathlib
import re
import subprocess
import sys

import h5py
import numpy as np

import lucifer.beam as beamio
import fieldio
from checkrec import group, purpose, record
from lucifer.flat import to_toml as to_groups
from lucifer.stats import scalars
from scipy.special import jv

C_LIGHT = 2.99792458e8
M_ELECTRON = 510998.95069  # eV, Bmad's value
Z0 = 1.25663706127e-6 * C_LIGHT  # Bmad's mu_0_vac (2018 CODATA) times c

AW = 0.84853
LAMBDA_W = 0.015
GAMMA0 = 11357.82
L_A, L_B = 0.18, 0.30          # probe lengths [m]
N_RAMP = 2.0                   # ramp periods (each end)
DL_FLAT = L_B - L_A            # the isolated flat length [m]
LAMBDA1 = 1e-10
SEED_P = 1e3                   # small-signal seed power [W]
SEED_W0 = 4e-4                 # 1/e^2 intensity radius [m]

# The probe grid is odd on purpose. fc_measured divides the energy modulation by the
# seed's on-axis envelope E0, and the probe beam sits on the axis. With a cell centered
# on the axis the beam reads E0 itself. With an even count the axis falls between four
# cells and the bilinear gather reads the Gaussian low by dx^2/(2 w0^2), 3.0e-3 at 128
# points and this waist, which the formula then charges to the coupling factor. At 127
# points the planar factor measures 0.75050 and at 128 points 0.74864 against the closed
# form's 0.75095. These runs stay on the CPU, which takes an odd grid.
PROBE = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = {lam}
  beam.n_particle = 2048
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-07
  beam.a_norm_emit = 4e-9
  beam.b_norm_emit = 4e-9
  beamlet_size = 8
  seed_power = {power}
  seed_waist_size = {w0}
  grid_n_pts = 129
  grid_half_width = 2e-3
  ran_seed = 4242
  unaveraged_steps_per_period = {spp}
  unaveraged_ramp_periods = {ramp}
  write_initial = T
  write_diag = T
&end
"""

def probe_nml(wd, **kw):
    """probe in the steady state at 3000 A, the unaveraged mode selected on the lattice
    and its two numbers stated by the run."""
    kw["ramp"] = int(kw["ramp"])
    kw["lat"] = unavg_wrapper(wd, kw["lat"])
    return PROBE.format(**kw)

GAIN = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 2048
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-05
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beamlet_size = 8
  seed_power = 5e3
  seed_waist_size = 30e-6
  grid_n_pts = 128
  grid_half_width = 2e-4
  ran_seed = 4242
  write_diag = T
&end
"""

# The windows below are slices of one wavelength on a segment whose step is three periods,
# so a step slips the field by three slices. run.step_slip_max refuses that for a beam that
# carries noise, since the start-up power is then three times too large. The rows here hold
# identities and not a level, so the key is at 0 and each run is the run that was recorded.

TDID = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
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
  ran_seed = 999
  write_diag = T
  step_slip_max = 0
&end
"""

def unavg_wrapper(wd, base):
    """A wrapper lattice selecting the unaveraged mode. The mode is per element, so it is
    a lattice attribute. Its two numbers are uniform, so the run states them."""
    name = f"w_{base.replace('.bmad','')}.bmad"
    (wd / name).write_text(
        f"call, file = {base}\n"
        f"wiggler::*[FEL_METHOD] = unaveraged\n")
    return name

# The paragraphs and the statements that the page of levels takes from this script. A
# statement says what a value is, what it is compared with and the reason for the bound
# where one is known. A statement that several checks share is written for all of them.

PURPOSE = (
    "The section checks the unaveraged model ([](#sec-unaveraged)) by its own conservation laws "
    "and by closed forms, with no run of Genesis4. The energy ledger ([](#sec-ledger)) is checked "
    "in a steady state and in a time-dependent window, the order of the splitting of a substep by "
    "a refinement on a fixed grid, the ends of a segment by a run without a seed, and the coupling "
    "factor, which the averaged model takes as an input, by the measurement of [](#sec-fcmeas). A "
    "whole segment and a line of averaged and unaveraged segments are compared with the averaged "
    "model, the single-precision twin of the step is compared with the step, the checks of the "
    "mixed line are repeated under the spectral propagator, and the response of the exit power to "
    "the current is measured in both models. The probes are the undulators "
    "`tests/bmad/unavg_probe_*.bmad` with $a_w = 0.84853$ and a period of 15 mm at $\\gamma_0 = "
    "11357.82$. Unless a part states otherwise, a probe is run in a steady state of 3000 A at a "
    "wavelength of 0.1 nm on a grid of 129 points, with 20 substeps per period and $\\sin^2$ ramps "
    "of two periods at each end. The script is `tests/scripts/check_unaveraged.py`.")

LEDGER_PURPOSE = (
    "The helical probe of 20 periods (`unavg_probe_helical_b.bmad`) is run with a seed, and the "
    "ledger file of the run is read, to which a row is written at the end of each record step. The "
    "turnover $\\sum|dU|$ is the sum of the absolute changes of the energy $U$ of the field from "
    "one row of the ledger to the next. The sum of the first two terms of the ledger, "
    "$E_{\\mathrm{beam}} + U$, is conserved to first order in the substep, and the sum of Eq. "
    "[](#eq-ledger) with every term is conserved to rounding ([](#sec-ledger)). The seed has a "
    "waist of 400 µm at powers of 100 MW and of 10 kW, and a waist of 100 µm at 100 MW. The seed "
    "of the smaller waist diffracts appreciably within a substep, and that of the larger waist "
    "does not. The ledger also contains the sum of the kicks of each record step, which is a "
    "second evaluation of the change of the energy of the beam.")
LEDGER_TWO = (
    "The value is the largest deviation of $E_{\\mathrm{beam}} + U$ from its value in the first "
    "row of the ledger, divided by the turnover, for the seed of 100 MW with a waist of 400 µm. "
    "The kick and the source are dual terms of one wave equation ([](#sec-unavg-kick)), so that "
    "the coherent exchange of energy cancels in this sum and the energy $U_{\\mathrm{sp}}$ of the "
    "deposits remains, which is of first order in the substep. The bound of $10^{-4}$ admits that "
    "energy at 20 substeps per period.")
LEDGER_EVERY = (
    "The value is the largest deviation of the sum of Eq. [](#eq-ledger) from its value in the "
    "first row of the ledger, divided by the turnover, for the seed of 100 MW with a waist of 400 "
    "µm. The sum is conserved to rounding, and the rounding is that of the energy of the field, "
    "which is larger than the turnover of this probe by several orders of magnitude. The bound is "
    "$10^{-6}$.")
LEDGER_INTERNAL = (
    "The value is the largest absolute difference between the sum of the kicks of a record step, "
    "less the change of $E_{\\mathrm{rad}}$, and the change of $E_{\\mathrm{beam}}$ over the step, "
    "divided by the largest absolute change of $E_{\\mathrm{beam}}$ in a record step, for the seed "
    "of 100 MW with a waist of 400 µm. The step adds the sum of its kicks to the stored $p_z$ by "
    "Eq. [](#eq-unavgenergy) and the ledger forms $\\gamma_j - \\gamma_0$ from $p_z$, so that the "
    "two evaluations differ by the rounding of $p_z$. A kick that was omitted or counted twice "
    "would give a value of order one. The bound is $10^{-8}$.")
LEDGER_EVERY_WEAK = (
    "The value is the largest deviation of the sum of Eq. [](#eq-ledger) from its value in the "
    "first row of the ledger, divided by the turnover, for a seed of 10 kW with a waist of 400 µm. "
    "The turnover is proportional to the power of the seed, so that the rounding of the energy of "
    "a particle is a larger fraction of it than at 100 MW. The bound of $10^{-5}$ requires that "
    "the step and the ledger form the change of the energy from $p_z$, since a change that is "
    "formed through $\\gamma$ is rounded at the last digit of $\\gamma$ and exceeds the bound "
    "([](#val-energy-change)).")
LEDGER_INTERNAL_WEAK = (
    "The value is the largest absolute difference between the sum of the kicks of a record step, "
    "less the change of $E_{\\mathrm{rad}}$, and the change of $E_{\\mathrm{beam}}$ over the step, "
    "divided by the largest absolute change of $E_{\\mathrm{beam}}$ in a record step, for a seed "
    "of 10 kW with a waist of 400 µm. A kick at this power is smaller than at 100 MW in proportion "
    "to the square root of the power, so that the rounding of $p_z$ is a larger fraction of the "
    "change. The bound is $10^{-4}$, which a change of the energy that is formed through $\\gamma$ "
    "exceeds ([](#val-energy-change)).")
LEDGER_EVERY_DAMPING = (
    "The value is the largest deviation of the sum of Eq. [](#eq-ledger) from its value in the "
    "first row of the ledger, divided by the turnover, for a seed of 10 kW with a waist of 400 µm "
    "and with `bmad.radiation_damping_on`. The radiated energy $E_{\\mathrm{rad}}$ is then larger "
    "than the turnover by many orders of magnitude, and the sum is conserved at the level of the "
    "bound only where the loss is added to $p_z$ in the form of the step ([](#sec-unavg-energy)). "
    "The bound is $10^{-4}$.")
LEDGER_TWO_NARROW = (
    "The value is the largest deviation of $E_{\\mathrm{beam}} + U$ from its value in the first "
    "row of the ledger, divided by the turnover, for the seed of 100 MW with a waist of 100 µm at "
    "the number of substeps per period that the name of the check states. The source is added to "
    "the plane of the record from which the kick was evaluated, before the diffraction "
    "([](#sec-unavg-kick)). A source that is added after the diffraction leaves in this sum a term "
    "of first order in the diffraction phase of a substep, which exceeds the bound of $10^{-4}$ "
    "for this seed.")
LEDGER_EVERY_NARROW = (
    "The value is the largest deviation of the sum of Eq. [](#eq-ledger) from its value in the "
    "first row of the ledger, divided by the turnover, for the seed of 100 MW with a waist of 100 "
    "µm at the number of substeps per period that the name of the check states. The sum is "
    "conserved to rounding at either number of substeps. The bound is $10^{-7}$.")

ORDER_PURPOSE = (
    "The helical probe of 20 periods is run with the seed of 100 MW and a waist of 100 µm at 20, "
    "40, 80 and 160 substeps per period, with the lattice, the beam and the transverse grid "
    "unchanged. The error of a run is its difference from the run at 160 substeps per period. For "
    "the field it is the norm of the difference of the complex fields of the final dumps, divided "
    "by the norm of the field of the reference, and for the particles it is the largest absolute "
    "difference of the energy of a particle of the final dumps. The observed order $p$ is the "
    "logarithm to the base 2 of the ratio of the error at 20 substeps per period to the error at "
    "40. The errors at 80 substeps per period are printed and are not compared.")
ORDER = (
    "The value is $1.7/p$ for the quantity that the name of the check states, and the bound of 1 "
    "requires an observed order of at least 1.7. The record of the step is the field at the "
    "midpoint of a substep, and the scheme is of second order only with the transport of the "
    "record by half a substep at the entrance and at the exit of the segment "
    "([](#sec-unavg-kick)). Without the two transports the order is one for a seed that diffracts. "
    "A negative $p$, which an error that increases with the number of substeps would give, also "
    "satisfies the criterion.")

ENDS_PURPOSE = (
    "The planar probe of 20 periods (`unavg_probe_planar_b.bmad`) is run without a seed, and the "
    "particles of the initial dump are compared with those of the final dump. The beamlets of the "
    "load have no noise and no bunching, so that the field remains at the level of rounding and "
    "the particles are subject to the magnetic push alone. With the $\\sin^2$ ramps the "
    "oscillation vanishes at the ends of the segment, where the transverse momentum of the "
    "unaveraged model is equal to that of the averaged model.")
BALLISTIC_GAMMA = (
    "The value is the largest absolute change of $\\gamma$ of a particle between the two dumps, "
    "divided by $\\gamma_0$. A magnetic field does no work, and the step changes $\\gamma$ only by "
    "the kick of the radiation, which is absent in this run. The bound is $10^{-12}$.")
BALLISTIC_EMITTANCE = (
    "The value is $|\\epsilon_x^{\\mathrm{out}}/\\epsilon_x^{\\mathrm{in}} - 1|$, where "
    "$\\epsilon_x$ is the rms emittance of $x$ and $p_x$ over the particles of a dump. The "
    "emittance is conserved where the fourth-order Runge-Kutta method of the push, which is not "
    "symplectic, introduces no error at this level and where the ramps return the oscillation to "
    "zero at the exit. The bound is $10^{-6}$.")
HANDOFF_X = (
    "The value is the absolute change of the mean of $x$ over the particles between the two dumps, "
    "in meters. A segment that begins with the full field, which `run.unaveraged_ramp_periods = "
    "-1` selects, starts the oscillation about a wrong mean momentum, and the centroid is then "
    "displaced by an amount of order $\\sqrt2\\,a_w L/\\gamma_0$ over the length $L$. The bound of "
    "$10^{-7}$ m is smaller than that displacement of this probe by more than two orders of "
    "magnitude.")
HANDOFF_PX = (
    "The value is the absolute change of the mean of $p_x$ over the particles between the two "
    "dumps, in units of $m_ec$. A segment that ended in the full field after a number of periods "
    "that is not whole would leave the momentum of the oscillation, of order $a_w$ in these units, "
    "in the mean. The probe has a whole number of periods, for which that momentum vanishes at the "
    "exit without a ramp as well, so that the check of the centroid is the one that detects a "
    "segment without ramps. The bound is $10^{-6}$.")
RAMP_ZERO = (
    "The value is 0 where the diagnostic file of the same run with `run.unaveraged_ramp_periods = "
    "0` is identical, byte for byte, to that of the run with ramps of two periods, and 1 "
    "otherwise. The value 0 of the key selects the default of two periods, and only the value $-1$ "
    "selects a segment without ramps.")

COUPLING_PURPOSE = (
    "The coupling factor is measured by Eq. [](#eq-fcmeas) with a pair of probes of 12 and of 20 "
    "periods, which have identical ramps of two periods, and a seed of 1 kW with a waist of 400 µm "
    "in the small-signal regime ([](#sec-fcmeas)). The phasor of the energy modulation of a probe "
    "is formed from its initial and its final dump, and the difference of the two phasors is that "
    "of a length of 0.12 m of the full field. The grid has an odd number of points, so that a cell "
    "is centered on the axis, where the beam is, and the bilinear interpolation returns the "
    "envelope of the seed on the axis. The unaveraged model calls no routine of the averaged "
    "coupling, so that the closed forms are measured and not assumed.")
COUPLING = (
    "The value is $|f_c^{\\mathrm{meas}}/f_c - 1|$ for the undulator and the harmonic $h$ that the "
    "name of the check states. The closed form is $f_c = a_w$ for the helical undulator and $f_c = "
    "a_w\\,|J_{(h-1)/2}(\\xi) - J_{(h+1)/2}(\\xi)|$ with $\\xi = (h/2)\\,a_w^2/(1+a_w^2)$ for the "
    "planar one (Eq. [](#eq-fc)). The probe of the third harmonic is the planar pair with a field "
    "of one third of the wavelength, and the load has no noise at that harmonic, because the "
    "beamlets of 8 particles cancel every harmonic below the eighth. The bound is "
    "$5\\times10^{-3}$.")
CONVERGENCE = (
    "The value is $|f_c(30)/f_c(20) - 1|$ for the coupling factor of the planar undulator measured "
    "at 30 and at 20 substeps per period. The lower limit of 10 substeps per period of "
    "`run.unaveraged_steps_per_period` rests on this convergence ([](#sec-unavg-step)). The factor "
    "at 10 substeps per period is printed and is not compared. The bound is $5\\times10^{-4}$.")

MIXED_PURPOSE = (
    "A whole segment of the Benchmark1-SASE line (`aramis_1seg.bmad`, 266 periods) is run in both "
    "models from the same generated beam, in a steady state of 3000 A with a seed of 5 kW on a "
    "grid of 128 points. The line `unavg_sandwich.bmad` contains an averaged segment, an "
    "unaveraged segment and an averaged segment of 0.6 m each, separated by pipes of 0.21 m, so "
    "that the beam and the field pass from one model to the other at boundaries inside a line. The "
    "unaveraged segment extends from 0.81 m to 1.41 m. The line is run with the beam and the seed "
    "of the whole segment, and the same line with its middle segment averaged is the reference for "
    "the exit power.")
GAIN_CURVE = (
    "The value is $|\\ln(P_{\\mathrm{u}}/P_{\\mathrm{a}})|$ for the powers of the unaveraged and "
    "of the averaged run at the exit of the segment. The two models are not expected to agree "
    "exactly, because the ramps of the unaveraged model shorten the length over which the field of "
    "the undulator is coupled to the beam ([](#sec-unavg-step)). The bound is 0.2.")
LEDGER_CONFINED = (
    "The value is 0 where the position of every row of the ledger file lies between 0.81 m and "
    "1.41 m, and 1 otherwise. A row of the ledger is written at a record of an unaveraged segment "
    "and at no record of an averaged segment or of a pipe.")
MIXED_LEDGER = (
    "The value is the largest deviation of $E_{\\mathrm{beam}} + U$ from its value in the first "
    "row of the ledger of the mixed line, divided by the turnover $\\sum|dU|$ of the rows. The sum "
    "of these two terms is conserved to the energy of the deposits over the unaveraged segment "
    "([](#sec-ledger)). The bound is $10^{-3}$.")
FRAMES_SAME = (
    "The value is 0 where every dataset of the final beam and of the final field of the mixed line "
    "with `run.dump_at_comb` and `run.comb_ds_save = 0.1` is equal, in every bit, to the dataset "
    "of the same name of the run without frames, and 1 otherwise. The datasets of the group `meta` "
    "are not compared. The record inside an unaveraged segment is the field at the midpoint of a "
    "substep, and a frame is transported back by half a substep on a copy of the record "
    "([](#sec-unavg-kick)), so that the writing of a frame does not change the run.")
FRAMES_INSIDE = (
    "The value is the absolute difference between 5 and the number of frames whose position lies "
    "strictly inside the unaveraged segment, and the bound of 0.5 requires that the number is 5. "
    "The comparison of the run with frames and the run without them therefore includes frames that "
    "were written inside that segment.")
MIXED_POWER = (
    "The value is $|\\ln(P_{\\mathrm{m}}/P_{\\mathrm{a}})|$ for the exit powers of the mixed line "
    "and of the same line with its three segments averaged. The two runs differ in the model of "
    "one segment, with its ramps. The bound is 0.05.")
MIXED_WAKE = (
    "The value is 0 where the run of the mixed line with a short-range wake of Bmad on the "
    "unaveraged segment ends with a nonzero exit status and prints `ELEMENT SR WAKES ARE NOT "
    "SUPPORTED IN THE UNAVERAGED MODE`, and 1 otherwise. A wake would remove energy from the beam "
    "by a channel for which the ledger has no term ([](#sec-ledger)).")

WINDOW_PURPOSE = (
    "The segment of the Benchmark1-SASE line is run in the unaveraged model in a time-dependent "
    "window of 8 slices of one wavelength, with shot noise and a seed of 10 kW, on a grid of 64 "
    "points. A record step of the segment is three periods, so that the field slips by three "
    "slices in a step. The run sets `run.step_slip_max = 0`, which permits that step for a beam "
    "with noise, since the checks of this part are identities and not levels of the power.")
THREADS = (
    "The value is 0 where the diagnostic file and the ledger file of the run at 1 thread are "
    "identical, byte for byte, to those of the run at 8 threads, and 1 otherwise. Each slice has "
    "private state and the sum of the energies is taken in a fixed order ([](#sec-unaveraged)), so "
    "that the result does not depend on the number of threads.")
WINDOW_LEDGER = (
    "The value is the largest deviation of the sum of Eq. [](#eq-ledger) from its value in the "
    "first row of the ledger of the run at 1 thread, divided by the turnover. The turnover is here "
    "the sum of the absolute changes of $U$ from one row to the next and of the final absolute "
    "values of $U_{\\mathrm{esc}}$, $U_{\\mathrm{sp}}$ and $E_{\\mathrm{rad}}$. The window is an "
    "open system, and the sum is conserved because the energy that the slippage transports out of "
    "the window is added to $U_{\\mathrm{esc}}$ ([](#sec-ledger)). The bound is $10^{-3}$.")

TWIN_PURPOSE = (
    "With `run.fp32_check = \"lockstep\"` a single-precision twin "
    "of the step advances every substep of a record step from the state that the step received, "
    "and its differences from the FP64 step are written at the end of the record step to the file "
    "`<out_root>.fp32.txt`, each as the largest over the slices. A device without double precision "
    "executes such a form of the step, and the twin measures on the CPU how far the form departs "
    "from the FP64 step. The segment of the Benchmark1-SASE line is run in the steady state of the "
    "comparison of the gain, in which a record step contains 60 substeps. Each of the first seven "
    "values of this part is the largest of a column of the file over the record steps of the run.")
TWIN_NO_ROWS = (
    "The check is recorded only where the file `<out_root>.fp32.txt` of the run contains no row of "
    "a record step, and it then fails.")
TWIN_TRANSVERSE = (
    "The value is the larger of the columns of $x$ and of $y$. A column is the largest absolute "
    "difference of the coordinate of a particle between the twin and the FP64 step, divided by the "
    "largest absolute value of that coordinate in the slice. The bound is $10^{-5}$.")
TWIN_MOMENTUM = (
    "The value is the larger of the columns of $p_x$ and of $p_y$, which are formed as the columns "
    "of the coordinates are. In a row of the unaveraged model the transverse momentum contains the "
    "oscillation in the undulator, and the difference is taken particle by particle, so that it "
    "includes an offset that the particles of a slice have in common. The bound is $10^{-4}$.")
TWIN_ENERGY = (
    "The value is the column of the energy, which is the largest absolute difference of the energy "
    "of a particle between the twin and the FP64 step, in units of the reference momentum, divided "
    "by the largest $|p_z|$ of the slice. The twin of the unaveraged model stores the energy as an "
    "offset from the reference energy, because the kick of a substep can be smaller than the "
    "spacing of single-precision numbers at $\\gamma$. The bound is $10^{-4}$.")
TWIN_PHASE = (
    "The value is the column of the phase, which is the largest absolute difference of the phase "
    "$\\theta$ of a particle between the twin and the FP64 step, in radians. In the unaveraged "
    "model the rate of the lag is the difference of two numbers that each exceed one by a quantity "
    "of order $1/\\gamma^2$ (Eq. [](#eq-unavgrate)), which at the energy of these runs is smaller "
    "than the spacing of single-precision numbers at one, so that the difference formed as it is "
    "written vanishes. The twin forms the rate without that difference. The bound is $10^{-3}$ "
    "rad.")
TWIN_PHASOR = (
    "The value is the column of the phasor, which is the absolute difference between the sums "
    "$\\sum_j w_j e^{-i\\theta_j}$ of the twin and of the FP64 step over the particles of a slice, "
    "divided by the sum of the weights. With that divisor the column is the error of the bunching "
    "factor. The bound is $10^{-5}$.")
TWIN_LEDGER = (
    "The value is the column of the ledger, which is the absolute difference between the energy "
    "that the kicks of the twin transfer to the particles of a slice in a record step and the same "
    "energy of the FP64 step, divided by the sum of the absolute energies of the kicks of the "
    "twin. The divisor is that turnover and not the net energy of the step, in which the gains and "
    "the losses of the particles nearly cancel. The bound is $10^{-4}$.")
TWIN_FIELD = (
    "The value is the column of the field. The twin keeps a single-precision record of the field "
    "of each slice, which it advances at every substep by a pair of transforms with the rounded "
    "propagator and by the addition of the source. The column is the norm of the difference "
    "between that record and the FP64 field at the end of the record step, divided by the norm of "
    "the FP64 field. The particles of the twin interpolate the FP64 field throughout, so that the "
    "column measures the arithmetic of the field alone. The bound is $5\\times10^{-5}$.")
TWIN_SAME_STREAM = (
    "The value is 0 where the diagnostic file of the run with the twin is identical, byte for "
    "byte, to that of the same run without it, and 1 otherwise. The twin is an instrument, and the "
    "FP64 run that it observes must not depend on it.")
TWIN_SAME_LEDGER = (
    "The value is 0 where the ledger file of the run with the twin is identical, byte for byte, to "
    "that of the same run without it, and 1 otherwise.")
TWIN_FREERUN = (
    "The value is 0 where the run with `run.fp32_check = \"freerun\"` ends with a nonzero exit "
    "status and prints `DOES NOT COVER THE UNAVERAGED MODE`, and 1 otherwise. A free run carries a "
    "single-precision state from one step to the next, and the twin of the unaveraged model, which "
    "is formed again from the FP64 state at every record step, has no such state.")

SPECTRAL_PURPOSE = (
    "The mixed line is run in the time-dependent window of 8 slices under `field.propagator = "
    "\"spectral\"` with `field.n_wavelength = 1`, at 8 threads ([](#spectral-unaveraged)). The "
    "substeps of a record step diffract each slice at $k_0$, and the remainder of the kernel at "
    "$k_0 + \\kappa$ and the ramp are applied once in a record step to the window and its pad. A "
    "record step of this line is one period, so that the field slips by one slice in a step. The "
    "same run under the slice propagator is the reference for the exit power, and the same run "
    "with the single-precision twin gives the rows of the twin. The file of the twin contains the "
    "120 record steps of the three segments, and the 80 rows of the two averaged segments are "
    "written by the twin of the averaged model ([](#val-levels-fp32-lockstep)). Each value of a "
    "column of the twin in this part is the largest over all 120 rows.")
SPECTRAL_LEDGER = (
    "The value is the largest deviation of the sum of Eq. [](#eq-ledger) from its value in the "
    "first row of the ledger, divided by the turnover, which is the sum of the absolute changes of "
    "$U$ from one row to the next and of the final absolute values of $U_{\\mathrm{esc}}$, "
    "$U_{\\mathrm{sp}}$ and $E_{\\mathrm{rad}}$. Under the spectral propagator $U$ includes the "
    "energy of the planes of the pad and $U_{\\mathrm{esc}}$ is the energy that the absorbing "
    "layer has removed ([](#sec-ledger)), because the light between the head of the window and its "
    "next crossing is in the pad. The bound is $10^{-4}$.")
SPECTRAL_POWER = (
    "The value is $|\\ln(P_{\\mathrm{sp}}/P_{\\mathrm{sl}})|$, where each power is the sum over "
    "the slices of the last record of the diagnostic file, for the mixed line under the spectral "
    "propagator and under the slice propagator. The bound is 0.05.")
SPECTRAL_TWIN_LEDGER = (
    "The value is the largest of the eighth column of the file of the twin. In the 40 rows of the "
    "unaveraged segment it is the column of the ledger, and in the rows of the averaged segments "
    "it is the column of the source of the twin of the averaged model. The column of the ledger is "
    "divided by the sum of the absolute energies of the kicks of a slice in a record step, which "
    "can be almost zero in a window that starts from noise. The bound of 0.25 is three times the "
    "value of the first run of the check.")
SPECTRAL_TWIN_FIELD = (
    "The value is the largest of the column of the field. In the rows of the unaveraged segment "
    "the single-precision record of the twin has received the remainder of the kernel after its "
    "substeps, and the column is formed after the FP64 pass of the remainder and before the slip. "
    "The rows of the averaged segments contain the column of the field of the twin of the averaged "
    "model. The bound is $5\\times10^{-5}$.")
SPECTRAL_COARSE = (
    "The value is 0 where the run of the mixed line with `field.n_wavelength = 2` ends with a "
    "nonzero exit status and prints `WHICH THE UNAVERAGED MODE DOES NOT COVER`, and 1 otherwise. "
    "The source of the unaveraged model resolves structure within a slice, so that a field with "
    "planes that are coarser than the slices is refused with it. The window of this run has 32 "
    "slices, so that a field of two slices to a plane has more than the 8 planes below which a "
    "stated sampling is refused, and that refusal does not precede this one.")

RESPONSE_PURPOSE = (
    "The segment of the Benchmark1-SASE line is run in the steady state of the comparison of the "
    "gain at 3000 A and at that current changed by the relative steps $\\epsilon$ of $10^{-12}$ to "
    "$10^{-6}$, of both signs, in the unaveraged model and in the averaged model. The central "
    "difference is $d(\\epsilon) = [P(+\\epsilon) - P(-\\epsilon)]/2P(0)$ for the exit power $P$, "
    "and the reference response is $r = d(10^{-6})/10^{-6}$. A change of the current changes the "
    "charge of every particle and nothing else at the start of the run, so that the exit power of "
    "a run whose rounding errors are proportional to its quantities changes by $r\\epsilon$. The "
    "unaveraged push forms the rate of the lag by Eq. [](#eq-unavgrate) and the averaged push "
    "forms the rate of the phase by Eq. [](#eq-thetarate). A rate that is formed as a difference "
    "of numbers near one has a rounding error that does not decrease with the step, and it fails "
    "both checks ([](#val-phase-rate)).")
RESPONSE_RATIO = (
    "The value is the largest of $|d(\\epsilon)/(r\\epsilon) - 1|$ over the steps $10^{-9}$, "
    "$10^{-8}$ and $10^{-7}$, for the model that the name of the check states. The bound is 0.03.")
RESPONSE_FLOOR = (
    "The value is the largest of $|d(\\epsilon) - r\\epsilon|$ over the steps $10^{-12}$, "
    "$10^{-11}$ and $10^{-10}$, for the model that the name of the check states. At these steps "
    "the change of the power is comparable to the rounding that remains in the exit power of a "
    "run, and the bound of $10^{-11}$ is ten times the larger of the levels of that rounding on "
    "the two builds.")

FAILED = False


def check(name, value, tol, note="", why=None):
    global FAILED
    ok = value <= tol
    print(f"--- {name}: {value:.3e} (check {tol:.0e}) {note} {'ok' if ok else '** FAIL **'}")
    # A name may end in a bracketed pair of measured values for the reader. The record's
    # name leaves them out, since the generator pairs the two builds' records by name.
    record(re.sub(r"\s*\[[^\]]*\]\s*$", "", name), value, tol, "max", ok, why)
    if not ok:
        FAILED = True


def run(exe, wd, name, text, threads="4"):
    (wd / (name + ".toml")).write_text(to_groups(text))
    r = subprocess.run([str(exe), name + ".toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})
    if r.returncode != 0:
        print(f"FAIL: {name} exited {r.returncode}:\n{r.stdout[-3000:]}\n{r.stderr[-1000:]}")
        sys.exit(1)


RESPONSE_STEPS = (1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6)


def power_follows_current(exe, wd, mode, lat):
    """The response of the exit power of one segment to the current, at relative steps of the
    current over six decades. Returns nothing: the two rows are checked here."""
    def power(tag, current):
        root = f"uv_resp_{mode[:2]}_{tag}"
        run(exe, wd, root, GAIN.format(root=root, lat=lat).replace(
            "beam.current = 3000", f"beam.current = {current!r}"))
        return float(scalars(wd / f"{root}.stats.h5", "run")["exit_power"])

    p0 = power("0", 3000.0)
    central = {}
    for k, eps in enumerate(RESPONSE_STEPS):
        central[eps] = (power(f"p{k}", 3000.0 * (1 + eps)) - power(f"m{k}", 3000.0 * (1 - eps))) / (2 * p0)
    r0 = central[1e-6] / 1e-6
    for eps in RESPONSE_STEPS:
        print(f"      step {eps:.0e}: dP/P = {central[eps]:+.6e}, response {central[eps] / eps:.6f}")
    ratio = max(abs(central[eps] / (r0 * eps) - 1) for eps in RESPONSE_STEPS[3:-1])
    floor = max(abs(central[eps] - r0 * eps) for eps in RESPONSE_STEPS[:3])
    check(f"exit power against the current, {mode}: the response at steps of 1e-9 to 1e-7 "
          f"against that at 1e-6, |ratio - 1|  [{r0:.6f}]", ratio, 3e-2, why=RESPONSE_RATIO)
    check(f"exit power against the current, {mode}: the change of the power at steps of 1e-12 "
          f"to 1e-10 against the response times the step, |dP/P - r eps|", floor, 1e-11, why=RESPONSE_FLOOR)


def run_expect_refusal(exe, wd, name, text, fragment):
    """The run must fail, with its own message."""
    (wd / (name + ".toml")).write_text(to_groups(text))
    r = subprocess.run([str(exe), name + ".toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
    return r.returncode != 0 and fragment in r.stdout


SAND_WAKE_LAT = """call, file = unavg_sandwich.bmad
UNDW: undb, sr_wake = {amp_scale = 1, scale_with_length = T,
  longitudinal = {1e14, 0, 0, 0.25, none}}
SEGW: line = (UNDA, P1, UNDW, P1, UNDA)
use, SEGW
"""


def dumps_identical(fa, fb):
    """Whether every dataset of the first openPMD dump, meta excluded, is in the second and
    the same to the bit. A dataset the second holds alone is not looked for."""
    with h5py.File(fa) as a, h5py.File(fb) as b:
        names = []
        a.visititems(lambda n, o: names.append(n)
                     if isinstance(o, h5py.Dataset) and not n.startswith("meta/") else None)
        return all(n in b and np.array_equal(a[n][()], b[n][()]) for n in names)


def read_par(path, lam):
    """A dump -> dict of concatenated per-slice arrays (these probes are single slice).

    Read through beamio, which is told the run's wavelength: an openPMD beam file states
    the slice partition and not the radiation it was sliced on. These probes are steady
    state, so the slice spacing is one wavelength."""
    slices = beamio.read_slices(path, lam, lam)
    return {q: np.concatenate([sl[q] for sl in slices])
            for q in ("gamma", "theta", "x", "y", "px", "py")}


def phasor(root, wd, lam):
    """F = (2/N) sum dgamma * exp(+i theta0) between the initial and final dumps.

    theta0 comes from the initial dump, where the reference phase phi0 is still zero, so
    the phase here is the absolute one the tracker used."""
    p0 = read_par(wd / f"{root}-initial.beam.h5", lam)
    p1 = read_par(wd / f"{root}-final.beam.h5", lam)
    dg = p1["gamma"] - p0["gamma"]
    return 2.0 * np.mean(dg * np.exp(1j * p0["theta"]))


def fc_measured(fa, fb, lam, h):
    ks = 2 * math.pi / lam
    ku = 2 * math.pi / LAMBDA_W
    beta0 = math.sqrt(GAMMA0**2 - 1) / GAMMA0
    e0 = math.sqrt(4 * Z0 * SEED_P / (math.pi * SEED_W0**2))
    delta = h * ku - ks * (1 + AW**2) / (2 * GAMMA0**2)   # h-th resonance detuning [1/m]
    sinc = abs(math.sin(delta * DL_FLAT / 2) / (delta * DL_FLAT / 2)) if delta != 0 else 1.0
    return abs(fb - fa) * beta0 * GAMMA0 * math.sqrt(2) * M_ELECTRON / (e0 * DL_FLAT * sinc)


def fc_closed(h):
    xi = (h / 2) * AW**2 / (1 + AW**2)
    h0, h1 = (h - 1) // 2, (h + 1) // 2
    return AW * abs(jv(h0, xi) - jv(h1, xi))




def ledger_closure(led):
    """The three rows of one ledger file, each over the field's turnover sum|dU|: the
    closure of E_beam + U_field, the closure of the sum with every column,
    E_beam + U_field + U_escaped - U_spont + E_radiated, and the kick side against the
    realized change of the beam's energy, over the largest change of a record."""
    turnover = max(np.abs(np.diff(led[:, 2])).sum(), 1e-300)
    two = led[:, 1] + led[:, 2]
    every = two + led[:, 4] - led[:, 5] + led[:, 6]
    dE_beam = np.diff(led[:, 1])
    kick = led[1:, 3] - np.diff(led[:, 6])
    return (np.abs(two - two[0]).max() / turnover, np.abs(every - every[0]).max() / turnover,
            np.abs(kick - dE_beam).max() / max(np.abs(dE_beam).max(), 1e-300))


def emit(p):
    x, px = p["x"], p["px"]
    vx = x - x.mean(); vp = px - px.mean()
    return math.sqrt(max((vx**2).mean() * (vp**2).mean() - (vx * vp).mean()**2, 0.0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--latdir", required=True)
    ap.add_argument("--workdir", required=True)
    args = ap.parse_args()

    exe = pathlib.Path(args.exe).resolve()
    latdir = pathlib.Path(args.latdir).resolve()
    wd = pathlib.Path(args.workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    for lat in ("unavg_probe_planar_a.bmad", "unavg_probe_planar_b.bmad",
                "unavg_probe_helical_a.bmad", "unavg_probe_helical_b.bmad",
                "aramis_1seg.bmad", "unavg_sandwich.bmad"):
        (wd / lat).write_bytes((latdir / lat).read_bytes())

    purpose(PURPOSE)
    with group("ledger", "The energy ledger in a steady state", LEDGER_PURPOSE):
        # 1. Energy ledger: strong-seed helical long probe (real turnover per record).
        run(exe, wd, "uv_ledger", probe_nml(wd, lat="unavg_probe_helical_b.bmad", root="uv_ledger",
            spp=20, ramp=N_RAMP, lam=LAMBDA1, power=1e8, w0=SEED_W0))
        two, every, internal = ledger_closure(np.loadtxt(wd / "uv_ledger.ledger.txt"))
        # The /u_s deposit makes kick and source exact energy duals, so E_beam + U_field is
        # conserved to the deposit's own energy, the column U_spont: 1.28e-5 of the turnover
        # at 20 substeps a period, and half that at 40. Genesis's averaged /gamma convention
        # in the deposit gives 6.7e-4 (validation.md, val-the-unaveraged-mode-fc).
        check("energy ledger: max|d(E_beam+U_field)| / sum|dU|", two, 1e-4, why=LEDGER_TWO)
        # With every column the sum is conserved to rounding. The level is 3.7e-14 of the
        # field's energy, which is 1.5e6 times this probe's turnover.
        check("energy ledger, every term: max|d(E_beam+U_field+U_escaped-U_spont+E_rad)| / sum|dU|",
              every, 1e-6, why=LEDGER_EVERY)
        # Internal consistency: the kick-side column must equal the realized beam change.
        # The step adds its kicks to the stored pz without passing them through gamma, and
        # the ledger forms gamma - gamma0 without a difference, so the level is the rounding
        # of pz. Either one formed through gamma rounds at an ulp of gamma, a level of
        # 1.5e-5 here. A missing or double-counted kick would sit at O(1).
        check("ledger internal: |dE_kick - dE_beam| / max|dE|", internal, 1e-8, why=LEDGER_INTERNAL)

        # 1a. The same at a seed of 10 kW, where the turnover is 1e-4 of the one above and a
        #     kick is 1e-2 of it. A kick rounded at an ulp of gamma leaves 3.6e-2 of the
        #     turnover here, and 9.2e-2 in the internal row. With radiation damping on, the
        #     radiated energy is 1.9e9 times the turnover and the sum must close all the same,
        #     which holds apply_radiation to the form of the step: 5.5e-2 without it.
        run(exe, wd, "uv_ledgw", probe_nml(wd, lat="unavg_probe_helical_b.bmad", root="uv_ledgw",
            spp=20, ramp=N_RAMP, lam=LAMBDA1, power=1e4, w0=SEED_W0))
        two, every, internal = ledger_closure(np.loadtxt(wd / "uv_ledgw.ledger.txt"))
        check("energy ledger at a 10 kW seed, every term over sum|dU|", every, 1e-5, why=LEDGER_EVERY_WEAK)
        check("ledger internal at a 10 kW seed: |dE_kick - dE_beam| / max|dE|", internal, 1e-4,
              why=LEDGER_INTERNAL_WEAK)
        run(exe, wd, "uv_ledgr", probe_nml(wd, lat="unavg_probe_helical_b.bmad", root="uv_ledgr",
            spp=20, ramp=N_RAMP, lam=LAMBDA1, power=1e4, w0=SEED_W0)
            .replace("&end", "  bmad.radiation_damping_on = T\n&end"))
        two, every, internal = ledger_closure(np.loadtxt(wd / "uv_ledgr.ledger.txt"))
        check("energy ledger at a 10 kW seed with radiation damping on, every term over sum|dU|",
              every, 1e-4, why=LEDGER_EVERY_DAMPING)

        # 1b. The ledger on a field that diffracts. The broad seed above diffracts little in a
        #     substep. A source added after the diffraction carries a cross term the kick has
        #     not charged, first order in the substep's diffraction phase: 1.2 percent of the
        #     turnover at 20 substeps a period on a 100 um waist, halving with the substep.
        #     The source lands on the record the kick read, so E_beam + U_field closes at the
        #     deposit's own energy as on the broad seed, 1.28e-5 at 20 substeps a period and
        #     half that at 40, and the sum with every column closes to rounding at both.
        for spp in (20, 40):
            root = f"uv_ledgd{spp}"
            run(exe, wd, root, probe_nml(wd, lat="unavg_probe_helical_b.bmad", root=root,
                spp=spp, ramp=N_RAMP, lam=LAMBDA1, power=1e8, w0=1e-4))
            two, every, internal = ledger_closure(np.loadtxt(wd / f"{root}.ledger.txt"))
            check(f"energy ledger, 100 um seed, {spp} substeps a period: max|d(E_beam+U_field)| / sum|dU|",
                  two, 1e-4, why=LEDGER_TWO_NARROW)
            check(f"energy ledger, 100 um seed, {spp} substeps a period, every term over sum|dU|",
                  every, 1e-7, why=LEDGER_EVERY_NARROW)

    with group("order", "The order of the splitting of a substep", ORDER_PURPOSE):
        # 1c. The order of the split. The lattice, the beam and the transverse grid are held
        #     and the substep is refined. The error of each resolution against the finest is
        #     read for the field, as a complex array, and for the particles' energies. The
        #     record the step advances is the substep's midpoint field, half a substep from
        #     the plane. Without the half-step carries at the segment's ends, the particles
        #     work against a field offset by a half-substep diffraction, the exit plane gets
        #     the same offset, and the order for a diffracting seed is one. With the carries
        #     the split is second order, and the observed order between 20 and 40 substeps a
        #     period must be 1.7 or more. The errors at 80 are printed and not judged.
        print("--- the split's order, fixed grid, 100 um seed:")
        spps = (20, 40, 80, 160)
        fld, gam = {}, {}
        for spp in spps:
            root = f"uv_ord{spp}"
            run(exe, wd, root, probe_nml(wd, lat="unavg_probe_helical_b.bmad", root=root,
                spp=spp, ramp=N_RAMP, lam=LAMBDA1, power=1e8, w0=1e-4))
            fld[spp] = fieldio.read_field(wd / f"{root}-final.wf.h5", "x")["u"]
            gam[spp] = read_par(wd / f"{root}-final.beam.h5", LAMBDA1)["gamma"]
        ref_f, ref_g = fld[spps[-1]], gam[spps[-1]]
        e_f = {s: float(np.linalg.norm(fld[s] - ref_f) / np.linalg.norm(ref_f)) for s in spps[:-1]}
        e_g = {s: float(np.max(np.abs(gam[s] - ref_g)) * M_ELECTRON) for s in spps[:-1]}
        for s in spps[:-1]:
            print(f"      {s:3d} substeps/period: field {e_f[s]:.3e}, energy {e_g[s]:.3e} eV")
        p_f = math.log2(e_f[20] / e_f[40])
        p_g = math.log2(e_g[20] / e_g[40])
        check("order: field, observed between 20 and 40 substeps a period (2 expected, floor 1.7)",
              1.7 / p_f, 1.0, note=f"[p = {p_f:.2f}]", why=ORDER)
        check("order: particle energy, observed between 20 and 40 (2 expected, floor 1.7)",
              1.7 / p_g, 1.0, note=f"[p = {p_g:.2f}]", why=ORDER)

    with group("ends", "A run without a seed and the ends of a segment", ENDS_PURPOSE):
        # 2. Ballistic dark run: B does no work. Ramps hand the emittance back.
        run(exe, wd, "uv_dark", probe_nml(wd, lat="unavg_probe_planar_b.bmad", root="uv_dark",
            spp=20, ramp=N_RAMP, lam=LAMBDA1, power=0.0, w0=SEED_W0))
        d0 = read_par(wd / "uv_dark-initial.beam.h5", LAMBDA1)
        d1 = read_par(wd / "uv_dark-final.beam.h5", LAMBDA1)
        check("ballistic: max|dgamma| (B does no work)",
              float(np.abs(d1["gamma"] - d0["gamma"]).max() / GAMMA0), 1e-12, why=BALLISTIC_GAMMA)
        check("ballistic: |emit_x out/in - 1| (ramp handoff)",
              abs(emit(d1) / emit(d0) - 1), 1e-6, why=BALLISTIC_EMITTANCE)
        # The coherent-quiver checks. A hard-edge entry (unaveraged_ramp_periods = -1, the
        # explicit test sentinel) starts the quiver about the wrong DC (pi = -a0 instead of
        # 0). That integrates to a centroid displacement ~a0*L/gamma, 3.2e-5 m against 1.9e-9
        # with the ramps, 19 sigma of this beam. A hard exit at a non-integer number of
        # periods would also leave the coherent quiver ~a0 in <px>. Both are checked.
        check("handoff: |<x>_out - <x>_in| (dark) [m]",
              abs(float(d1["x"].mean() - d0["x"].mean())), 1e-7, why=HANDOFF_X)
        check("handoff: |<px>_out - <px>_in| (dark, gamma*beta units)",
              abs(float(d1["px"].mean() - d0["px"].mean())), 1e-6, why=HANDOFF_PX)
        # A ramp of 0 takes the default, and only the sentinel -1 is a hard edge. The dark
        # run at 0 must therefore be the dark run at the default to the byte. A setup that
        # took 0 as a hard edge moves the orbit and fails this.
        run(exe, wd, "uv_dark0", probe_nml(wd, lat="unavg_probe_planar_b.bmad", root="uv_dark0",
            spp=20, ramp=0, lam=LAMBDA1, power=0.0, w0=SEED_W0))
        same = (wd / "uv_dark.diag.txt").read_bytes() == (wd / "uv_dark0.diag.txt").read_bytes()
        check("ramp: 0 runs the default of 2 periods, diag byte-identical (0 = yes)",
              0.0 if same else 1.0, 0.5, why=RAMP_ZERO)

    with group("coupling", "The coupling factor compared with the closed forms", COUPLING_PURPOSE):
        # 3. fc in both limits, differential pair measurement.
        results = {}
        for pol, lat_a, lat_b, lam, h in (
                ("planar", "unavg_probe_planar_a.bmad", "unavg_probe_planar_b.bmad", LAMBDA1, 1),
                ("helical", "unavg_probe_helical_a.bmad", "unavg_probe_helical_b.bmad", LAMBDA1, 1),
                ("planar_h3", "unavg_probe_planar_a.bmad", "unavg_probe_planar_b.bmad", LAMBDA1 / 3, 3)):
            for tag, lat in (("a", lat_a), ("b", lat_b)):
                run(exe, wd, f"uv_{pol}_{tag}", probe_nml(wd, lat=lat, root=f"uv_{pol}_{tag}",
                    spp=20, ramp=N_RAMP, lam=lam, power=SEED_P, w0=SEED_W0))
            fa = phasor(f"uv_{pol}_a", wd, lam)
            fb = phasor(f"uv_{pol}_b", wd, lam)
            fm = fc_measured(fa, fb, lam, h)
            fx = AW if (pol == "helical") else fc_closed(h)
            results[pol] = (fm, fx)
            check(f"fc measured vs closed form, {pol} (h={h}): |ratio-1|  [{fm:.5f} vs {fx:.5f}]",
                  abs(fm / fx - 1), 5e-3, why=COUPLING)

        # 5. Convergence at 10, 20 and 30 steps a period (planar pair). The floor of 10
        # rests on it.
        print("--- step-size convergence (planar fc, steps/period):")
        fcs = {}
        for spp in (10, 30):
            for tag, lat in (("a", "unavg_probe_planar_a.bmad"), ("b", "unavg_probe_planar_b.bmad")):
                run(exe, wd, f"uv_cv{spp}_{tag}", probe_nml(wd, lat=lat, root=f"uv_cv{spp}_{tag}",
                    spp=spp, ramp=N_RAMP, lam=LAMBDA1, power=SEED_P, w0=SEED_W0))
            fcs[spp] = fc_measured(phasor(f"uv_cv{spp}_a", wd, LAMBDA1),
                                   phasor(f"uv_cv{spp}_b", wd, LAMBDA1), LAMBDA1, 1)
        fcs[20] = results["planar"][0]
        for spp in (10, 20, 30):
            print(f"      {spp:3d} steps/period: fc = {fcs[spp]:.6f}")
        check("convergence: |fc(30)/fc(20) - 1|", abs(fcs[30] / fcs[20] - 1), 5e-4, why=CONVERGENCE)

    with group("mixed", "A segment and a mixed line compared with the averaged model", MIXED_PURPOSE):
        # 6. Gain curve: Benchmark1-SASE segment, unaveraged vs averaged, same start.
        run(exe, wd, "uv_gain_unavg", GAIN.format(root="uv_gain_unavg",
            lat=unavg_wrapper(wd, "aramis_1seg.bmad")))
        run(exe, wd, "uv_gain_avg", GAIN.format(root="uv_gain_avg", lat="aramis_1seg.bmad"))
        pu = np.loadtxt(wd / "uv_gain_unavg.diag.txt")[:, 2]
        pa = np.loadtxt(wd / "uv_gain_avg.diag.txt")[:, 2]
        lnr = abs(math.log(pu[-1] / pa[-1]))
        check(f"gain curve: |ln(P_unavg/P_avg)| at segment exit  [{pu[-1]:.4e} vs {pa[-1]:.4e}]",
              lnr, 0.2, note="(priced integrator-structure difference)", why=GAIN_CURVE)

        # 7. Mixed line: averaged / unaveraged / averaged sandwich with pipe interludes. A
        # run that completes has passed the convention-flag asserts at real internal
        # boundaries. The ledger must be confined to and conserved over the unaveraged
        # segment. A wake on that segment must be refused, and the exit power is compared
        # with the all-averaged twin.
        (wd / "sandwich_avg.bmad").write_text(
            "call, file = unavg_sandwich.bmad\n"
            "UNDB[FEL_METHOD] = averaged\n")
        run(exe, wd, "uv_sand", GAIN.format(root="uv_sand", lat="unavg_sandwich.bmad"))
        run(exe, wd, "uv_sand_avg", GAIN.format(root="uv_sand_avg", lat="sandwich_avg.bmad"))
        led = np.loadtxt(wd / "uv_sand.ledger.txt")
        confined = float(((led[:, 0] > 0.81 - 1e-9) & (led[:, 0] < 1.41 + 1e-9)).all())
        check("sandwich: ledger rows confined to the unaveraged segment (0 = yes)",
              1.0 - confined, 0.5, why=LEDGER_CONFINED)
        etot = led[:, 1] + led[:, 2]
        turn = np.abs(np.diff(led[:, 2])).sum()
        check("sandwich: ledger max|d(E+U)| / sum|dU| on the middle segment",
              np.abs(etot - etot[0]).max() / max(turn, 1e-300), 1e-3, why=MIXED_LEDGER)
        # A diagnostic must not steer the run it observes, and a frame written inside the
        # unaveraged segment is the one that could. The record there is the substep's
        # midpoint field and the frame carries the plane's, so the writer diffracts, on a
        # copy. With frames every 0.1 m through the mixed line, five of them inside the
        # unaveraged segment, the final beam and field must be the frames-off run's to the bit.
        run(exe, wd, "uv_sandfr", GAIN.format(root="uv_sandfr", lat="unavg_sandwich.bmad").replace(
            "  write_diag = T\n", "  write_diag = T\n  run.dump_at_comb = T\n  run.comb_ds_save = 0.1\n"))
        inside = 0
        for fr in sorted(wd.glob("uv_sandfr-[0-9]*.wf.h5")):
            with h5py.File(fr) as h5:
                z = float(np.ravel(h5["lucifer/frame"].attrs["sPosition"])[0])
            inside += int(0.81 + 1e-9 < z < 1.41 - 1e-9)
        same = all(dumps_identical(wd / f"uv_sandfr-final.{k}.h5", wd / f"uv_sand-final.{k}.h5")
                   for k in ("beam", "wf"))
        check(f"sandwich: frames on against off, final beam and field identical to the bit "
              f"({inside} frames inside the unaveraged segment) (0 = yes)", 0.0 if same else 1.0, 0.5,
              why=FRAMES_SAME)
        check("sandwich: frames landed inside the unaveraged segment (5 expected)", abs(inside - 5), 0.5,
              why=FRAMES_INSIDE)

        ps = np.loadtxt(wd / "uv_sand.diag.txt")[:, 2]
        pa2 = np.loadtxt(wd / "uv_sand_avg.diag.txt")[:, 2]
        check(f"sandwich: |ln(P_mixed/P_averaged)| at exit  [{ps[-1]:.4e} vs {pa2[-1]:.4e}]",
              abs(math.log(ps[-1] / pa2[-1])), 5e-2, note="(one segment's ramp+mode price)", why=MIXED_POWER)
        (wd / "sandwich_wake.bmad").write_text(SAND_WAKE_LAT)
        refused = run_expect_refusal(exe, wd, "uv_sandw",
            GAIN.format(root="uv_sandw", lat="sandwich_wake.bmad"),
            "ELEMENT SR WAKES ARE NOT SUPPORTED IN THE UNAVERAGED MODE")
        check("sandwich: wake on the unaveraged segment refused (0 = yes)",
              0.0 if refused else 1.0, 0.5, why=MIXED_WAKE)

    with group("window", "The time-dependent window", WINDOW_PURPOSE):
        # 8. Thread invariance: the parallel slice loop must be invisible. A multi-slice
        # time-dependent unaveraged run (slippage active, so slices interleave through the
        # field) at 1 thread and at 8 threads must produce byte-identical diagnostics and
        # ledger. The averaged path carries the same guarantee (per-slice private state,
        # fixed-order energy reduction).
        wl = unavg_wrapper(wd, "aramis_1seg.bmad")
        run(exe, wd, "uv_tid1", TDID.format(root="uv_tid1", lat=wl), threads="1")
        run(exe, wd, "uv_tid8", TDID.format(root="uv_tid8", lat=wl), threads="8")
        same = all((wd / f"uv_tid1{s}").read_bytes() == (wd / f"uv_tid8{s}").read_bytes()
                   for s in (".diag.txt", ".ledger.txt"))
        check("thread invariance: 1-thread vs 8-thread TD run byte-identical (0 = yes)",
              0.0 if same else 1.0, 0.5, why=THREADS)

        # 9. The time-dependent ledger closure. The window is an open system, since slippage
        # transmits the head slice's light out of the simulation. The deposit's own
        # |dE_src|^2 is the one field-energy term the kick/deposit duality does not charge
        # to the beam (physically: the substep's spontaneous emission). Both are banked as
        # ledger columns, as is E_rad, the energy the beam radiates under bmad_com's
        # radiation switches. So the closing quantity is exact:
        #     E_beam + U_window + U_escaped - U_spont + E_rad = const.
        # Wakes would be a second, unbanked exit channel from the beam. They are refused in
        # this mode, so the closure holds.
        led = np.loadtxt(wd / "uv_tid1.ledger.txt")
        etot = led[:, 1] + led[:, 2] + led[:, 4] - led[:, 5] + led[:, 6]
        turn = np.abs(np.diff(led[:, 2])).sum() + abs(led[-1, 4]) + abs(led[-1, 5]) + abs(led[-1, 6])
        check("TD ledger: max|d(E_beam+U_window+U_escaped-U_spont+E_rad)| / turnover",
              np.abs(etot - etot[0]).max() / max(turn, 1e-300), 1e-3, why=WINDOW_LEDGER)

    with group("twin", "The single-precision twin of the step", TWIN_PURPOSE):
        # 10. The single-precision twin (validation.md, val-unaveraged-fp32, and this mode's
        # section of fel_unaveraged_mod). Apple GPUs carry no FP64, so a device port of this
        # mode needs a single-precision form of the advance with its divergence from FP64
        # measured first. The twin is that measurement, and the levels below are what it reads.
        #
        # Seven rows are asserted: the transverse pair, the transverse momentum pair, the
        # energy, theta, the phasor, the ledger and the field. The transverse rows and the
        # energy test the reformulated charts. theta tests the phase, and it is the row the
        # mode lives on. The slippage rate is a difference of two numbers that are both one
        # to within 1.3e-8, so the naive single-precision form returns exactly zero and the
        # phase is destroyed. The mutation that replaces the identity with that form takes
        # this row from 1.3e-5 rad to 1.7 rad.
        #
        # The instrument may not steer what it observes, so the FP64 stream and the ledger
        # are required byte-identical with the twin on against off. That is the same demand
        # the averaged instrument carries and it is the one that would catch a twin writing
        # into the run's own state.

        print("--- the single-precision twin of the unaveraged advance:")
        run(exe, wd, "uv_tw", GAIN.format(root="uv_tw", lat=unavg_wrapper(wd, "aramis_1seg.bmad"))
            .replace("&end", '  run.fp32_check = "lockstep"\n&end'))
        rows = [l.split() for l in (wd / "uv_tw.fp32.txt").read_text().splitlines()
                if l and not l.startswith("#") and l.split()[0].isdigit()]
        if not rows:
            check("twin: the stream carries per-step rows", 1.0, 0.5, note="[none written]", why=TWIN_NO_ROWS)
        else:
            cols = np.array([[float(v) for v in r] for r in rows])
            worst = cols.max(axis=0)
            print(f"      {len(rows)} steps instrumented, worst over the run:")
            for i, nm in ((1, "x"), (2, "px"), (3, "y"), (4, "py"), (5, "pz"), (6, "theta"),
                          (7, "phasor"), (8, "ledger"), (9, "field")):
                print(f"        {nm:<7} {worst[i]:.3e}")
            check("twin: worst transverse row", max(worst[1], worst[3]), 1e-5, why=TWIN_TRANSVERSE)
            check("twin: worst transverse momentum row", max(worst[2], worst[4]), 1e-4, why=TWIN_MOMENTUM)
            check("twin: worst energy row", worst[5], 1e-4, why=TWIN_ENERGY)
            check("twin: worst phase row [rad]", worst[6], 1e-3,
                  note="(the slippage identity holds it here; the naive form reads 1.7)", why=TWIN_PHASE)
            check("twin: worst phasor row", worst[7], 1e-5, why=TWIN_PHASOR)
            # The energy the twin's kicks moved against the FP64 step's, scaled by the
            # energy the step actually moved rather than by what it netted: over a record
            # step the gains and losses very nearly cancel, and against that net the ratio
            # reaches 3, which says something about the cancellation and nothing about
            # single precision.
            check("twin: worst ledger row, its energy against the FP64 step's", worst[8], 1e-4,
                  why=TWIN_LEDGER)
            # The field row is this mode's and not the averaged instrument's: sixty substeps
            # of transform pair, rounded propagator and source add stand behind one row where
            # the averaged twin's field crosses one. The row is the twin's record against the
            # FP64 field in the L2 norm, so the tolerance is the deeper accumulation's.
            check("twin: worst field row, after every substep of the record step", worst[9], 5e-5,
                  why=TWIN_FIELD)

        run(exe, wd, "uv_twoff", GAIN.format(root="uv_twoff",
            lat=unavg_wrapper(wd, "aramis_1seg.bmad")))
        same_diag = (wd / "uv_tw.diag.txt").read_bytes() == (wd / "uv_twoff.diag.txt").read_bytes()
        same_led = (wd / "uv_tw.ledger.txt").read_bytes() == (wd / "uv_twoff.ledger.txt").read_bytes()
        check("twin: the FP64 stream is identical with it on against off (0 = yes)",
              0.0 if same_diag else 1.0, 0.5, why=TWIN_SAME_STREAM)
        check("twin: the ledger is identical with it on against off (0 = yes)",
              0.0 if same_led else 1.0, 0.5, why=TWIN_SAME_LEDGER)

        # freerun compounds a single-precision state across steps and this twin carries none,
        # so the mode refuses it, with its own message.
        refused = run_expect_refusal(exe, wd, "uv_twfree", GAIN.format(root="uv_twfree",
            lat=unavg_wrapper(wd, "aramis_1seg.bmad"))
            .replace("&end", '  run.fp32_check = "freerun"\n&end'),
            "DOES NOT COVER THE UNAVERAGED MODE")
        check("twin: freerun refused in the unaveraged mode (0 = yes)",
              0.0 if refused else 1.0, 0.5, why=TWIN_FREERUN)

    with group("spectral", "The mixed line under the spectral propagator", SPECTRAL_PURPOSE):
        # 11. The spectral propagator with the mode. The sandwich carries the time-dependent
        # window of check 8, so the unaveraged segment slips one slice a record step and the
        # ramp crosses once a step, and the light it emits reaches the trailing segment. The
        # ledger closes with the pad accounted (fel_unavg_struct), and the exit power sits
        # against the slice propagator's unaveraged run at the level the averaged line's own
        # propagator difference sets, 2e-3 of the exit power measured on this window.
        print("--- the spectral propagator with the unaveraged mode:")
        sp = TDID.replace('lattice = "{lat}"', 'lattice = "unavg_sandwich.bmad"').replace(
            "&end", '  field.propagator = "spectral"\n  field.n_wavelength = 1\n&end')
        run(exe, wd, "uv_spsand", sp.format(root="uv_spsand", lat=""), threads="8")
        run(exe, wd, "uv_slsand", TDID.replace('lattice = "{lat}"', 'lattice = "unavg_sandwich.bmad"').format(
            root="uv_slsand", lat=""), threads="8")
        led = np.loadtxt(wd / "uv_spsand.ledger.txt")
        etot = led[:, 1] + led[:, 2] + led[:, 4] - led[:, 5] + led[:, 6]
        turn = np.abs(np.diff(led[:, 2])).sum() + abs(led[-1, 4]) + abs(led[-1, 5]) + abs(led[-1, 6])
        check("spectral: TD ledger on the sandwich, "
              "max|d(E_beam+U_field+U_escaped-U_spont+E_rad)| / turnover",
              np.abs(etot - etot[0]).max() / max(turn, 1e-300), 1e-4, why=SPECTRAL_LEDGER)
        confined = float(((led[:, 0] > 0.81 - 1e-9) & (led[:, 0] < 1.41 + 1e-9)).all())
        check("spectral: ledger rows confined to the unaveraged segment (0 = yes)", 1.0 - confined, 0.5,
              why=LEDGER_CONFINED)
        pu = np.loadtxt(wd / "uv_spsand.diag.txt")
        ps = np.loadtxt(wd / "uv_slsand.diag.txt")
        ns = int(re.search(r"nslice = (\d+)", (wd / "uv_spsand.diag.txt").open().read(400)).group(1))
        p_sp, p_sl = pu[-ns:, 2].sum(), ps[-ns:, 2].sum()
        check(f"spectral: |ln(P_spectral/P_slices)| at exit, unaveraged sandwich  [{p_sp:.4e} vs {p_sl:.4e}]",
              abs(math.log(p_sp / p_sl)), 5e-2, note="(the propagators' own difference)", why=SPECTRAL_POWER)
        # The single-precision twin under the propagator, on the same window: the rows of
        # check 10, and the FP64 stream and the ledger against the run above.
        run(exe, wd, "uv_sptw", sp.format(root="uv_sptw", lat="")
            .replace("&end", '  run.fp32_check = "lockstep"\n&end'), threads="8")
        rows = [l.split() for l in (wd / "uv_sptw.fp32.txt").read_text().splitlines()
                if l and not l.startswith("#") and l.split()[0].isdigit()]
        if not rows:
            check("spectral twin: the stream carries per-step rows", 1.0, 0.5, note="[none written]",
                  why=TWIN_NO_ROWS)
        else:
            cols = np.array([[float(v) for v in r] for r in rows])
            worst = cols.max(axis=0)
            print(f"      {len(rows)} steps instrumented under the propagator, worst over the run:")
            for i, nm in ((1, "x"), (2, "px"), (3, "y"), (4, "py"), (5, "pz"), (6, "theta"),
                          (7, "phasor"), (8, "ledger"), (9, "field")):
                print(f"        {nm:<7} {worst[i]:.3e}")
            check("spectral twin: worst transverse row", max(worst[1], worst[3]), 1e-5, why=TWIN_TRANSVERSE)
            check("spectral twin: worst transverse momentum row", max(worst[2], worst[4]), 1e-4,
                  why=TWIN_MOMENTUM)
            check("spectral twin: worst energy row", worst[5], 1e-4, why=TWIN_ENERGY)
            check("spectral twin: worst phase row [rad]", worst[6], 1e-3, why=TWIN_PHASE)
            check("spectral twin: worst phasor row", worst[7], 1e-5, why=TWIN_PHASOR)
            # The ledger row is scaled by the energy the record step turned over, and on this
            # dark-start shot-noise window a slice can turn over almost nothing, so the row
            # is the window's and not the mode's: 8.3e-2 here against 1.6e-5 on the steady
            # input file above, and the bound is three times the first measurement.
            check("spectral twin: worst ledger row, its energy against the FP64 step's", worst[8], 2.5e-1,
                  note="(the window's own: a slice can turn over almost nothing)", why=SPECTRAL_TWIN_LEDGER)
            check("spectral twin: worst field row, after the substeps and the remainder pass", worst[9], 5e-5,
                  why=SPECTRAL_TWIN_FIELD)
        same_diag = (wd / "uv_sptw.diag.txt").read_bytes() == (wd / "uv_spsand.diag.txt").read_bytes()
        same_led = (wd / "uv_sptw.ledger.txt").read_bytes() == (wd / "uv_spsand.ledger.txt").read_bytes()
        check("spectral twin: the FP64 stream is identical with it on against off (0 = yes)",
              0.0 if same_diag else 1.0, 0.5, why=TWIN_SAME_STREAM)
        check("spectral twin: the ledger is identical with it on against off (0 = yes)",
              0.0 if same_led else 1.0, 0.5, why=TWIN_SAME_LEDGER)
        # A window of 32 slices, so two slices a plane leaves the 8 planes a stated sampling
        # must, and the mode's own refusal is the one that fires.
        coarse = (sp.format(root="uv_spcoarse", lat="")
                  .replace("field.n_wavelength = 1", "field.n_wavelength = 2")
                  .replace("beam.z_min = -4e-10", "beam.z_min = -1.6e-9")
                  .replace("beam.z_max = 4e-10", "beam.z_max = 1.6e-9")
                  .replace("window_length = 8e-10", "window_length = 3.2e-9")
                  .replace("bunch_charge = 8.0e-15", "bunch_charge = 3.2e-14"))
        refused = run_expect_refusal(exe, wd, "uv_spcoarse", coarse,
                                     "WHICH THE UNAVERAGED MODE DOES NOT COVER")
        check("spectral: a field coarser than the slice with the unaveraged mode refused (0 = yes)",
              0.0 if refused else 1.0, 0.5, why=SPECTRAL_COARSE)

    with group("response", "The response of the exit power to the current", RESPONSE_PURPOSE):
        # 12. The exit power follows the current, on the segment of check 6.
        power_follows_current(exe, wd, "unaveraged", unavg_wrapper(wd, "aramis_1seg.bmad"))
        power_follows_current(exe, wd, "averaged", "aramis_1seg.bmad")

    if FAILED:
        print("unaveraged checks: FAIL")
        sys.exit(1)
    print("unaveraged checks: PASS")


if __name__ == "__main__":
    main()
