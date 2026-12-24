#!/usr/bin/env python3
"""
The spontaneous radiation of one undulator against the closed forms of undulator
radiation (docs/undulator-spectrum.md, tests/scripts/undulator_radiation.py). Lucifer
alone: the references are formulas.

Two undulators are run. tests/bmad/und_flash1.bmad is the FLASH1 undulator, planar, 165
periods of 27.3 mm at 668 MeV, radiating at 13.7 nm, and a third of it, 55 periods.
tests/bmad/und_delta.bmad is the LCLS Delta afterburner in its circular mode, helical,
100 periods of 32 mm at 4 GeV, radiating at 707 eV.

The emitter is one loaded slice of one wavelength in a longer window, 62 electrons with
shot noise, far below any gain. The field slips ahead of the slice by one wavelength a
period, so each plane of the pulse file is what the slice radiated in one period, drifted
to the exit. The sum of a plane over x and y is its component at zero angle, which the
drift leaves alone. With S the slice's sum of w exp(-i theta) over its particles, w a
particle's electrons, the script holds:

  the emitter   each plane's zero-angle component is one constant times conj(S) at the
                period that radiated it, so the spectrum on the axis is that of S along
                the undulator and one run gives it with no average over seeds.
  on axis       the line against sinc^2(pi N nu), nu = omega/omega_1 - 1: its width over
                0.8859/N, its level at the zeros nu = m/N, and its largest difference
                from sinc^2 over four lobes. At 165 periods, at 55, and in the helical
                undulator.
  the level     the energy per unit angular frequency and solid angle at the peak, over
                |sum of S|^2, against W1(0) of undulator_radiation.py.
  with angle    a row of the grid's transform is one transverse wavenumber k_perp, and
                x = gamma_z^2 (k_perp/k_0)^2. The ridge of the transform in x, and in y,
                and along the pulse, against nu = -x, which is what the envelope equation
                gives, and its distance at the widest wavenumber from the resonance of
                undulator radiation, nu (1 + nu) = -x. The level along the ridge over the
                spectrum of what the slice deposits in one step, which is 1 where the
                model applies no angular factor, and the formula's W1 at that wavenumber
                beside it. With run.source_filter off and on.
  spectral      the 55-period undulator with field.propagator = "spectral", where each
                frequency diffracts at its own wavenumber: the ridge against the
                resonance.
  the beam      the same lines with FLASH1's emittance, with its energy spread, in a
                window shorter than the slippage and in slices of three wavelengths.
  unaveraged    the 55-period undulator with fel_method = unaveraged.
  a bunch       1024 loaded slices with shot noise at SEEDS seeds: the planes of each
                run on the axis against the sum of conj(S) over the slices and periods
                that radiated into them, and the energy on the axis over what one
                electron radiates times the electrons.

The device runs the 55-period undulator in check_device.py, through on_device() here,
since a device run holds that section's lock. The device keeps no pulse file, so its
window holds the whole pulse and read() takes the planes from the final field.

The curves the page draws are written to undulator_spectrum.json in the work directory,
from which report_undulator_spectrum.py draws them. The pulse files are removed.

Run by the validation suite. Exits nonzero on failure.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys

import h5py
import numpy as np

from checkrec import group, purpose, record
from lucifer.field import read_field, read_pulse
from lucifer.flat import to_toml

import pool
import undulator_radiation as ur

FAILED = False
SEEDS = 8
N_BUNCH = 1024              # Loaded slices of the bunch.

FLASH = dict(lattice="und_flash1.bmad", e_tot=6.684941e8, b_max=0.47, l_period=0.0273, helical=False,
             lambda0=1.37e-8, half_width=1.0e-3)
DELTA = dict(lattice="und_delta.bmad", e_tot=4e9, b_max=0.80015309, l_period=0.032, helical=True,
             lambda0=1.753666e-9, half_width=2.5e-4)

FLAT = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lattice}"
  out_root = "{root}"
  source_filter = {filter}
  lambda0 = {lambda0}
  beam.n_particle = {n_particle}
  beam.bunch_charge = {charge}
  beam.z_distribution = "GRID"
  beam.z_min = {z_min}
  beam.z_max = {z_max}
  beam.sig_pz = {sig_pz}
  beam.a_norm_emit = {emit}
  beam.b_norm_emit = {emit}
  beamlet_size = 8
  grid_n_pts = {grid}
  grid_half_width = {half_width}
  window_length = {window}
  n_wavelength = {n_wavelength}
  shot_noise = T
  ran_seed = {seed}
{extra}&end
"""

WRAP = "call, file = {lattice}\n{lines}\n"

# The paragraphs and the statements that the page of levels prints. A statement is shared by
# the rows that differ in the undulator, in the number of periods or in the transverse axis.

PURPOSE = (
    "The section compares the spontaneous radiation of one undulator with the closed forms of "
    "undulator radiation ([](#und-formulas)), which `tests/scripts/undulator_radiation.py` evaluates. "
    "No other code enters a comparison. Two undulators are run: the planar undulator of FLASH1, "
    "`tests/bmad/und_flash1.bmad`, at 165 periods and at 55, and the helical Delta undulator, "
    "`tests/bmad/und_delta.bmad`, at 100 periods ([](#tab-und-undulators)). Except in the last part, a "
    "run loads one slice of 62 electrons with shot noise in a longer window, at a current far below "
    "that required for gain, and the script reads the planes of the pulse that the slice radiated "
    "([](#tab-und-runs)). In the notes, the on-axis spectrum is the squared magnitude of the Fourier "
    "sum, over the planes of the pulse, of the sum of each plane over the cells of the grid, as a "
    "function of the frequency $\\nu$ relative to the carrier of the run ([](#und-on-axis)). The "
    "spectrum at a transverse wavenumber is the same sum of the component of the field at that "
    "wavenumber along one transverse axis, at zero wavenumber along the other, and the frequency of "
    "its maximum is measured from that of the maximum at zero wavenumber. $N$ is the number of "
    "periods, $x$ is the quantity of Eq. [](#eq-und-x), and a width is the full width at half maximum "
    "of the fundamental peak. $S_j$ is the sum of Eq. [](#eq-und-s) over the particles of the loaded "
    "slice after period $j$, computed from the bunching and the charge that the statistics file "
    "records. The run of 55 periods on the device is recorded in [](#val-levels-device). The script "
    "is `tests/scripts/check_undulator_spectrum.py`.")

SLICE_PURPOSE = (
    "The three runs are of 165 periods of the FLASH1 undulator, of the 100 periods of the Delta "
    "undulator and of 55 periods of the FLASH1 undulator. The loaded slice has a normalized emittance "
    "of $10^{-14}$ m and a relative energy spread of $10^{-6}$, for which the change of $S$ along the "
    "undulator is negligible, and the source filter is off. The bounds of this part were set from the "
    "values that the two builds measured.")
BEAM_PURPOSE = (
    "The runs are of 165 periods of the FLASH1 undulator with one change each: the normalized "
    "emittance of FLASH1, 1.5 µm, its relative energy spread, $6 \\times 10^{-4}$, a window of 65 "
    "wavelengths, which is shorter than the slippage of 165 wavelengths, and slices of three "
    "wavelengths. With the emittance or the energy spread each beamlet radiates a peak that is "
    "displaced by its own detuning, and the sum over the beamlets with the phases of the shot noise "
    "is one realization of a random function ([](#und-beam)). The run in the short window, whose "
    "planes leave the window and are assembled into the pulse file from the bank, is compared with "
    "the bounds of the run in the window of 257 wavelengths ([](#und-window)).")
FILTER_PURPOSE = (
    "The run is that of the emittance of FLASH1 with `run.source_filter = true`, and it is compared "
    "with the run of the same beam and the same seed with the filter off. The shot noise of a beam of "
    "this size radiates into every transverse wavenumber of the grid. The edge of the filter is the "
    "angle that the run derives and records as `setup/filter_edge` in its statistics file "
    "([](#sec-source-filter)). The first six rows compare the on-axis spectrum with the bounds of the "
    "run with the filter off.")
SPECTRAL_PURPOSE = (
    "The run is that of 55 periods of the FLASH1 undulator with `field.propagator = \"spectral\"`, "
    "which applies to each frequency of the pulse the kernel of its own wavenumber ([](#und-angle)). "
    "The bounds of the rows of the on-axis spectrum were set from the values that the two builds "
    "measured.")
UNAVG_PURPOSE = (
    "The run is that of 55 periods of the FLASH1 undulator with `fel_method = unaveraged` on the "
    "undulator. In this model the field of the undulator rises over two periods at the entrance of "
    "the element and falls over two periods at its exit, and the periods of these ramps radiate less "
    "than the others ([](#und-unaveraged)). The ranges and the bounds of this part were set about the "
    "values that the two builds measured.")
BUNCH_PURPOSE = (
    "Eight runs of 55 periods of the FLASH1 undulator load a bunch of 1024 slices, each of 62 "
    "electrons in 8 beamlets with shot noise, at the seeds 1000 to 1007, on a grid of 32 points in a "
    "window of 1088 wavelengths. Each plane of the pulse then contains the radiation of up to 55 "
    "slices ([](#und-bunch)).")

_EMITTER = (
    "The value is the largest magnitude, over the planes of the pulse, of the difference between the "
    "sum of a plane over the cells of the grid and $\\kappa S_j^*$ of Eq. [](#eq-und-plane), divided "
    "by the largest magnitude of such a sum. The constant $\\kappa$ is fitted by least squares over "
    "the planes, and $S_j^*$ is placed at the plane into which the slice radiated in period $j$.")
_PEAK = (
    "The value is the magnitude of the difference between the frequency of the maximum of the "
    "on-axis spectrum and the fundamental frequency of Eq. [](#eq-und-resonance) on the axis, "
    "evaluated from the field, the period and the energy that the lattice states, in units of "
    "$0.8859/N$. The maximum is sought within $0.5/N$ of the carrier of the run.")
_WIDTH = (
    "The value is the full width at half maximum of the fundamental peak of the on-axis spectrum, "
    "found by bisection on each side of its maximum, divided by $0.8859/N$, the width of Eq. "
    "[](#eq-und-line).")
_ZEROS = (
    "The value is the largest of the on-axis spectrum at the three frequencies that lie $m/N$ above "
    "that of its maximum, $m = 1, 2, 3$, divided by the maximum.")
_SINC = (
    "The value is the largest magnitude of the difference between the on-axis spectrum, divided by "
    "its maximum, and $\\mathrm{sinc}^2(\\pi N\\nu)$ of Eq. [](#eq-und-line) centered on the maximum, "
    "at 801 frequencies within $4/N$ of the maximum.")
_LEVEL = (
    "The value is the spectral intensity on the axis at the maximum of the peak, computed from the "
    "field of the pulse by Eq. [](#eq-und-level), divided by the closed form. The closed form is "
    "$W_1(0)$ of Eq. [](#eq-und-planar) for the planar undulator, or of Eq. [](#eq-und-helical) for "
    "the helical one, multiplied by the squared magnitude of the Fourier sum of $S_j^*$ at the "
    "frequency of the maximum ([](#und-level)).")

# One slice of negligible size and energy spread, and the run in the short window.
AXIS = dict(
    emitter=_EMITTER + (
        " The sum of a plane is its component of zero transverse wavenumber, which free propagation "
        "leaves unchanged, and a slice of negligible size and energy spread deposits a source "
        "proportional to $S^*$ in each period ([](#und-emitter))."),
    peak=_PEAK,
    width=_WIDTH + (
        " A pulse of $N$ equal planes has this width. The row therefore shows that the field advances "
        "by one plane in each period, that every period deposits the same source, and that no part of "
        "the pulse is lost at the ends of the undulator or of the window ([](#und-on-axis))."),
    zeros=_ZEROS + (
        " Eq. [](#eq-und-line) has zeros at these frequencies, and so has the spectrum of $N$ equal "
        "planes, Eq. [](#eq-und-sampled)."),
    sinc=_SINC + (
        " The spectrum of $N$ equal planes one wavelength apart is Eq. [](#eq-und-sampled), which "
        "exceeds Eq. [](#eq-und-line) by $\\sin^2(\\pi N\\nu)/3N^2$ to lowest order. That difference is "
        "at most $1.1 \\times 10^{-4}$ in the shortest undulator of the runs, of 55 periods, and the "
        "bound is above it."),
    level=_LEVEL + (
        " The ratio is 1 where the source of the model contains the coupling factor, the wavelength "
        "and the energy in the combination of the closed form."),
)

# One slice with the emittance or the energy spread of FLASH1, with the source filter off or on.
AXIS_BEAM = dict(
    emitter=_EMITTER + (
        " The coupling of Eq. [](#eq-source) depends on the energy and on the transverse position of "
        "a particle, which the bunching of the statistics file does not contain, and the bound admits "
        "the variation of the coupling over the particles of this beam ([](#und-beam))."),
    peak=_PEAK + (
        " The maximum of the spectrum of this beam is displaced by a fraction of a width that the "
        "seed determines ([](#und-beam)). The interval of the search extends to 0.56 widths on each "
        "side of the carrier, at which the fundamental of the lattice lies, so that a value above the "
        "bound of one width does not occur."),
    width=_WIDTH + (
        " The peak of this beam is one realization of a random function, whose width differs from "
        "that of Eq. [](#eq-und-line) by an amount that the seed determines, and the range is "
        "correspondingly wide ([](#und-beam))."),
    zeros=_ZEROS + (
        " Eq. [](#eq-und-line) has zeros at these frequencies. The zeros of the spectrum of this beam "
        "are filled to a level that the seed determines, and the bound is correspondingly wide "
        "([](#und-beam))."),
    sinc=_SINC + (
        " The spectrum of this beam is one realization of a random function, and the bound is "
        "correspondingly wide ([](#und-beam))."),
    level=_LEVEL + (
        " The Fourier sum contains the change of $S_j$ along the undulator, so that the ratio remains "
        "1 for this beam, and the range admits the variation of the coupling over its particles "
        "([](#und-beam))."),
)

# The spectral propagator. Its bounds were set from the values measured, and the statements
# give the comparison alone.
AXIS_SPECTRAL = dict(
    peak=_PEAK,
    width=_WIDTH,
    zeros=_ZEROS + " Eq. [](#eq-und-line) has zeros at these frequencies.",
    sinc=_SINC,
    level=_LEVEL,
)

WIDTH_RATIO = (
    "The value is the width of the fundamental peak at 55 periods of the FLASH1 undulator divided by "
    "that at 165 periods, which is 3 for a width proportional to $1/N$. Each of the two widths is "
    "compared with $0.8859/N$ to one part in a thousand by a row of its own, and the range of this "
    "row follows from those two.")

_RIDGE = (
    "The value is the largest magnitude of the difference between the frequency of the maximum of "
    "the spectrum at a transverse wavenumber and $-x$ of Eq. [](#eq-und-envelope), in units of "
    "$0.8859/N$, over the non-negative wavenumbers of the grid along each transverse axis for which "
    "$x$ is at most ")
_RIDGE_WHY = (
    " The kernel of the default propagator advances the phase of such a component by $2\\pi x$ from "
    "one plane of the pulse to the next, which displaces the peak by $-x$ ([](#und-angle)).")
_SEED = (
    " The maximum of the spectrum of this beam is displaced at each wavenumber by an amount that the "
    "seed determines ([](#und-beam)), ")
_EXACT = (
    "The value is the frequency of the maximum of the spectrum at the widest transverse wavenumber "
    "of the comparison along the transverse axis $x$, less the resonance of undulator radiation at "
    "that wavenumber, Eq. [](#eq-und-nux), in units of $0.8859/N$. Eq. [](#eq-und-envelope) lies "
    "above the resonance by $x^2$ to second order, and the row records this distance, which the "
    "default propagator does not remove ([](#und-angle)).")

# The ridge and the level along it: the default propagator, in the averaged and the unaveraged model.
ANGLE = dict(
    ridge=_RIDGE + "0.14 for the FLASH1 undulator and at most 0.20 for the Delta undulator." + _RIDGE_WHY,
    exact=_EXACT + (
        " The range contains the difference of the two equations at that wavenumber, which is 5.2 "
        "widths at $x = 0.139$ for 165 periods of the FLASH1 undulator, 1.7 widths for 55 periods, and "
        "7.9 widths at $x = 0.195$ for the Delta undulator."),
    deposit=(
        "The value is the largest magnitude of $q - 1$ over the transverse wavenumbers at which the "
        "frequency of the maximum is compared with Eq. [](#eq-und-envelope). The quotient $q$ is the "
        "maximum of the spectrum at a transverse wavenumber divided by the energy that the slice "
        "deposits at that wavenumber in one period, each relative to its value at zero wavenumber. "
        "The deposited energy is the mean over the $N$ planes of the pulse of the squared magnitude "
        "of the transverse transform of a plane, which free propagation leaves unchanged. The "
        "quotient is 1 where the model applies no factor that depends on the angle of emission "
        "([](#und-factor))."),
    factor=(
        "The value is the angular factor of undulator radiation divided by the quotient $q$ of the "
        "preceding row, both at the widest transverse wavenumber of the comparison along the "
        "transverse axis that the name states. The factor is $W_1(\\theta)$ of Eq. "
        "[](#eq-und-jackson) at the angle of the resonance of that wavenumber, per unit area of "
        "transverse wavenumber and relative to its value on the axis. Since $q$ is 1 to the bound of "
        "that row, this row records the factor that the model does not apply, and the range "
        "brackets the value of the formula: 0.34 along $x$, the plane of the oscillation, and 1.05 "
        "along $y$ for the FLASH1 undulator, and 0.38 along either axis for the Delta undulator "
        "([](#ex-und-factor))."),
)

# The ridge of the beam with the emittance of FLASH1, source filter off.
ANGLE_BEAM = dict(
    ridge=_RIDGE + "0.14." + _RIDGE_WHY + _SEED + "and the bound is correspondingly wide.",
    exact=_EXACT + _SEED + (
        "and the range is correspondingly wide about the difference of the two equations at that "
        "wavenumber, which is 5.2 widths at $x = 0.139$."),
)

ANGLE_FILTER = dict(
    ridge=_RIDGE + (
        "one half of its value at the edge of the filter, beyond which the filter removes the "
        "source.") + _RIDGE_WHY + _SEED + "and the bound is correspondingly wide.",
)
KEPT = (
    "The value is the largest magnitude of $r - 1$ over the transverse wavenumbers along either "
    "transverse axis whose angle $k_\\perp/k_0$ is below 0.8 of the edge of the filter. The ratio $r$ "
    "is the energy at a transverse wavenumber, summed over the $N$ planes of the pulse, in the run "
    "with the filter on divided by that in the run with the filter off. The filter multiplies the "
    "transform of the source by the sigmoid of Eq. [](#eq-sigmoid), which is close to 1 below the "
    "edge.")
CUT = (
    "The value is the largest of the ratio $r$ of the preceding row over the transverse wavenumbers "
    "along either transverse axis whose angle is above 1.2 of the edge of the filter, where the "
    "sigmoid of Eq. [](#eq-sigmoid) is close to zero.")

ANGLE_SPECTRAL = dict(
    ridge=(
        "The value is the largest magnitude of the difference between the frequency of the maximum "
        "of the spectrum at a transverse wavenumber and the resonance of undulator radiation at that "
        "wavenumber, Eq. [](#eq-und-nux), in units of $0.8859/N$, over the non-negative wavenumbers "
        "of the grid along each transverse axis for which $x$ is at most 0.08. The spectral "
        "propagator applies to each frequency the kernel of its own wavenumber, so that the "
        "displacement of the peak satisfies Eq. [](#eq-und-nux) ([](#und-angle))."),
    linear=(
        "The value is the frequency of the maximum of the spectrum at the widest transverse "
        "wavenumber of the comparison along the transverse axis $x$, plus $x$ of Eq. [](#eq-und-x), "
        "in units of $0.8859/N$. It is the distance of the run from Eq. [](#eq-und-envelope), which "
        "the default propagator gives. The resonance lies below that equation by $x^2$ to second "
        "order, which is 0.44 widths at $x = 0.077$ for 55 periods, and the range brackets this "
        "distance."),
)

SLICE3 = dict(
    width=_WIDTH + (
        " With slices of three wavelengths the field advances by one plane in three periods, each "
        "plane receives the source of three periods, and the pulse is sampled every three "
        "wavelengths, which leaves the width of the peak unchanged ([](#und-window))."),
    level=(
        "The value is the spectral intensity on the axis at the maximum of the peak, computed from "
        "the field of the pulse by Eq. [](#eq-und-level), divided by $W_1(0)$ of Eq. "
        "[](#eq-und-planar) multiplied by the squared magnitude of the sum of $S_j$ over the 165 "
        "periods. At the maximum the Fourier sum over the planes reduces to their sum, to which each "
        "period contributes its source whatever the length of a slice, so that the ratio is 1 as for "
        "slices of one wavelength ([](#und-window))."),
)

UNAVG = dict(
    width=_WIDTH + (
        " The periods of the two ramps radiate less than the others, so that the peak is wider than "
        "that of $N$ equal planes ([](#und-unaveraged))."),
    sinc=_SINC + (
        " The planes that the periods of the ramps radiate are lower than the others, so that the "
        "spectrum departs from Eq. [](#eq-und-line) ([](#und-unaveraged))."),
    level=(
        "The value is the spectral intensity on the axis at the maximum of the peak, computed from "
        "the field of the pulse by Eq. [](#eq-und-level), divided by $W_1(0)$ of Eq. "
        "[](#eq-und-planar) multiplied by the squared magnitude of $N$ times the mean of $S$ over the "
        "records of the run after the first. The unaveraged model records $S$ at every step, and $N$ "
        "times its mean over the undulator takes the place of the sum over the periods. The periods "
        "of the ramps radiate less than the others, so that the ratio is below 1 "
        "([](#und-unaveraged))."),
)

BUNCH_EMITTER = (
    "The value is the largest, over the eight runs, of the largest magnitude of the difference "
    "between the sum of a plane over the cells of the grid and $\\kappa$ multiplied by the sum of "
    "$S_j^*$ over the slices and the periods that radiated into that plane, divided by the largest "
    "magnitude of such a sum of a plane. The constant $\\kappa$ is fitted by least squares in each "
    "run. The row shows that Eq. [](#eq-und-plane) holds for the sum over the slices, so that the "
    "spectrum of a run is that of the shot noise that was loaded.")
BUNCH_ENERGY = (
    "The value is the mean over the eight seeds of the energy that a run radiates on the axis per "
    "unit solid angle, divided by that of one electron, $W_1(0)\\,N$ in the units of Eq. "
    "[](#eq-und-level), multiplied by the number of electrons of the bunch. By Parseval's theorem "
    "the energy of a run is the sum over the planes of the pulse of the squared magnitude of the "
    "sum of a plane over the cells of the grid. The ratio is 1 where the mean of $|S|^2$ in a slice "
    "is equal to the number of its electrons ([](#val-levels-shot-noise)). The half width of the "
    "range, 0.15, exceeds the standard error of the mean at the standard deviation that the next "
    "row admits, $0.3/\\sqrt{8} = 0.11$.")
BUNCH_SCATTER = (
    "The value is the standard deviation, over the eight seeds, of the ratio of the preceding row.")


# The bounds. Each is set from what the debug and the production build measured, which
# agree to every printed digit (docs/generated/validation-measured.md). TIGHT holds the
# runs of a beam with no size and no energy spread, where the slice's S does not change
# along the undulator. BEAM holds the runs of FLASH1's emittance or energy spread, where
# each beamlet radiates a line displaced by its own detuning and the sum, with the shot
# noise's phases, is one draw of a speckle: the peak moves by a fraction of a width and
# the zeros fill in, as the seed decides.
TIGHT = dict(emitter=1e-7, peak=1e-3, width=1e-3, zeros=1e-6, sinc=5e-4, level=1e-3)
BEAM = dict(emitter=3e-3, peak=1.0, width=0.2, zeros=0.3, sinc=0.4, level=1e-2)
BOUNDS = dict(
    flash=dict(ridge=2e-3, exact=[4.9, 5.5], deposit=1e-5, factor_x=[0.335, 0.351], factor_y=[1.03, 1.065]),
    delta=dict(ridge=2e-3, exact=[7.6, 8.3], deposit=1e-5, factor_x=[0.375, 0.393], factor_y=[0.375, 0.393]),
    size=dict(BEAM, ridge=4.0, exact=[3.0, 8.0]),
    spread=BEAM,
    window=TIGHT,
    filter=dict(BEAM, ridge=1.5, kept=0.1, cut=1e-3),
    spectral=dict(peak=1e-3, width=4e-2, zeros=2e-3, sinc=4e-2, level=6e-2, ridge=0.1, linear=[-0.55, -0.38]),
    slice3=dict(width=1e-3, level=1e-3),
    unavg=dict(width=[1.03, 1.06], sinc=0.08, level=[0.92, 0.96], ridge=0.06, exact=[1.6, 1.9], deposit=0.03,
               factor_x=[0.335, 0.360], factor_y=[1.03, 1.07]),
    bunch=dict(emitter=1e-4, energy=[0.85, 1.15], scatter=0.3),
    # The device computes in single precision. Its line and level are inside the bounds
    # of the CPU's runs. Its planes follow its own S to 1.3e-6 and differ from the CPU's
    # planes by 2.6e-4 of the largest, and those two bounds are three times these.
    device=dict(TIGHT, emitter=4e-6, planes=8e-4),
)


def check(name, value, bound, kind="max", why=None):
    """Print and record one check of a number against its bound. why is the statement that
    the page of levels prints for the row."""
    global FAILED
    if kind == "range":
        ok = bound[0] <= value <= bound[1]
        text = f"range {bound[0]:.3e} .. {bound[1]:.3e}"
    else:
        ok = {"max": value <= bound, "min": value >= bound, "equal": value == bound}[kind]
        text = f"{kind} {bound:.1e}"
    print(f"--- {name}: {value:.4e} ({text}) {'ok' if ok else '** FAIL **'}")
    record(name, value, bound, kind, ok, why=why)
    FAILED = FAILED or not ok


class Run:
    """One run of the emitter: what it was started with, and what it radiated."""

    def __init__(self, name, und, n_period, window, grid=128, emit=1e-14, sig_pz=1e-6, filter="F",
                 n_wavelength=1, n_loaded=1, n_particle=512, seed=777, lines="", extra="", device=False):
        self.name, self.und, self.n_period, self.window = name, und, n_period, window
        self.grid, self.emit, self.sig_pz, self.filter = grid, emit, sig_pz, filter
        self.n_wavelength, self.n_loaded, self.n_particle = n_wavelength, n_loaded, n_particle
        self.seed, self.lines, self.extra, self.device = seed, lines, extra, device
        if device:
            # S_j is formed from the bunching of the stats file, which the levels were
            # recorded with in double precision.
            self.extra += '  device = "metal"\n  device_stats = "host"\n'
        self.u = ur.Undulator(und["e_tot"], und["b_max"], und["l_period"], n_period, und["helical"])

    def start(self, exe, wd, threads="4"):
        """Write the input file and run it."""
        lam = self.und["lambda0"]
        lattice = self.und["lattice"]
        if self.lines:
            lattice = f"{self.name}.bmad"
            (wd / lattice).write_text(WRAP.format(lattice=self.und["lattice"], lines=self.lines))
        # The window is centered on the bunch, and the current of a GRID bunch is
        # evaluated at the slice centers. With as many slices in the window as are loaded,
        # odd or even alike, the loaded slices' centers are half a slice inside the bunch
        # and no center is at an edge of it, where rounding would decide.
        half = 0.5 * self.n_loaded * self.n_wavelength * lam
        if (round(self.window / self.n_wavelength) - self.n_loaded) % 2:
            sys.exit(f"{self.name}: the window's slice count and the loaded slices differ in parity")
        text = FLAT.format(lattice=lattice, root=self.name, filter=self.filter, lambda0=lam,
                           n_particle=self.n_particle, charge=1e-17 * self.n_loaded, z_min=-half, z_max=half,
                           sig_pz=self.sig_pz, emit=self.emit, grid=self.grid,
                           half_width=self.und["half_width"], window=self.window * lam,
                           n_wavelength=self.n_wavelength, seed=self.seed, extra=self.extra)
        (wd / f"{self.name}.toml").write_text(to_toml(text))
        r = subprocess.run([str(exe), f"{self.name}.toml"], cwd=wd, capture_output=True, text=True,
                           env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})
        if r.returncode != 0:
            print(f"FAIL: {self.name} exited {r.returncode}:\n{r.stdout[-2500:]}\n{r.stderr[-800:]}")
            sys.exit(1)

    def read(self, wd, keep_planes=True):
        """Read the pulse and the slices' S along the undulator, and remove the pulse.
        A run whose window held the whole pulse wrote no pulse file, and its planes are
        those of the final field, in the same order."""
        path = wd / f"{self.name}-pulse.wf.h5"
        if path.exists():
            w = read_pulse(path).wavefront
            field = np.asarray(w.Ex)
            self.dx, self.dz = float(w.dx), float(w.dz)
            self.cell = float(w.dx) * float(w.dy)
        else:
            if keep_planes:
                sys.exit(f"{self.name}: no pulse file, and the final field is read on the axis only")
            f = read_field(wd / f"{self.name}-final.wf.h5")
            field = np.moveaxis(f["u"], 0, -1)
            self.dx, self.dz = float(f["dx"]), float(f["dz"])
            self.cell = float(f["dx"]) * float(f["dy"])
        self.a0 = field.sum(axis=(0, 1))                       # The zero-angle component of each plane.
        if keep_planes:
            f2 = np.fft.fft2(field, axes=(0, 1))
            self.along = {"x": f2[:, 0, :], "y": f2[0, :, :]}  # (angle, plane), the other angle zero.
            self.theta = np.fft.fftfreq(field.shape[0], self.dx) * self.und["lambda0"]
        with h5py.File(wd / f"{self.name}.stats.h5") as h:
            b = np.asarray(h["beam/slice/bunching"])
            phase = np.asarray(h["beam/slice/bunching_phase"])
            electrons = np.asarray(h["beam/slice/charge_live"]) / ur.E_CHARGE
        self.s = electrons * b * np.exp(1j * phase)             # (record, slice)
        self.electrons = float(electrons[0].sum())
        self.loaded = np.nonzero(electrons[0])[0]
        path.unlink(missing_ok=True)
        (wd / f"{self.name}-final.wf.h5").unlink(missing_ok=True)

    # The pulse as the slices' S predicts it. A slice radiates one plane a period, which
    # is then one plane further ahead of the slice at every later period. Record j of the
    # stats file is the beam after period j, and the plane of period j ends n_period - j
    # planes ahead of the plane the last period radiated.

    def predicted(self):
        """sum of conj(S) over the periods and slices that radiated into each plane."""
        n = self.n_period
        out = np.zeros(len(self.a0), dtype=complex)
        first = self.first_plane - self.loaded[0]
        for i in self.loaded:
            for j in range(1, n + 1):
                out[i + first + n - j] += np.conj(self.s[j, i])
        return out

    @property
    def first_plane(self):
        """The plane the first loaded slice's last period radiated."""
        lit = np.nonzero(np.abs(self.a0) > 1e-9 * np.abs(self.a0).max())[0]
        return int(lit.min())

    def spectrum(self, planes, nu):
        """|sum of planes exp(-2 pi i nu p)|^2 at the relative frequencies nu, p in
        wavelengths along the pulse."""
        p = np.arange(len(planes)) * self.dz / self.und["lambda0"]
        return np.abs(np.exp(-2j * np.pi * np.outer(np.atleast_1d(nu), p)) @ planes) ** 2

    def level(self, nu):
        """The energy per unit angular frequency and solid angle on the axis at nu
        [J s / sr], from the field in V/m: (eps0 c / 2) k^2 |E(k = 0, omega)|^2 / (2 pi)^3."""
        k = 2 * np.pi / self.und["lambda0"]
        e = self.spectrum(self.a0, nu) * (self.cell * self.dz / ur.C_LIGHT) ** 2
        return ur.EPS0 * ur.C_LIGHT / 2 * k ** 2 * e / (2 * np.pi) ** 3


def peak_of(f, lo, hi, n=4001):
    """The place and height of the largest value of f on [lo, hi], refined by a parabola."""
    x = np.linspace(lo, hi, n)
    y = f(x)
    k = int(np.clip(np.argmax(y), 1, n - 2))
    a, b, c = y[k - 1], y[k], y[k + 1]
    d = 0.5 * (a - c) / (a - 2 * b + c)
    return x[k] + d * (x[1] - x[0]), b - 0.25 * (a - c) * d


def width_of(f, center, height, span):
    """The full width at half of height of f about center, by bisection."""
    def edge(sign):
        lo, hi = 0.0, span
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if f(np.array([center + sign * mid]))[0] > 0.5 * height:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)
    return edge(1) + edge(-1)


def on_axis(run, label, bounds, rec, why):
    """The line on the axis: the emitter, the place of the maximum, the width, the zeros,
    sinc^2 and the level. why holds the statement of each row under the key of its bound,
    and a row whose key it lacks is recorded without one."""
    n, u = run.n_period, run.u
    pred = run.predicted()
    if "emitter" in bounds:
        scale = np.vdot(pred, run.a0) / np.vdot(pred, pred)     # The one constant, a least-squares fit.
        check(f"{label}: planes that differ from the constant times conj(S), over the largest",
              float(np.abs(run.a0 - scale * pred).max() / np.abs(run.a0).max()), bounds["emitter"],
              why=why.get("emitter"))
    f = lambda nu: run.spectrum(run.a0, nu)
    center, height = peak_of(f, -0.5 / n, 0.5 / n)
    # The resonance of the lattice's undulator, against the carrier the run was given.
    detuning = run.und["lambda0"] / u.wavelength - 1
    check(f"{label}: frequency of the spectral maximum less the undulator's fundamental, in units of the peak's FWHM",
          abs(center - detuning) * n / ur.LINE_WIDTH, bounds["peak"], why=why.get("peak"))
    width = width_of(f, center, height, 1.0 / n)
    check(f"{label}: FWHM of the fundamental peak over 0.8859/N", width * n / ur.LINE_WIDTH,
          [1 - bounds["width"], 1 + bounds["width"]], "range", why=why.get("width"))
    zeros = f(center + np.arange(1, 4) / n) / height
    check(f"{label}: spectrum at the zeros nu = 1/N, 2/N and 3/N, over its maximum", float(zeros.max()), bounds["zeros"],
          why=why.get("zeros"))
    nu = center + np.linspace(-4.0 / n, 4.0 / n, 801)
    measured = f(nu) / height
    check(f"{label}: largest difference from sinc^2 over four lobes", float(np.abs(measured - ur.line(n, nu - center)).max()),
          bounds["sinc"], why=why.get("sinc"))
    ratio = float(run.level(center)[0] / (u.on_axis_level() * run.spectrum(pred, center)[0]))
    check(f"{label}: on-axis spectral intensity at the maximum over the closed form", ratio, [1 - bounds["level"], 1 + bounds["level"]], "range",
          why=why.get("level"))
    rec[run.name] = dict(n_period=n, helical=u.helical, nu=(nu - center).tolist(), line=measured.tolist(),
                         center=center, detuning=detuning, width=width * n / ur.LINE_WIDTH, level=ratio,
                         planes=(np.abs(run.a0) / np.abs(run.a0).max()).tolist(), first_plane=run.first_plane)
    return center


def resonance(x):
    """The relative frequency of the fundamental at the transverse wavenumber k_perp,
    with x = gamma_z^2 (k_perp / k_0)^2. The fundamental at the angle theta has the
    wavenumber k = k_0 / (1 + gamma_z^2 theta^2), and k_perp = k theta, so that
    nu (1 + nu) = -x. It is -x/(1 + x') at x' = gamma_z^2 theta^2, and -x to first order."""
    return 0.5 * (np.sqrt(1 - 4 * x) - 1)


def with_angle(run, label, x_max, bounds, rec, why, deposit=True, exact=True, spectral=False):
    """The ridge and the level along it, in x and in y. A row of the grid's transform is
    one transverse wavenumber k_perp, and x is gamma_z^2 (k_perp / k_0)^2. why holds the
    statements of the rows: ridge, exact or linear, deposit, and factor for both axes."""
    n, u = run.n_period, run.u
    lit = slice(run.first_plane, run.first_plane + n)
    out = {}
    for axis in ("x", "y"):
        planes = run.along[axis]
        own = (np.abs(planes[:, lit]) ** 2).mean(axis=1)        # What one step deposits, at each wavenumber.
        rows = []
        on = None
        for i in range(0, len(run.theta) // 2):
            x = u.gamma_z2 * run.theta[i] ** 2
            if x > x_max:
                break
            f = lambda nu, i=i: run.spectrum(planes[i], nu)
            center, height = peak_of(f, resonance(x) - 1.5 / n, -x + 1.5 / n, 2401)
            on = height if i == 0 else on
            # The formula at this wavenumber: at the angle k_perp / k of its resonance,
            # and per unit area of k_perp, which is per solid angle over k^2.
            theta = run.theta[i] / (1 + resonance(x))
            factor = u.angular_factor(theta, 0.0) if axis == "x" else u.angular_factor(0.0, theta)
            rows.append((x, center, height / on, own[i] / own[0], factor / (1 + resonance(x)) ** 2))
        out[axis] = np.array(rows)
    both = np.vstack([out["x"], out["y"]])
    center0 = out["x"][0, 1]
    last = out["x"][-1]
    widths = n / ur.LINE_WIDTH
    if spectral:
        check(f"{label}: frequency of the maximum at each transverse wavenumber less the resonance, in units of the FWHM, at its largest",
              float(np.abs(both[:, 1] - center0 - resonance(both[:, 0])).max() * widths), bounds["ridge"],
              why=why.get("ridge"))
        check(f"{label}: frequency of the maximum at the widest wavenumber within x = {x_max:g}, less -x, in units of the FWHM",
              float((last[1] - center0 + last[0]) * widths), bounds["linear"], "range", why=why.get("linear"))
    else:
        check(f"{label}: frequency of the maximum at each transverse wavenumber less -x, in units of the FWHM, at its largest",
              float(np.abs(both[:, 1] - center0 + both[:, 0]).max() * widths), bounds["ridge"],
              why=why.get("ridge"))
        if exact:
            check(f"{label}: frequency of the maximum at the widest wavenumber within x = {x_max:g}, less the resonance, in units of the FWHM",
                  float((last[1] - center0 - resonance(last[0])) * widths), bounds["exact"], "range",
                  why=why.get("exact"))
    if deposit:
        check(f"{label}: spectral intensity at the maximum of each transverse wavenumber over the spectrum of the deposited source, less 1",
              float(np.abs(both[:, 2] / both[:, 3] - 1).max()), bounds["deposit"], why=why.get("deposit"))
        for axis in ("x", "y"):
            last = out[axis][-1]
            check(f"{label}: the formula's factor at the widest wavenumber along {axis}, over the model's",
                  float(last[4] / (last[2] / last[3])), bounds[f"factor_{axis}"], "range", why=why.get("factor"))
    rec[run.name].update({f"ridge_{a}": out[a].tolist() for a in out})
    return out


def source_filter(on, off, wd, rec):
    """The filter on against the filter off, the same beam: what is kept and what is cut."""
    label = "FLASH1, source filter on"
    with h5py.File(wd / f"{on.name}.stats.h5") as h:
        edge = float(np.asarray(h["setup/filter_edge"]).ravel()[0])
    x_edge = on.u.gamma_z2 * edge ** 2
    on_axis(on, label, BOUNDS["filter"], rec, AXIS_BEAM)
    with_angle(on, label, 0.5 * x_edge, BOUNDS["filter"], rec, ANGLE_FILTER, deposit=False, exact=False)
    lit = slice(on.first_plane, on.first_plane + on.n_period)
    kept = {}
    for axis in ("x", "y"):
        ratio = (np.abs(on.along[axis][:, lit]) ** 2).sum(axis=1) / (np.abs(off.along[axis][:, lit]) ** 2).sum(axis=1)
        half = len(on.theta) // 2
        kept[axis] = np.column_stack([np.abs(on.theta[:half]) / edge, ratio[:half]])
    both = np.vstack([kept["x"], kept["y"]])
    check(f"{label}: energy at an angle over the filter off, less 1, at its largest inside 0.8 of the edge",
          float(np.abs(both[both[:, 0] < 0.8, 1] - 1).max()), BOUNDS["filter"]["kept"], why=KEPT)
    check(f"{label}: energy at an angle over the filter off, at its largest outside 1.2 of the edge",
          float(both[both[:, 0] > 1.2, 1].max()), BOUNDS["filter"]["cut"], why=CUT)
    rec[on.name].update(edge=edge, x_edge=x_edge, kept_x=kept["x"].tolist(), kept_y=kept["y"].tolist())


def slice3(run, rec):
    """Slices of three wavelengths: a plane is three periods of the slice's radiation."""
    n, u = run.n_period, run.u
    f = lambda nu: run.spectrum(run.a0, nu)
    center, height = peak_of(f, -0.5 / n, 0.5 / n)
    width = width_of(f, center, height, 1.0 / n)
    label = "FLASH1, slices of 3 wavelengths"
    check(f"{label}: FWHM of the fundamental peak over 0.8859/N", width * n / ur.LINE_WIDTH,
          [1 - BOUNDS["slice3"]["width"], 1 + BOUNDS["slice3"]["width"]], "range", why=SLICE3["width"])
    s_sum = abs(run.s[1:n + 1, run.loaded[0]].sum())
    ratio = float(run.level(center)[0] / (u.on_axis_level() * s_sum ** 2))
    check(f"{label}: on-axis spectral intensity at the maximum over the closed form", ratio,
          [1 - BOUNDS["slice3"]["level"], 1 + BOUNDS["slice3"]["level"]], "range", why=SLICE3["level"])
    rec[run.name] = dict(width=width * n / ur.LINE_WIDTH, level=ratio)


def unaveraged(run, rec):
    """The unaveraged mode on the 55-period undulator."""
    n, u = run.n_period, run.u
    b = BOUNDS["unavg"]
    label = "FLASH1, 55 periods, unaveraged"
    f = lambda nu: run.spectrum(run.a0, nu)
    center, height = peak_of(f, -0.5 / n, 0.5 / n)
    width = width_of(f, center, height, 1.0 / n)
    check(f"{label}: FWHM of the fundamental peak over 0.8859/N", width * n / ur.LINE_WIDTH, b["width"], "range",
          why=UNAVG["width"])
    nu = center + np.linspace(-4.0 / n, 4.0 / n, 801)
    measured = f(nu) / height
    check(f"{label}: largest difference from sinc^2 over four lobes",
          float(np.abs(measured - ur.line(n, nu - center)).max()), b["sinc"], why=UNAVG["sinc"])
    # S is recorded at every step of the unaveraged mode. Its mean over the undulator
    # times the periods is the sum over periods of the averaged mode.
    s_sum = abs(run.s[1:, run.loaded[0]].mean()) * n
    ratio = float(run.level(center)[0] / (u.on_axis_level() * s_sum ** 2))
    check(f"{label}: on-axis spectral intensity at the maximum over the closed form", ratio, b["level"], "range",
          why=UNAVG["level"])
    rec[run.name] = dict(n_period=n, helical=u.helical, nu=(nu - center).tolist(), line=measured.tolist(),
                         center=center, width=width * n / ur.LINE_WIDTH, level=ratio,
                         planes=(np.abs(run.a0) / np.abs(run.a0).max()).tolist(), first_plane=run.first_plane)
    with_angle(run, label, 0.14, b, rec, ANGLE)


# The run on the device, which on_device() records in the section of check_device.py: the
# statements of one slice of negligible size, each with the origin of its bound on the device.
_AS_CPU = (" The {} is that of the same row of the runs on the CPU "
           "([](#val-levels-undulator-spectrum-one-slice)).")
DEVICE = dict(
    emitter=_EMITTER + (
        " A slice of negligible size and energy spread deposits a source proportional to $S^*$ in "
        "each period ([](#und-emitter)). The device computes in single precision, and the bound is "
        "three times the value that was first measured on it."),
    peak=AXIS["peak"] + _AS_CPU.format("bound"),
    width=AXIS["width"] + _AS_CPU.format("range"),
    zeros=AXIS["zeros"] + _AS_CPU.format("bound"),
    sinc=AXIS["sinc"] + _AS_CPU.format("bound"),
    level=AXIS["level"] + _AS_CPU.format("range"),
)
DEVICE_PLANES = (
    "The value is the largest magnitude, over the $N$ planes into which the slice radiated, of the "
    "difference between the sum of a plane over the cells of the grid in the run on the device and "
    "the same sum in the run on the CPU, divided by the largest magnitude of such a sum in the run "
    "on the CPU. The two runs load the same beam, so that the difference is that of the "
    "single-precision arithmetic of the device over the undulator. The bound is three times the "
    "value that was first measured.")


def on_device(exe, wd):
    """The 55-period undulator on the device and on the CPU, in a window that holds the
    whole pulse: the device's line and level as the CPU's are held, and the planes of the
    two pulses against each other. Called by check_device.py, in whose section the rows
    are recorded, with the statements of DEVICE and DEVICE_PLANES. Returns whether it passed."""
    b = BOUNDS["device"]
    label = "undulator spectrum, FLASH1, 55 periods, run.device = metal"
    cpu = Run("us_dev_cpu", FLASH, 55, 129, lines="use, SEG55")
    run = Run("us_dev", FLASH, 55, 129, lines="use, SEG55", device=True)
    for r in (cpu, run):
        r.start(exe, wd)
        r.read(wd, keep_planes=False)
    on_axis(run, label, b, {}, DEVICE)
    mine = run.a0[run.first_plane:run.first_plane + run.n_period]
    theirs = cpu.a0[cpu.first_plane:cpu.first_plane + cpu.n_period]
    check(f"{label}: planes that differ from the CPU's, over the largest",
          float(np.abs(mine - theirs).max() / np.abs(theirs).max()), b["planes"], why=DEVICE_PLANES)
    return not FAILED


def a_bunch(runs, wd, rec):
    """Many loaded slices with shot noise: each run against its own S, and the seeds' mean."""
    n, u = runs[0].n_period, runs[0].u
    nu = np.linspace(-4.0 / n, 4.0 / n, 161)
    worst, energy, mean = 0.0, [], np.zeros(len(nu))
    for r in runs:
        r.read(wd, keep_planes=False)
        (wd / f"{r.name}.stats.h5").unlink()                    # 47 MB a seed.
        pred = r.predicted()
        scale = np.vdot(pred, r.a0) / np.vdot(pred, pred)
        worst = max(worst, float(np.abs(r.a0 - scale * pred).max() / np.abs(r.a0).max()))
        # One electron's energy on the axis over the line is W1(0) N. The planes' sum of
        # |a0|^2 is that energy in the units of level(), by Parseval's theorem.
        k = 2 * np.pi / r.und["lambda0"]
        per_plane = ur.EPS0 * ur.C_LIGHT / 2 * k ** 2 * (r.cell * r.dz / ur.C_LIGHT) ** 2 / (2 * np.pi) ** 3
        energy.append(float(per_plane * (np.abs(r.a0) ** 2).sum() / (u.on_axis_level() * n * r.electrons)))
        mean += r.level(nu) / (u.on_axis_level() * n ** 2 * r.electrons) / len(runs)
    b = BOUNDS["bunch"]
    check("a bunch: planes that differ from the constant times the sum of conj(S), over the largest", worst, b["emitter"],
          why=BUNCH_EMITTER)
    check(f"a bunch: energy on the axis over one electron's times the electrons, mean of {len(runs)} seeds",
          float(np.mean(energy)), b["energy"], "range", why=BUNCH_ENERGY)
    check(f"a bunch: the same, the seeds' standard deviation", float(np.std(energy)), b["scatter"], why=BUNCH_SCATTER)
    rec["bunch"] = dict(n_period=n, slices=N_BUNCH, seeds=len(runs), electrons=runs[0].electrons,
                        nu=nu.tolist(), line=mean.tolist(), energy=energy)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--workdir", required=True)
    args = ap.parse_args()
    exe = pathlib.Path(args.exe).resolve()
    wd = pathlib.Path(args.workdir).resolve()

    short = "use, SEG55"
    runs = dict(
        flash=Run("us_flash", FLASH, 165, 257),
        filter=Run("us_filter", FLASH, 165, 257, emit=1.5e-6, filter="T"),
        flash55=Run("us_flash55", FLASH, 55, 97, lines=short),
        delta=Run("us_delta", DELTA, 100, 161),
        size=Run("us_size", FLASH, 165, 257, emit=1.5e-6),
        spread=Run("us_spread", FLASH, 165, 257, grid=64, sig_pz=6e-4),
        window=Run("us_window", FLASH, 165, 65, grid=64),
        slice3=Run("us_slice3", FLASH, 165, 261, grid=64, n_wavelength=3),
        spectral=Run("us_spectral", FLASH, 55, 97, lines=short, extra='  propagator = "spectral"\n'),
        unavg=Run("us_unavg", FLASH, 55, 97, lines=short + "\nwiggler::*[FEL_METHOD] = unaveraged"),
    )
    bunch = [Run(f"us_bunch{k}", FLASH, 55, N_BUNCH + 64, grid=32, n_loaded=N_BUNCH, n_particle=64,
                 seed=1000 + k, lines=short) for k in range(SEEDS)]
    pool.run_all([lambda r=r: r.start(exe, wd) for r in list(runs.values()) + bunch])
    rec = {}
    purpose(PURPOSE)

    # The line on the axis, the level, the ridge.
    with group("one-slice", "One slice of negligible size and energy spread", SLICE_PURPOSE):
        for key, label, x_max in (("flash", "FLASH1, 165 periods", 0.14), ("delta", "Delta, 100 periods", 0.20)):
            r = runs[key]
            r.read(wd)
            on_axis(r, label, TIGHT, rec, AXIS)
            with_angle(r, label, x_max, BOUNDS[key], rec, ANGLE)
        r = runs["flash55"]
        r.read(wd, keep_planes=False)
        on_axis(r, "FLASH1, 55 periods", TIGHT, rec, AXIS)
        check("FLASH1: FWHM of the fundamental peak at 55 periods over that at 165",
              rec["us_flash55"]["width"] * 165 / (rec["us_flash"]["width"] * 55), [2.99, 3.01], "range",
              why=WIDTH_RATIO)

    # What the beam and the window add, and the ridge of the beam of FLASH1's emittance,
    # whose shot noise radiates into every angle the grid holds.
    with group("beam", "The emittance, the energy spread, the window and the slices", BEAM_PURPOSE):
        for key, label in (("size", "FLASH1, emittance 1.5 um"), ("spread", "FLASH1, energy spread 6e-4"),
                           ("window", "FLASH1, window of 65 wavelengths")):
            r = runs[key]
            r.read(wd, keep_planes=(key == "size"))
            on_axis(r, label, BOUNDS[key], rec, AXIS if key == "window" else AXIS_BEAM)
        r = runs["slice3"]
        r.read(wd, keep_planes=False)
        slice3(r, rec)
        with_angle(runs["size"], "FLASH1, emittance 1.5 um", 0.14, BOUNDS["size"], rec, ANGLE_BEAM, deposit=False)

    # The source filter, on the same beam.
    with group("source-filter", "The source filter", FILTER_PURPOSE):
        r = runs["filter"]
        r.read(wd)
        source_filter(r, runs["size"], wd, rec)

    # The spectral propagator, in which each frequency diffracts at its own wavenumber.
    with group("spectral", "The spectral propagator", SPECTRAL_PURPOSE):
        r = runs["spectral"]
        r.read(wd)
        label = "FLASH1, 55 periods, field.propagator = spectral"
        on_axis(r, label, BOUNDS["spectral"], rec, AXIS_SPECTRAL)
        with_angle(r, label, 0.08, BOUNDS["spectral"], rec, ANGLE_SPECTRAL, deposit=False, spectral=True)

    # The unaveraged mode.
    with group("unaveraged", "The unaveraged model", UNAVG_PURPOSE):
        r = runs["unavg"]
        r.read(wd)
        unaveraged(r, rec)

    # The bunch.
    with group("bunch", "A bunch of 1024 slices", BUNCH_PURPOSE):
        a_bunch(bunch, wd, rec)

    (wd / "undulator_spectrum.json").write_text(json.dumps(rec))
    if FAILED:
        print("FAIL: undulator-spectrum checks")
        sys.exit(1)
    print("PASS: undulator-spectrum checks")


if __name__ == "__main__":
    main()
