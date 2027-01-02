#!/usr/bin/env python3
"""
Check the load path (manual sec-loading).

Fourteen things, each on the check built for it:

  keep exactness   load_mode = "keep" hands every particle of the bunch through as a
                   beamlet of copies. The per-slice currents and charge-weighted moments
                   the loader records are recomputed here from the bunch file with the same
                   binning, and must agree to roundoff. The dump the load writes must carry
                   the bunch's charge. No copy may be stored outside its slice: every
                   phase of the dump lies in [0, 2 pi n_wavelength), at three wavelengths
                   per slice and at one. A copy beyond the end of its slice is moved by
                   the first migration pass, and its beamlet is then quiet in neither
                   slice.
  split weights    the same load with every particle split into coincident copies at a
                   third and two thirds of its charge must record the same currents and
                   moments to roundoff.
  in-cone startup  a generated Gaussian bunch in sample mode radiates, inside 3 urad at
                   the end of the first undulator, the physical spontaneous power of the
                   beam within that angle. That power is 0.1325 MW per slice at 3 kA on
                   256 points of 1.57 um, the interior mean of a flat window
                   (docs/startup-noise.md, the table under "The source filter, measured"). A field record collects
                   the emission of every beam slice it slipped past. For a bunch the
                   comparable quantity is therefore a sum over a window long enough that
                   nothing escapes: the in-cone power summed over the records, divided by
                   the summed current in units of 3 kA. The power inside the angle is read
                   from the stats file.
  refusals         noise asked for on a load that is not quiet is refused with the floor
                   in the message: the generator without the quiet start, and a bunch of
                   copies whose phases were shifted singly. The unshifted copies load, and
                   the message says the noise went on particles sharing their transverse
                   coordinates. A slice dump given as beam.position_file is refused.
                   A negative window.n_wavelength is refused with the value in the
                   message, where 0 derives the spacing from the gain.
  steady state     a steady state is stated by beam.current. It must load one slice of
                   that current, each particle with the weight I * spacing / (c n), in the
                   averaged and the unaveraged mode and under the sample and the keep
                   load. The charge of that slice with no length, beam.bunch_charge with
                   beam.sig_z = 0 and no grid extent, is refused under the three loads and
                   in a window of several slices, with a message that names beam.current.
                   The current is refused together with a charge, and for a kept bunch
                   with a length. The electrons load admits no steady state and refuses
                   the one slice.
  derived grid     setup derives the transverse grid from the beam where the input file
                   leaves it out: a half width of nine rms beam sizes and the smallest
                   power of two whose cell is at most a seventh of one. The number of
                   points is 128 for every beam, and forty beam sizes are loaded, since a
                   quotient of the two rules that is rounded without a tolerance gives 256
                   for some of them. A half width restated to the digits of the printout
                   keeps the 128 points, and one of ten beam sizes has 256.
  flat bunch       a flat bunch from its description has the charge that the input file
                   states, for lengths that are no whole number of slices as for those that
                   are, in a stated and in a derived window and under the sample and the
                   electrons load. Each slice has the current of the part of it that the
                   bunch covers. A beam.sig_z beside a flat bunch changes neither the Pierce
                   parameter nor the derived spacing.
  bunch file       a run whose beam is read from a file derives the slice spacing, the
                   integration step and the grid that a description of the same bunch
                   gives, under the three loads, with unequal weights and with a stated
                   charge. A stated value of each is kept, a run from a dump derives its
                   step from the dump, and a bunch shorter than a cooperation length has
                   four slices or more to its rms length.
  wavelength       a run whose input file states no field.lambda0 takes the resonance of the
                   first FEL element at the energy of its beam: that of the lattice for a
                   description, that of the bunch for a bunch file, and for a dump the
                   wavelength of its field file. The formula is evaluated here from the
                   lattice, for a helical, a planar and an unaveraged undulator and for a
                   line of two resonances. A stated value is kept, the spacing, the step and
                   the grid are those of a run that states the resonance, the resolved
                   input file repeats the load, and a lattice with no FEL element is refused.
  noise default    a time-dependent run whose input file states no beam.shot_noise is loaded
                   with the shot noise, in the sample and the keep mode, from a bunch file
                   and with a seed, bit for bit as one that states true. A steady state, a
                   load without the quiet start and a dump are loaded as with false. A
                   stated false is kept, and a dark run that states it is warned of. A
                   beamlet too small for the noise is refused, with a message that the key
                   is not stated.
  sampling window  a bunch file in the sample mode whose input file states no
                   beam.resample.slice_width is sampled over the shortest length that
                   holds 3.5 percent of its charge. The slices of a bunch with a long
                   tail and a chirp have the energy spread of the bunch, and those of a
                   Gaussian bunch its emittance, its current and its charge. A stated
                   width is kept, the resolved input file repeats the load, and a window
                   of fewer than 1000 particles is reported.
  short bunch      the derived spacing is at most a quarter of the rms length of the bunch
                   that the input file describes, as for a bunch file, and at most a
                   quarter of the cooperation length. A Gaussian and a flat bunch have the
                   spacing that the file of the same bunch gives, a stated spacing is kept,
                   and a bunch of less than four wavelengths has one wavelength a slice.
  seed waist       a run that states field.seed_power and no field.seed_waist_size has the
                   waist (sigma/pi sqrt(lambda lambda_u/rho))^(1/2), evaluated here for two
                   lines, and that of the description for a bunch file. A stated waist is
                   kept, the derived grid holds the power of the seed, and a line with no
                   FEL element is refused with the reason.
  time axis        the particle of a bunch file that arrives first is loaded at the head of
                   the window, the slice of the highest index. The bunch has a current that
                   rises from head to tail and an energy offset on its earliest eighth, and
                   openPMD-beamphysics writes it. The dump of the load is compared with the
                   file in the keep mode, in the sample mode and in the electrons mode with
                   the particles drawn and kept, and so is the dump of a load that begins
                   from a dump. Under the chamber wake the earliest slices lose the least
                   energy.

Usage:

  check_load.py --exe <lucifer> --workdir <dir>
"""

from lucifer.flat import to_toml
from lucifer.stats import scalars
import argparse
import pathlib
import re
import subprocess
import sys
import tomllib

import h5py
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import lucifer.beam as beamio
import bunchfile  # noqa: E402
from lucifer.field import read_field  # noqa: E402
import pool  # noqa: E402
from checkrec import group, purpose, record  # noqa: E402

LAMBDA0 = 1e-10
Z0 = 4e-7 * np.pi * bunchfile.C_LIGHT
SAMPLE = 3
SPACING = SAMPLE * LAMBDA0
E_CHARGE = 1.602176634e-19
PHASE_MARGIN = 1e-9

PURPOSE = (
    'The section checks the load of the beam ([](#sec-loading)): the keep mode against the bunch '
    'that it retains, the loads that the program refuses, the power of the start-up inside a cone '
    'of angles, a steady state that is stated by its current, the transverse grid that '
    'setup derives from the beam, the charge of a flat bunch, the numerical parameters that are '
    'derived for a beam that is read from a file, the default of the shot noise, the sampling window of a '
    'bunch file, the slice spacing of a short bunch, the waist of a seed, and the direction in which a bunch '
    'file is loaded. Every run is of Lucifer alone, and Genesis4 enters no comparison. The runs have `field.lambda0` at 0.1 nm, and most of them '
    'load the beam on one undulator segment of Aramis and stop, `run.load_only = true`. The script '
    'is `tests/scripts/check_load.py`.')

KEEP_PURPOSE = (
    'The runs load a Gaussian bunch of 40000 particles in the keep mode, `beam.load_mode = "keep"` '
    '([](#sec-keep)), under the quiet start and without shot noise, as 8 copies per particle, and '
    'stop after the load. The slices are of 3 wavelengths, and one run has slices of 1 wavelength. '
    'The first load writes the bunch that it generated with `beam.write_openpmd_file`, so that the '
    'script reads the particles that the loader was given.')

REFUSALS_PURPOSE = (
    'The runs are loads that the program must refuse, and one load that it must accept. The quiet '
    'floor of a slice is $\\max_h |b(h)|^2 N_\\lambda$, and shot noise is refused for a load in which '
    'the floor exceeds 0.01, since the noise that such a load already has would be counted twice '
    '([](#sec-noise)). Every run loads the beam and stops. A refusal passes when the program exits '
    'with an error and its output contains the text that the statement of the row gives.')

INCONE_PURPOSE = (
    'The runs are of a Gaussian bunch with a peak current of 3 kA and an rms length of 5.5 nm, '
    'loaded in the sample mode with the quiet start and shot noise in slices of 12 wavelengths, '
    'through the first undulator of Aramis on a grid of 256 points, with the source filter off. A '
    'record of the field collects the emission of every slice of the beam that it has slipped '
    'past, so that the power of a record is not proportional to the current of its slice. The '
    'quantity compared is therefore the power inside the angle `run.source_filter_angle`, '
    '$3\\times 10^{-6}$ rad, summed over the records at the end of the undulator and divided by the '
    'sum of the current in units of 3 kA. The window has 24 slices beyond the bunch on each side '
    'and the field slips 22 slices along the undulator, so that every record that began on the '
    'bunch is in the window at the end. The first run loads every slice with the same number of '
    'beamlets, `beam.beamlet_min_electrons = 0`, and the second has the default of that key '
    '([](#pl-fewer)). Both have the first-order kick. The third has the default method, the weight '
    'load ([](#shot-weight)), and is the mean of four seeds.')

STEADY_PURPOSE = (
    'A steady state is stated by its current, `beam.current`. Four runs load a seeded slice of one '
    'wavelength at 3000 A, in the averaged and in the unaveraged mode and under the sample and the '
    'keep load, and write the particle dump of the load, `run.write_initial = true`. The other '
    'runs state the slice in a form that the program must refuse, and stop after the load. A '
    'refusal passes when the program exits with an error and its output contains the text that '
    'the statement of the row gives.')

GRID_PURPOSE = (
    'Where the input file does not state the transverse grid, setup derives it from the rms beam '
    'size $\\sigma$ ([](#sec-field)). The half width is $9\\sigma$, and the number of points is the '
    'smallest power of two for which the cell is at most $\\sigma/7$, which is 128 for every beam. '
    'The two rules divide to a whole number of cells, so that a rounding of the quotient without a '
    'tolerance would depend on the last bit of $\\sigma$. The runs load the slice of the previous part '
    'and stop. They have 40 normalized emittances from 0.41 to 0.449 µm, equal in the two planes, and '
    'state no grid, or state the half width alone.')

FLAT_PURPOSE = (
    'A flat bunch, `beam.z_distribution = "GRID"`, has the current $I = Qc/L$ for a charge $Q$ and a '
    'length $L$, and a slice has $I$ times the fraction of it that the bunch covers '
    '([](#pl-described)). The runs load such a bunch in slices of 3 wavelengths and stop. In a window '
    'of 64 slices, in which the bunch is centered, it has a length of 0.5, 1.5, 2.5, 8, 9, 9.5, 10.3, '
    '31, 47 or 64 slices. Where the input file states no window, the length is 8, 9.3, 9.5, 10.4 or '
    '29.3 slices, and the bunch begins at the first slice. One more run states neither a window nor '
    'the spacing of the slices, for a bunch of 9.6 nm. The sample load has a current of 3 kA and no '
    'shot noise, and the electrons load has 30 A, which is 187 electrons in a full slice. A run that '
    'the program refuses is entered in the rows of its load with the value 99.')

FILE_PURPOSE = (
    'A run whose beam is read from a file derives the spacing of the slices, the integration step and '
    'the transverse grid from the particles of the file, by the rules that a described beam has '
    '([](#sec-window), [](#sec-element)). A first run writes a Gaussian bunch of 100000 particles with '
    'a peak current of 300 A and an rms length of 60 nm, on the lattice of one undulator segment of '
    'Aramis without its `ds_step`. The bunch is then loaded with no numerical parameter stated: from '
    'its description, and from its file in the sample, the keep and the electrons mode, in a file in '
    'which every second particle is divided into parts of a tenth and of nine tenths of its weight, '
    'and with a stated charge of three times that of the file, for which the description has the same '
    'charge. The five loads from a file state the grid, and are repeated with no grid stated. The '
    'estimate of a file is of a finite number of particles: its peak current is that of the '
    'densest stretch of 1000 particles, so that it lies above that of the description by a few '
    'percent, and $\\rho$ varies as its cube root. A run that the program refuses is entered with the '
    'value 99.')

WHY_FILE_SPACING = (
    "The value is the largest $|n/n_0 - 1|$ over the five loads from the file, where $n$ is the derived "
    "`window.n_wavelength` and $n_0$ is that of the description of the same charge. The spacing is a "
    "quarter of the cooperation length, which varies as $1/\\rho$, rounded down to a whole number. An "
    "excess of the peak current of 15 percent, about five times the standard deviation of a count of "
    "1000, gives 0.05, and the rounding at most 0.02.")

WHY_FILE_STEP = (
    "The value is the number of loads from the file, of the five, whose undulator has a number of steps "
    "other than that of the description of the same charge, or whose `setup/step_from` is other than "
    "that of the description. It must be zero. The step is a whole number of periods, and the largest "
    "that a twentieth of the gain length admits is 9.6 periods for the charge of the file and 6.7 for "
    "three times that charge, so that the error of the current does not change it.")

WHY_FILE_GRID = (
    "The value is the largest $|h/h_0 - 1|$ over the five loads from the file, where $h$ is the derived "
    "`field.grid_half_width` and $h_0$ is that of the description. The beam size is that of the two "
    "normalized emittances of the stretch in the Twiss parameters of the lattice, and the rms of 1000 "
    "particles has a standard deviation of about 2 percent. The row also requires 128 points in every "
    "load.")

WHY_FILE_STATED = (
    "Four loads from the file state one value each: `window.n_wavelength`, `field.grid_n_pts`, "
    "`field.grid_half_width`, or the `ds_step` of the lattice. The value is the number of the loads in "
    "which the stated value is replaced, or in which one of the others differs from that of the load "
    "that states none. It must be zero.")

WHY_FILE_DUMP = (
    "The run begins from the particle dump that the load of the description writes, with the spacing "
    "of that load stated. The value is the difference between its number of steps in the undulator and "
    "that of the description, and it must be zero. The $\\rho$ of the dump is that of its slices, since "
    "a dump is read after the lattice is set up.")

WHY_FILE_SHORT = (
    "The value is $4 n\\lambda_s/\\sigma_z$ for the derived $n$ of a bunch file with the rms length "
    "$\\sigma_z = 3$ nm at a peak current of 3 kA, a fifth of its cooperation length. The spacing is at "
    "most a quarter of the rms length, as it is estimated from the charge and the peak current of the "
    "file. An estimate of the current below the peak would lengthen it, for which the bound "
    "allows a tenth. A quarter of the cooperation length would give a value of 5.")

WAVELENGTH_PURPOSE = (
    "The input files of this part state no [`field.lambda0`](#param-wavefront-lambda0), and setup "
    "derives it. The value is compared with the resonance "
    "$\\lambda_u(1+a_w^2)/(2\\gamma^2)$ of the first FEL element, which the script evaluates from the "
    "parameters of the lattice. The beam is a Gaussian bunch of 300 A with an rms length of 60 nm on "
    "one undulator, except where a statement names another. Every run stops after the load.")

WHY_WAVE_LATTICE = (
    "The value is the largest $|\\lambda/\\lambda_0 - 1|$ over four loads of the described bunch, "
    "where $\\lambda$ is the derived `field.lambda0` and $\\lambda_0$ the resonance at the energy of the "
    "lattice. The lattices are a helical undulator, the same in the unaveraged mode, a planar undulator "
    "of FLASH1, and two helical segments of which the second has a field lower by 0.2 percent, whose "
    "wavelength is that of the first. The bound is a floor of rounding. A load that is refused is "
    "counted as 99.")

WHY_WAVE_FILE = (
    "The value is $|\\lambda/\\lambda_0 - 1|$ for a bunch file whose electrons have an energy 0.5 percent "
    "above that of the lattice, where $\\lambda_0$ is the resonance at the mean energy of the file. The "
    "program takes the mean over the densest stretch, of at least 1000 of the 100000 particles. At a "
    "spread of $8.8\\times 10^{-5}$ the two means differ by at most three parts in $10^6$ at one standard "
    "deviation, and the wavelength by twice that. The resonance at the energy of the lattice differs "
    "from $\\lambda_0$ by 1 percent. A load that is refused is counted as 99.")

WHY_WAVE_DUMP = (
    "The value is $|\\lambda/\\lambda_0 - 1|$ for a run that starts from the dump of a load with a stated "
    "wavelength $\\lambda_0$, 0.1 percent below the resonance. The program takes $\\lambda$ from the "
    "attribute `photonEnergy` of the field file, and the conversion there and back is exact to a few "
    "parts in $10^{16}$. A run that is refused is counted as 99.")

WHY_WAVE_STATED = (
    "The value is the number of loads, of three, whose wavelength is not the stated one to the last "
    "bit or whose resolved input file marks it as derived. The stated wavelength is 0.1 percent below "
    "the resonance. The loads are those of the description, of the bunch file and of the dump.")

WHY_WAVE_SAME = (
    "The value is the number of loads, of six, in which the slice spacing, the number of steps, the "
    "half width or the number of points of the grid differs from that of the load with the derived "
    "wavelength, or a particle of the dump differs in any bit. The loads are those of the description, "
    "of the bunch file and of the same file with one particle in 40, whose densest stretch is as long "
    "as the cooperation length and so depends on the wavelength. Three of the six state the derived "
    "wavelength and no other derived value. The other three are run on the resolved input files of the "
    "loads with the derived wavelength.")

WHY_WAVE_REFUSED = (
    "The run is a reference run on a lattice with no FEL element, so that there is no resonance from "
    "which to derive a wavelength. The row passes when the program exits with an error, the message "
    "names `FIELD.LAMBDA0` and the reason, `NO FEL ELEMENT`, and the same run with a stated "
    "`field.lambda0` succeeds.")

NOISE_PURPOSE = (
    "The input files of this part state no [`beam.shot_noise`](#param-beam-shot-noise), or state it for "
    "comparison. The beam is a Gaussian bunch of 300 A with an rms length of 60 nm on one undulator, "
    "with 64 macroparticles per slice in beamlets of 8, and every run stops after the load. Two loads "
    "are the same when every record of their particle dumps is identical in every bit and their "
    "resolved input files state the same value of the key.")

WHY_NOISE_ON = (
    "The value is the number of loads, of four, that state no `beam.shot_noise` and differ from the "
    "load that states `true`, or whose resolved input file marks the value as derived. The loads are of "
    "the described bunch in the sample mode, of the same bunch with a seed of 1 kW, of the bunch in the "
    "keep mode, and of a bunch file.")

WHY_NOISE_OFF = (
    "The value is the number of loads, of three, that state no `beam.shot_noise` and differ from the "
    "load that states `false`, or whose resolved input file does not mark the value as derived. No "
    "noise can be imposed on these loads: a steady state of 300 A, the bunch with "
    "`beam.quiet_start = false`, and the dump of an earlier load.")

WHY_NOISE_KEPT = (
    "The value is the number of loads, of four, that state `beam.shot_noise = false` and whose resolved "
    "input file has another value or marks it as derived, or whose particles are those of the load that "
    "states no value. The loads are those of the row on a time-dependent load.")

WHY_NOISE_REPEAT = (
    "The value is the number of runs, of three, on the resolved input file of a load that states no "
    "`beam.shot_noise` and that differ from that load. The loads are the described bunch in the sample "
    "mode, the steady state and the bunch without the quiet start.")

WHY_NOISE_DARK = (
    "The row passes when the header of the described bunch with `beam.shot_noise = false` and no seed "
    "has the line that nothing starts the radiation, and the headers of three other loads do not: of the "
    "same run with a seed, of the run that states no `beam.shot_noise`, and of the bunch without the "
    "quiet start.")

WHY_NOISE_BEAMLET = (
    "The run states `beam.beamlet_size = 1`, and a beamlet of one macroparticle cannot have the shot "
    "noise. The row passes when the program exits with an error whose message contains `beam.shot_noise "
    "IS NOT STATED`, and the same run with `beam.shot_noise = false` succeeds.")

SAMPLING_PURPOSE = (
    "The input files of this part name a bunch file in the sample mode and state no "
    "[`beam.resample.slice_width`](#param-beam-resample-slice-width), or state it for comparison. The first file is a "
    "Gaussian bunch of 3 kA and 30 nm rms of 100,000 particles. In the second the arrival times of one "
    "particle in five are multiplied by ten, which makes a tail, and the energy rises by ten energy "
    "spreads in one rms length. Every run loads 2048 macroparticles per slice on one undulator, without "
    "noise, and stops. The slices that enter are those within 1.5 rms lengths of the center.")

WHY_SAMPLING_CHIRP = (
    "The value is the relative difference between the energy spread of a slice of the second file, as "
    "the mean over the slices, and that of the bunch over the length of a slice, "
    "$\\sigma_\\delta\\sqrt{1 + (10\\,\\Delta s/\\sigma_z)^2/12}$, whose second term is the chirp within the slice. A "
    "window of 1 percent of the length of the file, which the tail determines, gives more than twice "
    "the energy spread.")

WHY_SAMPLING_EMITTANCE = (
    "The value is the relative difference between the normalized emittance of a slice of the first file, "
    "as the mean over the slices and the two planes, and that of the description. The emittance of the "
    "few particles in a window that is too short is below that of the bunch.")

WHY_SAMPLING_CURRENT = (
    "The value is the rms, over the slices of the first file, of the relative difference between the "
    "current of a slice and the Gaussian current of the description at its center.")

WHY_SAMPLING_CHARGE = (
    "The value is the relative difference between the charge of the load of the first file and that of "
    "the file. The windows of two neighboring slices leave no particle out where a window is at least "
    "one slice long.")

WHY_SAMPLING_KEPT = (
    "The value is the number of loads, of three, in which a stated width is not kept. Two state 0.01 and "
    "0.02, and each counts where its resolved input file has another value or marks it as derived. The third states the "
    "width that the program derives for the first file, and counts where a particle differs in any bit "
    "from that of the load with the derived width.")

WHY_SAMPLING_REPEAT = (
    "The value is the number of runs, of two, on the resolved input file of a load with a derived width "
    "whose particles differ in any bit from those of that load. The loads are those of the two files.")

WHY_SAMPLING_SPARSE = (
    "The row passes when the load of one particle in 20 of the first file prints the warning that the "
    "sampling window holds fewer than 1000 particles, and the load of the whole file does not.")

SHORT_PURPOSE = (
    "The input files of this part describe bunches on one segment of Aramis and state no "
    "[`window.n_wavelength`](#param-window-n-wavelength). The spacing is derived as the whole number of "
    "wavelengths in a quarter of the cooperation length $\\ell_c$ or in a quarter of the length "
    "$\\sigma_I = Qc/(\\sqrt{2\\pi}\\,I)$ of the bunch, whichever is the smaller ([](#sec-window)). Every run "
    "stops after the load. The peak current is 3 kA, at which a quarter of the cooperation length is 38 "
    "wavelengths.")

WHY_SHORT_FILE = (
    "The value is the largest difference, in wavelengths, between the spacing of a described bunch and "
    "that of a bunch file with 100,000 particles of the same bunch. The bunches are a Gaussian of 3 nm rms "
    "and a flat bunch of 9.6 nm. The peak current of a file is that of its densest stretch and "
    "may exceed that of the description by the scatter of a count. Without "
    "the bound the spacings of the descriptions are 38 wavelengths.")

WHY_SHORT_LONG = (
    "The value is the relative difference between the spacing of a described Gaussian bunch of 30 nm rms, "
    "twice the cooperation length, and that of the file of this bunch. The cooperation length determines "
    "both, and it varies as the cube root of the current.")

WHY_SHORT_RULE = (
    "The value is the number of loads, of ten, whose spacing is not the rule evaluated in the script "
    "from the $\\rho$ of the run and the description. Gaussian bunches have 0.3, 3, 7.5 and 30 nm rms, and "
    "that of 0.3 nm has the least spacing of one wavelength. Flat bunches have 9.6 and 100 nm. The bunch "
    "of 3 nm is loaded in the keep and the electrons mode as well. In the last two loads "
    "[`beam.current`](#param-beam-current) is stated, once beside a `beam.sig_z` of 3 nm and once with a "
    "window of 64 slices. Every slice then has the stated current, and the cooperation length "
    "alone determines the spacing.")

WHY_SHORT_STATED = (
    "The value is the number of loads, of two, whose stated spacing is not kept. The Gaussian bunch of "
    "3 nm rms states 20 wavelengths and the flat bunch of 9.6 nm states 38, both above the bound.")

SEED_PURPOSE = (
    "The input files of this part state [`field.seed_power`](#group-fel-wavefront-init), 5 kW, and no "
    "`field.seed_waist_size`. The waist is derived as $w_0^2 = (\\sigma/\\pi)\\sqrt{\\lambda\\lambda_u/\\rho}$ "
    "from the rms size $\\sigma$ of the beam and the Pierce parameter $\\rho$ ([](#sec-seed)). The beam is a "
    "steady state of 3 kA on one segment of Aramis, except where a statement names another, and every run "
    "stops after the load. A load that is refused is entered with the value 99.")

WHY_SEED_RULE = (
    "The value is the largest $|w/w_0 - 1|$ over two loads, where $w$ is the derived "
    "`field.seed_waist_size` and $w_0$ the rule evaluated in the script from the $\\sigma$ and the $\\rho$ "
    "of the run and the period of the lattice. The second load is a steady state of 2.5 kA at 13.7 nm on "
    "the undulator of FLASH1. The bound is a floor of rounding.")

WHY_SEED_FILE = (
    "The value is $|w/w_0 - 1|$ for the waist $w$ of a bunch file with 100,000 particles and that of its "
    "description, $w_0$, a Gaussian bunch of 300 A and 60 nm rms. The size and the peak current of a file "
    "are those of its densest stretch of 1000 particles or more. The waist varies as $\\sigma^{2/3}$ and as "
    "$I^{-1/12}$, so that an error of 5 percent in the size changes it by 3 percent and one of 15 percent "
    "in the current by 1 percent.")

WHY_SEED_STATED = (
    "The value is the number of loads, of three, whose `field.seed_waist_size` is not the stated 30 µm or "
    "is marked as derived in the resolved input file. The loads are the two steady states and the bunch "
    "file.")

WHY_SEED_POWER = (
    "The value is the largest $|P/P_0 - 1|$ over the same two steady states, where $P$ is the power of the "
    "field that the run writes after the load, on the derived grid, and $P_0$ the stated power. The seed "
    "is normalized to its power on an infinite plane, so that a grid that cuts it or does not resolve it "
    "changes $P$.")

WHY_SEED_REFUSED = (
    "The run is a reference run on a lattice with no FEL element, so that there is no gain from which to "
    "derive a waist. The row passes when the program exits with an error whose message contains "
    "`FIELD.SEED_WAIST_SIZE` and `THE PIERCE PARAMETER`, and the same run with a stated waist succeeds.")

AXIS_PURPOSE = (
    "The axis of the window increases toward the head, so that the particle that arrives first belongs in "
    "the slice of the highest index ([](#sec-loading)). The bunch of this part has no symmetry in time. It is "
    "40 nm long, its current rises linearly from zero at the head to 3 kA at the tail, and the particles of the first "
    "5 nm to arrive have 5 MeV more than the others. openPMD-beamphysics writes the file, and Lucifer "
    "has no part in it. The dump of the loaded beam, `run.write_initial`, is then compared with the "
    "file through the arrival times that openPMD-beamphysics reads from both. A load that is refused "
    "is entered with the value 99.")

WHY_AXIS_MARK = (
    "The value is the displacement, over the length of the bunch, of the mean arrival time of the "
    "particles of the energy offset relative to the mean of the bunch, between the file and the dump of "
    "the load. A load in the reversed direction gives 1.17. ")

WHY_AXIS_MODE = {
    "keep": "The mode is keep, which retains the particles of the file, and a particle moves by less than "
            "one slice, 0.01 of the length.",
    "sample": "The mode is sample. The window from which a slice is filled extends one half of a slice beyond it, and "
              "the number of the particles with the offset is a random sample.",
    "drawn": "The mode is electrons, and the file holds fewer particles than electrons, which are drawn "
             "from it.",
    "kept": "The mode is electrons, and every particle of the file is one electron, which is kept."}

WHY_AXIS_DUMP = (
    "The load begins from the dump of the load in the keep mode, `beam.file`, and its own dump is compared with "
    "that of the keep mode in the same way. Both are in the axis of the window, and the bound is the "
    "precision of the file.")

WHY_AXIS_SHARE = (
    "The value is the largest difference, over the quarters of the length of the bunch and over the four "
    "loads of the file, between the fraction of the charge that the file has in the quarter and that of the "
    "dump. The file has 1/16, 3/16, 5/16 and 7/16 from the head to the tail, and a load in the reversed "
    "direction gives 0.37.")

WHY_AXIS_WAKE = (
    "The value is the energy that the slices with the energy offset lose to the chamber wake, over the "
    "largest loss of a slice, for the load in the keep mode on one undulator segment. These particles "
    "arrive first, and the wake acts behind its source, so that they lose nearly nothing. In a load in "
    "the reversed direction they follow the whole bunch, and the ratio is near one.")

WHY_FLAT_CHARGE = (
    "The value is the largest difference between the sum of the weights in the dump of the load and the "
    "charge of the input file, relative to the latter, over the lengths of the bunch. The fractions "
    "of the slices sum to the length of the bunch, so that the bound is a floor of rounding.")

WHY_FLAT_SLICES = (
    "The value is the largest difference between the current of a slice in the dump and $I$ times the "
    "fraction of the slice that the bunch covers, which the script computes from the length and the "
    "window, relative to $I$. All slices of all loads of the two rows on the charge enter, so that a "
    "charge that is correct in its sum and is assigned to the wrong slices is detected.")

WHY_FLAT_WHOLE = (
    "The value is the largest difference between the currents of two slices of one load, relative to "
    "$I$, for a bunch whose ends coincide with ends of slices: of 8 and of 64 slices in the window of "
    "64, and of 8 slices in a derived window. It must be zero. A slice that the bunch covers to within "
    "$10^{-9}$ of its length has the full current to the last bit.")

WHY_FLAT_ELECTRONS = (
    "The value is the largest difference between the number of particles of the electrons load and "
    "$Q/e$ rounded to a whole number, over the lengths and the two windows of this part. It must be "
    "zero, since that load has one particle for each electron of the charge.")

WHY_FLAT_SIG_Z = (
    "The value is the largest of $|\\rho/\\rho_0 - 1|$ and of $|n/n_0 - 1|$, where $\\rho$ is `setup/rho_1d` "
    "and $n$ the derived `window.n_wavelength` of a load with `beam.sig_z` of 0.3 nm or of 100 nm "
    "beside a flat bunch of 9.6 nm, and $\\rho_0$ and $n_0$ are those of the same bunch without that key. "
    "It must be zero, since the length of a flat bunch does not depend on that key.")

WHY_GRID_POINTS = (
    "The value is the number of loads, of the 40, whose grid has a number of points other than 128 or "
    "whose number of points before the rounding to a power of two, `setup/grid_n_pts_unrounded`, is "
    "other than 127. It must be zero. The input files state neither `field.grid_n_pts` nor "
    "`field.grid_half_width`.")

WHY_GRID_RESTATED = (
    "The value is the number of loads, of the 40, whose grid has a number of points other than 128, "
    "and it must be zero. Each input file states `field.grid_half_width` as the half width that the "
    "load above derived, rounded to six significant digits, which are those of the header of a run, "
    "and leaves `field.grid_n_pts` to be derived. The rounded half width is above or below $9\\sigma$ "
    "by up to a few parts in $10^6$.")

WHY_GRID_WIDE = (
    "The value is the number of points of the grid of one load, and the bound is the number that it "
    "must equal. The input file states a half width of $10\\sigma$, for which 128 points would give a "
    "cell of $\\sigma/6.35$, so that the next power of two is required.")

WHY_GRID_CELL = (
    "The value is the largest cell of the 81 loads of this part, relative to $\\sigma/7$ of its beam. "
    "The cell is `setup/grid_cell` and the beam size `setup/beam_size` of the stats file. For 128 "
    "points over the derived half width the ratio is $126/127$.")

WHY_INCONE = (
    "The value is $|P/P_0 - 1|$, where $P$ is the power inside $3\\times 10^{-6}$ rad per 3 kA of "
    "summed current, as the paragraph of this part defines it{mean}. $P_0$ is the mean power per "
    "slice inside the same angle in the interior of a flat window of 3 kA with the filter off, the "
    "unfiltered row at 1024 macroparticles in the table of [](#sn-filter). The power of one seed is "
    "one draw of the shot noise. The row also requires the stated angle in the stats file, and "
    "less than $10^{-3}$ of the largest power of a record in the first and last records.")

WHY_SS_SLICE = (
    "The row passes when the particle dump that the run writes after the load holds exactly one "
    "slice, and the slice holds particles.")

WHY_SS_CURRENT = (
    "The value is the difference between the current of the slice in the dump of the load, "
    "$c \\sum w / \\Delta$ for the weights $w$ of its particles and a slice of length $\\Delta$, and the "
    "stated current $I$, relative to $I$. The loader gives the slice the charge $I\\Delta/c$, so that "
    "the bound is a floor of rounding.")

WHY_SS_WEIGHT = (
    "The value is the largest difference between the weight of a particle in the dump of the load "
    "and $I\\Delta/(cn)$, relative to that weight, for the stated current $I$, a slice of length "
    "$\\Delta$ and the $n$ particles of the dump. The loader divides the charge of the slice equally "
    "among its particles, so that the bound is a floor of rounding.")

WHY_SS_CHARGE = (
    "The run states the charge of the slice in place of its current, `beam.bunch_charge` "
    "$= I\\Delta/c$ with `beam.sig_z = 0` and no extent of the bunch in $z$. A charge is a current "
    "only over a length, and this bunch has none. The row passes when the program exits with an "
    "error and the message contains `BEAM.BUNCH_CHARGE IS SET FOR A BUNCH WITH NO LENGTH` and "
    "`STATE BEAM.CURRENT`.")

WHY_SLICE_COUNT = (
    "The value is the number of slices in the first of two records of a load, and the bound is the "
    "number in the second. The row is written only when the two numbers differ, and the records "
    "are then not compared.")

INPUT = """[run]
  lattice = "{lat}"
  run.out_root = "{root}"
  run.ran_seed = {seed}
{pextra}  window.n_wavelength = {sample}
/
[beam]
{bextra}/
[field]
  field.lambda0 = {lam:.6e}
  field.seed_power = 0
  field.grid_n_pts = {ngrid}
  field.grid_half_width = 2e-4
/
"""

BUNCH = """  beam.n_particle = 40000
  beamlet_size = 8
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beam.sig_z = 3e-10
  beam.sig_pz = 8.8e-5
  beam.bunch_charge = 1.5e-14
"""

# The steady state: a seeded slice of one wavelength at 3000 A.

STEADY = INPUT.replace("  field.seed_power = 0\n", "  field.seed_power = 5e3\n  field.seed_waist_size = 30e-6\n")
STEADY_CURRENT = 3000.0
STEADY_BEAM = """  beam.n_particle = 1024
  beamlet_size = 8
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beam.sig_pz = 8.8e-5
"""

# The same slice with no grid, for which setup derives one.

DERIVED_GRID = STEADY.replace("  field.grid_n_pts = {ngrid}\n  field.grid_half_width = 2e-4\n", "")
GRID_EMIT = [(410 + i) * 1e-9 for i in range(40)]


# A flat bunch: the lengths in slices for a window of FLAT_WINDOW slices and for a derived one.

FLAT_WINDOW = 64
FLAT_STATED = [0.5, 1.5, 2.5, 8, 9, 9.5, 10.3, 31, 47, 64]
FLAT_DERIVED = [8, 9.3, 9.5, 10.4, 29.3]
FLAT_ALIGNED = [(8, FLAT_WINDOW), (64, FLAT_WINDOW), (8, 0)]    # The bunch ends at ends of slices.
FLAT_BEAM = """  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beam.sig_pz = 8.8e-5
  beam.z_distribution = "GRID"
"""

# A bunch file and its description: the peak current and the rms length of the bunch, and those of
# a bunch shorter than its cooperation length. Neither states a spacing, a step or a grid.

FILE_BUNCH = (300.0, 6e-8)
FILE_SHORT = (3000.0, 3e-9)
FILE_LATTICE = "aramis_1seg_nostep.bmad"
FILE_INPUT = """[run]
  lattice = "{lat}"
  run.out_root = "{root}"
  run.ran_seed = {seed}
  run.load_only = T
{pextra}/
[beam]
  beam.resample.slice_width = 0.01
{bextra}/
[field]
  field.lambda0 = {lam:.6e}
  field.seed_power = 0
/
"""

# The direction of a bunch file: the length (m), the current at the tail (A), the energy offset of
# the earliest eighth (eV), the number of particles and the slice spacing in wavelengths.

AXIS_LENGTH = 4e-8
AXIS_CURRENT = 3000.0
AXIS_OFFSET = 5e6
AXIS_PARTICLES = 40000
AXIS_SPACING = 4
AXIS_LINES = f"  window.n_wavelength = {AXIS_SPACING}\n  grid_n_pts = 32\n  grid_half_width = 2e-4\n"
AXIS_BOUND = dict(keep=0.01, sample=0.01, drawn=0.01, kept=0.01)
AXIS_WAKE = "  wake.on = T\n  wake.radius = 1e-3\n  wake.conductivity = 5.8e7\n  wake.relaxation = 8.1e-6\n"

# A derived sampling window: the input that states none, and the bunch, a Gaussian of SAMPLING_BUNCH
# (A, m) whose slices have the relative energy spread SAMPLING_SIG_PZ. In the second file the arrival
# times of one particle in five are ten times those of the first, and the energy rises by
# SAMPLING_CHIRP energy spreads in one rms length.

SAMPLING_INPUT = FILE_INPUT.replace("  beam.resample.slice_width = 0.01\n", "")
SAMPLING_BUNCH = (3000.0, 3e-8)
SAMPLING_SIG_PZ = 8.8e-5
SAMPLING_CHIRP = 10.0

# A described bunch and its derived spacing: the peak current (A), the rms lengths of the Gaussian
# bunches and the lengths of the flat ones (m).

SHORT_CURRENT = 3000.0
SHORT_GAUSS = (3e-10, 3e-9, 7.5e-9, 3e-8)
SHORT_FLAT = (9.6e-9, 1e-7)

# A derived seed waist: the input with a seed and no waist, and for each line its lattice, its
# wavelength and period (m), its current (A), its relative energy spread and its normalized emittance (m).

SEED_POWER = 5e3
SEED_STATED = 30e-6
SEED_INPUT = FILE_INPUT.replace("  field.lambda0 = {lam:.6e}\n  field.seed_power = 0\n", "")
SEED_LINES = {"aramis": (FILE_LATTICE, 1e-10, 0.015, 3000.0, 8.8e-5, 4e-7),
              "flash1": ("und_flash1.bmad", 1.37e-8, 0.0273, 2500.0, 6e-4, 1.5e-6)}

# A derived wavelength: the parameters of the lattices, and the input with no wavelength.

WAVE_INPUT = FILE_INPUT.replace("  field.lambda0 = {lam:.6e}\n", "")
WAVE_ARAMIS = dict(gamma=11357.82, l_period=0.015, aw=0.84853)
WAVE_FLASH1 = dict(gamma=6.684941e8 / beamio.M_ELECTRON, l_period=0.0273,
                   aw=0.47 * bunchfile.C_LIGHT * 0.0273 / (2 * np.pi * beamio.M_ELECTRON) / np.sqrt(2))
WAVE_TAPER = "aramis_2seg_taper.bmad"
WAVE_NO_FEL = "aramis_1seg_no_fel.bmad"
WAVE_ENERGY = 1.005
WAVE_THIN = 40        # One particle of this many is left in a file of few particles.


def run(exe, wd, root, bextra, pextra="", lat="aramis_1seg.bmad", seed=777, ngrid=64,
        sample=SAMPLE, threads="4", template=None):
    """One run. Returns (returncode, stdout)."""
    template = INPUT if template is None else template
    (wd / f"{root}.toml").write_text(to_toml(template.format(lat=lat, root=root, seed=seed, pextra=pextra,
                                                     bextra=bextra, lam=LAMBDA0, ngrid=ngrid, sample=sample)))
    r = subprocess.run([exe, f"{root}.toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})
    (wd / f"{root}.log").write_text(r.stdout + r.stderr)
    return r.returncode, r.stdout + r.stderr


def time_axis(exe, wd):
    """The direction in which a bunch file is loaded, against the arrival times of the file."""
    from beamphysics import ParticleGroup

    c, mc2 = bunchfile.C_LIGHT, beamio.M_ELECTRON
    p0 = mc2 * np.sqrt(WAVE_ARAMIS["gamma"] ** 2 - 1)
    charge = AXIS_CURRENT * AXIS_LENGTH / (2 * c)

    def bunch(name, n, q):
        """The file of n particles of the charge q [C]. The time is zero at the head."""
        rng = np.random.default_rng(1)
        ct = AXIS_LENGTH * np.sqrt(rng.random(n))
        x, y, px, py = (s * rng.standard_normal(n) for s in (2e-5, 2e-5, 1e-6 * p0, 1e-6 * p0))
        p = ParticleGroup(data=dict(x=x, y=y, z=np.zeros(n), px=px, py=py, pz=p0 + AXIS_OFFSET * (ct < AXIS_LENGTH / 8),
                                    t=ct / c, weight=np.full(n, q / n), status=np.ones(n, int), species="electron"))
        p.write(str(wd / name))
        return p

    def load(root, lines, template=FILE_INPUT):
        """One load. Returns its dump as openPMD-beamphysics reads it, or None when it was refused."""
        rc, out = run(exe, wd, root, lines + AXIS_LINES, pextra="  run.write_initial = T\n", threads="1",
                      template=template)
        if rc != 0:
            print(f"  {root} exited {rc}: " + " ".join(re.split("ERROR|FATAL", out)[-1].split())[:220])
            return None
        return ParticleGroup(str(wd / f"{root}-initial.beam.h5"))

    def place(p):
        """The particles' arrival times about the mean of the bunch, over its length."""
        return c * (p.t - np.average(p.t, weights=p.weight)) / AXIS_LENGTH

    def mark(p):
        """The mean of these times over the particles of the energy offset."""
        m = p.pz > p0 + AXIS_OFFSET / 2
        return np.average(place(p)[m], weights=p.weight[m]) if m.any() else 99.0

    def shares(p):
        """The fraction of the charge in each quarter of the length, the earliest first."""
        x = place(p)
        quarter = np.minimum(4 * (x - x.min()) / (x.max() - x.min()), 3).astype(int)
        return np.bincount(quarter, weights=p.weight, minlength=4) / p.weight.sum()

    many = bunch("axis_bunch.h5", AXIS_PARTICLES, charge)
    single = bunch("axis_electrons.h5", AXIS_PARTICLES, AXIS_PARTICLES * E_CHARGE)
    keep = '  beam.position_file = "axis_bunch.h5"\n  load_mode = "keep"\n  beamlet_size = 8\n  shot_noise = F\n'
    jobs = {"keep": lambda: load("ldaxis_keep", keep),
            "sample": lambda: load("ldaxis_sample", '  beam.position_file = "axis_bunch.h5"\n  load_mode = "sample"\n'
                                                    "  beam.n_particle = 2048\n  beamlet_size = 8\n  shot_noise = F\n"),
            "drawn": lambda: load("ldaxis_drawn", '  beam.position_file = "axis_bunch.h5"\n  load_mode = "electrons"\n'
                                                  f"  beam.bunch_charge = {charge / 10:.17e}\n"),
            "kept": lambda: load("ldaxis_kept", '  beam.position_file = "axis_electrons.h5"\n  load_mode = "electrons"\n'),
            "wake": lambda: load("ldaxis_wake", keep + AXIS_WAKE, FILE_INPUT.replace("  run.load_only = T\n", ""))}
    got = dict(zip(jobs, pool.run_all(jobs.values(), threads_per_job=1)))
    dump = None if got["keep"] is None else load(
        "ldaxis_dump", '  beam.file = "ldaxis_keep-initial.beam.h5"\n  field.file = "ldaxis_keep-initial.wf.h5"\n'
                       "  beamlet_size = 8\n")

    def moved(p, of):
        return 99.0 if p is None or of is None else abs(mark(p) - mark(of))

    share = 0.0
    for name, source in (("keep", many), ("sample", many), ("drawn", many), ("kept", single)):
        here = None if got[name] is None else shares(got[name])
        share = max(share, 99.0 if here is None else np.abs(here - shares(source)).max())
        if here is not None:
            print(f"  {name}: charge per quarter from the head {' '.join(f'{v:.4f}' for v in here)}, file "
                  f"{' '.join(f'{v:.4f}' for v in shares(source))}")
    wake = 99.0
    if got["wake"] is not None:
        with h5py.File(wd / "ldaxis_wake.stats.h5") as h:
            energy = h["beam/slice/energy"][()]
        lost = energy[0] - energy[-1]
        first = np.nanmean(lost[energy[0] > np.hypot(p0, mc2) + AXIS_OFFSET / 2])
        print(f"  wake: the slices of the marked particles lose {first:.4g} eV, and the largest loss is "
              f"{np.nanmax(lost):.4g} eV")
        wake = abs(first / np.nanmax(lost))

    ok = True
    names = {"keep": "the keep mode", "sample": "the sample mode", "drawn": "electrons drawn from the file",
             "kept": "the electrons of the file"}
    rows = [(f"time axis: the place of the marked particles, {text}, over the length",
             moved(got[k], single if k == "kept" else many), AXIS_BOUND[k], WHY_AXIS_MARK + WHY_AXIS_MODE[k])
            for k, text in names.items()]
    rows += [("time axis: the place of the marked particles, a load from a dump, over the length",
              moved(dump, got["keep"]), 1e-4, WHY_AXIS_DUMP),
             ("time axis: the charge in the quarters of the bunch, load less file", share, 0.01, WHY_AXIS_SHARE),
             ("time axis: the loss of the marked particles to the wake, over the largest loss", wake, 0.05, WHY_AXIS_WAKE)]
    for label, value, bound, why in rows:
        good = value <= bound
        print(f"  {label}: {value:.3g} (check <= {bound:g})  {'ok' if good else 'FAIL'}")
        record(label, value, bound, "max", good, why)
        ok = ok and good
    return ok


def load_record(wd, root):
    """The loader's per-slice current, count and five charge-weighted moments."""
    rows = []
    for line in (wd / f"{root}.import.txt").read_text().splitlines():
        if line.startswith("slice "):
            f = line.split()
            rows.append([float(f[2]), int(f[3])] + [float(v) for v in f[4:9]])
    return np.array(rows)


def bunch_record(b, n_copy):
    """The same record recomputed from the bunch: the loader's binning and its chart."""
    s = bunchfile.position(b)
    isl, nslice, _ = bunchfile.slice_index(s, SPACING)
    p0_mc = b["p0c"] / bunchfile.M_ELECTRON            # The lattice's reference, the loader's too.
    px = b["px"] / bunchfile.EV_C / (bunchfile.M_ELECTRON * p0_mc)
    py = b["py"] / bunchfile.EV_C / (bunchfile.M_ELECTRON * p0_mc)
    p_mc = np.sqrt(b["px"] ** 2 + b["py"] ** 2 + b["pz"] ** 2) / bunchfile.EV_C / bunchfile.M_ELECTRON
    pz = (p_mc - p0_mc) / p0_mc
    rows = []
    for i in range(1, nslice + 1):
        m = isl == i
        w = b["w"][m]
        cur = bunchfile.C_LIGHT * w.sum() / SPACING
        if w.sum() > 0:
            mom = [np.sum(w * q[m]) / w.sum() for q in (b["x"], px, b["y"], py, pz)]
        else:
            mom = [0.0] * 5
        rows.append([cur, int(m.sum()) * n_copy] + mom)
    return np.array(rows)


def compare(a, b, tol, what, why=None):
    """Rows of the two records against each other, relative to each column's scale."""
    if a.shape != b.shape:
        print(f"FAIL: {what}: {a.shape[0]} slices against {b.shape[0]}")
        record(f"{what}, slice count", a.shape[0], b.shape[0], "equal", False, WHY_SLICE_COUNT)
        return False
    scale = np.maximum(np.abs(b).max(axis=0), 1e-300)
    worst = float(np.max(np.abs(a - b) / scale))
    good = worst <= tol
    print(f"  {what}: worst relative difference {worst:.3e} over {a.shape[0]} slices "
          f"(check <= {tol:.0e})  {'ok' if good else 'FAIL'}")
    record(what, worst, tol, "max", good, why)
    return good


def keep_exactness(exe, wd):
    ok = True
    bextra = BUNCH + '  load_mode = "keep"\n  quiet_start = T\n  shot_noise = F\n' \
                     '  write_openpmd_file = "load_bunch.h5"\n'
    rc, out = run(exe, wd, "ldkeep", bextra, pextra="  run.load_only = T\n")
    if rc != 0:
        print(f"FAIL: the keep load exited {rc}:\n{out[-1500:]}")
        return False
    b = bunchfile.read_bunch(wd / "load_bunch.h5")
    rec = load_record(wd, "ldkeep")
    ok = compare(rec, bunch_record(b, 8), 1e-10, "keep mode against the bunch, currents, counts and moments",
                 why="The value is the largest difference between the record that the loader writes to "
                     "`<out_root>.import.txt` and the same record computed by the script from the particles "
                     "of the bunch with the same division into slices, relative to the largest magnitude of "
                     "each quantity over the slices. The record holds, for each slice, the current, the "
                     "number of macroparticles and the charge-weighted mean of each of the five coordinates "
                     "other than the phase. The keep mode retains every particle with its transverse momenta "
                     "exact ([](#sec-keep)), so that the two records are the same sums and the bound is a "
                     "floor of rounding.") and ok

    # The dump the load wrote: the bunch's charge, in eight copies per particle.
    q_dump = sum(sl["weight"].sum() for sl in beamio.read_slices(wd / "ldkeep-initial.beam.h5", LAMBDA0, SPACING))
    n_dump = sum(sl["n"] for sl in beamio.read_slices(wd / "ldkeep-initial.beam.h5", LAMBDA0, SPACING))
    dq = abs(q_dump - b["w"].sum()) / b["w"].sum()
    good = dq <= 1e-12 and n_dump == 8 * len(b["x"])
    print(f"  the dump carries the bunch's charge: relative difference {dq:.3e}, "
          f"{n_dump} macroparticles for {len(b['x'])} particles  {'ok' if good else 'FAIL'}")
    record("the dump carries the bunch's charge", dq, 1e-12, "max", good,
           why="The value is the difference between the sum of the weights in the particle dump of the load "
               "and the sum of the weights of the bunch, relative to the latter. A particle of weight $w$ "
               "becomes 8 copies of weight $w/8$, so that the bound is a floor of rounding. The row also "
               "requires that the dump hold 8 macroparticles for each particle of the bunch.")
    ok = ok and good

    # The copies stand within the slice of their particle. The count is of the phases
    # outside [0, 2 pi n_wavelength) by more than PHASE_MARGIN, which is above the rounding
    # of the dump's time and far below the spacing of the copies, 2 pi / 8.
    rc, out = run(exe, wd, "ldkeep1", bextra.replace('  write_openpmd_file = "load_bunch.h5"\n', ''),
                  pextra="  run.load_only = T\n", sample=1)
    if rc != 0:
        print(f"FAIL: the keep load at one wavelength per slice exited {rc}:\n{out[-1500:]}")
        return False
    for root, sample in (("ldkeep", SAMPLE), ("ldkeep1", 1)):
        theta = np.concatenate([sl["theta"] for sl in beamio.read_slices(wd / f"{root}-initial.beam.h5",
                                                                         LAMBDA0, sample * LAMBDA0)])
        n_out = int(np.sum((theta < -PHASE_MARGIN) | (theta > 2 * np.pi * sample + PHASE_MARGIN)))
        good = n_out == 0 and theta.size > 0
        name = f"keep mode, quiet start, copies stored outside their slice, {sample} wavelength" \
               + ("s" if sample > 1 else "") + " per slice"
        print(f"  {name}: {n_out} of {theta.size} (check == 0)  {'ok' if good else 'FAIL'}")
        record(name, n_out, 0, "equal", good,
               why="The value is the number of macroparticles in the dump of the load whose phase lies "
                   "outside $[0, 2\\pi n)$ by more than $10^{-9}$ rad, for slices of $n$ wavelengths, and "
                   "it must be zero. The copies of a particle are placed within the wavelength that "
                   "contains it ([](#sec-keep)), and a copy stored beyond the end of its slice would be "
                   "transferred by the first pass of slice migration, which would separate its beamlet "
                   "([](#mig-keep)). The margin of $10^{-9}$ rad is above the rounding of the time that the "
                   "dump stores and far below the spacing of the copies, $2\\pi/8$. The row also requires "
                   "that the dump hold particles.")
        ok = ok and good

    # Split weights: a third and two thirds, coincident, must record the same load.
    rc, out = run(exe, wd, "ldsplit", bextra.replace('  write_openpmd_file = "load_bunch.h5"\n', '')
                  + "  resample_split_weights = T\n", pextra="  run.load_only = T\n")
    if rc != 0:
        print(f"FAIL: the split keep load exited {rc}:\n{out[-1500:]}")
        return False
    rec_s = load_record(wd, "ldsplit")
    rec_s[:, 1] = rec[:, 1]                       # Twice the particles by construction.
    ok = compare(rec_s, rec, 1e-11, "split weights against the unsplit load",
                 why="The value is the largest difference between the record of a load in which "
                     "`beam.resample_split_weights` divides each particle of the bunch into two coincident "
                     "particles, of one third and of two thirds of its weight, and the record of the load "
                     "without the division, relative to the largest magnitude of each quantity over the "
                     "slices. The number of macroparticles doubles by construction and is not compared. "
                     "The division changes neither the charge of a slice nor a charge-weighted mean, so "
                     "that the bound is a floor of rounding.") and ok
    return ok


# The in-cone check. The page's input file is a flat 3 kA over 300 slices of 12 wavelengths
# on a 256-point grid of 2e-4 m half width, with 1024 macroparticles per slice in
# beamlets of 8 and the filter off. Its statistic is the mean over the interior slices,
# 80 to 230. The target is that input file run by startup_noise.py's filter experiment with the
# production build of lucifer 8be17ae, 1.3253e5 W, where the page records 1.328e5 W from
# the same input file before the even-grid propagator was corrected. Here the current is
# a Gaussian, the bunch's own, at the same peak: sigma_z of 5.5e-9 m, 37 slices of 12
# wavelengths across 8 sigma. The window has 24 slices of headroom on each side. The field
# slips 22 slices over the first undulator, 266 periods, and every record that started on
# the bunch must still be in the window at its end.

INCONE_TARGET = 1.3253e5
INCONE_CUT = 3e-6
INCONE_SAMPLE = 12
SIG_Z = 5.5e-9
I_PEAK = 3000.0
Q_INCONE = I_PEAK * np.sqrt(2 * np.pi) * SIG_Z / bunchfile.C_LIGHT
WINDOW = 8 * SIG_Z + 2 * 24 * INCONE_SAMPLE * LAMBDA0


INCONE_WEIGHT_SEEDS = (777, 778, 779, 780)


def incone(exe, wd):
    """The in-cone start-up power of a Gaussian bunch in sample mode, three ways. The first
    run gives every slice the same beamlets, beam.beamlet_min_electrons = 0. The second takes
    the default, which loads the slices of little charge with fewer beamlets, 52 of the 85
    here. The two are different shots at one seed, since the random numbers after the first
    such slice differ. Both take the first-order kick, which the target was measured with.
    The third is the default, the weight load, as the mean of INCONE_WEIGHT_SEEDS, since one
    shot has a spread of 0.2 of the target."""
    ok = True
    for root, limit, kick, seeds, name in (
            ("ldcone", "  beam.beamlet_min_electrons = 0\n", "first_order", (777,),
             "in-cone startup, Gaussian bunch in sample mode"),
            ("ldconef", "", "first_order", (777,),
             "in-cone startup, Gaussian bunch in sample mode, fewer beamlets in the slices of little charge"),
            ("ldconew", "", "weight", INCONE_WEIGHT_SEEDS,
             f"in-cone startup, Gaussian bunch in sample mode, the weight load, mean of {len(INCONE_WEIGHT_SEEDS)} seeds")):
        runs = [incone_run(exe, wd, root if len(seeds) == 1 else f"{root}{seed}", limit, kick, seed) for seed in seeds]
        if any(r is None for r in runs):
            ok = False
            continue
        per_3ka = float(np.mean([r[0] for r in runs]))
        angle, edge, n_record = runs[0][1], max(r[2] for r in runs), runs[0][3]
        rel = abs(per_3ka / INCONE_TARGET - 1)
        good = rel <= 0.35 and abs(angle - INCONE_CUT) <= 1e-9 and edge < 1e-3
        print(f"  {name}: {per_3ka:.4e} W per 3 kA slice inside "
              f"{angle:.1e} rad at the end of the first undulator, summed over {n_record} records "
              f"(edge records carry {edge:.1e} of the peak), against {INCONE_TARGET:.3e} W: "
              f"relative {rel:.3f} (check <= 0.35)  {'ok' if good else 'FAIL'}")
        record(name, rel, 0.35, "max", good,
               WHY_INCONE.replace("{mean}", "" if len(seeds) == 1 else ", averaged over four seeds"))
        ok = good and ok
    return ok


def incone_run(exe, wd, root, limit, kick, seed):
    """One in-cone run: the power per 3 kA slice, the split angle, the edge share and the records,
    or None when the run failed."""
    bextra = f"""  beam.n_particle = 1024
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beam.sig_z = {SIG_Z:.6e}
  beam.sig_pz = 8.804506566858e-5
  beam.bunch_charge = {Q_INCONE:.12e}
  beamlet_size = 8
  quiet_start = T
  shot_noise = T
  shot_noise_method = "{kick}"
{limit}"""
    pextra = (f'  run.track_end = "UND##1"\n  run.source_filter = F\n'
              f'  run.source_filter_angle = {INCONE_CUT:.1e}\n'
              f'  window.window_length = {WINDOW:.6e}\n')
    # The target comes from the page's input file on the same 256 points this run takes. What
    # this check reads against it is the difference between this Gaussian bunch and the
    # page's flat window. The parity of this input file moves its in-cone power by 3.4 percent
    # of itself (docs/validation.md, the transverse grid).
    rc, out = run(exe, wd, root, bextra, pextra=pextra, lat="aramis.bmad", ngrid=256, seed=seed,
                  sample=INCONE_SAMPLE)
    if rc != 0:
        print(f"FAIL: the in-cone run {root} exited {rc}:\n{out[-1500:]}")
        return None
    with h5py.File(wd / f"{root}.stats.h5") as h:
        angle = float(np.ravel(h["field/total/split_angle"][()])[0])
        p_in = np.asarray(h["field/total/power_inside_angle"])
        p_tot = np.asarray(h["field/total/power"])
        cur = np.asarray(h["beam/slice/current"])[0]
    last = np.where(np.isfinite(p_in).any(axis=1))[0][-1]
    edge = max(p_tot[last, 0], p_tot[last, -1]) / p_tot[last].max()
    per_3ka = float(np.nansum(p_in[last]) / np.sum(cur / I_PEAK))
    return per_3ka, angle, edge, p_in.shape[1]


def refusals(exe, wd):
    ok = True
    floor_re = re.compile(r"MAX_H \|B\(H\)\|\^2 \* N_LAMBDA =\s*([0-9.E+-]+)")

    # The generator without the quiet start carries the load's own noise already.
    rc, out = run(exe, wd, "ldloud", BUNCH.replace("40000", "512") + "  quiet_start = F\n  shot_noise = T\n",
                  pextra="  run.load_only = T\n")
    m = floor_re.search(out)
    good = rc != 0 and "NOT QUIET ENOUGH" in out and m is not None
    print(f"  refused, noise on the unquiet generator: {'ok' if good else 'MISSED'}"
          + (f", floor |b|^2 N_lambda = {float(m.group(1)):.2e}" if m else ""))
    record("refused, noise on the unquiet generator", None, None, "bool", good,
           why="The run generates a bunch in the sample mode with 512 macroparticles per slice, without "
               "the quiet start, `beam.quiet_start = false`, and asks for shot noise. A generated load "
               "without the quiet start has the noise of its own sampling, far above the threshold of the "
               "quiet floor. The row passes when the program exits with an error and the message contains "
               "`NOT QUIET ENOUGH` and the value of the floor.")
    ok = ok and good

    # A bunch of copies made outside the loader loads with the noise on the copies.
    b = bunchfile.read_bunch(wd / "load_bunch.h5")
    bunchfile.write_bunch(wd / "load_bunch.h5", wd / "load_copies.h5",
                          bunchfile.copies(b, 8, LAMBDA0, SPACING))
    rc, out = run(exe, wd, "ldcopies", '  beam.position_file = "load_copies.h5"\n'
                  '  load_mode = "keep"\n  quiet_start = F\n  shot_noise = T\n  shot_noise_method = "first_order"\n  beamlet_size = 8\n',
                  pextra="  run.load_only = T\n")
    s = scalars(wd / "ldcopies.stats.h5", "setup") if rc == 0 else {}
    good = rc == 0 and s.get("noise_groups") == "particles sharing their transverse coordinates"
    print(f"  copies made outside the loader take the noise on the copies: {'ok' if good else 'FAIL'}"
          + (f", floor {s['quiet_floor']:.2e}" if "quiet_floor" in s else ""))
    record("copies made outside the loader take the noise on the copies", None, None, "bool",
           good,
           why="The script writes a bunch of 8 copies of each particle, spaced evenly over one wavelength "
               "within the slice of the particle, and the run keeps it without the quiet start and asks for "
               "shot noise under the first-order kick. The bunch is quiet, although the loader did not "
               "make its copies. The row passes when the run succeeds and `setup/noise_groups` of the "
               "stats file is `particles sharing their transverse coordinates`, the second of the rules "
               "of [](#pl-groups).")
    ok = ok and good

    # The same copies shifted singly are not quiet, and the message says by how much.
    bunchfile.write_bunch(wd / "load_bunch.h5", wd / "load_shifted.h5",
                          bunchfile.copies(b, 8, LAMBDA0, SPACING, shift=1.0))
    rc, out = run(exe, wd, "ldshift", '  beam.position_file = "load_shifted.h5"\n'
                  '  load_mode = "keep"\n  quiet_start = F\n  shot_noise = T\n  shot_noise_method = "first_order"\n  beamlet_size = 8\n',
                  pextra="  run.load_only = T\n")
    m = floor_re.search(out)
    good = rc != 0 and "NOT QUIET ENOUGH" in out and m is not None
    print(f"  refused, copies shifted singly: {'ok' if good else 'MISSED'}"
          + (f", floor |b|^2 N_lambda = {float(m.group(1)):.2e}" if m else ""))
    record("refused, copies shifted singly", None, None, "bool", good,
           why="The script writes a bunch of 8 copies of each particle in which every copy is displaced "
               "separately by a uniformly distributed fraction of one wavelength, so that the copies of a "
               "particle no longer cancel its bunching. The run keeps the bunch without the quiet start "
               "and asks for shot noise. The row passes when the program exits with an error and the "
               "message contains `NOT QUIET ENOUGH` and the value of the floor.")
    ok = ok and good

    # A slice dump is not a bunch.
    rc, out = run(exe, wd, "lddump", '  beam.position_file = "ldkeep-initial.beam.h5"\n'
                  '  load_mode = "keep"\n  beamlet_size = 8\n', pextra="  run.load_only = T\n")
    good = rc != 0 and "BEAM DUMP IN SLICES" in out
    print(f"  refused, a slice dump through beam.position_file: {'ok' if good else 'MISSED'}")
    record("refused, a slice dump through beam.position_file", None, None, "bool", good,
           why="The run names the particle dump of a load as `beam.position_file`. The dump has one patch "
               "of particles per slice, and the time of each slice is counted from the start of that "
               "slice, so that the slices would coincide if the dump were read as a bunch. The key that "
               "loads a dump is `beam.file`. The row passes when the program exits with an error and the "
               "message contains `BEAM DUMP IN SLICES`.")
    ok = ok and good

    # A negative spacing is refused by the input reader, from the schema's bound on
    # window.n_wavelength, with the value in the message. A setup that derived it as
    # though it were 0 would never be reached.
    rc, out = run(exe, wd, "ldnegsample", BUNCH, pextra="  run.load_only = T\n", sample=-3)
    good = rc != 0 and "n_wavelength = -3 IS OUTSIDE ITS RANGE" in out
    print(f"  refused, a negative window.n_wavelength: {'ok' if good else 'MISSED'}")
    record("refused, a negative window.n_wavelength", None, None, "bool", good,
           why="The run states `window.n_wavelength = -3`. The value 0 asks the program to derive the "
               "spacing of the slices, and the range of the key in the schema excludes a negative value, "
               "so that the reader of the input file refuses it before any spacing is derived. The row "
               "passes when the program exits with an error and the message contains "
               "`n_wavelength = -3 IS OUTSIDE ITS RANGE`.")
    ok = ok and good
    return ok


def particle_bytes(wd, root):
    """The bytes of every particle record of the dump of a load."""
    out = {}
    with h5py.File(wd / f"{root}-initial.beam.h5") as h:
        h.visititems(lambda n, o: out.__setitem__(n, o[()].tobytes()) if isinstance(o, h5py.Dataset) else None)
    return out


def steady_state(exe, wd):
    """A steady state stated by its current, the refusal of a charge with no length, and
    the refusals of beam.current."""
    ok = True
    charge = STEADY_CURRENT * LAMBDA0 / bunchfile.C_LIGHT
    by_current = f"  beam.current = {STEADY_CURRENT:.1f}\n"
    by_charge = f"  beam.bunch_charge = {charge:.17e}\n  beam.sig_z = 0\n"
    for mode, lat in (("averaged", "aramis_1seg.bmad"), ("unaveraged", "aramis_1seg_unavg.bmad")):
        for load in ("sample", "keep"):
            root = f"ldss_{mode[:2]}_{load[0]}i"
            rc, out = run(exe, wd, root, STEADY_BEAM + f'  load_mode = "{load}"\n' + by_current,
                          pextra="  run.write_initial = T\n", lat=lat, sample=1, template=STEADY)
            if rc != 0:
                print(f"FAIL: {root} exited {rc}:\n{out[-1500:]}")
                return False
            sl = beamio.read_slices(wd / f"{root}-initial.beam.h5", LAMBDA0, LAMBDA0)
            what = f"steady state by its current, {mode}, {load} load"
            good = len(sl) == 1 and sl[0]["weight"].size > 0
            print(f"  {what}: one slice of {sl[0]['weight'].size} particles: {'ok' if good else 'FAIL'}")
            record(f"{what}: one slice", None, None, "bool", good, WHY_SS_SLICE)
            ok = ok and good
            if not good:
                continue
            w_each = charge / sl[0]["weight"].size
            d_stated = abs(sl[0]["current"] - STEADY_CURRENT) / STEADY_CURRENT
            d_w = float(np.max(np.abs(sl[0]["weight"] - w_each)) / w_each)
            for name, value, tol, why in (
                    ("the current of the slice against the stated current, rel", d_stated, 1e-13,
                     WHY_SS_CURRENT),
                    ("the weights of the particles against I spacing / (c n), rel", d_w, 1e-13,
                     WHY_SS_WEIGHT)):
                good = value <= tol
                print(f"  {what}: {name} {value:.3e} (check <= {tol:.0e})  {'ok' if good else 'FAIL'}")
                record(f"{what}: {name}", value, tol, "max", good, why)
                ok = ok and good

    # A charge is a current only over a length. The charge of the slice with no length is
    # refused under every load, and in a window of several slices, with a message that names
    # the key of the current.
    cases = [(f"under the {load} load", f"ldss_q{load[0]}", STEADY_BEAM + f'  load_mode = "{load}"\n' + by_charge)
             for load in ("sample", "keep")]
    cases.append(("under the electrons load", "ldss_qe",
                  STEADY_BEAM.replace("  beam.n_particle = 1024\n", "").replace("  beamlet_size = 8\n", "")
                  + by_charge + '  load_mode = "electrons"\n'))
    cases.append(("in a window of eight slices", "ldss_qw", STEADY_BEAM + by_charge + "  window.n_slice = 8\n"))
    for what, root, lines in cases:
        rc, out = run(exe, wd, root, lines, pextra="  run.load_only = T\n", sample=1, template=STEADY)
        good = (rc != 0 and "BEAM.BUNCH_CHARGE IS SET FOR A BUNCH WITH NO LENGTH" in out
                and "STATE BEAM.CURRENT" in out)
        print(f"  refused, a charge with no length {what}: {'ok' if good else 'MISSED'}")
        record(f"refused, a charge with no length {what}", None, None, "bool", good, WHY_SS_CHARGE)
        ok = ok and good

    # The current and a charge both state the charge of the slice.
    rc, out = run(exe, wd, "ldss_both", STEADY_BEAM + by_current + "  beam.bunch_charge = 1e-15\n",
                  pextra="  run.load_only = T\n", sample=1, template=STEADY)
    good = rc != 0 and "BEAM.CURRENT AND BEAM.BUNCH_CHARGE BOTH SET THE CHARGE" in out
    print(f"  refused, beam.current with beam.bunch_charge: {'ok' if good else 'MISSED'}")
    record("refused, beam.current with beam.bunch_charge", None, None, "bool", good,
           why="The run states `beam.current` together with `beam.bunch_charge`, each of which sets the "
               "charge of the slice. The row passes when the program exits with an error and the message "
               "contains `BEAM.CURRENT AND BEAM.BUNCH_CHARGE BOTH SET THE CHARGE`.")
    ok = ok and good

    # A kept bunch with a length has the current of its particles.
    rc, out = run(exe, wd, "ldss_keeplen", STEADY_BEAM + by_current + '  load_mode = "keep"\n  beam.sig_z = 3e-10\n',
                  pextra="  run.load_only = T\n", sample=1, template=STEADY)
    good = rc != 0 and 'BEAM.CURRENT IS SET WITH beam.load_mode = "keep"' in out
    print(f"  refused, beam.current for a kept bunch with a length: {'ok' if good else 'MISSED'}")
    record("refused, beam.current for a kept bunch with a length", None, None, "bool", good,
           why="The run states `beam.current` under the keep load for a bunch with `beam.sig_z` of 0.3 nm. "
               "A kept bunch with a length has the current of its particles, and the key states a steady "
               "state alone under this load. The row passes when the program exits with an error and the "
               "message contains `BEAM.CURRENT IS SET WITH beam.load_mode = \"keep\"`.")
    ok = ok and good

    # One periodic slice of electrons is a bunch train, so the electrons load has no steady state.
    rc, out = run(exe, wd, "ldss_electrons", STEADY_BEAM.replace("  beam.n_particle = 1024\n", "").replace(
                  "  beamlet_size = 8\n", "") + by_current + '  load_mode = "electrons"\n',
                  pextra="  run.load_only = T\n", sample=1, template=STEADY)
    good = rc != 0 and "NEEDS A TIME-DEPENDENT WINDOW" in out
    print(f"  refused, a steady state under the electrons load: {'ok' if good else 'MISSED'}")
    record("refused, a steady state under the electrons load", None, None, "bool", good,
           why="The run states `beam.current` under the electrons load, `beam.load_mode = \"electrons\"` "
               "([](#sec-electrons)). One periodic slice of electrons is a train of bunches and not a "
               "bunch, so that this load has no steady state. The row passes when the program exits with "
               "an error and the message contains `NEEDS A TIME-DEPENDENT WINDOW`.")
    ok = ok and good
    return ok


def derived_grid(exe, wd):
    """The grid that setup derives, over forty beam sizes: with neither key stated, with the
    half width stated to the digits of the printout, and with a half width of ten beam sizes."""

    def load(root, emit, half=None):
        """One load. Returns the setup scalars of its stats file, or None when the run failed."""
        lines = STEADY_BEAM.replace("4e-7", f"{emit:.3e}") + f"  beam.current = {STEADY_CURRENT:.1f}\n"
        if half is not None:
            lines += f"  field.grid_half_width = {half:.17e}\n"
        rc, out = run(exe, wd, root, lines, pextra="  run.load_only = T\n", sample=1, threads="1",
                      template=DERIVED_GRID)
        if rc != 0:
            print(f"FAIL: {root} exited {rc}:\n{out[-1500:]}")
            return None
        return scalars(wd / f"{root}.stats.h5", "setup")

    unset = pool.run_all([lambda i=i, e=e: load(f"ldgrid{i}", e) for i, e in enumerate(GRID_EMIT)],
                         threads_per_job=1)
    if any(s is None for s in unset):
        return False
    halves = [float(f"{s['grid_half_width']:.5e}") for s in unset]
    stated = pool.run_all([lambda i=i, e=e, h=h: load(f"ldgridh{i}", e, h)
                           for i, (e, h) in enumerate(zip(GRID_EMIT, halves))], threads_per_job=1)
    wide = load("ldgridw", GRID_EMIT[0], 10 * unset[0]["beam_size"])
    if wide is None or any(s is None for s in stated):
        return False

    ok = True
    n_unset = sum(s["grid_n_pts"] != 128 or s["grid_n_pts_unrounded"] != 127 for s in unset)
    n_stated = sum(s["grid_n_pts"] != 128 for s in stated)
    cell = max(7 * s["grid_cell"] / s["beam_size"] for s in unset + stated + [wide])
    for name, value, bound, kind, why in (
            ("derived grid, neither key stated, loads without 128 points", n_unset, 0, "equal", WHY_GRID_POINTS),
            ("derived grid, half width stated to six digits, loads without 128 points", n_stated, 0, "equal",
             WHY_GRID_RESTATED),
            ("derived grid, half width of ten beam sizes, points", int(wide["grid_n_pts"]), 256, "equal",
             WHY_GRID_WIDE),
            ("derived grid, the largest cell over a seventh of the beam size", cell, 1.0, "max", WHY_GRID_CELL)):
        good = value == bound if kind == "equal" else value <= bound
        print(f"  {name}: {value:.6g} (check {'==' if kind == 'equal' else '<='} {bound:g})  {'ok' if good else 'FAIL'}")
        record(name, value, bound, kind, good, why)
        ok = ok and good
    return ok


def flat_bunch(exe, wd):
    """The charge and the slices of a flat bunch from its description, and a beam.sig_z beside it."""

    def load(root, length, current, extra, sample=SAMPLE):
        """One load of a bunch of length [m]. Returns the charge that the input file states, the
        weights of each slice of the dump, the spacing and the setup scalars, or None when the run
        was refused."""
        charge = current * length / bunchfile.C_LIGHT
        lines = FLAT_BEAM + (f"  beam.bunch_charge = {charge:.17e}\n  beam.z_min = {-length / 2:.17e}\n"
                             f"  beam.z_max = {length / 2:.17e}\n") + extra
        rc, out = run(exe, wd, root, lines, pextra="  run.load_only = T\n", sample=sample, threads="1")
        if rc != 0:
            print(f"  {root} exited {rc}: " + " ".join(out.split("ERROR")[-1].split())[:200])
            return None
        setup = scalars(wd / f"{root}.stats.h5", "setup")
        with h5py.File(wd / f"{root}.stats.h5") as h:
            n_wl = int(h["params/window/n_wavelength"][()])
        sl = beamio.read_slices(wd / f"{root}-initial.beam.h5", LAMBDA0, n_wl * LAMBDA0)
        return charge, [s["weight"] for s in sl], n_wl, setup

    def covered(length, n_bunch, i):
        """The fraction of slice i that a bunch of this length covers, centered in n_bunch slices.
        The unit of length is a slice."""
        lo = (n_bunch - length) / 2
        return max(0.0, min(i + 1, lo + length) - max(i, lo))

    sample = "  beam.n_particle = 64\n  beamlet_size = 8\n  shot_noise = F\n"
    electrons = '  load_mode = "electrons"\n'
    cases = [(length, FLAT_WINDOW) for length in FLAT_STATED] + [(length, 0) for length in FLAT_DERIVED]
    jobs, keys = [], []
    for load_name, lines, current in (("s", sample, 3000.0), ("e", electrons, 30.0)):
        for length, window in cases:
            root = f"ldflat_{load_name}{'w' if window else 'd'}{length:g}"
            extra = lines + (f"  window.n_slice = {window}\n" if window else "")
            jobs.append(lambda root=root, length=length, current=current, extra=extra:
                        load(root, length * SPACING, current, extra))
            keys.append((load_name, length, window))
    for sig_z in (0.0, 3e-10, 1e-7):
        jobs.append(lambda sig_z=sig_z: load(f"ldflat_z{sig_z:g}", 9.6e-9, 3000.0,
                                             sample + f"  beam.sig_z = {sig_z}\n", sample=0))
        keys.append(("z", sig_z, 0))
    got = dict(zip(keys, pool.run_all(jobs, threads_per_job=1)))

    def charge_error(key):
        if got[key] is None:
            return 99.0
        charge, w, _, _ = got[key]
        return abs(sum(x.sum() for x in w) / charge - 1)

    def slice_error(key):
        if got[key] is None:
            return 99.0
        charge, w, n_wl, _ = got[key]
        length = 9.6e-9 / (n_wl * LAMBDA0) if key[0] == "z" else key[1]
        n_bunch = key[2] or int(np.ceil(length - 1e-9))
        return max(abs(x.sum() * length / charge - covered(length, n_bunch, i)) for i, x in enumerate(w))

    def spread(key):
        if got[key] is None:
            return 99.0
        q = [x.sum() for x in got[key][1] if x.size > 0]
        return (max(q) - min(q)) / max(q)

    def electron_error(key):
        if got[key] is None:
            return 99
        return abs(sum(x.size for x in got[key][1]) - round(got[key][0] / E_CHARGE))

    def sig_z_error(key):
        if got[key] is None or got[("z", 0.0, 0)] is None:
            return 99.0
        (_, _, n_wl, setup), (_, _, n_0, setup_0) = got[key], got[("z", 0.0, 0)]
        return max(abs(setup["rho_1d"] / setup_0["rho_1d"] - 1), abs(n_wl / n_0 - 1))

    stated = [("s", length, FLAT_WINDOW) for length in FLAT_STATED]
    derived = [("s", length, 0) for length in FLAT_DERIVED] + [("z", 0.0, 0)]
    ok = True
    for name, value, bound, kind, why in (
            ("flat bunch, a stated window: the charge of the load against the stated charge, rel",
             max(map(charge_error, stated)), 1e-12, "max", WHY_FLAT_CHARGE),
            ("flat bunch, a derived window: the charge of the load against the stated charge, rel",
             max(map(charge_error, derived)), 1e-12, "max", WHY_FLAT_CHARGE),
            ("flat bunch: the current of each slice against the part that the bunch covers, rel",
             max(map(slice_error, stated + derived)), 1e-9, "max", WHY_FLAT_SLICES),
            ("flat bunch of whole slices: the spread of the currents of its slices, rel",
             max(spread(("s", *c)) for c in FLAT_ALIGNED), 0, "equal", WHY_FLAT_WHOLE),
            ("flat bunch, the electrons load: electrons more or fewer than the stated charge",
             max(electron_error(("e", *c)) for c in cases), 0, "equal", WHY_FLAT_ELECTRONS),
            ("flat bunch with beam.sig_z: the change of the Pierce parameter and the spacing, rel",
             max(sig_z_error(("z", s, 0)) for s in (3e-10, 1e-7)), 0, "equal", WHY_FLAT_SIG_Z)):
        good = value == bound if kind == "equal" else value <= bound
        print(f"  {name}: {value:.3e} (check {'==' if kind == 'equal' else '<='} {bound:g})  {'ok' if good else 'FAIL'}")
        record(name, value, bound, kind, good, why)
        ok = ok and good
    return ok


def bunch_file(exe, wd):
    """The spacing, the step and the grid derived for a bunch file against those derived for the
    description of the same bunch."""
    stated_step = (wd / "aramis_1seg.bmad").read_text()
    if stated_step.count(", ds_step = 0.045") != 1:
        print("FAIL: aramis_1seg.bmad does not state its ds_step as this check expects")
        return False
    (wd / FILE_LATTICE).write_text(stated_step.replace(", ds_step = 0.045", ""))

    def described(current, sig_z, factor=1.0):
        """The description of a Gaussian bunch, with its charge multiplied by a factor."""
        charge = factor * current * np.sqrt(2 * np.pi) * sig_z / bunchfile.C_LIGHT
        return ("  beam.a_norm_emit = 4e-7\n  beam.b_norm_emit = 4e-7\n  beam.sig_pz = 8.8e-5\n"
                f"  beam.sig_z = {sig_z:.17e}\n  beam.bunch_charge = {charge:.17e}\n"), charge

    def load(root, lines, pextra="", lat=FILE_LATTICE, keep_dump=False):
        """One load. Returns the derived values of its stats file, or None when it was refused. The
        dumps of the load are removed, unless a later load begins from them."""
        rc, out = run(exe, wd, root, lines, pextra=pextra, lat=lat, threads="1", template=FILE_INPUT)
        if not keep_dump:
            for kind in ("beam", "wf"):
                (wd / f"{root}-initial.{kind}.h5").unlink(missing_ok=True)
        if rc != 0:
            print(f"  {root} exited {rc}: " + " ".join(out.split("ERROR")[-1].split())[:200])
            return None
        s = scalars(wd / f"{root}.stats.h5", "setup")
        with h5py.File(wd / f"{root}.stats.h5") as h:
            n_wl = int(h["params/window/n_wavelength"][()])
        return dict(n_wl=n_wl, n_step=int(s["n_fel_step"]), step_from=s["step_from"],
                    half=s["grid_half_width"], n_pts=int(s["grid_n_pts"]))

    # The bunch files, each written by a keep load of its description.
    keep = '  load_mode = "keep"\n  beamlet_size = 8\n  shot_noise = F\n'
    sample = "  beam.n_particle = 64\n  beamlet_size = 8\n  shot_noise = F\n"
    text, charge = described(*FILE_BUNCH)
    text_3, charge_3 = described(*FILE_BUNCH, factor=3)
    text_s, _ = described(*FILE_SHORT)
    write = pool.run_all([
        lambda: load("ldfile_w", text + keep + '  beam.n_particle = 100000\n  write_openpmd_file = "file_bunch.h5"\n'),
        lambda: load("ldfile_ws", text_s + keep + '  beam.n_particle = 100000\n  write_openpmd_file = "file_short.h5"\n',
                     pextra="  window.n_wavelength = 38\n")],
        threads_per_job=1)
    if any(w is None for w in write):
        print("FAIL: a bunch file was not written")
        return False
    b = bunchfile.read_bunch(wd / "file_bunch.h5")
    part = np.arange(len(b["x"])) % 2 == 0
    split = {k: np.concatenate([v, v[part]]) for k, v in b.items() if k != "p0c"}
    split["w"] = np.concatenate([np.where(part, 0.1 * b["w"], b["w"]), 0.9 * b["w"][part]])
    bunchfile.write_bunch(wd / "file_bunch.h5", wd / "file_split.h5", split)

    file = '  beam.position_file = "file_bunch.h5"\n'
    jobs = dict(
        d1=lambda: load("ldfile_d1", text + sample.replace("= 64", "= 4096"), keep_dump=True),
        d3=lambda: load("ldfile_d3", text_3 + sample),
        n_wl=lambda: load("ldfile_n", file + sample, pextra="  window.n_wavelength = 20\n"),
        n_pts=lambda: load("ldfile_g", file + sample + "  field.grid_n_pts = 64\n"),
        half=lambda: load("ldfile_h", file + sample + "  field.grid_half_width = 2.5e-4\n"),
        n_step=lambda: load("ldfile_l", file + sample, lat="aramis_1seg.bmad"),
        short=lambda: load("ldfile_x", sample + '  beam.position_file = "file_short.h5"\n'))
    loads = dict(sample=file + sample, keep=file + keep, electrons=file + '  load_mode = "electrons"\n',
                 split=sample + '  beam.position_file = "file_split.h5"\n',
                 charge=file + sample + f"  beam.bunch_charge = {charge_3:.17e}\n")
    grid = "  field.grid_n_pts = 128\n  field.grid_half_width = 2e-4\n"
    for key, lines in loads.items():
        jobs[key] = lambda key=key, lines=lines: load(f"ldfile_{key}", lines)
        jobs[key, "grid"] = lambda key=key, lines=lines: load(f"ldfile_{key}_g", lines + grid)
    got = dict(zip(jobs, pool.run_all(jobs.values(), threads_per_job=1)))
    if got["d1"] is None or got["d3"] is None:
        print("FAIL: a load of the description was refused")
        return False
    got["dump"] = load("ldfile_f", '  beam.file = "ldfile_d1-initial.beam.h5"\n'
                                   '  field.file = "ldfile_d1-initial.wf.h5"\n',
                       pextra=f"  window.n_wavelength = {got['d1']['n_wl']}\n")

    pairs, grids = [[(got[key], got["d3" if k == "charge" else "d1"]) for k, key in keys]
                    for keys in ([(k, (k, "grid")) for k in loads], [(k, k) for k in loads])]
    print("  spacing: " + ", ".join(f"{k} {f and f['n_wl']} of {d['n_wl']}" for k, (f, d) in zip(loads, pairs)))
    print("  steps:   " + ", ".join(f"{k} {f and f['n_step']} of {d['n_step']}" for k, (f, d) in zip(loads, pairs)))
    spacing = max(99.0 if f is None else abs(f["n_wl"] / d["n_wl"] - 1) for f, d in pairs)
    steps = sum(f is None or (f["n_step"], f["step_from"]) != (d["n_step"], d["step_from"]) for f, d in pairs)
    width = max(99.0 if f is None or f["n_pts"] != 128 else abs(f["half"] / d["half"] - 1) for f, d in grids)

    # One value stated and the rest derived. The step at 20 wavelengths a slice is the same nine periods.
    stated = dict(n_wl=20, n_pts=64, half=2.5e-4, n_step=round(3.99 / 0.045))
    kept, free = 0, got["sample"]
    for key, value in stated.items():
        g = got[key]
        rest = [k for k in ("n_wl", "n_step", "half", "n_pts") if k != key and not (key == "half" and k == "n_pts")]
        kept += (g is None or free is None or not np.isclose(g[key], value, rtol=1e-12)
                 or any(g[k] != free[k] for k in rest))
    of_dump = 99 if got["dump"] is None else abs(got["dump"]["n_step"] - got["d1"]["n_step"])
    short = 99.0 if got["short"] is None else 4 * got["short"]["n_wl"] * LAMBDA0 / FILE_SHORT[1]

    ok = True
    for name, value, bound, kind, why in (
            ("bunch file: the derived spacing against that of the description, rel", spacing, 0.07, "max",
             WHY_FILE_SPACING),
            ("bunch file: loads whose step is not that of the description", steps, 0, "equal", WHY_FILE_STEP),
            ("bunch file: the derived half width against that of the description, rel", width, 0.05, "max",
             WHY_FILE_GRID),
            ("bunch file: loads in which a stated value is not kept", kept, 0, "equal", WHY_FILE_STATED),
            ("bunch file, a dump: steps more or fewer than those of the description", of_dump, 0, "equal",
             WHY_FILE_DUMP),
            ("bunch file, a short bunch: the derived spacing over a quarter of the rms length", short, 1.1, "max",
             WHY_FILE_SHORT)):
        good = value == bound if kind == "equal" else value <= bound
        print(f"  {name}: {value:.3e} (check {'==' if kind == 'equal' else '<='} {bound:g})  {'ok' if good else 'FAIL'}")
        record(name, value, bound, kind, good, why)
        ok = ok and good
    return ok


def wavelength(exe, wd):
    """The wavelength derived where the input file states none, against the resonance of the lattice."""
    one = (wd / "aramis_1seg.bmad").read_text().replace(", ds_step = 0.045", "")
    line, method = "SEG1: line = (UND)", "&\n     fel_method = averaged"
    if one.count(line) != 1 or one.count(method) != 1 or "ds_step" in one:
        print("FAIL: aramis_1seg.bmad does not state its line, method and step as this check expects")
        return False
    (wd / FILE_LATTICE).write_text(one)
    (wd / WAVE_TAPER).write_text(one.replace(
        line, "UND2: UND, b_max = 0.998 * 0.84853 * (twopi / 0.015) * m_electron / c_light\n"
              "D1: drift, l = 0.5\nSEG1: line = (UND, D1, UND2)"))
    (wd / WAVE_NO_FEL).write_text(one.replace(method, "&\n     fel_method = off"))

    def resonance(gamma, l_period, aw):
        return l_period * (1 + aw**2) / (2 * gamma**2)

    def load(root, lines, pextra="", lat=FILE_LATTICE, stated=None, resolved=None):
        """One load, or one of the resolved input file of an earlier load. Returns the wavelength,
        its mark and the derived values, or None when the load was refused, and the printout."""
        if resolved is None:
            wave = "" if stated is None else f"  field.lambda0 = {stated!r}\n"
            rc, out = run(exe, wd, root, lines + wave, pextra=pextra, lat=lat, threads="1", template=WAVE_INPUT)
        else:
            r = subprocess.run([exe, f"{resolved}.resolved.toml", f'run.out_root="{root}"'], cwd=wd,
                               capture_output=True, text=True, env={"OMP_NUM_THREADS": "1", "PATH": "/usr/bin:/bin"})
            rc, out = r.returncode, r.stdout + r.stderr
        if rc != 0:
            print(f"  {root} exited {rc}: " + " ".join(re.split("ERROR|FATAL", out)[-1].split())[:220])
            return None, out
        s = scalars(wd / f"{root}.stats.h5", "setup")
        text = (wd / f"{root}.resolved.toml").read_text()
        at = tomllib.loads(text)
        mark = re.search(r"^lambda0 = \S+(.*)$", text, re.M).group(1)
        return dict(lam=at["field"]["lambda0"], derived="derived" in mark,
                    rest=(at["window"]["n_wavelength"], int(s["n_fel_step"]), s["grid_half_width"],
                          int(s["grid_n_pts"]))), out

    charge = FILE_BUNCH[0] * np.sqrt(2 * np.pi) * FILE_BUNCH[1] / bunchfile.C_LIGHT
    text = ("  beam.a_norm_emit = 4e-7\n  beam.b_norm_emit = 4e-7\n  beam.sig_pz = 8.8e-5\n"
            f"  beam.sig_z = {FILE_BUNCH[1]:.17e}\n  beam.bunch_charge = {charge:.17e}\n")
    sample = "  beam.n_particle = 64\n  beamlet_size = 8\n  shot_noise = F\n"
    lam0 = resonance(**WAVE_ARAMIS)
    off = 0.999 * lam0

    # The bunch file is written with a stated wavelength, so that it exists whatever the others do.
    first, _ = load("ldwave_w", text + '  load_mode = "keep"\n  beamlet_size = 8\n  shot_noise = F\n'
                    '  beam.n_particle = 100000\n  write_openpmd_file = "wave_bunch.h5"\n', stated=lam0)
    (wd / "ldwave_w-initial.beam.h5").unlink(missing_ok=True)
    if first is None:
        print("FAIL: the bunch file was not written")
        return False
    b = bunchfile.read_bunch(wd / "wave_bunch.h5")
    p0 = b.pop("p0c")
    for k in ("px", "py", "pz"):
        b[k] = WAVE_ENERGY * b[k]
    bunchfile.write_bunch(wd / "wave_bunch.h5", wd / "wave_high.h5", b)
    thin = {k: v[::WAVE_THIN] * (WAVE_THIN if k == "w" else 1) for k, v in b.items()}
    bunchfile.write_bunch(wd / "wave_bunch.h5", wd / "wave_thin.h5", thin)
    p_mc = np.sqrt(b["px"]**2 + b["py"]**2 + b["pz"]**2) / bunchfile.EV_C / beamio.M_ELECTRON
    gamma = np.average(np.sqrt(p_mc**2 + 1), weights=b["w"])
    print(f"  the file at {gamma * beamio.M_ELECTRON / 1e9:.5f} GeV, on a lattice of momentum {p0 / 1e9:.5f} GeV/c")

    file = '  beam.position_file = "wave_high.h5"\n' + sample
    file_thin = '  beam.position_file = "wave_thin.h5"\n' + sample
    ref = "  run.reference_run = T\n"
    jobs = dict(
        helical=lambda: load("ldwave_h", text + sample),
        unaveraged=lambda: load("ldwave_u", text + sample, lat="aramis_1seg_unavg.bmad"),
        planar=lambda: load("ldwave_p", text + sample, lat="und_flash1.bmad", pextra="  window.n_wavelength = 13\n"),
        taper=lambda: load("ldwave_t", text + sample, lat=WAVE_TAPER),
        file=lambda: load("ldwave_f", file),
        thin=lambda: load("ldwave_x", file_thin),
        kept=lambda: load("ldwave_hs", text + sample, stated=off),
        file_kept=lambda: load("ldwave_fs", file, stated=off),
        none=lambda: load("ldwave_n", text + sample, pextra=ref, lat=WAVE_NO_FEL),
        none_stated=lambda: load("ldwave_ns", text + sample, pextra=ref, lat=WAVE_NO_FEL, stated=lam0))
    out = dict(zip(jobs, pool.run_all(jobs.values(), threads_per_job=1)))
    got = {k: v[0] for k, v in out.items()}

    dump = '  beam.file = "ldwave_hs-initial.beam.h5"\n  field.file = "ldwave_hs-initial.wf.h5"\n'
    second = dict()
    if got["kept"] is not None:
        spacing = f"  window.n_wavelength = {got['kept']['rest'][0]}\n"
        second["dump"] = lambda: load("ldwave_d", dump, pextra=spacing)
        second["dump_kept"] = lambda: load("ldwave_ds", dump, pextra=spacing, stated=off)
    pairs = (("helical", "ldwave_h", text + sample), ("file", "ldwave_f", file), ("thin", "ldwave_x", file_thin))
    for k, root, lines in pairs:
        if got[k] is None:
            continue
        second[k, "stated"] = lambda k=k, root=root, lines=lines: load(root + "2", lines, stated=got[k]["lam"])
        second[k, "resolved"] = lambda root=root: load(root + "3", "", resolved=root)
    got.update({k: v[0] for k, v in zip(second, pool.run_all(second.values(), threads_per_job=1))})

    def error(key, lam):
        g = got.get(key)
        return 99.0 if g is None or not g["derived"] else abs(g["lam"] / lam - 1)

    lattice = max(error(k, resonance(**par)) for k, par in dict(
        helical=WAVE_ARAMIS, unaveraged=WAVE_ARAMIS, taper=WAVE_ARAMIS, planar=WAVE_FLASH1).items())
    of_file = error("file", resonance(gamma, WAVE_ARAMIS["l_period"], WAVE_ARAMIS["aw"]))
    not_kept = sum(got.get(k) is None or got[k]["lam"] != off or got[k]["derived"]
                   for k in ("kept", "file_kept", "dump_kept"))
    differ = 0
    for k, root, _ in pairs:
        for how, tail in (("stated", "2"), ("resolved", "3")):
            g = got.get((k, how))
            differ += (g is None or g["lam"] != got[k]["lam"] or g["rest"] != got[k]["rest"]
                       or particle_bytes(wd, root + tail) != particle_bytes(wd, root))
    text_none = " ".join(out["none"][1].split())
    refused = (got["none"] is None and "FIELD.LAMBDA0" in text_none and "NO FEL ELEMENT" in text_none
               and got["none_stated"] is not None)

    ok = True
    for name, value, bound, kind, why in (
            ("wavelength, a description: the derived value against the resonance, rel", lattice, 1e-12, "max",
             WHY_WAVE_LATTICE),
            ("wavelength, a bunch file off the energy of the lattice: against the resonance, rel", of_file, 2e-5,
             "max", WHY_WAVE_FILE),
            ("wavelength, a dump: against that of the run that wrote it, rel", error("dump", off), 1e-14, "max",
             WHY_WAVE_DUMP),
            ("wavelength: loads in which a stated value is not kept", not_kept, 0, "equal", WHY_WAVE_STATED),
            ("wavelength: loads that differ from that of the derived value", differ, 0, "equal", WHY_WAVE_SAME)):
        good = value == bound if kind == "equal" else value <= bound
        print(f"  {name}: {value:.3e} (check {'==' if kind == 'equal' else '<='} {bound:g})  {'ok' if good else 'FAIL'}")
        record(name, value, bound, kind, good, why)
        ok = ok and good
    print(f"  refused, no wavelength and no FEL element: {'ok' if refused else 'MISSED'}")
    record("refused, no wavelength and no FEL element", None, None, "bool", refused, WHY_WAVE_REFUSED)
    for f in wd.glob("ldwave_*-initial.*.h5"):
        f.unlink()
    return ok and refused


def noise_default(exe, wd):
    """The shot noise of a load whose input file does not state the key."""
    (wd / FILE_LATTICE).write_text((wd / "aramis_1seg.bmad").read_text().replace(", ds_step = 0.045", ""))
    charge = FILE_BUNCH[0] * np.sqrt(2 * np.pi) * FILE_BUNCH[1] / bunchfile.C_LIGHT
    plane = "  beam.a_norm_emit = 4e-7\n  beam.b_norm_emit = 4e-7\n  beam.sig_pz = 8.8e-5\n"
    bunch = plane + f"  beam.sig_z = {FILE_BUNCH[1]:.17e}\n  beam.bunch_charge = {charge:.17e}\n"
    count = "  beam.n_particle = 64\n  beamlet_size = 8\n"
    keep = '  load_mode = "keep"\n  beamlet_size = 8\n  beam.n_particle = 4000\n'

    def load(root, lines, noise=None, seed_power=0, resolved=None):
        """One load. Returns the value of the key in its resolved input file, its mark, whether the
        header says that nothing starts the radiation and the particles, or None when the load was
        refused, and the printout."""
        if resolved is None:
            lines += "" if noise is None else f"  shot_noise = {noise}\n"
            template = FILE_INPUT if seed_power == 0 else FILE_INPUT.replace(
                "seed_power = 0\n", f"seed_power = {seed_power}\n  field.seed_waist_size = 30e-6\n")
            rc, out = run(exe, wd, root, lines, lat=FILE_LATTICE, threads="1", template=template)
        else:
            r = subprocess.run([exe, f"{resolved}.resolved.toml", f'run.out_root="{root}"'], cwd=wd,
                               capture_output=True, text=True, env={"OMP_NUM_THREADS": "1", "PATH": "/usr/bin:/bin"})
            rc, out = r.returncode, r.stdout + r.stderr
        if rc != 0:
            print(f"  {root} exited {rc}: " + " ".join(re.split("ERROR|FATAL", out)[-1].split())[:220])
            return None, out
        m = re.search(r"^shot_noise = (\S+)(.*)$", (wd / f"{root}.resolved.toml").read_text(), re.M)
        return dict(value=m.group(1) == "true", derived="derived" in m.group(2),
                    dark="nothing starts the radiation" in out, particles=particle_bytes(wd, root)), out

    first, _ = load("ldnoise_w", bunch + keep + '  write_openpmd_file = "noise_bunch.h5"\n', "F")
    if first is None:
        print("FAIL: the bunch file was not written")
        return False
    dump = '  beam.file = "ldnoise_w-initial.beam.h5"\n  field.file = "ldnoise_w-initial.wf.h5"\n'
    spacing = tomllib.loads((wd / "ldnoise_w.resolved.toml").read_text())["window"]["n_wavelength"]
    dump += f"  window.n_wavelength = {spacing}\n"
    noisy = dict(sample=(bunch + count, 0), seeded=(bunch + count, 1e3), keep=(bunch + keep, 0),
                 file=(count + '  beam.position_file = "noise_bunch.h5"\n', 0))
    quiet = dict(steady=(plane + count + f"  beam.current = {FILE_BUNCH[0]}\n", 1e3),
                 loud=(bunch + count + "  quiet_start = F\n", 0), dump=(dump, 0))
    jobs = {}
    for key, (lines, power) in {**noisy, **quiet}.items():
        for noise in (None, "F") + (("T",) if key in noisy else ()):
            jobs[key, noise] = lambda key=key, noise=noise, lines=lines, power=power: load(
                f"ldnoise_{key}_{noise or 'u'}", lines, noise, power)
    small = bunch + "  beam.n_particle = 64\n  beamlet_size = 1\n"
    jobs["small", None] = lambda: load("ldnoise_small_u", small)
    jobs["small", "F"] = lambda: load("ldnoise_small_F", small, "F")
    out = dict(zip(jobs, pool.run_all(jobs.values(), threads_per_job=1)))
    got = {k: v[0] for k, v in out.items()}
    again = ("sample", "steady", "loud")
    repeat = dict(zip(again, pool.run_all(
        [lambda k=k: load(f"ldnoise_{k}_r", "", resolved=f"ldnoise_{k}_u")[0] for k in again], threads_per_job=1)))

    def same(a, b):
        return a is not None and b is not None and a["value"] == b["value"] and a["particles"] == b["particles"]

    on = sum(not same(got[k, None], got[k, "T"]) or got[k, None]["derived"] for k in noisy)
    off = sum(not same(got[k, None], got[k, "F"]) or not got[k, None]["derived"] for k in quiet)
    kept = sum(got[k, "F"] is None or got[k, "F"]["value"] or got[k, "F"]["derived"] or got[k, None] is None
               or got[k, "F"]["particles"] == got[k, None]["particles"] for k in noisy)
    differ = sum(not same(repeat[k], got[k, None]) for k in again)
    dark = [got[k] is not None and got[k]["dark"] for k in (
        ("sample", "F"), ("seeded", "F"), ("sample", None), ("loud", None))] == [True, False, False, False]
    text = " ".join(out["small", None][1].split())
    refused = (got["small", None] is None and "beam.shot_noise IS NOT STATED" in text
               and got["small", "F"] is not None)

    ok = True
    for name, value, why in (
            ("shot noise: time-dependent loads that differ from those with true", on, WHY_NOISE_ON),
            ("shot noise: loads without noise that differ from those with false", off, WHY_NOISE_OFF),
            ("shot noise: loads in which a stated false is not kept", kept, WHY_NOISE_KEPT),
            ("shot noise: runs on the resolved input file that differ", differ, WHY_NOISE_REPEAT)):
        print(f"  {name}: {value} (check == 0)  {'ok' if value == 0 else 'FAIL'}")
        record(name, value, 0, "equal", value == 0, why)
        ok = ok and value == 0
    for name, good, why in (
            ("shot noise: a line in the header where nothing starts the radiation", dark, WHY_NOISE_DARK),
            ("refused, a beamlet of one macroparticle under the default noise", refused, WHY_NOISE_BEAMLET)):
        print(f"  {name}: {'ok' if good else 'MISSED'}")
        record(name, None, None, "bool", good, why)
        ok = ok and good
    for f in wd.glob("ldnoise_*-initial.*.h5"):
        f.unlink()
    return ok


def sampling_window(exe, wd):
    """The sampling window of a bunch file whose input file does not state it."""
    (wd / FILE_LATTICE).write_text((wd / "aramis_1seg.bmad").read_text().replace(", ds_step = 0.045", ""))
    current, sig_z = SAMPLING_BUNCH
    charge = current * np.sqrt(2 * np.pi) * sig_z / bunchfile.C_LIGHT

    def load(root, lines, resolved=None):
        """One load. Returns its derived values and its particles, or None when it was refused."""
        if resolved is None:
            rc, out = run(exe, wd, root, lines + "  shot_noise = F\n", lat=FILE_LATTICE, threads="1",
                          template=SAMPLING_INPUT)
        else:
            r = subprocess.run([exe, f"{resolved}.resolved.toml", f'run.out_root="{root}"'], cwd=wd,
                               capture_output=True, text=True, env={"OMP_NUM_THREADS": "1", "PATH": "/usr/bin:/bin"})
            rc, out = r.returncode, r.stdout + r.stderr
        if rc != 0:
            print(f"  {root} exited {rc}: " + " ".join(re.split("ERROR|FATAL", out)[-1].split())[:220])
            return None
        m = re.search(r"^slice_width = (\S+)(.*)$", (wd / f"{root}.resolved.toml").read_text(), re.M)
        with h5py.File(wd / f"{root}.stats.h5") as h:
            spacing = int(h["params/window/n_wavelength"][()]) * LAMBDA0
        return dict(width=float(m.group(1)), text=m.group(1), derived="derived" in m.group(2), spacing=spacing,
                    sparse="sampling window of the bunch" in " ".join(out.split()), particles=particle_bytes(wd, root))

    first = load("ldwin_w", "  beam.a_norm_emit = 4e-7\n  beam.b_norm_emit = 4e-7\n"
                 f"  beam.sig_pz = {SAMPLING_SIG_PZ}\n  beam.sig_z = {sig_z:.17e}\n  beam.bunch_charge = {charge:.17e}\n"
                 '  load_mode = "keep"\n  beamlet_size = 8\n  beam.n_particle = 100000\n'
                 '  write_openpmd_file = "win_gauss.h5"\n')
    if first is None:
        print("FAIL: the bunch file was not written")
        return False
    b = {k: v for k, v in bunchfile.read_bunch(wd / "win_gauss.h5").items() if k != "p0c"}
    thin = {k: v[::20] * (20 if k == "w" else 1) for k, v in b.items()}
    bunchfile.write_bunch(wd / "win_gauss.h5", wd / "win_thin.h5", thin)
    tail = {k: np.copy(v) for k, v in b.items()}
    tail["t"][::5] *= 10
    tail["pz"] *= 1 + SAMPLING_CHIRP * SAMPLING_SIG_PZ * bunchfile.C_LIGHT * tail["t"] / sig_z
    bunchfile.write_bunch(wd / "win_gauss.h5", wd / "win_tail.h5", tail)

    def lines(name, width=None):
        return (f'  beam.position_file = "{name}.h5"\n  beam.n_particle = 2048\n  beamlet_size = 4\n'
                + ("" if width is None else f"  beam.resample.slice_width = {width}\n"))

    got = dict(zip(("gauss", "tail", "thin", "one", "two"), pool.run_all([
        lambda: load("ldwin_gauss", lines("win_gauss")), lambda: load("ldwin_tail", lines("win_tail")),
        lambda: load("ldwin_thin", lines("win_thin")), lambda: load("ldwin_one", lines("win_gauss", 0.01)),
        lambda: load("ldwin_two", lines("win_gauss", 0.02))], threads_per_job=1)))
    if got["gauss"] is None or got["tail"] is None:
        print("FAIL: a bunch file was not loaded")
        return False
    same, *again = pool.run_all([
        lambda: load("ldwin_same", lines("win_gauss", got["gauss"]["text"])),
        lambda: load("ldwin_gauss_r", "", resolved="ldwin_gauss"),
        lambda: load("ldwin_tail_r", "", resolved="ldwin_tail")], threads_per_job=1)

    def core(key, time):
        """The slices of a load within 1.5 rms lengths of the center, with their positions."""
        spacing = got[key]["spacing"]
        sl = beamio.read_slices(wd / f"ldwin_{key}-initial.beam.h5", LAMBDA0, spacing)
        at = -bunchfile.C_LIGHT * time.max() + np.arange(len(sl)) * spacing
        return sl, [(x, p) for x, p in zip(at, sl) if abs(x) < 1.5 * sig_z]

    def emittance(p, x, px):
        c = np.cov(p[x], p[px], aweights=p["weight"], bias=True)
        return np.sqrt(np.linalg.det(c))

    _, slices = core("tail", tail["t"])
    slope = SAMPLING_CHIRP * got["tail"]["spacing"] / sig_z
    chirp = np.mean([p["gamma"].std() / p["gamma"].mean() for _, p in slices])
    chirp = abs(chirp / (SAMPLING_SIG_PZ * np.sqrt(1 + slope**2 / 12)) - 1)
    whole, slices = core("gauss", b["t"])
    emit = abs(np.mean([0.5 * (emittance(p, "x", "px") + emittance(p, "y", "py")) for _, p in slices]) / 4e-7 - 1)
    spread = np.sqrt(np.mean([(bunchfile.C_LIGHT * p["weight"].sum() / got["gauss"]["spacing"]
                               / (current * np.exp(-0.5 * (x / sig_z)**2)) - 1)**2 for x, p in slices]))
    lost = abs(sum(p["weight"].sum() for p in whole) / b["w"].sum() - 1)
    print(f"  the window: {got['gauss']['width']:.3e} of the first file, {got['tail']['width']:.3e} of the second, "
          f"slices of {got['gauss']['spacing']:.3e} m")

    kept = sum(got[k] is None or got[k]["width"] != w or got[k]["derived"] for k, w in (("one", 0.01), ("two", 0.02)))
    kept += same is None or same["derived"] or same["particles"] != got["gauss"]["particles"]
    differ = sum(r is None or r["particles"] != got[k]["particles"] for r, k in zip(again, ("gauss", "tail")))
    sparse = got["thin"] is not None and got["thin"]["sparse"] and not got["gauss"]["sparse"]

    ok = True
    for name, value, bound, kind, why in (
            ("sampling window: the slice energy spread of a bunch with a tail and a chirp, rel", chirp, 0.1, "max",
             WHY_SAMPLING_CHIRP),
            ("sampling window: the slice emittance of a Gaussian bunch, rel", emit, 0.02, "max", WHY_SAMPLING_EMITTANCE),
            ("sampling window: the spread of the slice currents of a Gaussian bunch", spread, 0.03, "max",
             WHY_SAMPLING_CURRENT),
            ("sampling window: the charge of the load against that of the file, rel", lost, 1e-3, "max",
             WHY_SAMPLING_CHARGE),
            ("sampling window: loads in which a stated width is not kept", kept, 0, "equal", WHY_SAMPLING_KEPT),
            ("sampling window: runs on the resolved input file that differ", differ, 0, "equal", WHY_SAMPLING_REPEAT)):
        good = value == bound if kind == "equal" else value <= bound
        shown = value if kind == "equal" else f"{value:.3e}"
        print(f"  {name}: {shown} (check {'==' if kind == 'equal' else '<='} {bound:g})  {'ok' if good else 'FAIL'}")
        record(name, value, bound, kind, good, why)
        ok = ok and good
    print(f"  sampling window: a warning for a sparse file: {'ok' if sparse else 'MISSED'}")
    record("sampling window: a warning where it holds fewer than 1000 particles", None, None, "bool", sparse,
           WHY_SAMPLING_SPARSE)
    for f in wd.glob("ldwin_*-initial.*.h5"):
        f.unlink()
    return ok and sparse


def short_bunch(exe, wd):
    """The spacing derived for a described bunch against the rule, and against that of its file."""

    def bunch(form, length):
        """The description of a bunch, and its length Q c / (sqrt(2 pi) I) in wavelengths."""
        sigma = length / np.sqrt(2 * np.pi) if form == "flat" else length
        shape = (f'  beam.z_distribution = "GRID"\n  beam.z_min = {-length / 2:.17e}\n  beam.z_max = {length / 2:.17e}\n'
                 if form == "flat" else f"  beam.sig_z = {length:.17e}\n")
        charge = SHORT_CURRENT * np.sqrt(2 * np.pi) * sigma / bunchfile.C_LIGHT
        return plane + shape + f"  beam.bunch_charge = {charge:.17e}\n", sigma / LAMBDA0

    def load(root, lines, pextra=""):
        """The derived spacing of one load, and that of its cooperation length, or None when refused."""
        rc, out = run(exe, wd, root, lines, pextra=pextra, lat=FILE_LATTICE, threads="1", template=FILE_INPUT)
        for f in wd.glob(f"{root}-initial.*.h5"):
            f.unlink()
        if rc != 0:
            print(f"  {root} exited {rc}: " + " ".join(out.split("ERROR")[-1].split())[:200])
            return None
        with h5py.File(wd / f"{root}.stats.h5") as h:
            return int(h["params/window/n_wavelength"][()]), 1 / (4 * np.pi * float(h["setup/rho_1d"][()]))

    (wd / FILE_LATTICE).write_text((wd / "aramis_1seg.bmad").read_text().replace(", ds_step = 0.045", ""))
    plane = "  beam.a_norm_emit = 4e-7\n  beam.b_norm_emit = 4e-7\n  beam.sig_pz = 8.8e-5\n"
    sample = "  beam.n_particle = 64\n  beamlet_size = 8\n  shot_noise = F\n"
    keep = '  load_mode = "keep"\n  beamlet_size = 8\n  shot_noise = F\n'
    current = plane + sample + f"  beam.current = {SHORT_CURRENT}\n"
    bunches = [("gauss", v) for v in SHORT_GAUSS] + [("flat", v) for v in SHORT_FLAT]
    short, flat, long = bunches[1], bunches[4], bunches[3]
    name = lambda b: f"{b[0]}{b[1] * 1e9:g}"  # noqa: E731

    # The described bunches, and the files that the keep load writes of the two Gaussian ones. The
    # file of the flat bunch has the particles of the short one at times that are uniform over its length.

    jobs = {b: (lambda b=b: load(f"ldshort_{name(b)}", bunch(*b)[0] + sample)) for b in bunches}
    jobs["keep"] = lambda: load("ldshort_keep", bunch(*short)[0] + keep + "  beam.n_particle = 4096\n")
    jobs["electrons"] = lambda: load("ldshort_electrons", bunch(*short)[0] + '  load_mode = "electrons"\n')
    jobs["sig_z"] = lambda: load("ldshort_sig_z", current + f"  beam.sig_z = {short[1]}\n")
    jobs["window"] = lambda: load("ldshort_window", current, pextra="  window.n_slice = 64\n")
    for b, n in ((short, 20), (flat, 38)):
        jobs["stated", b] = lambda b=b, n=n: load(f"ldshort_{name(b)}_s", bunch(*b)[0] + sample,
                                                  pextra=f"  window.n_wavelength = {n}\n")
    for b in (short, long):
        jobs["write", b] = lambda b=b: load(f"ldshort_{name(b)}_w", bunch(*b)[0] + keep +
                                            f'  beam.n_particle = 100000\n  write_openpmd_file = "short_{name(b)}.h5"\n')
    got = dict(zip(jobs, pool.run_all(jobs.values(), threads_per_job=1)))
    if got["write", short] is None or got["write", long] is None:
        print("FAIL: a bunch file was not written")
        return False
    of_flat = bunchfile.read_bunch(wd / f"short_{name(short)}.h5")
    count = len(of_flat["t"])
    of_flat["t"] = ((np.random.default_rng(1).permutation(count) + 0.5) / count - 0.5) * flat[1] / bunchfile.C_LIGHT
    of_flat["w"] = np.full(count, SHORT_CURRENT * flat[1] / bunchfile.C_LIGHT / count)
    bunchfile.write_bunch(wd / f"short_{name(short)}.h5", wd / f"short_{name(flat)}.h5",
                          {k: v for k, v in of_flat.items() if k != "p0c"})
    files = dict(zip((short, flat, long), pool.run_all(
        [lambda b=b: load(f"ldshort_{name(b)}_f", sample + f'  beam.position_file = "short_{name(b)}.h5"\n')
         for b in (short, flat, long)], threads_per_job=1)))

    def rule(key, sigma):
        """The spacing of the rule, with no bound from the length where sigma is None."""
        l_coop = got[key][1]
        return max(1, int(0.25 * min(l_coop, l_coop if sigma is None else sigma) + 1e-9))

    wrong = 0
    for key, b in [(b, b) for b in bunches] + [("keep", short), ("electrons", short), ("sig_z", None), ("window", None)]:
        wrong += got[key] is None or got[key][0] != rule(key, b and bunch(*b)[1])
    apart = max(99 if got[b] is None or files[b] is None else abs(files[b][0] - got[b][0]) for b in (short, flat))
    of_long = 99.0 if got[long] is None or files[long] is None else abs(files[long][0] / got[long][0] - 1)
    kept = sum(got["stated", b] is None or got["stated", b][0] != n for b, n in ((short, 20), (flat, 38)))
    print("  spacing: " + ", ".join(f"{k if isinstance(k, str) else name(k)} {g and g[0]}" for k, g in got.items()
                                    if k[0] not in ("stated", "write"))
          + "; of the files: " + ", ".join(f"{name(b)} {g and g[0]}" for b, g in files.items()))

    ok = True
    for label, value, bound, kind, why in (
            ("short bunch: the derived spacing against that of its bunch file, wavelengths", apart, 1, "max",
             WHY_SHORT_FILE),
            ("bunch of two cooperation lengths: the derived spacing against that of its bunch file, rel", of_long, 0.07,
             "max", WHY_SHORT_LONG),
            ("described bunches: loads whose derived spacing is not that of the rule", wrong, 0, "equal", WHY_SHORT_RULE),
            ("short bunch: loads in which a stated spacing is not kept", kept, 0, "equal", WHY_SHORT_STATED)):
        good = value == bound if kind == "equal" else value <= bound
        print(f"  {label}: {value:.3g} (check {'==' if kind == 'equal' else '<='} {bound:g})  {'ok' if good else 'FAIL'}")
        record(label, value, bound, kind, good, why)
        ok = ok and good
    return ok


def seed_waist(exe, wd):
    """The waist of a seed whose input file states none, against the rule."""
    one = (wd / "aramis_1seg.bmad").read_text().replace(", ds_step = 0.045", "")
    (wd / FILE_LATTICE).write_text(one)
    (wd / WAVE_NO_FEL).write_text(one.replace("&\n     fel_method = averaged", "&\n     fel_method = off"))

    def load(root, beam, lat=FILE_LATTICE, lam=LAMBDA0, stated=None, pextra="", keep=False):
        """One load. Returns the waist, its mark, the size of the beam, rho and the power of the
        field, or None when the load was refused, and the printout. The field's keys follow the beam's."""
        waist = "" if stated is None else f"  field.seed_waist_size = {stated!r}\n"
        lines = beam + f"  field.lambda0 = {lam!r}\n  field.seed_power = {SEED_POWER!r}\n" + waist
        rc, out = run(exe, wd, root, lines, pextra=pextra, lat=lat, threads="1", template=SEED_INPUT)
        if rc != 0:
            print(f"  {root} exited {rc}: " + " ".join(re.split("ERROR|FATAL", out)[-1].split())[:220])
            return None, out
        m = re.search(r"^seed_waist_size = (\S+)(.*)$", (wd / f"{root}.resolved.toml").read_text(), re.M)
        s = scalars(wd / f"{root}.stats.h5", "setup")
        power = None
        if keep:
            f = read_field(wd / f"{root}-initial.wf.h5")
            power = float(np.sum(np.abs(f["u"]) ** 2)) * f["dx"] * f["dy"] / (2 * Z0)
        for h5 in wd.glob(f"{root}-initial.*.h5"):
            h5.unlink()
        return dict(waist=float(m.group(1)), derived="derived" in m.group(2), sigma=s["beam_size"],
                    rho=s["rho_1d"], power=power), out

    def beam(current, sig_pz, emit):
        return (f"  beam.a_norm_emit = {emit!r}\n  beam.b_norm_emit = {emit!r}\n  beam.sig_pz = {sig_pz!r}\n"
                + (f"  beam.current = {current!r}\n" if current else "")
                + "  beam.n_particle = 64\n  beamlet_size = 8\n")

    charge = FILE_BUNCH[0] * np.sqrt(2 * np.pi) * FILE_BUNCH[1] / bunchfile.C_LIGHT
    bunch = f"  beam.sig_z = {FILE_BUNCH[1]:.17e}\n  beam.bunch_charge = {charge:.17e}\n"
    plane = "  beam.a_norm_emit = 4e-7\n  beam.b_norm_emit = 4e-7\n  beam.sig_pz = 8.8e-5\n"
    sample = "  beam.n_particle = 64\n  beamlet_size = 8\n  shot_noise = F\n"
    of_file = sample + '  beam.position_file = "seed_bunch.h5"\n'
    initial = "  run.write_initial = T\n"
    no_gain = dict(beam=beam(3000.0, 8.8e-5, 4e-7), lat=WAVE_NO_FEL, pextra="  run.reference_run = T\n")

    # The bunch file is written with a stated waist, so that it exists whatever the others do.
    first, _ = load("ldseed_w", plane + bunch + '  load_mode = "keep"\n  beamlet_size = 8\n  shot_noise = F\n'
                    '  beam.n_particle = 100000\n  write_openpmd_file = "seed_bunch.h5"\n', stated=SEED_STATED)
    if first is None:
        print("FAIL: the bunch file was not written")
        return False
    jobs = {"described": lambda: load("ldseed_described", plane + bunch + sample),
            "file": lambda: load("ldseed_file", of_file),
            "file_s": lambda: load("ldseed_file_s", of_file, stated=SEED_STATED),
            "none": lambda: load("ldseed_none", **no_gain),
            "none_s": lambda: load("ldseed_none_s", **no_gain, stated=SEED_STATED)}
    for name, (lat, lam, _, *of_beam) in SEED_LINES.items():
        jobs[name] = lambda n=name, lat=lat, lam=lam, b=of_beam: load(f"ldseed_{n}", beam(*b), lat, lam,
                                                                      pextra=initial, keep=True)
        jobs[name + "_s"] = lambda n=name, lat=lat, lam=lam, b=of_beam: load(f"ldseed_{n}_s", beam(*b), lat, lam,
                                                                             stated=SEED_STATED)
    done = dict(zip(jobs, pool.run_all(jobs.values(), threads_per_job=1)))
    got = {k: v[0] for k, v in done.items()}

    def apart(name):
        """The derived waist of a line over that of the rule, less 1."""
        g, (_, lam, period, *_) = got[name], SEED_LINES[name]
        if g is None or not g["derived"]:
            return 99.0
        return abs(g["waist"] / np.sqrt(g["sigma"] / np.pi * np.sqrt(lam * period / g["rho"])) - 1)

    rule = max(apart(n) for n in SEED_LINES)
    file = 99.0 if got["file"] is None or got["described"] is None else abs(got["file"]["waist"] /
                                                                             got["described"]["waist"] - 1)
    kept = sum(g is None or g["derived"] or g["waist"] != SEED_STATED
               for g in (got["file_s"], *(got[n + "_s"] for n in SEED_LINES)))
    power = max(99.0 if got[n] is None else abs(got[n]["power"] / SEED_POWER - 1) for n in SEED_LINES)
    text = " ".join(done["none"][1].split())
    refused = got["none"] is None and "FIELD.SEED_WAIST_SIZE" in text and "THE PIERCE PARAMETER" in text
    for name, g in got.items():
        if g is not None:
            print(f"  {name}: waist {g['waist']:.4e} m, {'derived' if g['derived'] else 'stated'}, beam size {g['sigma']:.4e} m")

    ok = True
    for label, value, bound, kind, why in (
            ("seed waist: the derived waist against the rule, rel", rule, 1e-12, "max", WHY_SEED_RULE),
            ("seed waist: the derived waist of a bunch file against that of its description, rel", file, 0.05, "max",
             WHY_SEED_FILE),
            ("seed waist: loads in which a stated waist is not kept", kept, 0, "equal", WHY_SEED_STATED),
            ("seed waist: the power of the seed on the derived grid, rel", power, 1e-6, "max", WHY_SEED_POWER)):
        good = value == bound if kind == "equal" else value <= bound
        print(f"  {label}: {value:.3g} (check {'==' if kind == 'equal' else '<='} {bound:g})  {'ok' if good else 'FAIL'}")
        record(label, value, bound, kind, good, why)
        ok = ok and good
    good = refused and got["none_s"] is not None
    label = "seed waist: a line with no gain is refused with the reason"
    print(f"  {label}: {'ok' if good else 'FAIL'}")
    record(label, None, None, "bool", good, WHY_SEED_REFUSED)
    return ok and good


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--exe", required=True)
    p.add_argument("--workdir", required=True)
    a = p.parse_args()
    wd = pathlib.Path(a.workdir).resolve()
    exe = str(pathlib.Path(a.exe).resolve())

    purpose(PURPOSE)
    with group("keep", "The keep load", KEEP_PURPOSE):
        ok = keep_exactness(exe, wd)
    with group("refusals", "The loads that are refused", REFUSALS_PURPOSE):
        ok = refusals(exe, wd) and ok
    with group("in-cone", "The start-up power inside the cone", INCONE_PURPOSE):
        ok = incone(exe, wd) and ok
    with group("steady-state", "A steady state stated by its current", STEADY_PURPOSE):
        ok = steady_state(exe, wd) and ok
    with group("derived-grid", "The transverse grid derived from the beam", GRID_PURPOSE):
        ok = derived_grid(exe, wd) and ok
    with group("flat-bunch", "The charge of a flat bunch", FLAT_PURPOSE):
        ok = flat_bunch(exe, wd) and ok
    with group("bunch-file", "The parameters derived for a bunch file", FILE_PURPOSE):
        ok = bunch_file(exe, wd) and ok
    with group("wavelength", "The wavelength derived where the input file states none", WAVELENGTH_PURPOSE):
        ok = wavelength(exe, wd) and ok
    with group("noise-default", "The shot noise where the input file does not state it", NOISE_PURPOSE):
        ok = noise_default(exe, wd) and ok
    with group("sampling-window", "The sampling window of a bunch file", SAMPLING_PURPOSE):
        ok = sampling_window(exe, wd) and ok
    with group("short-bunch", "The slice spacing of a described bunch", SHORT_PURPOSE):
        ok = short_bunch(exe, wd) and ok
    with group("seed-waist", "The waist of a seed where the input file states none", SEED_PURPOSE):
        ok = seed_waist(exe, wd) and ok
    with group("time-axis", "The direction of a bunch file in the window", AXIS_PURPOSE):
        ok = time_axis(exe, wd) and ok
    print("  load-path checks: PASS" if ok else "  load-path checks: FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
