#!/usr/bin/env python3
"""
Statistical check of the weighted shot-noise loader against the closed form of its kick.

Genesis cannot represent nonuniform weights, so there is no reference to compare to.

Physics under test: after quiet loading plus Fawley-style noise, a beamlet standing for
N real electrons has <|b(h)|^2> = R_h(N)/N at every imposed harmonic, where R_h is the
ratio shot_noise_ratio.py computes and docs/shot-noise.md derives for the kick the input
file names, beam.shot_noise_method. Under the first-order kick R_h is 1 - 2/N to first
order and goes to 1 as N grows. A slice's <|b(h)|^2> * N_lambda is then the
charge-weighted mean of R_h over its beamlets, N_lambda the slice's real electron count.
This holds for uniform and for nonuniform per-particle weights.

Method: run lucifer with load_only = T over many seeds, in both weight modes. The modes
are uniform, and gen_test_weights = T, which alternates beamlet weights of 0.25x and
1.75x at constant charge. Each .beam.h5 gives the charge-weighted |b(h)|^2 per slice for
the imposed harmonics, and the expected value from the weights it carries, over 256 slices. The scaled
mean m = <|b(h)|^2 * N_lambda> is tested against the mean expected value r. b is a sum
of many independent beamlet contributions, so |b|^2*N_lambda is exponential with mean r
to excellent approximation, and the mean over n samples has sigma = r/sqrt(n). The check
is |m - r| < 5 r/sqrt(n) per weight mode, plus a looser per-harmonic check on n/3 samples.

The bunch charge is set so that a beamlet holds about 146, 50, 18 and 4 electrons, where
the fundamental's ratio is 0.98, 0.95, 0.87 and 0.56. A last charge leaves a quarter of an
electron to a beamlet. The loader then draws the kick for one electron and warns, and
the ratio is a quarter of the ratio at one electron, 0.040 at the fundamental. These
loads set beam.beamlet_min_electrons = 0, which gives every slice the same beamlets, so
that the count a beamlet holds is the one stated, and the first-order kick. The level
the loader records for each load, setup/shot_noise_ratio of the stats file, which
fel_shot_ratio computes, is held to shot_noise_ratio.py's to the four decimals that the
report of the load prints.

A Gaussian bunch is then loaded with the key at its default and at 18 electrons. Its
peak slice holds 50 electrons a beamlet and its last slices two electrons in all, so
the slices away from the peak are loaded with fewer beamlets. Each such slice must
carry the charge it carries with the key at 0, must have the beamlets
min(n_particle/beamlet_size, max(1, floor(N/n_min))) for its N electrons, and its
statistic must agree with the closed form for the beamlets it has. The mean is held
within five standard deviations of the mean, taken from the samples, since a slice of
one beamlet is not a sum of many. A uniform load at 146 electrons a beamlet, where no
slice has fewer, must be the same bits with the key at its default as with the key at 0.

The weight load, beam.shot_noise_method = "weight", counts a whole number of electrons
into every macroparticle and moves no phase. It runs at 146, 18, 4 and 1 electrons a
beamlet and at a quarter of an electron, and its statistic is held at harmonics 1 to 7 to
the bunch's electrons over their nearest whole number, which is 1 to a part in 1e4 here.
The loaded charge is held to the input file's to rounding, every weight to a whole number
of the counted electron's charge, and the variance of the slices' counts to the binomial
variance within five standard deviations. A Gaussian bunch whose last slices hold a
hundredth of an electron is loaded the same way: the charge is held, the slices that drew
no electron have no particles, and the statistic of the others is held to 1. In the keep
mode every particle must be present at the charge the kick load gives it.

With beam.beamlet_size unset the loader derives it from the harmonics carried, twice the
highest plus 2 or the smallest divisor of the slice's macroparticles at or above that. The
stats file must record the size, every slice must be loaded in beamlets of it, and the weight
load's statistic is held to 1 at every carried harmonic within five standard deviations. A
size set at twice the highest harmonic must be refused with the size that is accepted,
and that size must load.

With beam.n_particle unset the loader derives it, 512 beamlets of the derived size: 2048
macroparticles for the fundamental alone and 4096 with the third harmonic. The stats file
must state the count and every slice must hold it. A set count must be loaded as set.

A slice of several wavelengths is loaded over all its periods. A Gaussian bunch with
slices of 3 and of 12 wavelengths is loaded under the weight load, the first-order kick
and no noise, and every slice's sum of w exp(-i (m/n) theta) is taken at the m that are
not multiples of n, the slice's wavelengths: the wavenumbers at which a load that stood
its particles in one period had lines. With no noise the sum over the slice's charge is
held to rounding. Under the weight load its square over the slice's electrons is held to
1 within five standard deviations. The charge in each period of a slice is held to the
binomial spread at the load. In the dump at the end of a tracked segment, with migration
off and on, it is held to be no wider than that of the slice's macroparticles placed at
random.

The same statistic then runs on the loads that do not draw their own beamlets
(manual sec-noise):
- load_mode = "keep" from a generated bunch, where the loader makes the beamlets.
- A bunch of copies made outside the loader and loaded without the quiet start. The
  noise goes on the particles sharing their transverse coordinates.
- The same copies with their coordinates jittered so none coincide. The noise goes on
  the occupants of each deposit cell.
The loader's message must name the grouping it used.

Last, the stats file's mode split, the power within split_angle of the axis, is checked
against the same quantity taken from a field dump to 1e-6.

Usage: check_shot_noise.py --exe <lucifer> --workdir <dir> [--seeds N] [--lat <bmad file>]
Exit 0 only if every check passes.
"""

from __future__ import annotations

import argparse
import pathlib
import re
import subprocess
import sys

import h5py
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import fieldio  # noqa: E402

import lucifer.beam as beamio
import bunchfile
import shot_noise_ratio
from checkrec import group, purpose, record
from lucifer.flat import to_toml
from lucifer.stats import scalars
to_groups = to_toml

E_CHARGE = 1.602176634e-19

# The loads below share these. The cell rule reads the grid.
BEAMLET_SIZE = 8
GRID_N_PTS = 32
GRID_HALF_WIDTH = 2e-4

# The generated load: a uniform bunch over N_SLICE slices of N_PARTICLE / BEAMLET_SIZE
# beamlets. The slice count sets the samples a seed gives, 256 slices and 15 seeds a
# bound of 4.7% of the closed form over the three harmonics.
N_SLICE = 256
N_PARTICLE = 1024

# The electrons a beamlet holds in each scan of the generated load, the first the level
# every other load here is run at. The last is under one electron.
ELECTRONS = 146.4
SCAN = (ELECTRONS, 50.0, 18.0, 4.0, 0.25)

# The loader's own statement of its level at the fundamental, from fel_shot_ratio, and
# the worst difference from shot_noise_ratio.py over the scans of the first-order kick.
# The level is setup/shot_noise_ratio of the stats file.
stated_worst = {"first_order": 0.0}

# The electrons a beamlet holds in each scan of the weight load, and the harmonics its
# statistic is held at: every harmonic below the beamlet size.
WEIGHT_SCAN = (ELECTRONS, 18.0, 4.0, 1.0, 0.25)
WEIGHT_HARMONICS = tuple(range(1, BEAMLET_SIZE))

# The window the input file below states. A dump carries the slice partition and not the
# radiation it was sliced on, so the reader is told.
LAMBDA0 = 1e-10
SPACING = 3 * LAMBDA0

# The paragraphs and the statements that the levels page prints for this section, one name for each
# text. Rows that differ in a harmonic, a number of electrons or a seed share one statement.
PURPOSE = (
    'The section compares the noise of a loaded beam with the closed forms of the first-order kick '
    '([](#shot-kick)) and of the weight load ([](#shot-weight)). The statistic is '
    '$\\langle |b_h|^2 \\rangle N_\\lambda$, where $b_h$ is the bunching of a slice at harmonic $h$ and '
    '$N_\\lambda$ is the number of electrons of the slice, and the shot noise of a real beam gives 1. '
    'The runs are at a radiation wavelength of 0.1 nm and without the source filter. Apart from three '
    'tracked runs they set `run.load_only` and stop when the beam is loaded, and a statistic is a mean '
    'over the slices of the window and over the loads of several values of `run.ran_seed`. Where a '
    'part does not state otherwise, the window is 256 slices of 3 wavelengths and a slice is given '
    '1024 macroparticles in beamlets of 8. No run of Genesis4 is involved. The script is '
    '`tests/scripts/check_shot_noise.py`.')
GROUP_KICK = (
    'The loads of this part are under the first-order kick, `beam.shot_noise_method = "first_order"`, '
    'whose noise power is the fraction $R_h(N)$ of the shot-noise power for a beamlet of $N$ '
    'electrons ([](#eq-shot-rh)). The bunch is uniform over the window, every slice has 128 beamlets '
    '(`beam.beamlet_min_electrons = 0`), and the bunch charge is set so that a beamlet represents '
    '146.4, 50, 18, 4 or 0.25 electrons. Each charge is loaded with 15 seeds with equal weights, and '
    'again with the weights of alternate beamlets multiplied by 0.25 and by 1.75 at the same charge. '
    'The statistic is taken at harmonics 1 to 3, which are the harmonics that the kick of a beamlet '
    'of 8 imposes.')
WHY_KICK = (
    'The value is the mean of $|b_h|^2 N_\\lambda$ over the slices and the seeds, at the harmonic '
    'named or at harmonics 1 to 3 together where the row names none, taken from the weights and the '
    'phases of the particle dump. It is compared with the mean of the closed form of each slice, the '
    'charge-weighted mean of $R_h$ over its beamlets ([](#eq-shot-slice)), where $R_h(N) = N R_h(1)$ '
    'for a beamlet of less than one electron ([](#eq-shot-clamp)). The statistic of a slice is '
    'exponentially distributed, so that the bound is five standard errors of the mean, the closed '
    'form divided by the square root of the number of samples.')
WHY_KICK_WARNS = (
    'The row is true when the printout of at least one of the loads contains the warning `noise group '
    'of less than one real electron`, which the report of the load issues for the slices of one '
    'electron or more that have a beamlet of less than one electron ([](#shot-clamp)). The row is '
    'recorded for the charge at which a beamlet represents 0.25 electrons.')
WHY_KICK_STATED = (
    'The value is the largest difference, over every load of this part, between the level that the '
    'loader records as `setup/shot_noise_ratio` in the stats file and the mean over the slices of the '
    'closed form at the fundamental, which `tests/scripts/shot_noise_ratio.py` evaluates from the '
    'weights of the particle dump. The loader evaluates the same closed form in `fel_shot_ratio`. The '
    'bound is one unit of the fourth decimal place, the precision with which the report of the load '
    'prints the level.')
GROUP_WEIGHT = (
    'The loads of this part are under the weight load, `beam.shot_noise_method = "weight"`, which '
    'leaves the phases of the quiet load unchanged and assigns a whole number of electrons to every '
    'macroparticle ([](#shot-weight)). A bunch of charge $Q$ is represented by $n$ electrons of '
    'charge $Q/n$, where $n$ is the whole number nearest to $Q/e$, and the noise power is the '
    'fraction $R = (Q/e)/n$ of the shot-noise power at every harmonic below the beamlet size '
    '([](#eq-shot-weight-ratio)). A bunch that is uniform over the window, with 128 beamlets in every '
    'slice, is loaded with 15 seeds at 146.4, 18, 4, 1 and 0.25 electrons per beamlet. A Gaussian '
    'bunch whose last slices hold a hundredth of an electron is then loaded, and a bunch of 2048 '
    'particles in the keep mode. The statistic is taken at harmonics 1 to 7 with the charge that the '
    'slice was loaded with. The charge of one counted electron is the total charge of the particle '
    'dump divided by the whole number nearest to its number of electrons.')
WHY_WEIGHT = (
    'The value is the mean of $|b_h|^2 N_\\lambda$ over the slices and the seeds, at the harmonic '
    'named or at harmonics 1 to 7 together where the row names none, compared with $R = (Q/e)/n$ of '
    '[](#eq-shot-weight-ratio). The bound is five standard errors of the mean of exponentially '
    'distributed samples, $R$ divided by the square root of their number.')
WHY_WEIGHT_VARIANCE = (
    'The value is the mean square deviation of the numbers of electrons of the slices from their '
    'mean, $n/256$, divided by the binomial variance $n\\,p\\,(1 - p)$ with $p = 1/256$, over the '
    'slices of every seed. Each of the $n$ electrons of the bunch is assigned to a slice '
    'independently of the others, so that the ratio is 1. The bound is five standard errors of a '
    'variance estimated from $m$ samples of a normal variable, $5\\sqrt{2/m}$.')
WHY_WEIGHT_CHARGE = (
    'The value is the largest relative difference, over every load of the uniform bunch, between the '
    'total charge of the particle dump and `beam.bunch_charge`. Each of the $n$ electrons carries the '
    'charge $Q/n$, so that the charge of the load is $Q$, and the bound is a floor of rounding.')
WHY_WEIGHT_STATED = (
    'The value is the largest difference, over every load of the uniform bunch, between the level '
    'that the loader records as `setup/shot_noise_ratio` in the stats file and $R = (Q/e)/n$. The '
    'bound is one unit of the fourth decimal place, the precision with which the report of the load '
    'prints the level.')
WHY_WEIGHT_WHOLE = (
    'The row is true when, in every load of the uniform bunch, every weight is a whole multiple of '
    'the charge of one counted electron to within $10^{-6}$ of that charge, and the number of '
    'macroparticles in every slice with charge is a multiple of 8. A beamlet in which no '
    'macroparticle receives an electron is not loaded, and a macroparticle without an electron in a '
    'beamlet that is loaded is kept at zero weight, so that a slice consists of complete beamlets.')
WHY_GAUSS = (
    'A Gaussian bunch in a window of eight standard deviations is loaded with 15 seeds, with a charge '
    'at which the peak slice holds 32 electrons and the last slices a hundredth of an electron. The '
    'value is the mean of $|b_h|^2 N_\\lambda$ over harmonics 1 to 7, the seeds and the slices that '
    'have particles, compared with 1, which [](#eq-shot-multinomial) gives for a slice of any charge. '
    'The statistic of a slice of few electrons is not exponentially distributed, so that the bound is '
    'five standard errors of the mean, taken from the standard deviation of the samples.')
WHY_GAUSS_EMPTY = (
    'The row is true when, over the loads of the Gaussian bunch, at least one slice received no '
    'electron, a slice has no particles if and only if it has no charge, every weight is a whole '
    'multiple of the charge of one counted electron, and every slice with charge consists of complete '
    'beamlets of 8.')
WHY_GAUSS_WHOLE = (
    'The value is the largest distance, over the loads of the Gaussian bunch, of the sum of the '
    'numbers of electrons of the slices from a whole number. The number of electrons of a slice is '
    'its charge divided by the charge of one counted electron.')
WHY_KEPT = (
    'A bunch of 2048 particles of 146.4 electrons each is loaded in the keep mode with 5 seeds, where '
    'a beamlet is one particle of the bunch and its 7 copies. The value is the mean of $|b_h|^2 '
    'N_\\lambda$ over the slices, the seeds and harmonics 1 to 7, compared with 1, which the number of '
    'electrons chosen by [](#eq-shot-kept) gives for a particle of one electron or more. The bound is '
    'five standard errors of the mean of exponentially distributed samples, the reciprocal of the '
    'square root of their number.')
WHY_KEPT_CHARGE = (
    'The value is the largest relative difference between the charge of a beamlet under the weight '
    'load and the charge of the same beamlet under the first-order kick, over the keep-mode loads of '
    'the same bunch and seeds. The verdict requires in addition that every slice have the same number '
    'of macroparticles in the two loads. In the keep mode every particle of the bunch retains its own '
    'charge under either method, and the bound is a floor of rounding.')
GROUP_FILL = (
    'A slice of $n$ wavelengths is loaded over all of its periods ([](#sec-quiet)). A Gaussian bunch '
    'in a window of eight standard deviations, with 50 electrons per beamlet in its peak slice, is '
    'loaded in 256 slices of 3 and of 12 wavelengths under the weight load with 5 seeds, and under '
    'the first-order kick and without noise with 2 seeds each. For each slice the sum $\\sum_j '
    'w_j\\,e^{-i(m/n)\\theta_j}$ over its macroparticles, of weights $w_j$ and phases $\\theta_j$, is '
    'taken at the orders $m$ below $2n$ that are not multiples of $n$. These are wavenumbers between '
    'the harmonics, at which a load that places the particles of a slice in one period has lines. One '
    'load of the weight load in slices of 3 wavelengths is then tracked through one undulator '
    'segment, with the migration off and on.')
WHY_FILL_WEIGHT = (
    'The value is the mean, over the orders, the slices and the seeds of the weight load, of the '
    'squared magnitude of the sum divided by the product of the charge of the slice and the charge of '
    'one counted electron, which is the noise power at that wavenumber over the shot-noise power. It '
    'is compared with 1, which [](#eq-shot-multinomial) gives at a wavenumber where the quiet load '
    'has no bunching. The bound is five standard errors of the mean, taken from the standard '
    'deviation of the samples.')
WHY_FILL_SPREAD = (
    'The value is the mean, over the periods of the slices of $8n$ electrons or more, of the squared '
    'deviation of the number of electrons in a period from the number in the slice divided by $n$, '
    'over the binomial variance $N_\\lambda\\,(1/n)(1 - 1/n)$. The electrons of a slice are assigned to '
    'its macroparticles independently, so that the ratio is 1. The bound is five standard errors of a '
    'variance estimated from $m$ samples of a normal variable, $5\\sqrt{2/m}$.')
WHY_FILL_KICK = (
    'The value is the noise power over the shot-noise power at the orders that are not harmonics, '
    'formed as for the weight load, under the first-order kick, which imposes the noise at the '
    'harmonics that it kicks. The row records the level between the harmonics and does not judge it: '
    'the bound of zero is satisfied by every value.')
WHY_FILL_QUIET = (
    'The value is the largest magnitude of the sum divided by the charge of the slice, over the '
    'orders, the slices and the seeds of the load without noise (`beam.shot_noise = false`). The '
    'macroparticles of a quiet slice lie on one uniform grid over the slice, so that the sum '
    'vanishes, and the bound is a floor of rounding.')
WHY_FILL_TRACKED = (
    'The particle dump at the end of the tracked run is read, with `run.migrate` off or on as the row '
    'names. The value is the mean, over the periods of the slices of 24 electrons or more, of the '
    'squared deviation of the charge of a period from a third of that of the slice, over the variance '
    'of the same macroparticles placed in the periods at random. The particles have slipped by a '
    'fraction of a period, so that the number in a period is no longer binomial in the electrons, and '
    'the bound is on one side: $1 + 5\\sqrt{2/m}$ for $m$ periods, which is five standard errors of an '
    'estimated variance above 1.')
GROUP_FEWER = (
    'Under the first-order kick the sample mode loads a slice of $N_\\lambda$ electrons with the '
    'number of beamlets of [](#eq-shot-fewer), so that no beamlet of a slice of $N_{\\min}$ electrons '
    'or more represents fewer than $N_{\\min}$ electrons, where $N_{\\min}$ is '
    '`beam.beamlet_min_electrons`. A Gaussian bunch in a window of eight standard deviations, with 50 '
    'electrons per beamlet in its peak slice at 128 beamlets and two electrons in each of its last '
    'slices, is loaded with 15 seeds with the key at its default of 1 and with the key at 18. Each '
    'load is compared with the load of the same seed with the key at 0, in which every slice has 128 '
    'beamlets.')
WHY_FEWER_CHARGE = (
    'The row is true when, in every seed, the charge of every slice differs from the charge of the '
    'same slice in the load with the key at 0 by less than $10^{-12}$ of that charge. The rule '
    'changes the number of beamlets of a slice and leaves its charge unchanged, so that the limit is '
    'a floor of rounding.')
WHY_FEWER_COUNT = (
    'The row is true when every slice has $\\min(n_p/M, \\max(1, \\lfloor N_\\lambda/N_{\\min} '
    '\\rfloor))$ beamlets ([](#eq-shot-fewer)), where $N_\\lambda$ is taken from the load with the '
    'key at 0 and $n_p/M$ is 128. A slice whose $N_\\lambda/N_{\\min}$ lies within a relative '
    '$10^{-9}$ of a whole number is exempt, since rounding decides the integer part there.')
WHY_FEWER_FLOOR = (
    'The row is true when, in every slice of $N_{\\min}$ electrons or more, the electrons of the slice '
    'divided by its number of beamlets are not fewer than $N_{\\min}$, to a relative $10^{-12}$.')
WHY_FEWER_STATED = (
    'The row is true when `setup/n_slice_fewer_beamlets` of the stats file equals, in every seed, the '
    'number of slices of the particle dump that have fewer than 128 beamlets.')
WHY_FEWER = (
    'The slices are divided into three classes: those of fewer than $N_{\\min}$ electrons, which have '
    'one beamlet, the others that have fewer than 128 beamlets, and those that have 128. The value is '
    'the mean of $|b_h|^2 N_\\lambda$ over harmonics 1 to 3, the seeds and the slices of the class '
    'named, compared with the mean of the closed form [](#eq-shot-slice) for the number of beamlets '
    'that each slice has, all of equal charge. The statistic of a slice of one beamlet or of a few is '
    'not exponentially distributed, so that the bound is five standard errors of the mean, taken from '
    'the standard deviation of the samples.')
GROUP_SIZE = (
    'Where `beam.beamlet_size` is not set, the loader derives the size $M$ from the highest harmonic '
    '$h_{\\max}$ of `field.harmonics`, as $2h_{\\max} + 2$ or as the smallest divisor of the number of '
    'macroparticles in a slice that is not less than it ([](#eq-shot-size)). A uniform bunch of 18 '
    'electrons per beamlet is loaded under the weight load with 3 seeds, for four combinations of the '
    'harmonics and the number of macroparticles. A size that the input file sets at $2h_{\\max}$ must '
    'be refused, and the size $2h_{\\max} + 1$ must be accepted.')
WHY_SIZE_DERIVED = (
    'The row is true when, in every seed, the stats file gives `derived` as the origin of '
    '`beam.beamlet_size` and the size named as `setup/beamlet_size`, and the number of macroparticles '
    'in every slice of the particle dump is a multiple of that size. The size named is that of '
    '[](#eq-shot-size) for the harmonics and the number of macroparticles of the row.')
WHY_SIZE = (
    'The value is the mean of $|b_h|^2 N_\\lambda$ over the slices and the seeds at the harmonic '
    'named, compared with 1, which the weight load gives at every harmonic below the beamlet size '
    '([](#eq-shot-weight)). The bound is five standard errors of the mean of exponentially '
    'distributed samples, the reciprocal of the square root of their number.')
WHY_SIZE_REFUSED = (
    'Two runs set `beam.beamlet_size` with the highest harmonic named, for a number of macroparticles '
    'in a slice that is a multiple of both sizes. The row is true when the run with the size '
    '$2h_{\\max}$ ends with an error whose message contains `SET BEAM.BEAMLET_SIZE TO`, the number '
    '$2h_{\\max} + 1$ and `OR MORE`, and the run with the size $2h_{\\max} + 1$ completes with `input '
    'file` as the origin of the key in the stats file. At the size $2h_{\\max}$ the highest harmonic '
    'coincides with its own image ([](#shot-size)).')
GROUP_COUNT = (
    'Where `beam.n_particle` is not set in the sample mode, the loader gives every slice 512 beamlets '
    'of the derived size ([](#shot-count)). A uniform bunch of 18 electrons per beamlet is loaded '
    'once under the weight load with the fundamental alone and once with the third harmonic, and '
    'twice with the number set in the input file.')
WHY_COUNT_DERIVED = (
    'The row is true when the stats file gives `derived` as the origin of `beam.n_particle`, the '
    'number named as its value, 512 as `setup/beamlets_per_slice` and the derived size as '
    '`setup/beamlet_size`, and every slice of the particle dump holds the number named.')
WHY_COUNT_SET = (
    'The row is true when the origin of `beam.n_particle` in the stats file is not `derived` and '
    'every slice of the particle dump holds the number that the input file sets.')
GROUP_UNREDUCED = (
    'Two pairs of loads under the first-order kick compare `beam.beamlet_min_electrons` at its '
    'default with the key at 0, each pair at one seed. In the first pair the bunch is uniform over '
    'the window at 146.4 electrons per beamlet, so that the rule of [](#eq-shot-fewer) reduces no '
    'slice. In the second pair a bunch of the same charge is uniform over the middle half of the '
    'window, and the slices outside it have no charge.')
WHY_SAME_BITS = (
    'The row is true when the coordinates, the phases and the weights of every slice are equal bit '
    'for bit in the two loads of the bunch that is uniform over the window. A load in which no slice '
    'is reduced is identical to the load with the key at 0 ([](#shot-fewer)).')
WHY_EMPTY = (
    'The row is true when the window has at least one slice without charge, and every such slice has '
    '`beam.n_particle` macroparticles of zero weight with the key at 0 and no particles with the key '
    'at its default.')
WHY_EMPTY_BESIDE = (
    'The row is true when every slice with charge has the same number of macroparticles in the two '
    'loads, and its charge differs between them by less than $10^{-12}$ of that charge.')
GROUP_OTHER = (
    'The shot noise is imposed on groups of particles, which are identified by the first of three '
    'rules that applies and recorded as `setup/noise_groups` in the stats file ([](#pl-groups)). A '
    'bunch of 2048 particles of 146.4 electrons each is loaded in the keep mode under the first-order '
    'kick, once for each rule. The generated bunch is loaded with the quiet start, with 15 seeds. Two '
    'files that `tests/scripts/bunchfile.py` makes from that bunch are loaded without the quiet '
    'start, with 5 seeds each. In the first file every particle is 8 copies at evenly spaced phases '
    'with the same transverse coordinates, and in the second the transverse coordinates of every copy '
    'are displaced by up to 1 pm, so that no two coincide. The statistic is taken at harmonics 1 to '
    '3.')
WHY_OTHER_GROUPS = (
    'The row is true when `setup/noise_groups` of the stats file is the text named, in every seed of '
    'the load named.')
WHY_OTHER_KEEP = (
    'The value is the mean of $|b_h|^2 N_\\lambda$ over the slices and the seeds of the load of the '
    'generated bunch, at the harmonic named or at harmonics 1 to 3 together where the row names none. '
    'It is compared with the mean of the closed form [](#eq-shot-slice), in which a group is one '
    'particle of the bunch and its 7 copies. The bound is five standard errors of the mean of '
    'exponentially distributed samples, the closed form divided by the square root of their number.')
WHY_OTHER_COPIES = (
    'The value is the mean of $|b_h|^2 N_\\lambda$ over the slices and the seeds of the load of the '
    'file of copies, at the harmonic named or at harmonics 1 to 3 together where the row names none. '
    'It is compared with the mean of the closed form [](#eq-shot-slice), in which a group is the 8 '
    'copies of one particle. The bound is five standard errors of the mean of exponentially '
    'distributed samples, the closed form divided by the square root of their number.')
WHY_OTHER_CELLS = (
    'The value is the mean of $|b_h|^2 N_\\lambda$ over the slices and the seeds of the load of the '
    'file of displaced copies, at the harmonic named or at harmonics 1 to 3 together where the row '
    'names none. It is compared with the mean of the closed form [](#eq-shot-slice), in which a group '
    'is the particles of one deposit cell of the field grid and $R_h$ is evaluated for 256 phases and '
    '3 kicked harmonics, which represents a group whose phases are dense. The bound is five standard '
    'errors of the mean of exponentially distributed samples, the closed form divided by the square '
    'root of their number.')
GROUP_SPLIT = (
    'Every record of the stats file that contains the angular moments of the field contains also the '
    'power of each slice within `field/total/split_angle` of the axis, as '
    '`field/total/power_inside_angle`. One run of one undulator segment in the steady state at 3000 '
    'A, with a seed of 5 kW, writes its field at the end (`run.dump_field_at`), and the field file '
    'gives the same power by a second route.')
WHY_SPLIT = (
    'The value is the largest relative difference, over the slices, between the last record of '
    '`field/total/power_inside_angle` and the power within the same angle that the transform of the '
    "field file gives. Parseval's theorem makes the two equal, so that the bound admits rounding "
    'alone.')

NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = {n_particle}
  beam.bunch_charge = {charge:.12e}
  beam.z_distribution = "GRID"
  beam.z_min = {z_min:.6e}
  beam.z_max = {z_max:.6e}
  beam.sig_pz = 8.804506566858e-05
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  seed_power = 0
  grid_n_pts = {grid_n_pts}
  grid_half_width = {grid_half_width}
  beamlet_size = {beamlet_size}
  window_length = {window:.6e}
  n_wavelength = 3
  shot_noise = T
  beam.shot_noise_method = "{kick}"
  beam.beamlet_min_electrons = 0
  gen_test_weights = {testw}
  ran_seed = {seed}
  load_only = T
&end
"""

# The Gaussian bunch: the window is eight sigmas, the peak slice holds PEAK electrons a
# beamlet at the input file's count, and the last slices 3.4e-4 of the peak's charge.
PEAK = 50.0
GAUSS_NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = {n_particle}
  beam.bunch_charge = {charge:.12e}
  beam.sig_z = {sig_z:.12e}
  beam.sig_pz = 8.804506566858e-05
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  seed_power = 0
  grid_n_pts = {grid_n_pts}
  grid_half_width = {grid_half_width}
  beamlet_size = {beamlet_size}
  window_length = {window:.6e}
  n_wavelength = 3
  shot_noise = T
  beam.shot_noise_method = "{kick}"
{limit}  ran_seed = {seed}
  load_only = T
&end
"""


def cell_groups(sl):
    """The deposit cell of every particle, by the loader's own rule (fel_impose_noise)."""
    dx = 2 * GRID_HALF_WIDTH / (GRID_N_PTS - 1)
    ix = np.clip(((sl["x"] + GRID_HALF_WIDTH) / dx).astype(int), 0, GRID_N_PTS - 1)
    iy = np.clip(((sl["y"] + GRID_HALF_WIDTH) / dx).astype(int), 0, GRID_N_PTS - 1)
    return iy * GRID_N_PTS + ix


def b2_samples(dump_file, harmonics, cells=False):
    """Charge-weighted |b(h)|^2 * N_lambda for every slice and harmonic, each with the
    value the closed form expects of that slice.

    The dump is openPMD, so the weights are the ones the loader wrote. Reading the
    weights tests the loader instead of assuming it. A Genesis-format dump carries one
    current per slice and would need the alternating test pattern reconstructed.

    A particle's group holds BEAMLET_SIZE times its weight over e electrons, which is the
    count the loader draws the kick on. With cells set the group is the deposit cell's
    occupants, whose copies stand at many base phases, and the expected value is the
    closed form's for dense phases. The load is under the first-order kick.

    |b(h)| is invariant under a constant shift of theta, which is what a dump's missing
    reference phase amounts to. This statistic is therefore unaffected by it."""
    out, want = [], []
    for sl in beamio.read_slices(dump_file, LAMBDA0, SPACING):
        if sl["n"] == 0:
            continue
        n_lambda = sl["weight"].sum() / E_CHARGE
        w, theta = sl["weight"], sl["theta"]
        if cells:
            _, inverse = np.unique(cell_groups(sl), return_inverse=True)
            electrons = np.bincount(inverse, weights=w) / E_CHARGE
            m = 256
        else:
            electrons = BEAMLET_SIZE * w[::BEAMLET_SIZE] / E_CHARGE
            m = BEAMLET_SIZE
        for h in harmonics:
            b = np.sum(w * np.exp(-1j * h * theta)) / np.sum(w)
            out.append(abs(b) ** 2 * n_lambda)
            want.append(shot_noise_ratio.slice_ratio(electrons, h, m, (BEAMLET_SIZE - 1) // 2))
    return out, want


def run_mode(exe, lat, workdir, seeds, test_weights, electrons):
    """The generated load over the seeds, at the given electrons a beamlet."""
    samples = {h: ([], []) for h in (1, 2, 3)}
    tag = f"{'w' if test_weights else 'u'}{electrons:g}".replace(".", "p")
    clamped = False
    for seed in range(1, seeds + 1):
        root = f"sn_{tag}_{seed}"
        nml = workdir / f"{root}.toml"
        nml.write_text(to_groups(NML.format(lat=lat, root=root, seed=1000 + 7 * seed,
                                             n_particle=N_PARTICLE, window=N_SLICE * SPACING,
                                             z_min=-N_SLICE * SPACING / 2, z_max=N_SLICE * SPACING / 2,
                                             charge=electrons * E_CHARGE * N_SLICE * N_PARTICLE / BEAMLET_SIZE,
                                             grid_n_pts=GRID_N_PTS, grid_half_width=GRID_HALF_WIDTH,
                                             beamlet_size=BEAMLET_SIZE, kick="first_order",
                                             testw="T" if test_weights else "F")))
        r = subprocess.run([str(exe), nml.name], cwd=workdir,
                           capture_output=True, text=True)
        if r.returncode != 0:
            print(f"FAIL: loader run {root} exited {r.returncode}:\n{r.stdout[-2000:]}")
            sys.exit(1)
        clamped = clamped or "noise group of less than one real electron" in r.stdout
        dump = workdir / f"{root}-initial.beam.h5"
        vals, want = b2_samples(dump, (1, 2, 3))
        said = scalars(workdir / f"{root}.stats.h5", "setup").get("shot_noise_ratio")
        if said is None:
            print(f"FAIL: loader run {root} did not record its noise level:\n{r.stdout[-2000:]}")
            sys.exit(1)
        stated_worst["first_order"] = max(stated_worst["first_order"], abs(said - float(np.mean(want[0::3]))))
        # The scan runs 150 seeds at 25 MB of particles and 4 MB of field each.
        dump.unlink()
        (workdir / f"{root}-initial.wf.h5").unlink(missing_ok=True)
        for k, h in enumerate((1, 2, 3)):
            samples[h][0].extend(vals[k::3])
            samples[h][1].extend(want[k::3])
    return samples, clamped


def weight_statistics(dump, charge):
    """One weight-load dump: the statistic of every slice that has particles at
    WEIGHT_HARMONICS, the slices' electron counts, the relative error of the loaded charge
    against charge, and whether every weight is a whole number of the counted electron's
    charge. That charge is the dump's total over its nearest whole number of electrons."""
    slices = list(beamio.read_slices(dump, LAMBDA0, SPACING))
    total = float(sum(sl["weight"][: sl["n"]].sum() for sl in slices))
    unit = total / max(1.0, np.rint(total / E_CHARGE))
    vals = {h: [] for h in WEIGHT_HARMONICS}
    counts, whole = [], True
    for sl in slices:
        w = sl["weight"][: sl["n"]]
        counts.append(w.sum() / unit)
        if sl["n"] == 0 or w.sum() == 0:
            continue
        whole = whole and bool(np.all(np.abs(w / unit - np.rint(w / unit)) < 1e-6))
        whole = whole and sl["n"] % BEAMLET_SIZE == 0
        for h in WEIGHT_HARMONICS:
            b = np.sum(w * np.exp(-1j * h * sl["theta"][: sl["n"]])) / w.sum()
            vals[h].append(abs(b) ** 2 * w.sum() / E_CHARGE)
    return vals, np.asarray(counts), abs(total - charge) / charge, whole


def weight_scan(exe, lat, workdir, seeds):
    """The weight load of the uniform bunch over the seeds at each count of WEIGHT_SCAN."""
    ok = True
    worst_charge, whole_ok, stated = 0.0, True, 0.0
    for electrons in WEIGHT_SCAN:
        charge = electrons * E_CHARGE * N_SLICE * N_PARTICLE / BEAMLET_SIZE
        want = float(shot_noise_ratio.ratio_weight_total(charge / E_CHARGE))
        vals = {h: [] for h in WEIGHT_HARMONICS}
        counts = []
        tag = f"{electrons:g}".replace(".", "p")
        for seed in range(1, seeds + 1):
            root = f"sn_wt{tag}_{seed}"
            out, dump = run_load(exe, workdir, root, NML.format(
                lat=lat, root=root, seed=1000 + 7 * seed, n_particle=N_PARTICLE, window=N_SLICE * SPACING,
                z_min=-N_SLICE * SPACING / 2, z_max=N_SLICE * SPACING / 2, charge=charge, grid_n_pts=GRID_N_PTS,
                grid_half_width=GRID_HALF_WIDTH, beamlet_size=BEAMLET_SIZE, kick="weight", testw="F"))
            v, c, dq, whole = weight_statistics(dump, charge)
            dump.unlink()
            said = out.get("shot_noise_ratio")
            stated = max(stated, abs(said - want) if said is not None else 1.0)
            worst_charge = max(worst_charge, dq)
            whole_ok = whole_ok and whole
            counts.append(c)
            for h in WEIGHT_HARMONICS:
                vals[h].extend(v[h])

        count = f"{electrons:g} electron{'' if electrons == 1 else 's'} a beamlet"
        allv = np.concatenate([vals[h] for h in WEIGHT_HARMONICS])
        bound = 5 * want / np.sqrt(len(allv))
        good = abs(allv.mean() - want) < bound
        ok = ok and good
        print(f"--- shot noise, weight load, uniform weights, {count}: <|b(h)|^2 * N_lambda> = {allv.mean():.4f} "
              f"(closed form {want:.4f} +- {bound:.3f}, {len(allv)} samples)  {'ok' if good else 'FAIL'}")
        record(f"shot noise, weight load, uniform weights, {count}", allv.mean(), [want - bound, want + bound],
               "range", good, why=WHY_WEIGHT)
        for h in WEIGHT_HARMONICS:
            v = np.asarray(vals[h])
            bh = 5 * want / np.sqrt(len(v))
            goodh = abs(v.mean() - want) < bh
            ok = ok and goodh
            print(f"      harmonic {h}: {v.mean():.4f} (closed form {want:.4f} +- {bh:.3f})  {'ok' if goodh else 'FAIL'}")
            record(f"shot noise, weight load, uniform weights, {count}, harmonic {h}", v.mean(),
                   [want - bh, want + bh], "range", goodh, why=WHY_WEIGHT)

        # A slice's count is binomial: the bunch's electrons, each in this slice with probability 1/N_SLICE.
        c = np.concatenate(counts)
        n_total = np.rint(charge / E_CHARGE)
        variance = n_total * (1 - 1 / N_SLICE) / N_SLICE
        ratio = float(np.mean((c - n_total / N_SLICE) ** 2) / variance)
        bound = 5 * np.sqrt(2 / len(c))
        good = abs(ratio - 1) < bound
        ok = ok and good
        print(f"      the variance of the slices' electron counts over the binomial variance: {ratio:.4f} "
              f"(1 +- {bound:.3f}, {len(c)} slices)  {'ok' if good else 'FAIL'}")
        record(f"shot noise, weight load, {count}: the variance of the slices' counts over the binomial variance",
               ratio, [1 - bound, 1 + bound], "range", good, why=WHY_WEIGHT_VARIANCE)

    for name, value, limit, why in (
            ("the loaded charge against the input file's, worst over the scans", worst_charge, 1e-12,
             WHY_WEIGHT_CHARGE),
            ("the level the loader states against the closed form", stated, 1e-4, WHY_WEIGHT_STATED)):
        good = value <= limit
        ok = ok and good
        print(f"--- weight load, {name}: {value:.1e} (check <= {limit:g})  {'ok' if good else 'FAIL'}")
        record(f"shot noise, weight load, {name}", value, limit, "max", good, why=why)
    print(f"--- weight load, every weight is a whole number of counted electrons, in whole beamlets  "
          f"{'ok' if whole_ok else 'FAIL'}")
    record("shot noise, weight load, every weight is a whole number of counted electrons, in whole beamlets",
           None, None, "bool", whole_ok, why=WHY_WEIGHT_WHOLE)
    return ok and whole_ok


def weight_gauss(exe, lat, workdir, seeds):
    """The Gaussian bunch under the weight load. Its last slices hold two electrons at PEAK
    electrons a beamlet in the peak slice, so the peak is lowered until they hold a
    hundredth of an electron and most of them draw none."""
    sig_z = N_SLICE * SPACING / 8
    scale = 0.005
    charge = scale * PEAK * (N_PARTICLE / BEAMLET_SIZE) * E_CHARGE * np.sqrt(2 * np.pi) * sig_z / SPACING
    vals, worst_charge, whole_ok, n_empty, n_slices = [], 0.0, True, 0, 0
    for seed in range(1, seeds + 1):
        root = f"sn_wg_{seed}"
        text = gauss_text(lat, root, 3000 + 7 * seed, None, "weight")
        line = [x for x in text.splitlines() if "beam.bunch_charge" in x][0]
        _, dump = run_load(exe, workdir, root, text.replace(line, f"  beam.bunch_charge = {charge:.12e}"))
        v, c, dq, whole = weight_statistics(dump, charge)
        # The window is eight sigmas, so the charge loaded is the bunch's less its tails outside.
        worst_charge = max(worst_charge, abs(c.sum() - np.rint(c.sum())))
        whole_ok = whole_ok and whole
        n_empty += int(np.count_nonzero(c == 0))
        n_slices += len(c)
        for sl in beamio.read_slices(dump, LAMBDA0, SPACING):
            whole_ok = whole_ok and (sl["n"] == 0) == (sl["weight"][: sl["n"]].sum() == 0)
        dump.unlink()
        vals.extend(np.concatenate([v[h] for h in WEIGHT_HARMONICS]))
    v = np.asarray(vals)
    bound = 5 * v.std() / np.sqrt(len(v))
    good = abs(v.mean() - 1) < bound
    print(f"--- shot noise, weight load, Gaussian bunch, the slices with particles: <|b(h)|^2 * N_lambda> = "
          f"{v.mean():.4f} (closed form 1.0000 +- {bound:.3f}, {len(v)} samples)  {'ok' if good else 'FAIL'}")
    record("shot noise, weight load, Gaussian bunch, the slices with particles", v.mean(), [1 - bound, 1 + bound],
           "range", good, why=WHY_GAUSS)
    empty_ok = n_empty > 0 and whole_ok
    print(f"--- weight load, Gaussian bunch: {n_empty} of {n_slices} slices drew no electron and have no particles, "
          f"and the bunch is a whole number of counted electrons to {worst_charge:.1e}  "
          f"{'ok' if empty_ok and worst_charge < 1e-6 else 'FAIL'}")
    record("shot noise, weight load, Gaussian bunch: a slice that drew no electron has no particles", None, None,
           "bool", empty_ok, why=WHY_GAUSS_EMPTY)
    record("shot noise, weight load, Gaussian bunch: the loaded electrons are a whole number", worst_charge, 1e-6,
           "max", worst_charge < 1e-6, why=WHY_GAUSS_WHOLE)
    return good and empty_ok and worst_charge < 1e-6


def weight_kept(exe, lat, workdir, seeds):
    """Keep mode under the weight load, against the first-order kick's load of the same
    bunch: every particle is present, and its copies hold the charge the kick load's hold.
    The statistic is held to the keep mode's form, 1 at these 146 electrons a particle."""
    src = KEEP_BUNCH
    vals, worst, same_count = [], 0.0, True
    for seed in range(1, seeds + 1):
        dumps = {}
        for kick in ("first_order", "weight"):
            root = f"sn_keepw_{kick[0]}_{seed}"
            (workdir / f"{root}.toml").write_text(to_toml(KEEP_NML.format(
                lat=lat, root=root, seed=2000 + 7 * seed, quiet="T", source=src, kick=kick, grid_n_pts=GRID_N_PTS,
                grid_half_width=GRID_HALF_WIDTH, beamlet_size=BEAMLET_SIZE)))
            r = subprocess.run([str(exe), f"{root}.toml"], cwd=workdir, capture_output=True, text=True)
            if r.returncode != 0:
                print(f"FAIL: loader run {root} exited {r.returncode}:\n{r.stdout[-2000:]}")
                sys.exit(1)
            dumps[kick] = workdir / f"{root}-initial.beam.h5"
        for s0, s1 in zip(beamio.read_slices(dumps["first_order"], LAMBDA0, SPACING),
                          beamio.read_slices(dumps["weight"], LAMBDA0, SPACING)):
            same_count = same_count and s0["n"] == s1["n"]
            if s0["n"] == 0 or s0["n"] != s1["n"]:
                continue
            q0 = s0["weight"].reshape(-1, BEAMLET_SIZE).sum(axis=1)
            q1 = s1["weight"].reshape(-1, BEAMLET_SIZE).sum(axis=1)
            worst = max(worst, float(np.max(np.abs(q1 - q0) / q0)))
            w, theta = s1["weight"], s1["theta"]
            for h in WEIGHT_HARMONICS:
                b = np.sum(w * np.exp(-1j * h * theta)) / w.sum()
                vals.append(abs(b) ** 2 * w.sum() / E_CHARGE)
        for d in dumps.values():
            d.unlink()
    v = np.asarray(vals)
    bound = 5 / np.sqrt(len(v))
    good = abs(v.mean() - 1) < bound
    print(f"--- shot noise, weight load, keep mode: <|b(h)|^2 * N_lambda> = {v.mean():.4f} "
          f"(closed form 1.0000 +- {bound:.3f}, {len(v)} samples)  {'ok' if good else 'FAIL'}")
    record("shot noise, weight load, keep mode", v.mean(), [1 - bound, 1 + bound], "range", good,
           why=WHY_KEPT)
    held = same_count and worst < 1e-12
    print(f"--- weight load, keep mode: every particle is present at its own charge, worst {worst:.1e}  "
          f"{'ok' if held else 'FAIL'}")
    record("shot noise, weight load, keep mode: every particle of the bunch is present at its own charge",
           worst, 1e-12, "max", held, why=WHY_KEPT_CHARGE)
    return good and held


def fill_statistics(dump, n_period):
    """One dump of slices n_period wavelengths long: every slice's |sum w exp(-i (m/n) theta)|
    over its charge at the m below 2 n that are not multiples of n, the same squared over
    the slice's electrons, and each period's count of electrons less its share, squared,
    over the binomial variance of that share: the electrons' own, and the variance of the
    slice's macroparticles placed at random with the counts they carry."""
    spacing = n_period * LAMBDA0
    slices = list(beamio.read_slices(dump, LAMBDA0, spacing))
    total = float(sum(sl["weight"][: sl["n"]].sum() for sl in slices))
    unit = total / max(1.0, np.rint(total / E_CHARGE))
    orders = [m for m in range(1, 2 * n_period) if m % n_period]
    bunching, power, spread, placed = [], [], [], []
    for sl in slices:
        n = sl["n"]
        w = sl["weight"][:n]
        if n == 0 or w.sum() == 0:
            continue
        theta = sl["theta"][:n]
        s = np.array([np.sum(w * np.exp(-1j * m * theta / n_period)) for m in orders])
        bunching.append(np.abs(s).max() / w.sum())
        power.extend(np.abs(s) ** 2 / (w.sum() * unit))
        electrons = w.sum() / unit
        period = np.floor(theta / (2 * np.pi)).astype(int) % n_period
        counts = np.bincount(period, weights=w / unit, minlength=n_period)
        if electrons >= 8 * n_period:
            share = (1 - 1 / n_period) / n_period
            spread.extend((counts - electrons / n_period) ** 2 / (electrons * share))
            placed.extend((counts - electrons / n_period) ** 2 / (np.sum((w / unit) ** 2) * share))
    return np.asarray(bunching), np.asarray(power), np.asarray(spread), np.asarray(placed)


def slice_fill(exe, lat, workdir, seeds):
    """A Gaussian bunch in slices of 3 and of 12 wavelengths, loaded over the slices' periods."""
    ok = True
    sig_z = N_SLICE * SPACING / 8
    charge = PEAK * (N_PARTICLE / BEAMLET_SIZE) * E_CHARGE * np.sqrt(2 * np.pi) * sig_z / SPACING

    def text(root, seed, n_period, noise, track=False):
        t = gauss_text(lat, root, seed, None, "weight")
        t = t.replace("  n_wavelength = 3\n", f"  n_wavelength = {n_period}\n")
        t = t.replace('  shot_noise = T\n  beam.shot_noise_method = "weight"\n', noise)
        if n_period != 3:
            scale = n_period / 3
            for key, value in (("beam.sig_z", sig_z * scale), ("window_length", N_SLICE * SPACING * scale),
                               ("beam.bunch_charge", charge * scale)):
                line = [x for x in t.splitlines() if x.strip().startswith(key + " =")][0]
                t = t.replace(line, f"  {key} = {value:.12e}")
        return t.replace("  load_only = T\n", "") if track else t

    methods = (("weight", '  shot_noise = T\n  beam.shot_noise_method = "weight"\n'),
               ("first_order", '  shot_noise = T\n  beam.shot_noise_method = "first_order"\n'),
               ("no noise", "  shot_noise = F\n"))
    for n_period in (3, 12):
        for name, noise in methods:
            bunching, power, spread = [], [], []
            for seed in range(1, (seeds if name == "weight" else 2) + 1):
                root = f"sn_fill{n_period}_{name[0]}_{seed}"
                _, dump = run_load(exe, workdir, root, text(root, 5000 + 7 * seed, n_period, noise))
                b, p, c, _ = fill_statistics(dump, n_period)
                dump.unlink()
                bunching.extend(b)
                power.extend(p)
                spread.extend(c)
            label = f"slices of {n_period} wavelengths, {name}"
            if name == "no noise":
                worst = float(np.max(bunching))
                good = worst <= 1e-12
                print(f"--- {label}: worst |sum w exp(-i (m/n) theta)| over a slice's charge, m not a multiple of n: "
                      f"{worst:.1e} (check <= 1e-12)  {'ok' if good else 'FAIL'}")
                record(f"shot noise, {label}: bunching of a slice at the multiples of k_r/n that are not harmonics",
                       worst, 1e-12, "max", good, why=WHY_FILL_QUIET)
            elif name == "weight":
                v = np.asarray(power)
                bound = 5 * v.std() / np.sqrt(len(v))
                good = abs(v.mean() - 1) < bound
                print(f"--- {label}: noise power at the multiples of k_r/n that are not harmonics over the shot "
                      f"noise: {v.mean():.4f} (1 +- {bound:.3f}, {len(v)} samples)  {'ok' if good else 'FAIL'}")
                record(f"shot noise, {label}: noise power at the multiples of k_r/n that are not harmonics",
                       v.mean(), [1 - bound, 1 + bound], "range", good, why=WHY_FILL_WEIGHT)
                c = np.asarray(spread)
                cb = 5 * np.sqrt(2 / len(c))
                goodc = abs(c.mean() - 1) < cb
                print(f"      the spread of the electrons in a period of a slice over the binomial spread: "
                      f"{c.mean():.4f} (1 +- {cb:.3f}, {len(c)} periods)  {'ok' if goodc else 'FAIL'}")
                record(f"shot noise, {label}: the spread of a period's electrons over the binomial spread",
                       c.mean(), [1 - cb, 1 + cb], "range", goodc, why=WHY_FILL_SPREAD)
                good = good and goodc
            else:
                v = np.asarray(power)
                good = True
                print(f"--- {label}: noise power at the multiples of k_r/n that are not harmonics over the shot "
                      f"noise: {v.mean():.4f} (recorded, not judged)")
                record(f"shot noise, {label}: noise power at the multiples of k_r/n that are not harmonics",
                       v.mean(), 0.0, "min", True, why=WHY_FILL_KICK)
            ok = ok and good

    # The dump at the end of a tracked segment, with migration off and on. The particles
    # have slipped by a fraction of a period, each with the electrons it carries, so a
    # period's count is no longer the electrons' binomial one. It is held to be no wider
    # than the count of the same macroparticles placed at random. A slice whose particles
    # stood in one period reads a third of its macroparticle count here, hundreds.
    for migrate in ("F", "T"):
        root = f"sn_fillt_{migrate}"
        t = text(root, 5007, 3, methods[0][1], track=True) .replace("&end", f"  migrate = {migrate}\n&end")
        (workdir / f"{root}.toml").write_text(to_groups(t))
        r = subprocess.run([str(exe), f"{root}.toml"], cwd=workdir, capture_output=True, text=True)
        if r.returncode != 0:
            print(f"FAIL: the tracked run {root} exited {r.returncode}:\n{r.stdout[-2000:]}")
            sys.exit(1)
        _, _, _, c = fill_statistics(workdir / f"{root}-final.beam.h5", 3)
        for f in workdir.glob(f"{root}-*.h5"):
            f.unlink()
        cb = 1 + 5 * np.sqrt(2 / len(c))
        good = c.mean() <= cb
        ok = ok and good
        name = "with migration" if migrate == "T" else "without migration"
        print(f"--- slices of 3 wavelengths after a tracked segment, {name}: the spread of the charge in a "
              f"period over that of its macroparticles placed at random: {c.mean():.4f} (check <= {cb:.3f}, "
              f"{len(c)} periods)  {'ok' if good else 'FAIL'}")
        record(f"shot noise, slices of 3 wavelengths after a tracked segment, {name}: the spread of a period's "
               f"charge over that of its macroparticles placed at random", c.mean(), cb, "max", good,
               why=WHY_FILL_TRACKED)
    return ok


# The beamlet size the loader derives where beam.beamlet_size is 0, its default: the
# harmonics carried, the macroparticles in a slice and the size wanted. It is twice the
# highest harmonic plus 2, or the smallest divisor of the macroparticle count at or above
# that, which 16 is of 1024 where 12 is not.
DERIVED = (((1,), 1024, 4), ((1, 3), 1024, 8), ((1, 3, 5), 1536, 12), ((1, 3, 5), 1024, 16))
DERIVED_ELECTRONS = 18.0


def size_text(lat, root, seed, harmonics, n_particle, size, electrons_in_slice):
    """The uniform bunch under the weight load with the harmonics carried and the beamlet size given."""
    text = NML.format(lat=lat, root=root, seed=seed, n_particle=n_particle, window=N_SLICE * SPACING,
                      z_min=-N_SLICE * SPACING / 2, z_max=N_SLICE * SPACING / 2,
                      charge=electrons_in_slice * E_CHARGE * N_SLICE, grid_n_pts=GRID_N_PTS,
                      grid_half_width=GRID_HALF_WIDTH, beamlet_size=size, kick="weight", testw="F")
    return text.replace("  load_only = T\n", f"  harmonics = {', '.join(str(h) for h in harmonics)}\n  load_only = T\n")


def derived_size(exe, lat, workdir, seeds):
    """The beamlet size derived from the harmonics, the noise it carries at them, and the refusal."""
    ok = True
    for harmonics, n_particle, want_size in DERIVED:
        label = (f"harmonics {', '.join(str(h) for h in harmonics)}, {n_particle} macroparticles in a slice, "
                 f"beam.beamlet_size unset")
        electrons = DERIVED_ELECTRONS * n_particle / want_size
        vals = {h: [] for h in harmonics}
        sizes = set()
        for seed in range(1, seeds + 1):
            root = f"sn_ds{len(harmonics)}_{n_particle}_{seed}"
            out, dump = run_load(exe, workdir, root, size_text(lat, root, 3000 + 7 * seed, harmonics, n_particle,
                                                                 0, electrons))
            sizes.add((out["beamlet_size"], max(harmonics)) if out["origin"]["beamlet_size"] == "derived" else None)
            for sl in beamio.read_slices(dump, LAMBDA0, SPACING):
                w = sl["weight"][: sl["n"]]
                if sl["n"] == 0 or w.sum() == 0:
                    continue
                sizes.add((want_size, max(harmonics)) if sl["n"] % want_size == 0 else ("slice", sl["n"]))
                for h in harmonics:
                    b = np.sum(w * np.exp(-1j * h * sl["theta"][: sl["n"]])) / w.sum()
                    vals[h].append(abs(b) ** 2 * w.sum() / E_CHARGE)
            dump.unlink()
        good = sizes == {(want_size, max(harmonics))}
        ok = ok and good
        print(f"--- beamlet size, {label}: the stats file records a derived size of {want_size} and every slice is "
              f"loaded in beamlets of it  {'ok' if good else 'FAIL ' + str(sizes)}")
        record(f"beamlet size, {label}: derived as {want_size}, recorded in the stats file and loaded", None, None,
               "bool", good, why=WHY_SIZE_DERIVED)
        for h in harmonics:
            v = np.asarray(vals[h])
            bound = 5 / np.sqrt(len(v))
            goodh = abs(v.mean() - 1) < bound
            ok = ok and goodh
            print(f"      harmonic {h}: <|b(h)|^2 * N_lambda> = {v.mean():.4f} (1 +- {bound:.3f}, {len(v)} slices)  "
                  f"{'ok' if goodh else 'FAIL'}")
            record(f"beamlet size, {label}: noise power at harmonic {h} over the shot noise", v.mean(),
                   [1 - bound, 1 + bound], "range", goodh, why=WHY_SIZE)

    # A size the input file sets is honored above twice the highest harmonic and refused at it,
    # and the message carries the smallest size accepted.
    for harmonics, n_particle in (((1, 3), 1008), ((1, 3, 5), 990)):
        h_max = max(harmonics)
        said, set_origin = {}, ""
        for size in (2 * h_max, 2 * h_max + 1):
            root = f"sn_dr{h_max}_{size}"
            (workdir / f"{root}.toml").write_text(to_groups(size_text(
                lat, root, 3000, harmonics, n_particle, size, DERIVED_ELECTRONS * n_particle / size)))
            r = subprocess.run([str(exe), f"{root}.toml"], cwd=workdir, capture_output=True, text=True)
            said[size] = (r.returncode, r.stdout + r.stderr)
            if r.returncode == 0:
                with h5py.File(workdir / f"{root}.stats.h5", "r") as f:
                    set_origin = f["params/beam/beamlet_size"].attrs["origin"].decode()
            for f in workdir.glob(f"{root}-initial.*"):
                f.unlink()
        under, at = said[2 * h_max], said[2 * h_max + 1]
        good = (under[0] != 0 and f"SET BEAM.BEAMLET_SIZE TO {2 * h_max + 1} OR MORE" in under[1] and at[0] == 0
                and set_origin == "input file")
        ok = ok and good
        print(f"--- beamlet size, harmonic {h_max} carried: a size of {2 * h_max} is refused with the size "
              f"that is accepted, and {2 * h_max + 1} is loaded  {'ok' if good else 'FAIL'}")
        record(f"beamlet size, harmonic {h_max} carried: {2 * h_max} refused with the size accepted, "
               f"{2 * h_max + 1} loaded", None, None, "bool", good, why=WHY_SIZE_REFUSED)
    return ok


# The macroparticles the loader derives where beam.n_particle is 0, its default: 512
# beamlets of the derived size, for the harmonics carried.
COUNT_BEAMLETS = 512


def derived_count(exe, lat, workdir):
    """The macroparticle count derived from the beamlet size, and a set count honored."""
    ok = True
    for harmonics, size in (((1,), 4), ((1, 3), 8)):
        want = COUNT_BEAMLETS * size
        root = f"sn_dc{len(harmonics)}"
        out, dump = run_load(exe, workdir, root, size_text(lat, root, 3100, harmonics, 0, 0,
                                                             DERIVED_ELECTRONS * COUNT_BEAMLETS))
        said = [out["n_particle"], out["beamlets_per_slice"], out["beamlet_size"]]
        counts = {sl["n"] for sl in beamio.read_slices(dump, LAMBDA0, SPACING)}
        dump.unlink()
        good = (out["origin"]["n_particle"] == "derived" and said == [want, COUNT_BEAMLETS, size]
                and counts == {want})
        ok = ok and good
        label = f"harmonics {', '.join(str(h) for h in harmonics)}, beam.n_particle unset"
        print(f"--- macroparticle count, {label}: derived as {want}, {COUNT_BEAMLETS} beamlets of {size}, recorded in "
              f"the stats file and loaded in every slice  {'ok' if good else 'FAIL ' + str(counts)}")
        record(f"macroparticle count, {label}: derived as {want}, recorded in the stats file and loaded", None, None,
               "bool", good, why=WHY_COUNT_DERIVED)

    # A set count is loaded as set, with no line that it was derived.
    for n_particle, size in ((2048, 4), (512, 4)):
        root = f"sn_dc_set{n_particle}"
        out, dump = run_load(exe, workdir, root, size_text(lat, root, 3100, (1,), n_particle, size,
                                                             DERIVED_ELECTRONS * n_particle / size))
        counts = {sl["n"] for sl in beamio.read_slices(dump, LAMBDA0, SPACING)}
        dump.unlink()
        good = out["origin"]["n_particle"] != "derived" and counts == {n_particle}
        ok = ok and good
        print(f"--- macroparticle count, beam.n_particle = {n_particle} in beamlets of {size}: loaded as set  "
              f"{'ok' if good else 'FAIL'}")
        record(f"macroparticle count, beam.n_particle = {n_particle} in beamlets of {size}: loaded as set",
               None, None, "bool", good, why=WHY_COUNT_SET)
    return ok


def run_load(exe, workdir, root, text):
    """One load_only run from flat keys. Returns what its stats file records of the setup,
    with the resolved beam.n_particle and under "origin" where n_particle and beamlet_size
    came from, and its particle dump's path."""
    (workdir / f"{root}.toml").write_text(to_groups(text))
    r = subprocess.run([str(exe), f"{root}.toml"], cwd=workdir, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"FAIL: loader run {root} exited {r.returncode}:\n{r.stdout[-2000:]}")
        sys.exit(1)
    (workdir / f"{root}-initial.wf.h5").unlink(missing_ok=True)
    stats = workdir / f"{root}.stats.h5"
    out = scalars(stats, "setup")
    with h5py.File(stats, "r") as f:
        out["n_particle"] = int(f["params/beam/n_particle"][()])
        out["origin"] = {k: f[f"params/beam/{k}"].attrs["origin"].decode() for k in ("n_particle", "beamlet_size")}
    stats.unlink()
    return out, workdir / f"{root}-initial.beam.h5"


def gauss_text(lat, root, seed, limit, kick):
    sig_z = N_SLICE * SPACING / 8
    charge = PEAK * (N_PARTICLE / BEAMLET_SIZE) * E_CHARGE * np.sqrt(2 * np.pi) * sig_z / SPACING
    return GAUSS_NML.format(lat=lat, root=root, seed=seed, n_particle=N_PARTICLE, charge=charge,
                            sig_z=sig_z, window=N_SLICE * SPACING, grid_n_pts=GRID_N_PTS,
                            grid_half_width=GRID_HALF_WIDTH, beamlet_size=BEAMLET_SIZE, kick=kick,
                            limit="" if limit is None else f"  beam.beamlet_min_electrons = {limit:g}\n")


def fewer_beamlets(exe, lat, workdir, seeds, limit, label):
    """The Gaussian bunch with the fewest electrons a beamlet may hold at limit, None
    being the key left at its default, which the load is then held to as one electron.
    The load is under the first-order kick, which the rule is for."""
    kick = "first_order"
    n_min = 1.0 if limit is None else limit
    mbase = N_PARTICLE // BEAMLET_SIZE
    names = ("one beamlet, under the limit", "fewer beamlets", "the input file's beamlets")
    vals = {k: [] for k in names}
    want = {k: [] for k in names}
    worst_charge, count_ok, floor_ok, said_ok, n_fewer = 0.0, True, True, True, 0
    for seed in range(1, seeds + 1):
        tag = "d" if limit is None else f"{limit:g}"
        _, ref = run_load(exe, workdir, f"sn_g0_{tag}_{seed}",
                          gauss_text(lat, f"sn_g0_{tag}_{seed}", 3000 + 7 * seed, 0, kick))
        out, dump = run_load(exe, workdir, f"sn_g_{tag}_{seed}",
                             gauss_text(lat, f"sn_g_{tag}_{seed}", 3000 + 7 * seed, limit, kick))
        fewer_seed = 0
        for sl0, sl in zip(beamio.read_slices(ref, LAMBDA0, SPACING), beamio.read_slices(dump, LAMBDA0, SPACING)):
            q0, q = sl0["weight"].sum(), sl["weight"].sum()
            n_e = q0 / E_CHARGE
            worst_charge = max(worst_charge, abs(q - q0) / q0)
            beamlets = sl["n"] // BEAMLET_SIZE
            # A slice within rounding of a whole multiple of the limit may take either count.
            near = abs(n_e / n_min - round(n_e / n_min)) < 1e-9 * max(1.0, n_e / n_min)
            if not near and beamlets != min(mbase, max(1, int(np.floor(n_e / n_min)))):
                count_ok = False
            per = n_e / beamlets
            if n_e >= n_min and per < n_min * (1 - 1e-12):
                floor_ok = False
            key = names[2] if beamlets == mbase else names[1] if n_e >= n_min else names[0]
            fewer_seed += beamlets < mbase
            w, theta = sl["weight"], sl["theta"]
            for h in (1, 2, 3):
                b = np.sum(w * np.exp(-1j * h * theta)) / np.sum(w)
                vals[key].append(abs(b) ** 2 * n_e)
                want[key].append(shot_noise_ratio.slice_ratio(np.full(beamlets, per), h, BEAMLET_SIZE,
                                                              (BEAMLET_SIZE - 1) // 2))
        n_fewer += fewer_seed
        said_ok = said_ok and out.get("n_slice_fewer_beamlets") == fewer_seed
        ref.unlink()
        dump.unlink()

    ok = True
    for name, good, what, why in (
            (f"{label}: each slice's charge is the charge with the key at 0", worst_charge < 1e-12,
             f"worst {worst_charge:.1e}", WHY_FEWER_CHARGE),
            (f"{label}: each slice has min(n/M, max(1, floor(N/n_min))) beamlets", count_ok, "", WHY_FEWER_COUNT),
            (f"{label}: no beamlet is under the limit where the slice holds it", floor_ok, "", WHY_FEWER_FLOOR),
            (f"{label}: the loader states the slices with fewer beamlets", said_ok, f"{n_fewer} over the seeds",
             WHY_FEWER_STATED)):
        print(f"--- {name}  {what}  {'ok' if good else 'FAIL'}")
        record(f"shot noise, {name}", None, None, "bool", good, why=why)
        ok = ok and good
    for name in names:
        if not vals[name]:
            continue
        v, r = np.asarray(vals[name]), np.asarray(want[name])
        m, rm = v.mean(), r.mean()
        bound = 5 * v.std() / np.sqrt(len(v))
        good = abs(m - rm) < bound
        ok = ok and good
        print(f"--- shot noise, {label}, {name}: <|b(h)|^2 * N_lambda> = {m:.4f} "
              f"(closed form {rm:.4f} +- {bound:.3f}, {len(v)} samples)  {'ok' if good else 'FAIL'}")
        record(f"shot noise, {label}, {name}", m, [rm - bound, rm + bound], "range", good, why=WHY_FEWER)
    return ok


def same_bits(exe, lat, workdir):
    """A load in which no slice has fewer beamlets, with the key at its default and at 0."""
    def text(root, limit):
        base = NML.format(lat=lat, root=root, seed=1234, n_particle=N_PARTICLE, window=N_SLICE * SPACING,
                          z_min=-N_SLICE * SPACING / 2, z_max=N_SLICE * SPACING / 2,
                          charge=ELECTRONS * E_CHARGE * N_SLICE * N_PARTICLE / BEAMLET_SIZE,
                          grid_n_pts=GRID_N_PTS, grid_half_width=GRID_HALF_WIDTH,
                          beamlet_size=BEAMLET_SIZE, testw="F", kick="first_order")
        return base if limit else base.replace("  beam.beamlet_min_electrons = 0\n", "")
    _, a = run_load(exe, workdir, "sn_bits_0", text("sn_bits_0", True))
    _, b = run_load(exe, workdir, "sn_bits_d", text("sn_bits_d", False))
    same = True
    for s0, s1 in zip(beamio.read_slices(a, LAMBDA0, SPACING), beamio.read_slices(b, LAMBDA0, SPACING)):
        for k in ("x", "y", "px", "py", "pz", "theta", "weight"):
            same = same and np.array_equal(s0[k], s1[k])
    a.unlink()
    b.unlink()
    print(f"--- a load with no slice of fewer beamlets is the same bits with the key at its default "
          f"as at 0  {'ok' if same else 'FAIL'}")
    record("shot noise, no slice with fewer beamlets: the same bits as with beam.beamlet_min_electrons = 0",
           None, None, "bool", same, why=WHY_SAME_BITS)
    return same


def empty_slices(exe, lat, workdir):
    """A flat bunch over the middle half of the window, with the key at its default and at 0.
    At the default a slice with no charge has no particles, and at 0 it has the input file's
    count at zero weight. A slice with charge is the same either way."""
    def text(root, limit):
        base = NML.format(lat=lat, root=root, seed=4321, n_particle=N_PARTICLE, window=N_SLICE * SPACING,
                          z_min=-N_SLICE * SPACING / 4, z_max=N_SLICE * SPACING / 4,
                          charge=ELECTRONS * E_CHARGE * N_SLICE * N_PARTICLE / BEAMLET_SIZE,
                          grid_n_pts=GRID_N_PTS, grid_half_width=GRID_HALF_WIDTH,
                          beamlet_size=BEAMLET_SIZE, testw="F", kick="first_order")
        return base if limit else base.replace("  beam.beamlet_min_electrons = 0\n", "")
    _, a = run_load(exe, workdir, "sn_empty_0", text("sn_empty_0", True))
    _, b = run_load(exe, workdir, "sn_empty_d", text("sn_empty_d", False))
    n_empty, none_ok, same_ok, worst = 0, True, True, 0.0
    for s0, s1 in zip(beamio.read_slices(a, LAMBDA0, SPACING), beamio.read_slices(b, LAMBDA0, SPACING)):
        q0 = s0["weight"].sum()
        if q0 == 0:
            n_empty += 1
            none_ok = none_ok and s0["n"] == N_PARTICLE and s1["n"] == 0
        else:
            same_ok = same_ok and s1["n"] == s0["n"]
            worst = max(worst, abs(s1["weight"].sum() - q0) / q0)
    a.unlink()
    b.unlink()
    none_ok = none_ok and n_empty > 0
    same_ok = same_ok and worst < 1e-12
    print(f"--- a slice with no charge has no particles: {n_empty} such slices  {'ok' if none_ok else 'FAIL'}")
    record("shot noise, a slice with no charge is loaded with no particles", None, None, "bool", none_ok,
           why=WHY_EMPTY)
    print(f"--- the slices with charge beside them keep their particles and their charge, "
          f"worst {worst:.1e}  {'ok' if same_ok else 'FAIL'}")
    record("shot noise, the slices with charge beside slices with none keep their particles and charge",
           None, None, "bool", same_ok, why=WHY_EMPTY_BESIDE)
    return none_ok and same_ok


KEEP_NML = """[run]
  lattice = "{lat}"
  run.out_root = "{root}"
  run.source_filter = F
  run.ran_seed = {seed}
  run.load_only = T
  window.n_wavelength = 3
/
[beam]
  load_mode = "keep"
  quiet_start = {quiet}
  shot_noise = T
  shot_noise_method = "{kick}"
  beamlet_size = {beamlet_size}
{source}/
[field]
  field.lambda0 = 1e-10
  field.seed_power = 0
  field.grid_n_pts = {grid_n_pts}
  field.grid_half_width = {grid_half_width}
/
"""

KEEP_BUNCH = """  beam.n_particle = 2048
  beam.bunch_charge = 4.803322970853e-14
  beam.sig_z = 1.2e-9
  beam.sig_pz = 8.804506566858e-05
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
"""


def run_keep(exe, lat, workdir, seeds, label, source, quiet, want, cells=False):
    """The statistic on a load the loader did not make the beamlets of, or made in keep mode."""
    samples = {h: ([], []) for h in (1, 2, 3)}
    for seed in range(1, seeds + 1):
        root = f"sn_{label}_{seed}"
        (workdir / f"{root}.toml").write_text(to_toml(KEEP_NML.format(lat=lat, root=root, seed=2000 + 7 * seed,
                                                              quiet=quiet, source=source, kick="first_order",
                                                              grid_n_pts=GRID_N_PTS,
                                                              grid_half_width=GRID_HALF_WIDTH,
                                                              beamlet_size=BEAMLET_SIZE)))
        r = subprocess.run([str(exe), f"{root}.toml"], cwd=workdir, capture_output=True, text=True)
        if r.returncode != 0:
            print(f"FAIL: loader run {root} exited {r.returncode}:\n{r.stdout[-2000:]}")
            sys.exit(1)
        said = f"shot noise, {label} load: the noise reported on {want}"
        if scalars(workdir / f"{root}.stats.h5", "setup").get("noise_groups") != want:
            record(said, None, None, "bool", False, why=WHY_OTHER_GROUPS)
            print(f"FAIL: {root} did not report the noise on {want!r}:\n{r.stdout[-2000:]}")
            sys.exit(1)
        vals, expect = b2_samples(workdir / f"{root}-initial.beam.h5", (1, 2, 3), cells)
        for k, h in enumerate((1, 2, 3)):
            samples[h][0].extend(vals[k::3])
            samples[h][1].extend(expect[k::3])

    # Every seed's stats file named the grouping, or the run exited above.
    record(said, None, None, "bool", True, why=WHY_OTHER_GROUPS)
    return samples


def judge(samples, label, why):
    """The scaled mean against the closed form's, over all harmonics and per harmonic. Every row
    the call records takes the statement why."""
    ok = True
    allv = np.concatenate([samples[h][0] for h in (1, 2, 3)])
    r = float(np.mean(np.concatenate([samples[h][1] for h in (1, 2, 3)])))
    n = len(allv)
    m = allv.mean()
    bound = 5 * r / np.sqrt(n)
    good = abs(m - r) < bound
    ok = ok and good
    print(f"--- shot noise, {label}: <|b(h)|^2 * N_lambda> = {m:.4f} "
          f"(closed form {r:.4f} +- {bound:.3f}, {n} samples)  {'ok' if good else 'FAIL'}")
    record(f"shot noise, {label}", m, [r - bound, r + bound], "range", good, why=why)
    for h in (1, 2, 3):
        v = np.asarray(samples[h][0])
        rh = float(np.mean(samples[h][1]))
        mh = v.mean()
        bh = 5 * rh / np.sqrt(len(v))
        goodh = abs(mh - rh) < bh
        ok = ok and goodh
        print(f"      harmonic {h}: {mh:.4f} (closed form {rh:.4f} +- {bh:.3f})  {'ok' if goodh else 'FAIL'}")
        record(f"shot noise, {label}, harmonic {h}", mh, [rh - bh, rh + bh], "range", goodh, why=why)
    return ok


def other_loads(exe, lat, workdir, seeds):
    """Keep mode, then copies and cells made outside the loader from one written bunch,
    under the first-order kick."""
    ok = True

    def both(label, name, src, quiet, want, n_seed, why, cells=False):
        return judge(run_keep(exe, lat, workdir, n_seed, label, src, quiet, want, cells), name, why)

    src = KEEP_BUNCH + '  write_openpmd_file = "sn_bunch.h5"\n'
    ok = both("keep", "keep mode, beamlets of a generated bunch", src, "T", "the beamlets the loader made",
              seeds, WHY_OTHER_KEEP) and ok

    b = bunchfile.read_bunch(workdir / "sn_bunch.h5")
    bunchfile.write_bunch(workdir / "sn_bunch.h5", workdir / "sn_copies.h5",
                          bunchfile.copies(b, 8, LAMBDA0, SPACING))
    src = '  beam.position_file = "sn_copies.h5"\n'
    ok = both("copies", "copies made outside the loader", src, "F",
              "particles sharing their transverse coordinates", max(3, seeds // 3), WHY_OTHER_COPIES) and ok

    bunchfile.write_bunch(workdir / "sn_bunch.h5", workdir / "sn_cells.h5",
                          bunchfile.copies(b, 8, LAMBDA0, SPACING, jitter=1e-12))
    src = '  beam.position_file = "sn_cells.h5"\n'
    ok = both("cells", "the occupants of each deposit cell", src, "F",
              "the occupants of each deposit cell", max(3, seeds // 3), WHY_OTHER_CELLS, cells=True) and ok
    return ok


SPLIT_NML = """  lattice = "{lat}"
  out_root = "sn_split"
  source_filter = F
  dump_field_at = "END"
  ran_seed = 4321
  lambda0 = 1e-10
  beam.n_particle = 1024
  beamlet_size = 8
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  seed_power = 5e3
  seed_waist_size = 30e-6
  grid_n_pts = 64
  grid_half_width = 2e-4
&end
"""


def split_check(exe, lat, workdir):
    """
    The stats file's mode split against the same quantity taken from a field dump.

    Every record that takes the field angle moments also reports the power within
    split_angle of the axis, from the transform those moments already compute
    (manual sec-source-filter). A dump's own far field is an independent route
    to the same number, and Parseval makes the two equal. A difference is a bug in the
    masking or the normalization, and the 1e-6 check allows rounding only. One seeded
    steady-state segment is enough. The split depends on how the field is resolved and
    not on what the field is.
    """
    root = "sn_split"
    (workdir / f"{root}.toml").write_text(to_groups(SPLIT_NML.format(lat=lat)))
    r = subprocess.run([str(exe), f"{root}.toml"], cwd=workdir, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"FAIL: split run exited {r.returncode}:\n{r.stdout[-2000:]}")
        return False

    dumps = sorted(workdir.glob(f"{root}-at*.wf.h5")) + sorted(workdir.glob(f"{root}-final.wf.h5"))
    if not dumps:
        print("FAIL: the split run wrote no field dump")
        return False

    with h5py.File(workdir / f"{root}.stats.h5") as h:
        g = h["field/total"]
        angle = float(np.ravel(g["split_angle"][()])[0])
        p_in = np.atleast_1d(g["power_inside_angle"][-1])

    f = fieldio.read_field(str(dumps[-1]))
    u, dx = f["u"], f["dx"]
    n = u.shape[-1]
    kx = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    theta = np.sqrt(kx[None, :] ** 2 + kx[:, None] ** 2) / (2 * np.pi / f["wavelength"])
    spec = np.abs(np.fft.fft2(u, axes=(1, 2))) ** 2 / (n * n)
    inside = (spec * (theta <= angle)).sum(axis=(1, 2)) * dx * dx / (2 * fieldio.MU0_C)

    live = np.isfinite(p_in) & (inside > 0)
    if not live.any():
        print("FAIL: no slice carried both a split and a dump")
        return False
    worst = float(np.max(np.abs(p_in[live] - inside[live]) / inside[live]))
    good = worst <= 1e-6
    print(f"--- mode split against the dump's far field: worst {worst:.3e} over "
          f"{int(live.sum())} slices, angle {angle:.3e} rad (check <= 1e-6)  "
          f"{'ok' if good else 'FAIL'}")
    record("mode split against the dump's far field", worst, 1e-6, "max", good, why=WHY_SPLIT)
    return good


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("--exe", required=True)
    p.add_argument("--workdir", required=True)
    p.add_argument("--lat", default="aramis_1seg.bmad")
    p.add_argument("--seeds", type=int, default=25)
    global PARSED
    PARSED = p.parse_args()

    workdir = pathlib.Path(PARSED.workdir)
    exe = pathlib.Path(PARSED.exe).resolve()

    ok = True
    purpose(PURPOSE)
    with group("first-order", "The first-order kick on a uniform bunch", GROUP_KICK):
        for electrons in SCAN:
            for test_weights, label in ((False, "uniform weights"),
                                        (True, "nonuniform weights (0.25x/1.75x)")):
                samples, clamped = run_mode(exe, PARSED.lat, workdir, PARSED.seeds, test_weights, electrons)
                if electrons != ELECTRONS:
                    label += f", {electrons:g} electrons a beamlet"
                ok = judge(samples, label, WHY_KICK) and ok

                # The loader says so when a beamlet holds less than one electron, and only then.
                # The nonuniform weights at 4 electrons leave the light beamlets one electron to
                # rounding, where either answer is right.
                lightest = electrons * (0.25 if test_weights else 1)
                under = lightest < 1
                if clamped != under and abs(lightest - 1) > 0.01:
                    print(f"FAIL: {label}: the loader {'warned' if clamped else 'did not warn'} of a "
                          f"beamlet under one electron")
                    ok = False
                if under and abs(lightest - 1) > 0.01:
                    record(f"shot noise, {label}: the loader warns of beamlets under one electron",
                           None, None, "bool", clamped, why=WHY_KICK_WARNS)

        good = stated_worst["first_order"] <= 1e-4
        ok = ok and good
        print(f"--- the level the loader states for the first-order kick against the closed form: worst "
              f"{stated_worst['first_order']:.1e} over the scans (check <= 1e-4)  {'ok' if good else 'FAIL'}")
        record("shot noise, the level the loader states for the first-order kick against the closed form",
               stated_worst["first_order"], 1e-4, "max", good, why=WHY_KICK_STATED)

    with group("weight", "The weight load", GROUP_WEIGHT):
        ok = weight_scan(exe, PARSED.lat, workdir, PARSED.seeds) and ok
        ok = weight_gauss(exe, PARSED.lat, workdir, PARSED.seeds) and ok
        ok = weight_kept(exe, PARSED.lat, workdir, max(3, PARSED.seeds // 3)) and ok
    with group("slice-fill", "Slices of several wavelengths", GROUP_FILL):
        ok = slice_fill(exe, PARSED.lat, workdir, max(3, PARSED.seeds // 3)) and ok

    with group("fewer-beamlets", "Fewer beamlets in a slice of little charge", GROUP_FEWER):
        ok = fewer_beamlets(exe, PARSED.lat, workdir, PARSED.seeds, None,
                            "Gaussian bunch, beam.beamlet_min_electrons at its default") and ok
        ok = fewer_beamlets(exe, PARSED.lat, workdir, PARSED.seeds, 18.0,
                            "Gaussian bunch, beamlets of 18 electrons or more") and ok
    with group("beamlet-size", "The derived size of a beamlet", GROUP_SIZE):
        ok = derived_size(exe, PARSED.lat, workdir, max(3, PARSED.seeds // 5)) and ok
    with group("particle-count", "The derived number of macroparticles", GROUP_COUNT):
        ok = derived_count(exe, PARSED.lat, workdir) and ok
    with group("unreduced-slices", "Loads without a reduced slice and slices without charge",
               GROUP_UNREDUCED):
        ok = same_bits(exe, PARSED.lat, workdir) and ok
        ok = empty_slices(exe, PARSED.lat, workdir) and ok

    with group("other-loads", "The first-order kick in the keep mode and on copies", GROUP_OTHER):
        ok = other_loads(exe, PARSED.lat, workdir, PARSED.seeds) and ok
    with group("mode-split", "The power within the split angle", GROUP_SPLIT):
        ok = split_check(exe, PARSED.lat, workdir) and ok

    print("shot-noise statistical check:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
