#!/usr/bin/env python3
"""
Checks of the diagnostic output (manual sec-stats): the stats file, the dump_at
elements and the escaped-field bank. Each is held by an identity between two routes
rather than by a reference file.

  0. The stats file against the bmad-stats standard's own validator, and the file's
     description of itself: units, axes, the record axis, provenance, slice
     coordinates, envelope extremes and the element join.
  1. bunch_params reconstruction. bunch_params_from_stats.py applied to the per-record
     sufficient statistics must reproduce the calc_bunch_params values the tracker
     stored at element ends. This shows the per-record datasets are sufficient.
  2. The banked energy equals the ledger's U_escaped column. The slices are the same and
     the bookkeeping paths are independent: wavefront_params at drain time against the
     zero-fill energy sum.
  3. Analytic against numerical propagation. Each banked slice's rms size at the exit,
     from the free-space ABCD map on its moment matrix at bank time, must match the rms
     of the FFT-propagated slice in the pulse file.
  4. Pulse pooling. The pooled whole-pulse sigma from per-slice params must match the
     moments computed directly from the concatenated pulse file.
  2e. The derived window. With no window stated, the window holds the slippage of the
     schedule, no light leaves it, no bank is kept, and the two sums of the slippage that
     setup records are equal, on a line with and without a chicane.
  5. Thread invariance. Every dataset of the stats, escaped and pulse files is identical
     at 1 and 8 threads, outside the groups meta/, params/, setup/ and timing/ of the
     stats file. The comparison is by dataset, since HDF5 headers embed creation times.
     Also zero-length wake elements of both polarities.
     The checks that read the escaped file set run.write_escaped. A run that does not
     keeps the pulse alone, whose lucifer/pulse rows are the escaped file's, and the
     bytes of the bank that the stats file states are held to the files on disk
     (bank_bytes.py).
  5b. The bank in blocks. The three files are the same with blocks of 1, 5 and 1000
     planes, each banked plane of the pulse is the escaped plane carried to the exit by
     a propagator written here, and the planes that leave an empty head are zero.
  6. Refusal. A dump_beam_at entry that matches no element is refused, and so is
     run.write_escaped with the bank off.
  7. The pre-run. The work count, the estimate of the walk and the count of thin slices
     that the stats file records (setup/, timing/, run/n_thin_slice) on an input file
     loaded under the measured floor, load_only stopping after the setup, and the
     refusal of a harmonic at which the load carries no shot noise.
  7a. The mode peak. On a segment followed by a drift, a quadrupole and a drift the power
     inside the split angle is the same to rounding at the element ends from the
     undulator's on. run/z_mode_peak must be the first of them, the first record within
     1e-12 of the largest, and not the one the last bit favors.
  7b. The step against the slice (run.step_slip_max). A stated step that slips the field
     by three planes is refused for a beam with noise and accepted with a warning for a
     quiet load, and a step that the lattice does not state is derived within the bound.
     The derived step is then read on segments of other lengths, at a bound of 1.05 and at a
     bound of 1 that a whole number of periods meets, and the two counts in the message of
     the refusal are each tried by a run.
  8. The frame series (run.dump_at_comb). One frame per stats record, a frame at an
     element end identical to that element's own dump, labels unique in every frame and
     following migration, the frame's element name and position against the record of
     the stats file, frames landing inside an element, and a run with frames whose stats
     file is identical to that of the same run without.
  9. A frame against the stats row it sits on. Per-slice bunching and transverse
     centroid from the frame's own particles, per-slice power from the field frame, and
     the reduced projections integrating to the row's power. Also a slice range
     cutting both files.
 10. The interlude's own steps (run.interlude_ds_step). The knob at zero reproduces
     the run that never named it byte for byte in the diag text file. Cutting a pipe
     reproduces tracking it whole, and a cut quadrupole reproduces a lattice split by
     hand into the same pieces. Rows and frames land inside a quadrupole and a pipe at
     the s the rows carry. The stats file is exact-sized against the rows written, and
     setup records the pieces in the stats file of a load_only run. A wake-carrying
     element is not cut, space charge on a seam interlude is refused, a zero-length
     kicker kicks, and the transcribed Genesis interlude refuses the knob. The particle
     records of a frame inside a cut element state the frame's own position and time.
 11. refposition in the two Genesis-format files means what Genesis means: the in-bunch
     coordinate of slice 1 in Genesis's order. That is 0 for the pulse file and the
     window length for the escaped file, unmoved by a drift along the lattice. The
     escaped file's slices are numbered tail to head. openPMD-beamphysics reads the
     pulse at zmin 0 with the live slices equal to the final field. Genesis itself
     imports the pulse and re-dumps it slice by slice with the same refposition. Genesis
     is an external reader, and a round trip through this program's own reader cannot
     stand in for it.
 12. The parity of the transverse grid. The exit power of the steady-state example at
     255 points against its 256, with the cell held.

Run by the validation suite. Exits nonzero on failure.
"""

from __future__ import annotations

import argparse
import os
import pathlib
import re
import shutil
import subprocess
import sys

import h5py
import numpy as np

from checkrec import group, purpose, record
from lucifer.flat import to_toml
to_groups = to_toml

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from bunch_params_from_stats import bunch_params_at, pool_wavefront, M_ELECTRON  # noqa: E402
from lucifer.stats import read_stats, same_data  # noqa: E402
from lucifer.beam import read_slices  # noqa: E402
from lucifer.field import read_escaped  # noqa: E402
import bank_bytes  # noqa: E402
import fieldio  # noqa: E402

import validate_bmad_stats  # noqa: E402  The standard's own conformance checker.

FAILED = False

# The windows below are slices of one wavelength on a segment whose step is three periods,
# so a step slips the field by three slices. run.step_slip_max refuses that for a beam that
# carries noise, since the start-up power is then three times too large. The rows here hold
# identities and not a level, so the key is at 0 and each run is the run that was recorded.

NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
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
  keep_escaped_field = T
  write_escaped = T
  dump_beam_at = "UND"
  dump_field_at = "UND"
  step_slip_max = 0
{extra}&end
"""

WRAP = """call, file = aramis_1seg.bmad
wiggler::*[FEL_METHOD] = unaveraged
"""

# The frame-series input file. A short segment, a coarse comb so the frame count stays small,
# and migration on so labels have to follow particles between slices.

FRAME_NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "aramis_1seg.bmad"
  out_root = "{root}"
  lambda0 = 1e-10
  beam.n_particle = 256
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
  step_slip_max = 0
{extra}&end
"""

# The pre-run input file. It is averaged, seeded so it reaches saturation in one segment at
# little cost, and loaded at 512 macroparticles in beamlets of 8. That is 64 beamlets,
# half the floor at which the source filter's convergence was measured, so the load
# standing and the thin-slice list both have something to report.

PRE_NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "aramis_1seg.bmad"
  out_root = "{root}"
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
  step_slip_max = 0
{extra}&end
"""

# The pre-run's segment followed by a drift, a quadrupole and a drift, for the mode peak.
# Those change the field by rounding alone, so the mode power is the same at the element
# ends from the undulator's on, and the peak record must be the first of them. The run
# starts from noise, since the mode power of the seeded pre-run is largest at the entrance.

PEAK_TAIL = """call, file = aramis_1seg.bmad
D1: drift, l = 0.44
QF: quadrupole, l = 0.08, k1 = 2.0
D2: drift, l = 0.24
SEGT: line = (UND, D1, QF, D2)
use, SEGT
"""

# The relative distance within which a record counts as the peak, peak_rel_tol of
# fel_stats_convergence in src/fel_stats_mod.f90.
PEAK_REL_TOL = 1e-12

# Zero-length wake elements of both polarities, for check 5a. A zero-length element
# carrying an sr wake is a standard Bmad idiom: a wake assigned over an element range or
# a class lands on zero-length members. What differs is whether the kick can act. With
# scale_with_length = F the kick acts, and the element must be tracked, take a record,
# and repeat coords/s at the plane where the element before it ended. With T the kick is
# identically zero (wake_mod scales by l$), so the element is skipped and the file must
# come out as though the wake were absent. WKT_NONE replaces the T pipes with plain ones
# for that comparison.
ZL_WAKE = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 15
beginning[beta_b] = 15
{wkt}
WKF: pipe, l = 0, sr_wake = {{amp_scale = 1, scale_with_length = F,
  longitudinal = {{1e12, 0, 0, 0.25, none}}}}
UND: wiggler, l = 0.45, l_period = 0.015, field_calc = helical_model, &
      b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light, &
      fel_method = averaged, ds_step = 0.015
SEG: line = (WKT, UND, WKF, WKT)
use, SEG
"""

WKT_WAKE = """WKT: pipe, l = 0, sr_wake = {amp_scale = 1, scale_with_length = T,
  longitudinal = {1e12, 0, 0, 0.25, none}}"""

WKT_NONE = """WKT: pipe, l = 0"""


def particle_frames(wd, root):
    """The particle frame of every record of a series, in record order."""
    files = list(wd.glob(f"{root}-[0-9]*.beam.h5"))
    return sorted(files, key=lambda p: int(p.name.split("-")[-1].split(".")[0]))


def h5_identical(fa, fb):
    """Whether two HDF5 files hold the same data, with meta/, params/, setup/ and
    timing/ excluded. setup/ follows from params/ and timing/ is the wall clock.

    meta/ holds provenance as datasets (manual sec-meta), since HDF5 caps an
    attribute at 64 kB. input_echo carries out_root and timestamp carries the clock, so
    any two runs differ in meta/. params/ records every key of the input file, the frame and
    dump switches among them, so two runs that differ only in what they write differ
    there and nowhere else. Nothing in either is physics. Only datasets are compared, so
    attributes do not enter.

    same_data counts NaN as equal to NaN, which the stats file needs. See lucifer.stats.
    """
    with h5py.File(fa) as a, h5py.File(fb) as b:
        names_a, names_b = [], []
        keep = lambda n, o: isinstance(o, h5py.Dataset) and not n.startswith(("meta/", "params/", "setup/", "timing/"))
        a.visititems(lambda n, o: names_a.append(n) if keep(n, o) else None)
        b.visititems(lambda n, o: names_b.append(n) if keep(n, o) else None)
        if sorted(names_a) != sorted(names_b):
            return False
        return all(same_data(a[n][()], b[n][()]) for n in names_a)


PURPOSE = (
    "The checks of this section examine the files that a run writes beside its result: the stats file, the "
    "frames and the dumps of the beam and of the field, the escaped file and the pulse file of the bank, and "
    "the quantities that setup records before the run tracks. No reference file is kept. Each check compares "
    "two routes to one quantity, or a file with the statement of its format, or the output of a run with the "
    "refusal or the count that the input requires. The value of every check is compared with an upper bound. "
    "A value that is a count of defects, a difference of two counts or a flag has the bound 0.5, so that the "
    "row passes for the value zero alone. The parts follow the order in which the script makes its checks, "
    "and the paragraph of each part states its runs."
)


def check(name, value, tol, note="", why=None):
    """Print one check and record it. ``why`` is the statement of the check, which
    checkrec.record writes to the results file for the page of levels."""
    global FAILED
    ok = value <= tol
    print(f"--- {name}: {value:.3e} (check {tol:.0e}) {note} {'ok' if ok else '** FAIL **'}")
    record(name, value, tol, "max", ok, why=why)
    if not ok:
        FAILED = True


def setup_values(stats_file, group="setup"):
    """The scalars of a stats file's setup/ group, or of another, name to value."""
    with h5py.File(stats_file, "r") as f:
        return {k: (v[()].decode().strip() if v.dtype.kind == "S" else v[()].item()) for k, v in f[group].items()}


# The paragraphs of the parts from the stats file to the pre-run, and the statements of their
# checks. A statement says what the value is, what it is compared with and the reason for
# the bound, and checkrec.record writes it to the results file for the page of levels. A
# check whose value is a count, or a flag that is 0 where its assertion holds, has the
# bound 0.5, which requires zero.

STATS_FILE_PART = (
    "The stats file of the run `dg` is examined ([](#sec-stats)). `dg` is one undulator segment of "
    "3.99 m of the Benchmark1-SASE line in the unaveraged model, at 8 threads: its lattice file "
    "calls `tests/bmad/aramis_1seg.bmad` and sets `fel_method`. The window contains 8 slices of "
    "one wavelength at 0.1 nm, each loaded with 512 macroparticles in beamlets of 8 with shot "
    "noise, and a seed of 10 kW is present. The run keeps the escaped field, writes the escaped "
    "file, and dumps the beam and the field at the end of the undulator. The integration step of "
    "the segment is three periods, which moves the field by three slices in a step. "
    "`run.step_slip_max` refuses that step for a beam with noise, and the runs of this section set "
    "the key to zero, since their rows test identities and not a level of the power. The first "
    "check applies the validator of the bmad-stats standard, `validate_bmad_stats.py`, which is "
    "written from the standard alone. The other checks examine what the validator cannot: the "
    "description that each dataset gives of itself, the record axis, the provenance in `meta/`, "
    "the coordinates of the slices, the extremes of the envelope, and the relation of the records "
    "to the elements of the lattice.")
VALIDATOR = (
    "The value is the number of failures that `validate_bmad_stats.validate` reports for the stats "
    "file among the requirements that the bmad-stats standard states with MUST. A file conforms to "
    "the standard when the number is zero.")
SELF_DESCRIBED = (
    "The value is the number of datasets of the stats file without a unit, a label or a "
    "description, added to the number of groups without a kind or a description. Every dataset is "
    "taken from the table of `lucifer.stats`, and none is addressed by its name. The row passes "
    "when the number is zero. The axes that the name of the row mentions are examined in the next "
    "row.")
AXES_LABEL = (
    "The value is the number of defects that are found when every dimension of every dataset is "
    "labelled from the attribute `axes` alone: a dataset whose number of dimensions differs from "
    "the number of its named axes, an axis named twice, a name that is not a coordinate of the "
    "file, and a dimension whose length differs from that of its coordinate. A program that reads "
    "the file without knowledge of the names of its datasets depends on these properties. The row "
    "passes when the number is zero.")
S_MONOTONE = (
    "The value is the number of pairs of consecutive records between which `coords/s` decreases. "
    "The record number is the axis of the file and the position is a variable on it, so that a "
    "position may be repeated and may not decrease. The row passes when the number is zero.")
REPEAT_BOUNDARY = (
    "The value is the number of pairs of consecutive records with equal `coords/s` and equal "
    "`coords/ix_ele`. Two records at one position are expected where an element of zero length is "
    "tracked, and they then belong to different elements. Two records at one position within one "
    "element would indicate a defect of the walk. The row passes when the number is zero.")
REPEAT_BOUNDARY_DG = REPEAT_BOUNDARY + (
    " The lattice of `dg` contains no element of zero length, so that the row is satisfied here "
    "without a repeated position, and the part on elements of zero length makes the check on a "
    "lattice that has one.")
ATTRIBUTE_CAP = (
    "The value is the number of attributes of the stats file that are byte strings of more than "
    "60000 bytes. HDF5 limits an attribute to 64 kB, and a text beyond the limit would be absent "
    "from the file. The threshold lies below 65495 bytes, the largest attribute that HDF5 writes. "
    "The row passes when the number is zero.")
META_DATASETS = (
    "The value is the number of attributes of the group `meta/` other than `kind` and "
    "`description`. The texts of the provenance, among them the echo of the input file and the "
    "text of the lattice file, are stored as datasets, to which the limit on the size of an "
    "attribute does not apply ([](#sec-meta)). The row passes when the number is zero.")
N_LATTICE_FILES = (
    "The value is the difference between `meta/n_lattice_files` and 2. The lattice file of `dg` "
    "calls a second file, and `meta/lattice_source` contains the text of the first alone, so that "
    "the count is the statement from which a reader learns that the stored text is not the whole "
    "lattice. The row passes when the count is 2.")
NO_LOCAL = (
    "The value is the number of the following that are found in `meta/` of the stats file: the "
    "dataset `user`, the dataset `cwd`, and a directory in `lattice_file`. A run records the name "
    "of the user and the working directory only with `run.record_environment`, which `dg` does not "
    "set, and it records a path as the name of the file. The row passes when the number is zero, "
    "and no other value of the file is examined.")
T_SLICE = (
    "The value is the largest magnitude of `t_slice + ct_slice/c` over the slices, in seconds. The "
    "grid of the slices is uniform in the time of arrival, so that the time of a slice is its "
    "`ct_slice` divided by the speed of light, without the reference velocity. The row passes when "
    "the value does not exceed $10^{-30}$ s. The times of the slices of this window are of the "
    "order of $10^{-18}$ s, so that the bound requires agreement to about one part in $10^{12}$ "
    "and not in every bit. A factor of the reference velocity, which differs from one by some "
    "parts in $10^{9}$, would exceed it.")
Z_SLICE = (
    "The value is the largest magnitude of `z_slice/(beta0 ct_slice) - 1` over the slices after "
    "the first, whose coordinate is zero, where `beta0` is formed in the script from `run/p0c` and "
    "the rest energy of the electron. The bound of $10^{-15}$ admits the rounding of two "
    "evaluations of `beta0`.")
SLICE_AXIS = (
    "The value is the difference between the length of the coordinate `slice` and `run/n_slice`. "
    "The positions `ct_slice`, `t_slice` and `z_slice` are variables on that axis. The row passes "
    "when the two are equal, and the values of the coordinate are not examined.")
ENVELOPE_POSITION = (
    "The value is the largest difference, in metres, between the extremes of $x$ and $y$ in "
    "`beam/slice/rel_max` and `beam/slice/rel_min` at the record of the end of the undulator and "
    "the extremes of the particles of the dump at that element, each taken about the stored "
    "centroid of its slice. The dump contains the particles that the record examined and stores "
    "$x$ and $y$ unchanged, so that the two are equal in every bit. The bound of $10^{-30}$ m lies "
    "below the spacing of the numbers that are compared.")
ENVELOPE_MOMENTUM = (
    "The value is the largest difference between the stored extremes of $p_x$, $p_y$ and $p_z$ at "
    "that record and those of the particles of the dump, divided by the larger magnitude of the "
    "two stored extremes of the slice. The dump stores a momentum in its own unit, and the "
    "conversion from the reference momentum on writing and back on reading is not exact in every "
    "bit. The bound of $10^{-12}$ admits the rounding of that conversion.")
ENVELOPE_TIME = (
    "The value is the largest magnitude, in seconds, of the sum of the largest offset in time of a "
    "slice and its smallest offset in position divided by $\\beta_0 c$, and of the same sum with "
    "the largest and the smallest exchanged, over the records and the slices with finite entries. "
    "The offset of a particle in time from the centroid is its offset in position divided by "
    "$-\\beta_0 c$. The row passes when the value does not exceed $10^{-30}$ s, which for offsets "
    "of the order of $10^{-18}$ s is not agreement in every bit.")
AT_END_COUNT = (
    "The value is the difference between the number of records that `coords/at_element_end` "
    "selects and `run/n_element_end`. The row passes when the two numbers are equal, and the "
    "positions of the selected records are not compared with the ends of the elements.")
AT_END_ALIGNED = (
    "The value is the difference between the length of `beam/bunch/centroid` along its first axis "
    "and the number of records that the mask selects. An array that is written at the ends of "
    "elements alone has one row for each selected record. The row passes when the two are equal, "
    "and this array alone is examined.")
RECORD_IN_ELEMENT = (
    "The value is the number of records whose `coords/s` lies outside the interval from `s_start` "
    "to `s_end` of the row of `lattice/` that `coords/ix_ele` names, with a margin of 1 nm. A plot "
    "of the layout joins the records to the elements through this index. The row passes when the "
    "number is zero.")

MOMENTS_PART = (
    "The stats file of `dg` is read again. Four checks compare moments that the file stores at the "
    "end of the undulator with the same quantities formed by a second route: the Twiss parameters "
    "and the emittances of each slice by `bunch_params_from_stats.py`, the row of the whole window "
    "from the moments of the slices ([](#sec-pool)), and the moments of an element end from those "
    "of its record. Three further checks examine the places at which the angular moments of the "
    "field are stored as numbers.")
BUNCH_PARAMS = (
    "The value is the largest relative difference, over the slices at the end of the undulator, "
    "between the results of `calc_bunch_params` of Bmad that the file stores and the values that "
    "`bunch_params_from_stats.py` forms from the moments of the same record. The quantities are "
    "the Twiss parameters, the emittances, the sizes and the dispersion in the planes $x$, $y$ and "
    "$z$, and the three emittances of the normal modes, which are compared as sorted sets because "
    "Bmad does not order them by magnitude. The bound of $10^{-6}$ admits the difference between "
    "the eigenvalue routine of numpy and `mat_eigen` of Bmad, which enters the emittances of the "
    "normal modes alone.")
POOLED = (
    "The value is the largest relative difference, over the entries, between the centroid and the "
    "sigma matrix of the whole window, `beam/bunch/centroid` and `beam/bunch/sigma`, and the same "
    "quantities assembled in the script from the moments and the live charge of the slices. The "
    "assembly adds to the sigma matrix of each slice the covariance of its centroid about the "
    "centroid of the window, displaces the longitudinal coordinate of slice $i$ by its velocity "
    "multiplied by $i - 1$ spacings of the slices, and applies the corresponding shear of $z$ by "
    "$p_z$. The row passes when the difference does not exceed $10^{-9}$.")
BETWEEN_GROUP = (
    "The value is 0 when the assembly of the preceding row without the covariance of the centroids "
    "of the slices differs from the stored sigma matrix by more than $10^{-3}$ in some entry, and "
    "1 otherwise. Without that term the longitudinal variance would be that of one slice and not "
    "that of the window. The row shows that the preceding comparison detects the omission of the "
    "term.")
END_MOMENTS = (
    "The value is the largest magnitude of the difference between `beam/slice/centroid` and "
    "`beam/slice/sigma` at the records that the mask of the element ends selects and "
    "`beam/slice_twiss/centroid` and `beam/slice_twiss/sigma`. The second pair is written from the "
    "first, so that the difference is expected to vanish. The row passes when it does not exceed "
    "$10^{-30}$ in the units of each entry.")
ANGLE_VALID = (
    "The value is the number of pairs of a record and a slice at which the flag "
    "`field/x/angle_moments_valid` differs from its expected value. The angular moments of the "
    "field are computed at the first record and at the ends of elements, in the slices whose power "
    "does not vanish, and the flag is expected at exactly those places. The row passes when the "
    "number is zero.")
ANGLE_NAN = (
    "The value is 0 when the angular centroid of `field/x/centroid` is NaN at every place where "
    "the flag is not set, and 1 otherwise. A moment that was not computed is stored as NaN, so "
    "that a reader can distinguish it from a value.")
ANGLE_FINITE = (
    "The value is 0 when the angular centroid of `field/x/centroid` is finite at every place where "
    "the flag is set, and 1 otherwise.")

BANK_PART = (
    "The escaped file, the ledger file and the stats file of `dg` are compared. The window of `dg` "
    "is fixed, so that light leaves it at its head. A plane that leaves is banked, "
    "`field/total/escaped_energy` is the energy that has left, and `field/total/pulse_energy` is "
    "the energy of the whole pulse. The energy of the banked planes is the sum of the column "
    "`energy` of the rows `wavefrontParams` of the escaped file, which is read with "
    "`lucifer.field.read_escaped`. The escaped energy of the ledger is taken from the last row of "
    "the ledger file, and the energy in the window is the sum of `field/total/energy` over the "
    "slices.")
BANK_LEDGER = (
    "The value is the relative difference between the energy of the banked planes and the escaped "
    "energy of the ledger. The first is formed from the moments of each plane when it is banked, "
    "and the second is accumulated by the ledger as planes leave the window, so that the two are "
    "independent. The row passes when the difference does not exceed $10^{-12}$.")
PULSE_SUM = (
    "The value is the largest relative difference, over the records, between `pulse_energy` and "
    "the sum of the energy in the window and `escaped_energy`. The row passes when the difference "
    "does not exceed $10^{-12}$.")
PULSE_BANK = (
    "The value is the relative difference between `escaped_energy` at the last record and the "
    "energy of the banked planes. The row passes when the difference does not exceed $10^{-12}$.")
PULSE_LEDGER = (
    "The value is the relative difference between `escaped_energy` at the last record and the "
    "escaped energy of the ledger. The row passes when the difference does not exceed $10^{-12}$.")
PULSE_MONOTONE = (
    "The value is the largest relative decrease of `pulse_energy` from one record to the next, and "
    "zero where it never decreases. The energy in the window decreases where light leaves it, and "
    "the energy of the whole pulse does not, since the power of this seeded segment grows "
    "throughout the run. The row passes when the decrease does not exceed $10^{-12}$. If the "
    "energy in the window decreased at no record the row would distinguish nothing, and a further "
    "row would then be recorded as failed.")
PULSE_WINDOW_FALLS = (
    "The row is recorded only when the energy in the window decreases at no record, and it then "
    "fails, since the preceding row would distinguish nothing.")
EXIT_WINDOW = (
    "The value is the relative difference between `run/exit_window_energy` and the energy in the "
    "window at the last record. The row passes when the difference does not exceed $10^{-12}$.")
EXIT_PULSE = (
    "The value is the relative difference between `run/exit_pulse_energy` and `pulse_energy` at "
    "the last record. The row passes when the difference does not exceed $10^{-12}$.")

PULSE_ALONE_PART = (
    "The run `dgp` is `dg` without `run.write_escaped`. The banked planes are then written to the "
    "pulse file alone, whose group `lucifer/pulse` contains the rows that the escaped file holds "
    "in `lucifer/escaped`. The last three checks compare the bytes of the bank that the stats file "
    "states before the run tracks, `setup/bank_bytes_h1`, with the sizes of the files in the "
    "directory, through `bank_bytes.py`.")
ALONE_FILES = (
    "The value is 0 when `dgp-pulse.wf.h5` is the only pulse file or escaped file of `dgp` in the "
    "directory, and 1 otherwise.")
ALONE_LISTED = (
    "The value is 0 when the attribute `files` of the group `run` of the stats file of `dgp` lists "
    "the pulse file and no name that contains `escaped`, and 1 otherwise.")
ALONE_ROWS = (
    "The value is the largest magnitude of the difference between the datasets `zTransmit` and "
    "`wavefrontParams` of `lucifer/pulse`, in the pulse files of `dgp` and of `dg`, and those of "
    "`lucifer/escaped` in the escaped file of `dg`. NaN is taken as equal to NaN, since the row of "
    "an empty plane is NaN. The rows are required to be identical, and the bound is zero.")
ALONE_IDENTICAL = (
    "The value is 0 when every dataset of the pulse file of `dgp` is equal to that of `dg`, and 1 "
    "otherwise. The escaped file is written beside the pulse file and does not alter it.")
BANK_BYTES_BOTH = (
    "The value is the relative difference between the bytes that the stats file of `dg` states for "
    "the bank of the fundamental and the sum of the sizes of its pulse file and its escaped file. "
    "The statement counts the planes, at 16 bytes for each point of the grid, and the rows of the "
    "group `lucifer/`, and it omits the headers and the chunk index of HDF5. The bound of "
    "$10^{-2}$, `TOLERANCE` of `bank_bytes.py`, admits that omission.")
BANK_BYTES_PULSE = (
    "The value is the relative difference between the bytes that the stats file of `dgp` states "
    "for the bank of the fundamental and the size of its pulse file. The bound of $10^{-2}$, "
    "`TOLERANCE` of `bank_bytes.py`, admits the headers and the chunk index of HDF5, which the "
    "statement omits.")
BANK_BYTES_PEAK = (
    "The value is the relative difference between the peak on disk that `bank_bytes.stated` "
    "returns for `dgp` and the size of its pulse file. The banked planes are written to the files "
    "that the run keeps and to no other, and the function returns the stated bytes of those files "
    "as the peak as well, so that the row repeats the comparison of the preceding one.")
BANK_BYTES_MISSING = (
    "The row is recorded only when the stats file of `dg` or of `dgp` states no bytes for the bank "
    "of the fundamental, and it then fails, since the three comparisons of the bytes are not made.")

WINDOW_PART = (
    "Two runs derive their window ([](#sec-window)). `dgw` is the segment of `dg` in the averaged "
    "model. `dgc` is a line of two undulators of 0.45 m with a chicane of four bends between them, "
    "whose delay is 3.5 wavelengths, tracked with the key `interlude_model` set to `bmad`. Neither "
    "run states `window_length`, and neither has a seed, since a seed would fill the slices ahead "
    "of the bunch and its light would leave the window. A derived window has slices ahead of the "
    "bunch for the whole slippage of the line, so that no light of the bunch leaves it. Both runs "
    "ask for the escaped file.")
WINDOW_NO_ESCAPE = (
    "The value is the largest `field/total/escaped_energy` over the records, in joules. No light "
    "leaves a derived window, and the bound is zero.")
WINDOW_NO_FILES = (
    "The value is the number of escaped files and pulse files of the run in the directory. Neither "
    "file is written when no plane is banked, and the bound is zero.")
WINDOW_NO_BANK = (
    "The value is zero when `setup/` of the stats file contains no dataset `bank_bytes_h<h>`, and "
    "it is `setup/n_slice_leaving` otherwise. A run from which no light leaves states no bank "
    "before it tracks, and the bound is zero. The row reads the stats file, and the header that "
    "its name mentions is not examined.")
HEADROOM_SUM = (
    "The value is 0 when `setup/slippage_wavelengths`, the slippage over the line that the "
    "schedule of the walk applies, is equal to `setup/headroom_wavelengths`, the slippage for "
    "which the derived window has slices ahead of the bunch, and 1 otherwise. Both are results of "
    "`fel_setup_slippage`, and equality in every bit is required.")
HEADROOM_SLICES = (
    "The value is the difference between `setup/n_slice_headroom` and the integer nearest to the "
    "headroom in wavelengths divided by the wavelengths of a slice, of which these runs have one. "
    "The row passes when the two are equal.")
CHICANE_ROTATIONS = (
    "The value is the difference between `setup/slippage_chicane` and the number of wavelengths "
    "that is expected of the chicanes of the line. The number is 0 for the line without a chicane "
    "and 3 for the chicane of `dgc`, the integer part of its delay of 3.5 wavelengths. The row "
    "passes when the two are equal.")

PROPAGATION_PART = (
    "The banked planes of `dg` are compared at the exit of the line by two routes. The analytic "
    "route applies the map of free space to the moments that each plane had when it was banked, "
    "over the distance $\\Delta z$ from its position of transmission to the exit. The numerical "
    "route takes the moments of the banked planes of the pulse file, which the program has "
    "propagated to the exit with its transform. The pulse file is read with h5py alone.")
PROPAGATION_RMS = (
    "The value is the largest relative difference of the rms sizes in $x$ and in $y$ between the "
    "two routes, over the banked planes whose summed intensity exceeds $10^{-6}$ of the largest. "
    "The analytic variance in $x$ is $\\sigma_{11} + 2\\Delta z\\,\\sigma_{21} + \\Delta z^2 "
    "\\sigma_{22}$. The numerical route differs from it because the transform is periodic: the "
    "light of a divergent plane that reaches the edge of the grid returns at the opposite edge. "
    "The row passes when the difference does not exceed $2 \\times 10^{-2}$.")
POOLED_SIGMA = (
    "The value is the relative difference between two evaluations of the variance in $x$ of the "
    "whole pulse, which `pool_wavefront` of `bunch_params_from_stats.py` forms from the planes of "
    "the window at the last record together with the banked planes. The banked planes enter the "
    "first evaluation with the moments of the analytic route and the second with the centroids and "
    "the variances of the numerical route, with energies proportional to the summed intensities of "
    "the planes at the same total. The row passes when the difference does not exceed $2 \\times "
    "10^{-2}$.")

THREADS_PART = (
    "`dg` is run again at one thread, as `dg1`. The planes that leave the window are held in a "
    "block of as many planes as the run has threads, so that the two runs also differ in the size "
    "of that block.")
THREADS = (
    "The value is 0 when every dataset of the stats file, of the escaped file and of the pulse "
    "file of `dg1` is equal to that of `dg`, and 1 otherwise. The groups `meta/`, `params/`, "
    "`setup/` and `timing/` are excluded, since they contain the name of the output, the keys of "
    "the input, the time of the run and its clocks. The files are compared dataset by dataset, "
    "because the headers of HDF5 contain the time at which a file was created.")

BLOCKS_PART = (
    "The planes that leave the window are held in a block of as many planes as the run has "
    "threads. When the block is full, the moments of its planes are computed, one plane in each "
    "thread, and the block is written (`fel_flush_bank`). After the walk the banked planes are "
    "read, propagated to the exit and exchanged into the order of the mesh, a block from each end "
    "of them at a time (`fel_finish_pulse`). The environment variable `LUCIFER_BANK_BLOCK` sets "
    "another number of planes. `dg` is repeated with blocks of 1 plane, of 5 planes, which leaves "
    "a part of a block at each end of the count, and of 1000 planes, which holds every plane until "
    "the walk has ended. In a further run, `dgd`, the bunch fills the tail half of the window and "
    "no seed is present, so that the planes that leave first are empty. `dgd` is repeated with "
    "blocks of 1 plane and of 1000 planes.")
BLOCKS_SAME = (
    "The value is 0 when every dataset of the stats file, of the escaped file and of the pulse "
    "file of each of the three runs is equal to that of `dg`, whose block has 8 planes, and 1 "
    "otherwise.")
BLOCKS_ODD = (
    "The value is 0 when the number of banked planes of `dg` is odd, and 1 otherwise. With an odd "
    "number one plane remains in the middle of the exchange, so that this case of "
    "`fel_finish_pulse` is exercised.")
DRIFT_PLANE = (
    "The value is the largest difference, relative to the peak magnitude of the plane, between a "
    "banked plane of the pulse file and the corresponding plane of the escaped file after the "
    "script has propagated it through free space from its position of transmission $z_t$ to the "
    "exit at $s$. The escaped file holds each plane as it left the window. The script uses the "
    "transform of numpy and the paraxial propagator $\\exp[-i (s - z_t) \\lambda k_\\perp^2 / "
    "4\\pi]$, so that the place of each plane in the mesh, its position of transmission and its "
    "propagation are tested together. The row passes when the difference does not exceed "
    "$10^{-12}$.")
DRIFT_MOVES = (
    "The value is 0 when the propagation changes some plane by more than 0.1 of its peak "
    "magnitude, and 1 otherwise. The preceding row could otherwise be satisfied by planes that "
    "were not propagated.")
EMPTY_LAST = (
    "The value is 0 when the rows of `lucifer/pulse/wavefrontParams` of `dgd` whose angular "
    "centroid is NaN number at least one, are the last rows of the dataset, and have a power of "
    "zero, and 1 otherwise. The mesh runs from the tail of the pulse, so that the planes that left "
    "first are its last planes.")
EMPTY_ZERO = (
    "The value is the largest magnitude of the field, in V/m, in those planes of the pulse file "
    "and of the escaped file of `dgd`. An empty plane is written as zeros, and the bound is zero.")
EMPTY_BLOCKS = (
    "The value is 0 when every dataset of the stats file, of the escaped file and of the pulse "
    "file of `dgd` is unchanged with blocks of 1 plane and of 1000 planes, and 1 otherwise. The "
    "empty planes are counted as they leave and are written when the first plane with light has "
    "left, and the size of the block is not to alter the result.")

ZERO_LENGTH_PART = (
    "The lattice is a helical undulator of 0.45 m in the averaged model among three pipes of zero "
    "length that have a short-range wake ([](#sec-seam)). The wake of the pipe `WKF`, which "
    "follows the undulator, has `scale_with_length = F`, so that its kick acts: the element is "
    "tracked and takes a record at the position at which the undulator ended. The wake of the two "
    "pipes `WKT`, at the ends of the line, has `scale_with_length = T`, so that its kick vanishes "
    "with the length, and the elements are omitted from the walk. The run `zlw` has this lattice, "
    "and the run `zlwn` the same lattice with pipes `WKT` without a wake. Both have the input of "
    "`dg` and run at 4 threads.")
ZERO_LENGTH_REPEAT = (
    "The value is $1/n - 1$, where $n$ is the number of pairs of consecutive records of `zlw` with "
    "equal `coords/s`, and 0 where there is none. The record of `WKF` repeats the position of the "
    "end of the undulator. The value does not exceed the bound of 0.5 for any $n$, so that the row "
    "cannot fail. The number of the repeats and their elements are printed and not examined.")
ZERO_LENGTH_SAME = (
    "The value is 0 when every dataset of the stats file of `zlw` outside `meta/`, `params/`, "
    "`setup/` and `timing/` is equal to that of `zlwn`, and 1 otherwise. An element of zero length "
    "whose wake cannot act is omitted from the walk, so that the file is that of a lattice without "
    "the wake.")

ENVIRONMENT_PART = (
    "`dg` is run with `run.record_environment`, at 2 threads, as `dgenv`.")
ENVIRONMENT = (
    "The value is the difference between 2 and the number of the datasets `user` and `cwd` that "
    "are found in `meta/` of the stats file of `dgenv`. The two are written only when the input "
    "asks for them, and the first part of the section shows their absence from a run that does "
    "not. The row passes when both are present.")

REFUSALS_PART = (
    "Two inputs that differ from that of `dg` in one key are run at 4 threads, and each is "
    "required to be refused.")
REFUSE_DUMP = (
    "The value is 0 when the run with a second entry `NO_SUCH_ELEMENT` in `dump_beam_at` ends with "
    "a nonzero status and its output contains that name, and 1 otherwise. An entry of the list "
    "that matches no element of the lattice is an error of the input.")
REFUSE_ESCAPED = (
    "The value is 0 when the run with `write_escaped` and with `keep_escaped_field = F` ends with "
    "a nonzero status and prints `WRITE_ESCAPED = T KEEPS THE ESCAPED FILE`, and 1 otherwise. The "
    "escaped file is written from the bank, which that run does not keep.")

PRE_RUN_PART = (
    "The run `pre` is the segment of `dg` in the averaged model at 4 threads, with the source "
    "filter at its default and without a request for the escaped file or for a dump. Each slice is "
    "loaded with 512 macroparticles in beamlets of 8, which is 64 beamlets. The checks read from "
    "the stats file what the program records before and after it tracks: the counts of the work, "
    "the estimate of the time of the walk, the number of beamlets, the number of thin slices and "
    "the measured time of the walk.")
PRE_PRODUCT = (
    "The value is the relative difference between `setup/particle_steps` and the product of "
    "`setup/n_fel_step` and `setup/n_macroparticle`. The row passes when the difference does not "
    "exceed $10^{-12}$.")
PRE_ESTIMATE = (
    "The value is 0 when `timing/estimate_walk` is positive and `timing/estimate_machine` contains "
    "`M3 Max`, and 1 otherwise. The estimate is formed before the run tracks from rates that were "
    "measured on one computer, which the second dataset names. The row requires the presence of "
    "the estimate and of that name, and it does not judge the time.")
PRE_BEAMLETS = (
    "The value is the difference between `setup/beamlets_per_slice` and 64. The number is half of "
    "the 128 beamlets below which a slice is counted as thin. The row passes when the number is "
    "64, and the warning of the printout that its name mentions is not examined.")
PRE_THIN = (
    "The value is 0 when `run/n_thin_slice` is positive, and 1 otherwise. A slice is counted as "
    "thin when, at the record of the mode peak, it has fewer than 128 beamlets or more than 0.1 of "
    "its power outside the split angle, so that the slices of this run are counted.")
PRE_CLOCK = (
    "The value is 0 when `timing/walk`, the measured time of the walk, is positive, and 1 "
    "otherwise. The time is recorded beside the estimate and is not compared with it.")

MODE_PEAK_PART = (
    "The run `peak` is the segment of `pre` followed by a drift of 0.44 m, a quadrupole of 0.08 m "
    "and a drift of 0.24 m, without a seed, at 4 threads. The field is not amplified after the "
    "undulator, and its propagation through free space leaves its angular spectrum unchanged, so "
    "that the power inside the split angle is the same within rounding at the records of the "
    "element ends from the end of the undulator onward. The run starts from noise, because the "
    "mode power of a seeded run is largest at the entrance. `run/z_mode_peak` is the position of "
    "the first record whose mode power is within $10^{-12}$ of the largest, `peak_rel_tol` of "
    "`fel_stats_convergence`. The strict maximum among records that agree within rounding would be "
    "decided by the last bit.")
MODE_PLATEAU = (
    "The value is the number by which the records of the plateau fall short of three. The plateau "
    "contains the records whose power inside the split angle, the sum of "
    "`field/total/power_inside_angle` over the slices, is within $10^{-12}$ of the largest. The "
    "end of the undulator and the ends of the elements after it are expected among them. The row "
    "passes when the plateau has at least three records. Their positions are printed and not "
    "examined.")
MODE_FIRST = (
    "The value is the distance, in metres, between `run/z_mode_peak` and the position of the first "
    "record of the plateau, which the rule of the program selects. The row passes when the "
    "distance does not exceed 1 nm. The position is not compared with the end of the undulator, "
    "which the name of the row mentions.")

STEP_PART = (
    "The input of `pre` is run with `load_only` and without the line that sets `step_slip_max` to "
    "zero, so that `run.step_slip_max` has its default of 1.05, at 4 threads. In the first five "
    "checks the window has slices of one wavelength, and the step of the segment, three periods, "
    "moves the field by three slices in a step, for which the power of a start from noise is three times too large "
    "([](#sec-element)). The step is one period in the lattice `step_one.bmad`, and "
    "`step_unset.bmad` states none. The other checks change the length of the segment and the "
    "spacing of the slices. A run with `load_only` stops after its setup, which the stats "
    "file records.")
STEP_REFUSED = (
    "The value is 0 when the run at the step of three periods with shot noise ends with a nonzero "
    "status, its message `SLIPS THE FIELD BY ... PLANES` gives a number within 0.006 of 2.99, and "
    "the message contains `ds_step AT OR BELOW`, and 1 otherwise. The number 2.99 is the slippage "
    "of that step in planes of the field.")
STEP_ONE = (
    "The value is `setup/step_slip`, the slippage of one integration step in planes of the field, "
    "of the run at a step of one period, and it is 99 where the run is refused. The bound of 1.05 "
    "is the default of `run.step_slip_max`.")
STEP_DERIVED = (
    "The value is `setup/step_slip` of the run on the lattice that states no step, and it is 99 "
    "where the run is refused. A step that the lattice does not state is derived at setup within "
    "the bound of `run.step_slip_max`, whose default is 1.05.")
STEP_FROM = (
    "The value is 0 when `setup/step_from` of the run on the lattice that states no step is "
    "`slice`, and 1 otherwise. The dataset names what set the step of the first FEL element, and "
    "the value `slice` states that the bound on the slippage set it.")
STEP_QUIET = (
    "The value is 0 when the run at the step of three periods with `shot_noise = F` ends with a "
    "status of zero and prints the warning `! step slippage / plane = 2.99, above 1.05`, and 1 "
    "otherwise. The bound refuses a stated step for a beam with noise alone, and a quiet load is "
    "accepted with a warning.")
DERIVED_REFUSED = (
    "The segment is given a length of 4, 5, 6, 7, 8, 9, 10, 13, 17, 21, 25 or 266 periods and no "
    "step, at 4 wavelengths a slice and the default bound of 1.05 planes. The value is the number "
    "of these runs that are refused. A step that the program derives is within the bound from "
    "which it is derived, so that the count is required to be zero.")
DERIVED_SLIP = (
    "The value is the largest `setup/step_slip` of the same runs, the slippage of one integration "
    "step in planes of the field, and it is 99 where one is refused.")
DERIVED_FEWEST = (
    "The value is the number of runs in which the steps of the segment are not the fewest that "
    "satisfy the two bounds: the runs of the two checks above, and seven runs at 8 wavelengths a "
    "slice, in which the gain sets the step. The largest accepted step is the largest whole number "
    "of periods whose slippage is within 1.05 planes and whose length is within a twentieth of "
    "`setup/gain_length_1d`, and the fewest steps are the periods of the segment divided by that "
    "number and rounded up. A run that is refused is counted.")
DERIVED_WHOLE = (
    "The bound is 1, and the wavelength is that at which one period slips the field by one "
    "wavelength, less a part in 1e12. The largest step is then as many periods as a slice has "
    "wavelengths, and rounding moves the quotient that gives it below the whole number. The value "
    "is the number of runs that are refused or whose steps are not the fewest, of segments of 8, "
    "12, 30 and 41 periods at 2, 3 and 4 wavelengths a slice.")
STEP_COUNTS = (
    "The message of the refusal gives a largest `ds_step` and a smallest `window.n_wavelength`. "
    "Each is tried by a run, which has to be accepted, and so is the step of one step fewer and "
    "the spacing of one wavelength fewer, which have to be refused. The value is the number of the "
    "sixteen runs that do otherwise and of the messages whose two counts are not those of the "
    "arithmetic. They follow four refusals: steps of 3 and 4 periods at the bound of 1.05, and "
    "steps of 4 and 8 periods at the bound of 1 and the wavelength of the check above, where a "
    "count that follows the last bit of its quotient is one too large.")

LOAD_ONLY_PART = (
    "The run `pre2` is `pre` with `load_only`, and the input `pre_h` is that of `pre` with "
    "`harmonics = 1, 5`. Both run at 4 threads.")
LOAD_ONLY_SAME = (
    "The value is 0 when every value of `setup/` of `pre2` is equal to that of `pre`, every value "
    "of `timing/` of `pre2` other than the clocks `init_beam` and `init_field` is equal to that of "
    "`pre`, and both files contain those two clocks, and 1 otherwise. A run with `load_only` "
    "performs the setup of the run and stops, so that it records the same setup and the same "
    "estimate.")
LOAD_ONLY_RECORDS = (
    "The value is `run/n_record` of `pre2`, the number of records of the stats file. A run with "
    "`load_only` tracks nothing, and the row passes when the number is zero.")
HARMONIC_REFUSED = (
    "The value is 0 when the run with the fifth harmonic ends with a nonzero status and prints "
    "`BEAMLET_SIZE TO 11`, and 1 otherwise. A beamlet of $n$ macroparticles has shot noise at the "
    "harmonics up to $(n - 1)/2$, so that the fifth harmonic of a beam in beamlets of 8 would "
    "start from no noise. The message names 11, the smallest size that has noise at that harmonic.")


def headroom_checks(tag, stats_file, n_wavelength, chicane):
    """The two sums setup records, the schedule's slippage over the line and the slippage
    a derived window holds headroom for, come from one routine and must agree exactly, and
    the headroom's slices are nint of the wavelengths over n_wavelength. ``chicane`` is
    the rotations the line's chicanes must contribute."""
    s = setup_values(stats_file)
    terms = (f"[{s['slippage_wavelengths']:.6f} wavelengths: {s['slippage_undulator']:.6f} in undulator steps, "
             f"{s['slippage_interlude']} in interludes and at the end, {s['slippage_chicane']} in chicanes]")
    check(f"window: {tag}'s headroom is the schedule's slippage, the two recorded sums equal (0 = yes)",
          0.0 if s["slippage_wavelengths"] == s["headroom_wavelengths"] else 1.0, 0.5, note=terms,
          why=HEADROOM_SUM)
    check(f"window: {tag}'s headroom slices are nint(slippage / n_wavelength) (count)",
          abs(s["n_slice_headroom"] - round(s["headroom_wavelengths"] / n_wavelength)), 0.5,
          note=f"[{s['n_slice_headroom']} slices of headroom]", why=HEADROOM_SLICES)
    check(f"window: {tag}'s chicanes contribute {chicane} rotations (count)", abs(s["slippage_chicane"] - chicane), 0.5,
          why=CHICANE_ROTATIONS)


def run(exe, wd, name, text, threads="8", env=None):
    (wd / (name + ".toml")).write_text(to_groups(text))
    r = subprocess.run([str(exe), name + ".toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin", **(env or {})})
    if r.returncode != 0:
        print(f"FAIL: {name} exited {r.returncode}:\n{r.stdout[-3000:]}\n{r.stderr[-1000:]}")
        sys.exit(1)
    return r



# The interlude's own steps (run.interlude_ds_step). Tao's comb has two halves.
# comb_ds_save is the first: save_a_bunch_step selects among positions a tracker already
# reaches. The interlude step is the second, tao_lattice_calc_mod's n_slice branch,
# which cuts an element that would otherwise be crossed in one map. The lattice is a
# wiggler, a quadrupole whose fringes are live, a pipe and a wiggler. A cut element of
# each kind is exercised, and the wigglers keep their own steps either way.

INT_LAT = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 8.53711
beginning[alpha_a] = -0.703306
beginning[beta_b] = 17.3899
beginning[alpha_b] = 1.40348
UND: wiggler, l = 0.3, l_period = 0.015, field_calc = helical_model,
     b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light,
     fel_method = averaged, ds_step = 0.015
QF: quadrupole, l = 0.20, k1 = 8.0, fringe_type = full
P1: pipe, l = 0.40
SEG: line = (UND, QF, P1, UND)
use, SEG
"""

INT_NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 256
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beamlet_size = 8
  seed_power = 5e3
  seed_waist_size = 30e-6
  grid_n_pts = 64
  grid_half_width = 2e-4
  ran_seed = 999
  comb_ds_save = 0.02
  write_diag = T
{extra}&end
"""


# The paragraphs of the parts from the frame series on, and the statements of their checks. A
# statement is the text of a note on the page of levels: what the value is, what it is compared
# with and the reason for the bound, where the script has one. Checks that differ in a quantity
# or in a count share one statement.

G_FRAMES = (
    "With `run.dump_at_comb` the program writes a frame of the beam and a frame of the field at every "
    "record of the stats file. The run is one segment of the Benchmark1-SASE line, the undulator `UND` "
    "of 3.99 m of `aramis_1seg.bmad`, in the averaged model, in a window of 8 slices of one wavelength "
    "at 0.1 nm, with 256 macroparticles per slice in beamlets of 8, shot noise, a seed of 10 kW, "
    "`run.comb_ds_save = 1.0`, the slice migration on and a dump of the beam at the end of `UND`, at 4 "
    "threads. The step of the segment is three periods, which slips the field by three slices, and "
    "`run.step_slip_max = 0` admits it. The comb places records inside the undulator as well as at its "
    "ends. A second run is the same input without the frames and without the dump. A third run is the "
    "input in the unaveraged model, through a lattice file that sets `fel_method = unaveraged` on every "
    "wiggler, without the migration and the dump and with `run.device = \"off\"`.")
W_FR_COUNT = (
    "The value is the difference between the number of frames that the run wrote, the particle files "
    "`fr-<n>.beam.h5` or the field files `fr-<n>.wf.h5`, and the number of records of its stats file. "
    "One frame is written at every record, and the bound of 0.5 admits no difference.")
W_FR_SETUP = (
    "The value is the difference between `setup/n_frame` of the stats file, the number of frames that "
    "setup computes from the schedule of the records before the run tracks, and the number of particle "
    "frames that the run wrote. The bound of 0.5 admits no difference.")
W_FR_END = (
    "The run also dumps the beam at the end of `UND` through `run.dump_beam_at`. The value is 0 when at "
    "least one particle frame of the series has the datasets of that dump, each identical in every "
    "value, outside the groups `meta`, `params`, `setup` and `timing`, and 1 otherwise, and the bound of "
    "0.5 separates the two values. The frame at the end of an element and the dump of that element are "
    "written by one routine from one state. The criterion does not require that the matching frame be "
    "the one at the end of the element, and it compares no attribute.")
W_FR_UNIQUE = (
    "The value is the number of labels, the record `id` of the particles, that occur more than once "
    "within a frame, summed over the frames. A label identifies one macroparticle, and the bound of 0.5 "
    "admits no repetition.")
W_FR_NEW = (
    "The value is the number of labels of the last frame that the first frame does not contain. The "
    "migration moves a macroparticle to another slice or removes it from the window. A label that the "
    "first frame does not contain would belong to a macroparticle that was created or labelled again "
    "during the run, and the bound of 0.5 admits none.")
W_FR_MOVED = (
    "The slice of a label is found from the numbers of particles of the patches of its frame. The value "
    "is 0 when at least one label is in different slices in the first frame and in the last, and 1 "
    "otherwise, and the bound of 0.5 separates the two values. The row shows that the migration acted in "
    "the run, without which the two rows on the labels would not test that a label follows its "
    "macroparticle.")
W_FR_ATTR = (
    "The value is the number of frames whose attribute `elementName` of the group `lucifer/frame` "
    "differs from the name of the element of the corresponding record of the stats file, or whose "
    "attribute `sPosition` differs from the position of that record by more than 1e-9 m. The bound of "
    "0.5 admits no such frame.")
W_FR_UND = (
    "The value is 0 when the group `lucifer/frame` of the last frame, which lies at the end of the "
    "undulator, has the attributes `aw`, `ku`, `helical`, `tilt` and `felMethod`, and 1 otherwise, and "
    "the bound of 0.5 separates the two values. A reader of the frame forms the oscillation in the "
    "undulator from these attributes. The criterion is their presence, and their values are not "
    "compared.")
W_FR_SAME = (
    "The value is 0 when the stats file of the run with frames and that of the second run, without "
    "frames, have the same datasets outside the groups `meta`, `params`, `setup` and `timing`, each "
    "identical in every value, and 1 otherwise, and the bound of 0.5 separates the two values. The "
    "writer of a field frame rotates the record of the field into the order of time and restores it, and "
    "the row shows that the run is unchanged by the writing. The dumps of the two runs are not compared.")
W_UA_EXIT = (
    "A frame inside an unaveraged segment is written in coordinates whose transverse momentum contains "
    "the oscillation in the undulator. The value is the exit status of the third run, in the unaveraged "
    "model, and the bound of 0.5 admits the status zero alone.")
W_UA_SERIES = (
    "The value is 0 when the run in the unaveraged model wrote more than one particle frame, and 1 "
    "otherwise, and the bound of 0.5 separates the two values.")
W_UA_METHOD = (
    "The value is the number of particle frames of the run in the unaveraged model, from the second "
    "frame on, whose attribute `felMethod` of the group `lucifer/frame` is not `Unaveraged`. The first "
    "frame lies at the beginning of the lattice, before the segment, and is not examined. The bound of "
    "0.5 admits no such frame.")
W_FR_INSIDE = (
    "The value is 0 when at least two particle frames of the first run name the element `UND` at a "
    "position strictly between 0 and 3.99 m, the ends of the undulator, and 1 otherwise, and the bound "
    "of 0.5 separates the two values. A comb that wrote frames at the ends of the elements alone would "
    "satisfy every other row of this part.")

G_FRAME_ROW = (
    "A frame and the record of the stats file at the same position are two outputs of one state of the "
    "run, and each quantity of the record can be formed again from the frame. The run is that of the "
    "frame series in the averaged model, without the migration and without the dump, with "
    "`run.dump_reduced = T`, at 4 threads. The particles of a frame are read with "
    "`lucifer.beam.read_slices` at the wavelength of 0.1 nm and the spacing of the slices of the run.")
W_FV_BUNCH = (
    "The value is the largest absolute difference, over the slices of every particle frame, between the "
    "bunching formed here from the particles of the frame, the magnitude of the weighted mean of exp(i "
    "theta), and `beam/slice/bunching` of the corresponding record. The frame contains the coordinates "
    "of the tracker, so that the two numbers are the same sum over the same particles.")
W_FV_CENTROID = (
    "The value is the largest absolute difference, over the slices of every particle frame, between the "
    "weighted means of x, px, y and py of the particles of the frame and the first four components of "
    "`beam/slice/centroid` of the corresponding record, with x and y in meters and px and py divided by "
    "the reference momentum. The frame contains the coordinates of the tracker, inside the undulator as "
    "at its ends, and no conversion is applied, so that the two differ by the rounding of a weighted "
    "mean, which the bound of 1e-14 admits.")
W_FV_POWER = (
    "The value is the largest relative difference, over the slices of every field frame, between the "
    "power formed here from the field of the frame, the sum of |E|^2 over the transverse grid multiplied "
    "by the area of a cell and divided by 2 Z0, and `field/total/power` of the corresponding record. Z0 "
    "is the product of the permeability of free space and the speed of light, with the constants of "
    "Bmad.")
W_FV_XY = (
    "With `run.dump_reduced` the stats file contains projections of the intensity of the field. The "
    "value is the largest relative difference, over the records, between `field/x/reduced/xy_intensity` "
    "summed over the transverse grid and multiplied by the area of a cell, and `field/x/power` summed "
    "over the slices. Rule F16 of `docs/BMAD-STATS-EXT-FEL.md` states this identity. Both quantities are "
    "datasets of the stats file, and no frame is read.")
W_FV_SX = (
    "The value is the largest relative difference, over the records and the slices, between "
    "`field/x/reduced/slice_x_intensity` summed over x and multiplied by the area of a cell, and "
    "`field/x/power` of the slice. Rule F16 of `docs/BMAD-STATS-EXT-FEL.md` states this identity. Both "
    "quantities are datasets of the stats file, and no frame is read.")

G_RANGE = (
    "With `run.dump_slice_first` and `run.dump_slice_last` a frame contains the slices of the stated "
    "range alone. The input of the frame series is run in the averaged model, without the migration and "
    "without the dump, with the range of slices 3 to 5 of the 8 slices of the window, at 4 threads, and "
    "the last frame of the beam and the last frame of the field are examined. A further input states the "
    "range 4 to 99.")
W_RG_COUNT = (
    "The value is the difference between the number of slices that the last frame contains, the particle "
    "patches of the beam frame or the planes of the mesh of the field frame, and 3, the number of slices "
    "of the range. The bound of 0.5 admits no difference.")
W_RG_Z = (
    "The value is the difference between the first component of `gridGlobalOffset` of the mesh of the "
    "last field frame and the same component of the last field frame of the frame series, which contains "
    "the whole window, increased by the spacing of the slices multiplied by `sliceFirst` - 1. A mesh "
    "whose origin did not follow the range would displace the field of the range from its slices in a "
    "reader of the openPMD standard, while the times of the particles of the range remain those of their "
    "slices.")
W_RG_XY = (
    "The value is the larger of the differences of the two transverse components of `gridGlobalOffset` "
    "between the same two field frames. The range selects slices and leaves the transverse grid "
    "unchanged.")
W_RG_REFUSE = (
    "The input states the range of slices 4 to 99 in the window of 8 slices. The value is 0 when the "
    "exit status is not zero and the output contains `INSIDE THE WINDOW`, and 1 otherwise, and the bound "
    "of 0.5 separates the two values.")

G_INTERLUDE = (
    "With `run.interlude_ds_step` an element between two FEL segments is divided into pieces, max(1, "
    "int(1.01 L / ds)) of them for an element of length L, so that records of the stats file and frames "
    "lie inside it. The lattice is an averaged undulator of 0.3 m, a quadrupole of 0.20 m with `k1 = 8` "
    "and full fringe fields, a pipe of 0.40 m and the same undulator again. The input is a steady state "
    "of 3000 A at 0.1 nm with 256 macroparticles in beamlets of 8, a seed of 5 kW, the source filter off "
    "and `run.comb_ds_save = 0.02`. The tracked runs are made at 8 threads, and each writes the "
    "diagnostic text file (`run.write_diag`), which has one row for each record of a steady state and "
    "whose last row gives the exit power and the exit rms size in x. At a step of 0.04 m the quadrupole "
    "is divided into 5 pieces and the pipe into 10, and at 0.15 m the pipe is divided into 2 and the "
    "quadrupole is tracked whole. The quadrupole lies from 0.3 to 0.5 m and the pipe from 0.5 to 0.9 m.")
W_INT_OFF = (
    "The input is run without the key and with `run.interlude_ds_step = 0`. The value is 0 when the "
    "diagnostic text files of the two runs are identical in every byte, and 1 otherwise, and the bound "
    "of 0.5 separates the two values. Zero is the default of the key, under which every element between "
    "segments is tracked whole. The stats files of the two runs are not compared.")
W_INT_PIPE = (
    "The value is the relative difference of the exit power or of the exit rms size in x between the run "
    "at a step of 0.15 m, in which the pipe alone is divided, and the run in which every element is "
    "tracked whole. A pipe is a drift, whose map composes exactly, so that the division changes the "
    "result by rounding alone.")
W_INT_HAND = (
    "The value is the relative difference of the exit power or of the exit rms size in x between the run "
    "at a step of 0.04 m and a run without the key on a lattice with 5 quadrupoles and 10 pipes of 0.04 "
    "m in their place. The divided quadrupole is not compared with the whole one, since the map of a "
    "quadrupole of Bmad does not compose exactly. `element_slice_iterator` of Bmad keeps the fringe "
    "fields at the two ends of the element, where each quadrupole of the divided lattice has its own "
    "pair, and the row shows that this difference lies below the bound.")
W_INT_ROWS = (
    "The value is the difference between the number of rows of the diagnostic text file whose position "
    "lies strictly inside the element, by more than 1e-9 m from each end, and the expected number: none "
    "inside the quadrupole in the run that tracks it whole, 4 inside the quadrupole of 5 pieces and 9 "
    "inside the pipe of 10 pieces. The bound of 0.5 admits no difference.")
W_INT_ROWS_PIPE = (
    "The value is the sum of the difference between 1 and the number of rows strictly inside the pipe, "
    "and the number of rows strictly inside the quadrupole, in the run at a step of 0.15 m. The pipe of "
    "0.40 m is divided into 2 pieces and the quadrupole of 0.20 m is not divided, and the bound of 0.5 "
    "admits neither a difference nor a row inside the quadrupole.")
W_INT_NREC = (
    "The value is the difference between the number of records of `coords/s` of the stats file of the "
    "run at a step of 0.04 m and the number of rows of its diagnostic text file. Setup computes the "
    "number of records from the schedule before the run tracks, and the datasets of the stats file have "
    "that size, so that a difference would show that setup and the walk place a record differently. The "
    "bound of 0.5 admits no difference.")
W_INT_STEP = (
    "The value is the difference between `params/run/interlude_ds_step` of the stats file of the run at "
    "a step of 0.04 m and 0.04.")
W_INT_FRAMES = (
    "The run at a step of 0.04 m is repeated with `run.dump_at_comb`. The value is the difference "
    "between the number of particle frames of that run and the number of rows of the diagnostic text "
    "file of the run without frames. One frame is written at every record, and the bound of 0.5 admits "
    "no difference.")
W_INT_FRAME_S = (
    "The value is the largest difference between the attribute `sPosition` of the group `lucifer/frame` "
    "of a frame and the position of the row of the same index in the diagnostic text file of the run "
    "without frames.")
W_INT_FRAMES_IN = (
    "The value is the difference between the number of frames whose `sPosition` lies strictly inside the "
    "pipe, by more than 1e-9 m from each end, and 9, the number of the ends of pieces inside a pipe of "
    "10 pieces. The bound of 0.5 admits no difference.")
W_INT_SETUP = (
    "The input at a step of 0.04 m is run with `run.load_only`, which stops the run after setup. The "
    "value is 0 when `setup/n_interlude_piece` of its stats file is 15, the 5 pieces of the quadrupole "
    "and the 10 of the pipe, and `setup/n_interlude_element` is 2, and 1 otherwise, and the bound of 0.5 "
    "separates the two values.")
W_INT_SETUP0 = (
    "The value is `setup/n_interlude_piece` of the stats file of a run with `run.load_only` and without "
    "the key. No element is divided, and the bound of 0.5 admits the value zero alone.")
W_INT_WAKE = (
    "The pipe is given a short-range wake of Bmad whose table is zero at every point, and the input is "
    "run at a step of 0.04 m. The value is the number of rows of the diagnostic text file strictly "
    "inside the pipe. Bmad applies the short-range wake of an element once in a passage, as one kick for "
    "the length of the element, and a divided element would receive one kick for each piece, so that the "
    "walk tracks an element with a wake whole. The bound of 0.5 admits no row.")
W_INT_WAKE_Q = (
    "The value is the difference between the number of rows strictly inside the quadrupole and 4, in the "
    "run whose pipe has the wake of zero. The quadrupole has no wake and is divided into 5 pieces as "
    "before, and the bound of 0.5 admits no difference.")
W_INT_WAKE_P = (
    "The value is the relative difference of the exit power between the run whose pipe has the wake of "
    "zero and the run at a step of 0.04 m without a wake. The wake vanishes, so that the two runs differ "
    "in the division of the pipe alone, which changes the map of a drift by rounding.")
W_INT_GENESIS = (
    "The input at a step of 0.04 m is run with `run.interlude_model = \"genesis\"`. The value is 0 when "
    "the exit status is not zero and the output contains `TRANSCRIPTION OF GENESIS`, and 1 otherwise, "
    "and the bound of 0.5 separates the two values. The transcribed interlude of Genesis4 advances by "
    "the element, and the key is refused with that model.")
W_INT_WAKE_OFF = (
    "The lattice whose pipe has the wake of zero is run at a step of 0.04 m with `bmad.sr_wakes_on = F`. "
    "The value is the difference between the number of rows strictly inside the pipe and 9. With the "
    "wakes off the walk applies no wake and divides the element, and setup, which computes the number of "
    "records, must make the same decision, since the stats file would otherwise receive more records "
    "than it has places for. The bound of 0.5 admits no difference.")
W_INT_WAKE_OFF_P = (
    "The value is the relative difference of the exit power between the run with `bmad.sr_wakes_on = F` "
    "and the run at a step of 0.04 m on the lattice without a wake. The quadrupole and the pipe are "
    "divided in both runs, so that the row compares two runs with the same pieces and not a run that "
    "tracks the elements whole.")
W_INT_SC = (
    "The pipe is given `space_charge_method = slice`, and the input sets `bmad.csr_and_space_charge_on`, "
    "`space_charge.nz = 1` and `space_charge.rmax`, without `run.interlude_ds_step`. The value is 0 when "
    "the exit status is not zero and the output contains `NOT AN FEL ELEMENT`, and 1 otherwise, and the "
    "bound of 0.5 separates the two values. An element between segments is tracked for the bunch of one "
    "slice at a time through `track1_bunch` of Bmad, whose space charge requires the centroid orbit of "
    "the whole beam, so that the method is refused on such an element.")
W_INT_SC_MSG = (
    "The value is 0 when the output of the same run does not contain `CENTROID MUST BE SUPPLIED`, the "
    "message with which Bmad returns a bunch untracked and sets no error, and 1 otherwise, and the bound "
    "of 0.5 separates the two values.")

G_KICKER = (
    "The walk omits an element of zero length that Bmad tracks as the identity, and it tracks one that "
    "can act on the beam. The lattice of the interlude is run three times with an element `HK` between "
    "the quadrupole and the pipe: an `hkicker` of zero length with `kick = 1e-5`, an `hkicker` of 1e-6 m "
    "with the same kick, and a pipe of zero length. `run.interlude_ds_step` is not set. The mean of px "
    "divided by the reference momentum is read from `beam/slice/centroid` of the last record, at the "
    "exit of the line.")
W_KICK = (
    "The value is the relative difference between 1e-5 and the kick measured here, the difference of the "
    "mean px between the run with the kicker of zero length and the run with the pipe of zero length. A "
    "walk that omitted every element of zero length without a wake would lose the kick with no message.")
W_KICK_LONG = (
    "The value is the difference of the mean px between the run with the kicker of zero length and the "
    "run with the kicker of 1e-6 m, divided by the kick of the kicker of zero length, which is the "
    "difference of its mean px from that of the run with the pipe of zero length.")
W_KICK_REC = (
    "The value is the difference between 1 and the excess of the number of records of the stats file of "
    "the run with the kicker of zero length over that of the run with the pipe of zero length. The "
    "kicker is tracked and has a record, the pipe of zero length is omitted from the walk, and the bound "
    "of 0.5 admits no difference.")

G_FRAME_POS = (
    "The particle records of a frame state the position and the time of the frame. The frames are those "
    "of the run of the interlude at a step of 0.04 m with `run.dump_at_comb`, among which are frames at "
    "the ends of the pieces inside the quadrupole and the pipe.")
W_FP_S = (
    "The value is the largest difference, over the frames, between the record `sPosition` of the "
    "particles of the frame and the attribute `sPosition` of its group `lucifer/frame`. A writer that "
    "took the position from the upstream end of the element would give a frame inside an element the "
    "position of that end.")
W_FP_T = (
    "The value is the largest difference, over the frames, between the record `timeOffset` of the "
    "particles of the frame and the attribute `time` of its iteration. A writer that took the time from "
    "the upstream end of the element would give a frame inside an element the time of entry into the "
    "element.")

G_REFPOSITION = (
    "The pulse file and the escaped file state the place of their first plane along the pulse in the "
    "first component of `gridGlobalOffset`, which Genesis4 names `refposition`: the reader of Genesis4 "
    "places slice i of a field file at `refposition` + (i - 1) `slicespacing`. The run is two averaged "
    "undulators of 0.45 m with a pipe of 0.40 m between them, in a window of 8 slices of one wavelength "
    "at 0.1 nm, with 512 macroparticles per slice in beamlets of 8, shot noise, a seed of 10 kW and "
    "`run.write_escaped`, at 8 threads. The field is drifted through the pipe before the files are "
    "written. The two files are read with h5py, the pulse file with `Wavefront.from_openpmd` of "
    "openPMD-beamphysics, and a copy of the pulse in the layout of Genesis4 with Genesis4 itself, which "
    "is a reader that shares no code with the program.")
W_REF_PULSE = (
    "The value is the magnitude of the first component of `gridGlobalOffset` of the mesh of the pulse "
    "file. The first plane of the pulse file is the tail of the window, whose coordinate within the "
    "pulse is zero.")
W_REF_ESCAPED = (
    "The value is the difference between the first component of `gridGlobalOffset` of the mesh of the "
    "escaped file and the length of the window, the spacing of the planes multiplied by the number of "
    "slices of the window, which is the number of planes of the pulse file less that of the escaped "
    "file. The first plane of the escaped file is the one just beyond the head of the window.")
W_REF_DRIFT = (
    "The value is the larger of the differences of the two origins between this run and the first run of "
    "the section, one unaveraged segment with the same window and no element after it. The origin is a "
    "coordinate within the pulse and contains no position along the lattice, so that the drift through "
    "the pipe leaves it unchanged.")
W_REF_ZT = (
    "The value is 0 when `lucifer/escaped/zTransmit` of the escaped file does not increase from one "
    "plane of the mesh to the next and its first value exceeds its last, and 1 otherwise, and the bound "
    "of 0.5 separates the two values. The planes of the escaped file are in order from the tail of the "
    "pulse to its head, so that the first plane left the window last and the plane farthest ahead left "
    "it first.")
W_REF_ZCOORD = (
    "The value is 0 when the attribute `zCoordinate` of the mesh of the escaped file is NaN, and 1 "
    "otherwise, and the bound of 0.5 separates the two values. Each plane of the escaped file left the "
    "window at its own position, so that the file has no single position along the lattice.")
W_REF_BP_ZMIN = (
    "The value is the magnitude of `zmin` of the `Wavefront` that `Wavefront.from_openpmd` of "
    "openPMD-beamphysics forms from the pulse file.")
W_REF_BP_S = (
    "The value is the difference between `s_position` of that `Wavefront` and the `zCoordinate` of the "
    "final dump of the field, as `fieldio.read_field` reads it. The pulse file is written at the exit of "
    "the line.")
W_REF_BP_LIVE = (
    "The value is the largest difference between the first planes of the field of that `Wavefront`, as "
    "many as the window has slices, and the field of the final dump, divided by the largest magnitude of "
    "the final field. The first planes of the pulse file are the slices of the window at the exit.")
W_REF_BP_BANK = (
    "The value is the largest relative difference between the power of plane n_slice + i of the pulse, "
    "as openPMD-beamphysics reads it, and the power of plane i of the escaped file, over the planes "
    "whose power exceeds 1e-6 of the largest. Propagation in free space conserves the power of a plane, "
    "and the planes differ in power, so that agreement in order shows that the banked planes of the "
    "pulse are those of the escaped file in the same order.")
W_REF_GEN_COPY = (
    "The pulse is written in the layout of Genesis4 by `fieldio.write_genesis` and read again by "
    "`fieldio.read_field`. The value is the largest difference between the field of the copy and the "
    "field of the pulse file, divided by the largest magnitude of the field. The writer and the reader "
    "use the constants of Bmad, with which the wavelength of the run was formed, so that the two differ "
    "by rounding alone.")
W_REF_GEN_COUNT = (
    "Genesis4 imports the copy with `&importfield`, which takes its time window from the `refposition`, "
    "the `slicecount` and the `slicespacing` of the file, and writes the field again with `&write` "
    "without tracking. The value is the difference between the number of slices of the file that "
    "Genesis4 writes and that of the pulse, and the bound of 0.5 admits no difference.")
W_REF_GEN_FIELD = (
    "The value is the largest difference between the field of the file that Genesis4 writes and the "
    "field of the pulse file, slice by slice, divided by the largest magnitude of the field. Genesis4 "
    "scales the field by the wavelength of the file on import and by its own on export, and the copy "
    "states the wavelength of the run, so that the two differ by rounding alone. The row is recorded "
    "where the two files have the same numbers of slices and of grid points.")
W_REF_GEN_REF = (
    "The value is the difference between the `refposition` of the file that Genesis4 writes and the "
    "first component of `gridGlobalOffset` of the pulse file. Genesis4 places every slice where the copy "
    "stated it.")

G_GRID_PARITY = (
    "On a transverse grid with an even number of points the axis lies between four cells. The bilinear "
    "interpolation of a field that is centred on the axis then gives, for a beam on the axis, a value "
    "that is low by the square of the cell divided by twice the square of the waist, and the deposit has "
    "the same deficit. With an odd number of points a cell lies on the axis. The input file of the "
    "example `steady_state` is run without its dumps and with beamlets of 8, at its 256 points and at "
    "255 points with the half width of the grid multiplied by 254/255, which leaves the size of a cell "
    "unchanged, at 8 threads.")
W_GRID_PARITY = (
    "The value is the magnitude of the relative difference of the exit power, the sum of "
    "`field/total/power` over the slices of the last record, between the run at 255 points and the run "
    "at 256 points.")


def interludes(exe, wd):
    """
    Stats rows and frames along an interlude, and what the knob guarantees.

    The knob is off by default, and off must be the path of an input file that never names it.
    The first check is byte identity against such an input file. The second is that cutting an
    element does not change the answer, which is two comparisons, each at 1e-9.

    A pipe is a drift, whose map composes exactly, so the run with the pipe alone cut
    reproduces the run that tracks every element whole.

    A quadrupole in pieces is compared with a lattice split by hand into the same pieces,
    and not with the quadrupole whole. The pieces come from Bmad's element_slice_iterator,
    which keeps an element's fringes at its own ends rather than giving every piece a
    pair, as the hand-split lattice does. On FEL beam sizes the fringe difference is below
    notice, and the comparison checks that.

    The whole quadrupole is not the reference because Bmad's quadrupole map does not
    compose. It is one step of a fourth-order split of the paraxial map and the kinematic
    remainder, so the whole quadrupole carries the splitting error of one step and each
    piece a smaller one. On this line the power of the two runs differs by up to 7e-9
    along the second wiggler (docs/validation.md, the interlude's own steps). Before Bmad
    20261122-0 the map was the paraxial one, which composes exactly.
    """
    with group("interlude", "The steps of the interlude", G_INTERLUDE):
        print("--- the interlude's own steps:")
        (wd / "intlat.bmad").write_text(INT_LAT)
        # The hand-split pieces are the iterator's at interlude_ds_step = 0.04: five of the
        # quadrupole and ten of the pipe.
        hand = INT_LAT.replace("QF: quadrupole, l = 0.20, k1 = 8.0, fringe_type = full",
                               "QFS: quadrupole, l = 0.04, k1 = 8.0, fringe_type = full\n"
                               "QF: line = (5*QFS)")
        hand = hand.replace("P1: pipe, l = 0.40", "P1S: pipe, l = 0.04\nP1: line = (10*P1S)")
        (wd / "intlath.bmad").write_text(hand)

        run(exe, wd, "int_w", INT_NML.format(lat="intlat.bmad", root="int_w", extra=""))
        run(exe, wd, "int_off", INT_NML.format(lat="intlat.bmad", root="int_off",
            extra="  run.interlude_ds_step = 0\n"))
        same = (wd / "int_w.diag.txt").read_bytes() == (wd / "int_off.diag.txt").read_bytes()
        check("interlude: the knob at zero is the run that never named it (0 = yes)",
              0.0 if same else 1.0, 0.5,
              why=W_INT_OFF)

        run(exe, wd, "int_p", INT_NML.format(lat="intlat.bmad", root="int_p",
            extra="  run.interlude_ds_step = 0.04\n"))
        run(exe, wd, "int_h", INT_NML.format(lat="intlath.bmad", root="int_h", extra=""))
        # At a step of 0.15 m the iterator cuts the pipe of 0.40 m in two and leaves the
        # quadrupole of 0.20 m whole: max(1, int(1.01 L / ds)) pieces.
        run(exe, wd, "int_d", INT_NML.format(lat="intlat.bmad", root="int_d",
            extra="  run.interlude_ds_step = 0.15\n"))
        w = np.loadtxt(wd / "int_w.diag.txt")
        p = np.loadtxt(wd / "int_p.diag.txt")
        h = np.loadtxt(wd / "int_h.diag.txt")
        d = np.loadtxt(wd / "int_d.diag.txt")

        # The pieces are tracked, so they must not change the answer. Where the map of the
        # element composes exactly, its exit is the same however many pieces cross it.
        check("interlude: the pipe alone cut, exit power against the whole element",
              abs(d[-1, 2] - w[-1, 2]) / w[-1, 2], 1e-9,
              why=W_INT_PIPE)
        check("interlude: the pipe alone cut, exit sigma_x against the whole element",
              abs(d[-1, 8] - w[-1, 8]) / w[-1, 8], 1e-9,
              why=W_INT_PIPE)
        check("interlude: cut into pieces, exit power against the hand-split lattice of the "
              "same pieces, so the fringe difference the iterator buys is below notice here",
              abs(p[-1, 2] - h[-1, 2]) / h[-1, 2], 1e-9,
              why=W_INT_HAND)
        check("interlude: cut into pieces, exit sigma_x against the hand-split lattice of the "
              "same pieces",
              abs(p[-1, 8] - h[-1, 8]) / h[-1, 8], 1e-9,
              why=W_INT_HAND)

        # With the pieces on, rows land inside the quadrupole and inside the pipe. Tracked
        # whole, neither has a row inside. The element spans are 0.3 to 0.5 m and 0.5 to
        # 0.9 m on this line.
        def inside(rows, z0, z1):
            z = rows[:, 0]
            return int(((z > z0 + 1e-9) & (z < z1 - 1e-9)).sum())
        check("interlude: rows strictly inside the quadrupole, whole (0 expected)",
              abs(inside(w, 0.3, 0.5) - 0), 0.5,
              why=W_INT_ROWS)
        check("interlude: rows strictly inside the quadrupole, cut (4 expected)",
              abs(inside(p, 0.3, 0.5) - 4), 0.5, note=f"[{inside(p, 0.3, 0.5)}]",
              why=W_INT_ROWS)
        check("interlude: rows strictly inside the pipe, cut (9 expected)",
              abs(inside(p, 0.5, 0.9) - 9), 0.5, note=f"[{inside(p, 0.5, 0.9)}]",
              why=W_INT_ROWS)
        check("interlude: at a step of 0.15 m the pipe alone is cut (1 row inside it, none "
              "inside the quadrupole)",
              abs(inside(d, 0.5, 0.9) - 1) + inside(d, 0.3, 0.5), 0.5,
              note=f"[{inside(d, 0.5, 0.9)} and {inside(d, 0.3, 0.5)}]",
              why=W_INT_ROWS_PIPE)

        # The record-count precompute replays the walk, so the stats file is exact-sized. A
        # mismatch would mean the two disagree about where a row falls.
        with h5py.File(wd / "int_p.stats.h5") as f:
            nrec = f["coords/s"].shape[0]
            step = float(np.ravel(f["params/run/interlude_ds_step"])[0])
        check("interlude: the stats file holds exactly the rows the diag carries",
              abs(nrec - len(p)), 0.5, note=f"[{nrec} against {len(p)}]",
              why=W_INT_NREC)
        check("interlude: the stats file records the step it ran at", abs(step - 0.04), 1e-12,
              why=W_INT_STEP)

        # Frames along the interlude, which is what the knob is for.
        run(exe, wd, "int_f", INT_NML.format(lat="intlat.bmad", root="int_f",
            extra="  run.interlude_ds_step = 0.04\n  run.dump_at_comb = T\n"))
        frames = particle_frames(wd, "int_f")
        check("interlude: one frame per stats row with the pieces on",
              abs(len(frames) - len(p)), 0.5, note=f"[{len(frames)} frames, {len(p)} rows]",
              why=W_INT_FRAMES)
        zs = []
        for fr in frames:
            with h5py.File(fr) as f:
                zs.append(float(np.ravel(f["lucifer/frame"].attrs["sPosition"])[0]))
        zs = np.array(zs)
        check("interlude: the frames carry the rows' own s", np.abs(zs - p[:, 0]).max(), 1e-9,
              why=W_INT_FRAME_S)
        nin = int(((zs > 0.5 + 1e-9) & (zs < 0.9 - 1e-9)).sum())
        check("interlude: frames strictly inside the pipe (9 expected)", abs(nin - 9), 0.5,
              note=f"[{nin}]",
              why=W_INT_FRAMES_IN)

        # Setup records the pieces before the run tracks, and none when the element is
        # tracked whole.
        run(exe, wd, "int_hdr", INT_NML.format(lat="intlat.bmad", root="int_hdr",
            extra="  run.interlude_ds_step = 0.04\n  run.load_only = T\n"))
        s = setup_values(wd / "int_hdr.stats.h5")
        check("interlude: setup records the pieces before the run tracks",
              0.0 if (s["n_interlude_piece"] == 15 and s["n_interlude_element"] == 2) else 1.0, 0.5,
              note=f"[{s['n_interlude_piece']} pieces, {s['n_interlude_element']} elements]",
              why=W_INT_SETUP)
        run(exe, wd, "int_hdr0", INT_NML.format(lat="intlat.bmad", root="int_hdr0",
            extra="  run.load_only = T\n"))
        check("interlude: and none where nothing is cut",
              float(setup_values(wd / "int_hdr0.stats.h5")["n_interlude_piece"]), 0.5,
              why=W_INT_SETUP0)

        # The refusals. Bmad applies an element's short-range wake once per passage, as one
        # kick for the element's length, so a cut element would take one kick per piece. The
        # walk does not cut such an element, as Tao does not cut where CSR or space charge
        # would see the cut. The transcribed Genesis interlude is validated by transcription
        # fidelity and steps by the element, so the knob is refused outright with that model.
        # The wake below has a table that is zero everywhere. The element carries a wake,
        # which is what the walk keys on, and the physics is the no-wake run's, so only the
        # rows may differ.
        (wd / "intlatw.bmad").write_text(INT_LAT.replace(
            "P1: pipe, l = 0.40",
            "P1: pipe, l = 0.40, sr_wake = {scale_with_length = T, z_long = "
            "{position_dependence = none, w = {-1e-6 0.0, 0.0 0.0, 1e-6 0.0,}}}"))
        run(exe, wd, "int_wk", INT_NML.format(lat="intlatw.bmad", root="int_wk",
            extra="  run.interlude_ds_step = 0.04\n"))
        wk = np.loadtxt(wd / "int_wk.diag.txt")
        check("interlude: a wake-carrying element is not cut", abs(inside(wk, 0.5, 0.9) - 0), 0.5,
              note=f"[{inside(wk, 0.5, 0.9)} rows inside it]",
              why=W_INT_WAKE)
        check("interlude: and the elements without a wake still are",
              abs(inside(wk, 0.3, 0.5) - 4), 0.5, note=f"[{inside(wk, 0.3, 0.5)}]",
              why=W_INT_WAKE_Q)
        check("interlude: the zero wake left the physics alone, so only the rows differ",
              abs(wk[-1, 2] - p[-1, 2]) / p[-1, 2], 1e-9,
              why=W_INT_WAKE_P)

        (wd / "int_gen.toml").write_text(to_groups(INT_NML.format(lat="intlat.bmad", root="int_gen",
            extra='  run.interlude_ds_step = 0.04\n  run.interlude_model = "genesis"\n')))
        rg = subprocess.run([str(exe), "int_gen.toml"], cwd=wd, capture_output=True, text=True,
                            env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        refused = rg.returncode != 0 and "TRANSCRIPTION OF GENESIS" in (rg.stdout + rg.stderr)
        check("interlude: refused with the transcribed Genesis interlude (0 = yes)",
              0.0 if refused else 1.0, 0.5,
              why=W_INT_GENESIS)

        # The switch off. With bmad.sr_wakes_on off the walk applies no wake and cuts the
        # element like any other. The setup's record-count precompute must make the same
        # decision. If the precompute counts the element whole while the walk cuts it, the
        # run stops at the stats writer with more records than the precomputed count.
        run(exe, wd, "int_wko", INT_NML.format(lat="intlatw.bmad", root="int_wko",
            extra="  run.interlude_ds_step = 0.04\n  bmad.sr_wakes_on = F\n"))
        wko = np.loadtxt(wd / "int_wko.diag.txt")
        check("interlude: with sr_wakes_on off the wake element is cut like any other",
              abs(inside(wko, 0.5, 0.9) - 9), 0.5, note=f"[{inside(wko, 0.5, 0.9)} rows inside it]",
              why=W_INT_WAKE_OFF)
        check("interlude: and its physics is the whole-element run's",
              abs(wko[-1, 2] - p[-1, 2]) / p[-1, 2], 1e-9,
              why=W_INT_WAKE_OFF_P)

        # Space charge on a Bmad-seam interlude is refused. The seam tracks one slice's bunch
        # at a time through track1_bunch, whose space-charge and CSR paths need the centroid
        # orbit of the whole beam. Without it Bmad prints that the centroid must be supplied
        # and returns the bunch untracked with no error set. A drift carrying the attribute
        # then loses its transport while the run reports success. The input file configures a
        # space-charge term, so the refusal reached is this one and not the one for a solver
        # with nothing to solve.
        (wd / "intlat_sc.bmad").write_text(INT_LAT.replace(
            "P1: pipe, l = 0.40", "P1: pipe, l = 0.40, space_charge_method = slice"))
        (wd / "int_sc.toml").write_text(to_groups(INT_NML.format(lat="intlat_sc.bmad", root="int_sc",
            extra="  bmad.csr_and_space_charge_on = T\n  space_charge.nz = 1\n"
                  "  space_charge.rmax = 250e-6\n")))
        rs = subprocess.run([str(exe), "int_sc.toml"], cwd=wd, capture_output=True, text=True,
                            env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        refused = rs.returncode != 0 and "NOT AN FEL ELEMENT" in (rs.stdout + rs.stderr)
        check("interlude: space charge on a seam interlude is refused (0 = yes)",
              0.0 if refused else 1.0, 0.5,
              why=W_INT_SC)
        check("interlude: and Bmad's own centroid message never printed (0 = yes)",
              0.0 if "CENTROID MUST BE SUPPLIED" not in (rs.stdout + rs.stderr) else 1.0, 0.5,
              why=W_INT_SC_MSG)

    with group("thin-kicker", "A kicker of zero length", G_KICKER):
        # A zero-length element that can act is tracked. The walk skips a zero-length element
        # that Bmad tracks as the identity. A walk that skipped every zero-length element
        # without a wake would drop a thin kicker's kick with no message. The same kick
        # through a kicker of finite length is the control. A zero-length pipe in the
        # kicker's place gives the beam's own centroid, which the kick is taken against. The
        # pipe is the one element of the three that the walk skips, so its stats file is one
        # record shorter. A kicker is tracked whatever its kick, since its key carries a map.
        for tag, hk in (("thin", "HK: hkicker, l = 0, kick = 1e-5"),
                        ("long", "HK: hkicker, l = 1e-6, kick = 1e-5"),
                        ("none", "HK: pipe, l = 0")):
            (wd / f"intlat_{tag}.bmad").write_text(INT_LAT.replace(
                "P1: pipe, l = 0.40\n", f"P1: pipe, l = 0.40\n{hk}\n").replace(
                "SEG: line = (UND, QF, P1, UND)", "SEG: line = (UND, QF, HK, P1, UND)"))
            run(exe, wd, f"int_{tag}", INT_NML.format(lat=f"intlat_{tag}.bmad", root=f"int_{tag}",
                extra=""))
        px = {}
        nrec = {}
        for tag in ("thin", "long", "none"):
            with read_stats(wd / f"int_{tag}.stats.h5") as st:
                px[tag] = float(st["beam/slice/centroid"][-1, 0, 1])
                nrec[tag] = len(st.s)
        kick = px["thin"] - px["none"]
        check("thin kicker: a zero-length kicker kicks (1e-5 expected)", abs(kick - 1e-5) / 1e-5, 1e-3,
              note=f"[{kick:.4e}]",
              why=W_KICK)
        check("thin kicker: the same kick through a finite length agrees",
              abs(px["thin"] - px["long"]) / abs(kick), 1e-3,
              why=W_KICK_LONG)
        check("thin kicker: it takes a record, and the zero-length pipe is still skipped",
              abs((nrec["thin"] - nrec["none"]) - 1), 0.5, note=f"[{nrec['thin']} vs {nrec['none']}]",
              why=W_KICK_REC)

    with group("frame-position", "The position and the time in the particle records of a frame", G_FRAME_POS):
        # A frame's particle records say where the frame is: sPosition is the frame's s and
        # timeOffset is the iteration's time. A writer that set the coords at the containing
        # element's upstream face would give a frame inside a piece the element's start and
        # entry time, while the file's own attributes gave the frame's position.
        worst_s, worst_t = 0.0, 0.0
        for fr in frames:
            with h5py.File(fr) as f:
                it = f["data"][sorted(f["data"])[0]]
                el = it["particles/electron"]
                def value(rec):
                    return float(np.ravel(rec.attrs["value"] if "value" in rec.attrs else rec[()])[0])
                worst_s = max(worst_s, abs(value(el["sPosition"]) - float(np.ravel(f["lucifer/frame"].attrs["sPosition"])[0])))
                worst_t = max(worst_t, abs(value(el["timeOffset"]) - float(np.ravel(it.attrs["time"])[0])))
        check("frames: the particle sPosition is the frame's own [m]", worst_s, 1e-12,
              why=W_FP_S)
        check("frames: the particle timeOffset is the iteration's time [s]", worst_t, 1e-18,
              why=W_FP_T)

# refposition in the two Genesis-format files. Genesis's reader places slice i of a field
# file at refposition + (i-1) slicespacing (readFieldHDF5.cpp), so refposition is the
# in-bunch coordinate of slice 1, and the files this program writes say that: 0 for the
# pulse, whose slice 1 is the live window's tail, and the window length for the escaped
# file, whose slice 1 is the slot just past the head. The run below has an interlude, so
# the field is drifted along the lattice before the files are written. The check holds
# refposition unmoved by that drift, so that it never carries a lattice position.

# A closed-bump chicane between two segments, check_phasing's, at the angle whose
# arc-minus-chord delay is 3.5 wavelengths, so the schedule charges 3 rotations for it.
CHIC_LAT = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 15
beginning[beta_b] = 15
UND: wiggler, l = 0.45, l_period = 0.015, field_calc = helical_model, &
      b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light, &
      fel_method = averaged, ds_step = 0.015
ANG = sqrt(3.5e-10 / (2 * 0.05 / 3 + 0.025))
B1: sbend, l = 0.05, g =  ANG / 0.05
B2: sbend, l = 0.05, g = -ANG / 0.05
B3: sbend, l = 0.05, g = -ANG / 0.05
B4: sbend, l = 0.05, g =  ANG / 0.05
DD: pipe, l = 0.025
SEG: line = (UND, DD, B1, DD, B2, DD, B3, DD, B4, DD, UND)
use, SEG
"""

REF_LAT = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 15
beginning[beta_b] = 15
UND: wiggler, l = 0.45, l_period = 0.015, field_calc = helical_model,
     b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light,
     fel_method = averaged, ds_step = 0.015
P1: pipe, l = 0.40
SEG: line = (UND, P1, UND)
use, SEG
"""

GEN_LAT_REF = """UND: undulator = { lambdau=0.015000, nwig=30, aw=0.84853, helical=True};
SEG: line={UND};
"""

# Genesis imports the pulse file and writes it back with no tracking. &importfield sets
# the time window from the file (its refposition, slicecount and slicespacing), and
# &write dumps every slice of that window.
GEN_IMPORT_REF = """&setup
rootname=gref
lattice=ref.lat
beamline=SEG
lambda0=1e-10
gamma0=11357.82
delz=0.015
shotnoise=0
nbins = 8
&end

&importfield
file = {pulse}
&end

&write
field = GREF-copy
&end
"""


def grid_parity(exe, wd, examples):
    """The parity cost of a power-of-two grid, on the steady-state example's input file. The
    input file runs at its 256 points and at 255 with the cell held, the half width scaled by
    254/255, and the exit power's relative difference is recorded. On an even
    grid the axis falls between four cells, so a beam on the axis reads a centred field
    low by dx^2 over twice the waist squared through the bilinear gather, and the deposit
    returns the same deficit. An odd grid puts a cell on the axis. The example's dumps are
    left out, since the exit power is what the check reads, and the lattice is the
    example's own (docs/validation.md, the transverse grid)."""
    input_text = (examples / "steady_state" / "lucifer.toml").read_text()
    shutil.copy(examples / "aramis.bmad", wd / "aramis.bmad")
    input_text = input_text.replace('lattice = "../aramis.bmad"', 'lattice = "aramis.bmad"')
    input_text = "\n".join(line for line in input_text.splitlines()
                     if "dump_beam_at" not in line and "dump_field_at" not in line) + "\n"
    for needed in ('out_root = "steady_state"', "grid_n_pts = 256", "grid_half_width = 2e-4"):
        if needed not in input_text:
            print(f"FAIL: the steady-state example's input file no longer states {needed}")
            sys.exit(1)
    power = {}
    for n in (256, 255):
        text = input_text.replace('out_root = "steady_state"', f'out_root = "gp{n}"')
        text = text.replace("n_particle = 8192", "n_particle = 8192\nbeamlet_size = 8")
        if n == 255:
            text = text.replace("grid_n_pts = 256", "grid_n_pts = 255")
            text = text.replace("grid_half_width = 2e-4", f"grid_half_width = {2e-4 * 254 / 255:.12e}")
        (wd / f"gp{n}.toml").write_text(to_toml(text))
        r = subprocess.run([str(exe), f"gp{n}.toml"], cwd=wd, capture_output=True, text=True,
                           env={"OMP_NUM_THREADS": "8", "PATH": "/usr/bin:/bin"})
        if r.returncode != 0:
            print(f"FAIL: gp{n} exited {r.returncode}:\n{r.stdout[-2500:]}\n{r.stderr[-800:]}")
            sys.exit(1)
        with h5py.File(wd / f"gp{n}.stats.h5") as h5:
            power[n] = float(np.sum(h5["field/total/power"][-1]))
    check("grid parity: the steady-state example's exit power at 255 against 256 points, |rel|",
          abs(power[255] / power[256] - 1), 3e-2, note="(the cell held)",
          why=W_GRID_PARITY)


def refposition_checks(exe, genesis, wd):
    """Where the pulse and escaped files put their first plane along the pulse, the z of
    gridGlobalOffset, held against openPMD-beamphysics and against Genesis's own reader
    of a converted copy."""
    from beamphysics.wavefront import Wavefront

    print("--- the pulse and escaped files' place along the pulse:")
    (wd / "ref_int.bmad").write_text(REF_LAT)
    run(exe, wd, "dgi", NML.format(lat="ref_int.bmad", root="dgi", extra=""))

    def roots(root):
        """The z origin, the plane count and the spacing of both files, and the escaped
        file's transmission positions, read with h5py alone."""
        with h5py.File(wd / f"{root}-pulse.wf.h5") as h5:
            m = h5[fieldio.MESH_PATH]
            p_ref = float(np.atleast_1d(m.attrs["gridGlobalOffset"])[0])
            p_n = m["x"].shape[0]
            dz = float(np.atleast_1d(m.attrs["gridSpacing"])[0])
        with h5py.File(wd / f"{root}-escaped.wf.h5") as h5:
            m = h5[fieldio.MESH_PATH]
            b_ref = float(np.atleast_1d(m.attrs["gridGlobalOffset"])[0])
            b_n = m["x"].shape[0]
            zt = h5["lucifer/escaped/zTransmit"][...]
            z_coord = float(np.atleast_1d(m.attrs["zCoordinate"])[0])
        return p_ref, p_n, dz, b_ref, b_n, zt, z_coord

    p_ref, p_n, dz, b_ref, b_n, zt, z_coord = roots("dgi")
    p_ref0, _, _, b_ref0, _, _, _ = roots("dg")
    nlive = p_n - b_n
    check("pulse file: its z origin is 0, the window's tail [m]", abs(p_ref), 1e-18,
          why=W_REF_PULSE)
    check("escaped file: its z origin is the window length n_slice * dz [m]",
          abs(b_ref - nlive * dz), 1e-18, note=f"[{b_ref:.3e}, {nlive} live slices]",
          why=W_REF_ESCAPED)
    check("both: unmoved by the interlude's drift [m]",
          max(abs(p_ref - p_ref0), abs(b_ref - b_ref0)), 1e-18,
          why=W_REF_DRIFT)
    # Tail to head: the escaped file's first plane left last, and the furthest ahead left first.
    check("escaped file: zTransmit falls along the mesh (0 = yes)",
          0.0 if np.all(np.diff(zt) <= 0) and zt[0] > zt[-1] else 1.0, 0.5,
          note=f"[{b_n} banked, zTransmit {zt[0]:.3f} to {zt[-1]:.3f} m]",
          why=W_REF_ZT)
    check("escaped file: zCoordinate is NaN, since its planes left at their own positions (0 = yes)",
          0.0 if np.isnan(z_coord) else 1.0, 0.5,
          why=W_REF_ZCOORD)

    # openPMD-beamphysics reads the pulse: its first slice is at zmin 0, its position is
    # the exit plane, and the live slices are the final dump's, slice by slice, exact.
    w = Wavefront.from_openpmd(str(wd / "dgi-pulse.wf.h5"))
    fin = fieldio.read_field(wd / "dgi-final.wf.h5")
    live = np.transpose(w.Ex[:, :, :nlive], (2, 1, 0))
    rel = float(np.max(np.abs(live - fin["u"])) / np.max(np.abs(fin["u"])))
    check("pulse file: Wavefront.from_openpmd puts its first slice at zmin 0 [m]",
          abs(float(w.zmin)), 1e-18,
          why=W_REF_BP_ZMIN)
    check("pulse file: its s_position is the final dump's, the exit plane [m]",
          abs(w.s_position - fin["s_position"]), 1e-18,
          why=W_REF_BP_S)
    check("pulse file: the live slices are the final field, slice by slice, rel", rel, 1e-8,
          why=W_REF_BP_LIVE)
    # Its banked slices are the escaped file's in order. Free-space propagation conserves
    # each slice's energy and the slices differ in it, so energy in order is the test.
    bank = fieldio.read_field(wd / "dgi-escaped.wf.h5")
    e_b = fieldio.field_power(bank["u"], bank["dx"], bank["dy"])
    e_w = fieldio.field_power(np.transpose(w.Ex[:, :, nlive:], (2, 1, 0)), w.dx, w.dy)
    lit = e_b > 1e-6 * e_b.max()
    check("pulse file: plane n_slice + i carries the energy of escaped plane i, rel",
          float(np.max(np.abs(e_w[lit] / e_b[lit] - 1))), 1e-8, note=f"[{lit.sum()} of {b_n} slices lit]",
          why=W_REF_BP_BANK)

    # Genesis itself: the pulse written in its layout by fieldio, imported, and written
    # back. The re-dump places every slice where the copy said, with the pulse's z origin
    # as its refposition. The copy is written with Bmad's constants, as the program's
    # wavelength was: a converter that derives the wavelength from the photon energy with
    # CODATA's Planck constant states it 2.2e-10 above Bmad's truncated one, and Genesis
    # scales the field by the wavelength on import and by its own on export.
    pul = fieldio.read_field(wd / "dgi-pulse.wf.h5")
    fieldio.write_genesis(wd / "dgi-pulse.fld.h5", pul)
    gen = fieldio.read_field(wd / "dgi-pulse.fld.h5")
    check("pulse file: its copy in Genesis's layout reads back as the pulse, slice by slice, rel",
          float(np.max(np.abs(gen["u"] - pul["u"])) / np.max(np.abs(pul["u"]))), 1e-12,
          why=W_REF_GEN_COPY)
    (wd / "ref.lat").write_text(GEN_LAT_REF)
    (wd / "gref.in").write_text(GEN_IMPORT_REF.format(pulse="dgi-pulse.fld.h5"))
    r = subprocess.run([str(genesis), "gref.in"], cwd=wd, capture_output=True, text=True,
                       env=dict(os.environ, FI_PROVIDER="tcp"))
    if r.returncode != 0:
        print(f"FAIL: genesis import of the pulse's copy:\n{r.stdout[-1500:]}\n{r.stderr[-500:]}")
        sys.exit(1)
    cp = fieldio.read_field(wd / "GREF-copy.fld.h5")
    check("pulse file: Genesis imports the copy and re-dumps the same slice count",
          abs(cp["u"].shape[0] - pul["u"].shape[0]), 0.5, note=f"[{pul['u'].shape[0]} slices]",
          why=W_REF_GEN_COUNT)
    if cp["u"].shape == pul["u"].shape:
        check("pulse file: Genesis's re-dump is the pulse, slice by slice, rel",
              float(np.max(np.abs(cp["u"] - pul["u"])) / np.max(np.abs(pul["u"]))), 1e-12,
              why=W_REF_GEN_FIELD)
    check("pulse file: and its refposition is the pulse's z origin [m]", abs(cp["zmin"] - pul["zmin"]), 1e-18,
          why=W_REF_GEN_REF)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--latdir", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--genesis", required=True, help="genesis4 binary, for the import of the pulse file")
    ap.add_argument("--examples", required=True, help="the examples directory, for the grid parity check")
    args = ap.parse_args()

    exe = pathlib.Path(args.exe).resolve()
    latdir = pathlib.Path(args.latdir).resolve()
    wd = pathlib.Path(args.workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    (wd / "aramis_1seg.bmad").write_bytes((latdir / "aramis_1seg.bmad").read_bytes())
    (wd / "dg_wrap.bmad").write_text(WRAP)

    purpose(PURPOSE)

    r_dg = run(exe, wd, "dg", NML.format(lat="dg_wrap.bmad", root="dg", extra=""))

    with group("stats-file", "The stats file and the bmad-stats standard", STATS_FILE_PART):
        # 0. The acceptance test is the standard's own validator, which knows no program. A
        # bmad-stats file conforms when the validator reports zero MUST failures, and
        # everything the validator checks comes from the spec alone. The named checks below
        # hold what it cannot see: the physics identities, and the declarations only this
        # writer knows it owes.
        rep = validate_bmad_stats.validate(wd / "dg.stats.h5")
        for level, where, msg in rep.rows:
            if level == "MUST":
                print(f"    {level} {where}: {msg}")
        check("bmad-stats: the generic validator reports zero MUST failures", rep.n_must, 0.5,
              note=f"[{sum(1 for r in rep.rows if r[0] != 'INFO')} findings in "
                   f"{len(rep.rows)} rows]", why=VALIDATOR)

        with read_stats(wd / "dg.stats.h5") as st:
            nslice = int(st.run["n_slice"])

            # 0a. The file describes itself. A walk of every dataset checks that each says
            # what it is and what its dimensions run over. A generic reader depends on this,
            # so it is checked generically rather than name by name.
            bad = []
            for name, unit, label, axes, descrip in st.units_table():
                if unit == '' or descrip == '' or label == '':
                    bad.append(f"{name}: no unit, label or description")
            for name, kind in st.kind.items():
                if kind == '' or st.group_description[name] == '':
                    bad.append(f"{name}/: group carries no kind or description")
            check("stats: every dataset carries unit, label, description and axes", len(bad), 0.5,
                  note=f"[{len(st.units_table())} datasets, {len(st.kind)} groups" +
                       (f"; first problem {bad[0]}]" if bad else "]"), why=SELF_DESCRIBED)

            # 0a2. The acceptance test is a generic load: label every dimension of every
            # dataset from @axes alone. The load fails if a name does not resolve to a
            # coordinate, if a dimension has no name, if a length disagrees with its
            # coordinate, or if one dataset names an axis twice. Any of these would force a
            # reader to guess from a length or to dedupe by rule. Nothing here knows a
            # dataset name.
            bad = []
            for name, unit, label, axes, descrip in st.units_table():
                shape = st[name].shape
                if len(axes) != len(shape):
                    bad.append(f"{name}: {len(shape)} dimensions, {len(axes)} named")
                    continue
                if len(set(axes)) != len(axes):
                    bad.append(f"{name}: names an axis twice ({','.join(axes)})")
                for k, ax in enumerate(axes):
                    if ax not in st.axis_names:
                        bad.append(f"{name}: @axes names {ax}, which is not an axis")
                    elif len(st.coord(ax)) != shape[k]:
                        bad.append(f"{name}: dimension {k} is {shape[k]} long, {ax} is "
                                   f"{len(st.coord(ax))}")
            check("stats: every dimension of every dataset labels itself", len(bad), 0.5,
                  note=f"[{len(st.axis_names)} axes: {', '.join(st.axis_names)}" +
                       (f"; first problem {bad[0]}]" if bad else "]"), why=AXES_LABEL)

            # 0a3. The record number is the axis, and s is a variable on it. s must be
            # non-decreasing. Where s repeats, the two records must sit in different
            # elements, which is what a zero-length element applying a wake kick gives: it
            # records at the plane where the element before it ended. Two records at one
            # plane inside one element would be a defect in the walk that this axis choice
            # hides. The zero-length wake lattice of check 5a gives this a real duplicate.
            ds = np.diff(st.s)
            dup = np.flatnonzero(ds == 0)
            unexplained = [int(i) for i in dup if st.ix_ele[i] == st.ix_ele[i + 1]]
            check("stats: s is non-decreasing along the record axis", int(np.sum(ds < 0)), 0.5,
                  why=S_MONOTONE)
            check("stats: every repeated s straddles an element boundary", len(unexplained), 0.5,
                  note=f"[{len(dup)} repeats in {len(st.s)} records]", why=REPEAT_BOUNDARY_DG)

            # 0a4. Provenance is held in datasets. HDF5 caps one attribute at 64 kB, and
            # 65495 bytes is the largest that writes. The echoed namelist is 12 kB and a real
            # lattice text 37 kB, so as attributes they would sit at half the cap, and a
            # larger text would go missing with only a warning. Every text in meta/ is a
            # dataset, and nothing in the file depends on the cap.
            meta = st.meta
            big = []

            def note_attrs(name, obj):
                for key, val in obj.attrs.items():
                    if isinstance(val, bytes) and len(val) > 60000:
                        big.append(f"{name}@{key} is {len(val)} bytes")

            with h5py.File(wd / "dg.stats.h5") as h5:
                h5.visititems(note_attrs)
                note_attrs("/", h5)
                n_meta_attrs = len([k for k in h5["meta"].attrs if k not in ("kind", "description")])
            check("stats: no attribute is near HDF5's 64 kB cap", len(big), 0.5,
                  note=f"[{'; '.join(big) if big else 'largest well under'}]", why=ATTRIBUTE_CAP)
            check("stats: meta/ holds its texts as datasets", n_meta_attrs, 0.5,
                  note=f"[{len(meta)} datasets, input_echo {len(meta['input_echo'])} bytes]",
                  why=META_DATASETS)

            # 0a5. The file does not overstate itself. dg tracks a wrapper lattice, so the
            # parser opens two files and lattice_source holds only the outer one.
            # n_lattice_files records the count, and this run is the case that needs it: a
            # reader of lattice_source alone would think it had the whole lattice.
            check("stats: n_lattice_files reports the wrapper's second file",
                  abs(int(meta["n_lattice_files"]) - 2), 0.5,
                  note=f"[{meta['n_lattice_files']} files, source "
                       f"{len(meta['lattice_source'])} bytes]", why=N_LATTICE_FILES)

            # 0a6. A stats file travels. Nothing identifies a person or a machine unless the
            # run asked for it, and a path is a basename.
            leaks = [k for k in ("user", "cwd") if k in meta]
            leaks += ["lattice_file has a directory"] if "/" in meta["lattice_file"] else []
            check("stats: the default file carries no machine-local values", len(leaks), 0.5,
                  note=f"[{', '.join(leaks) if leaks else 'clean'}]", why=NO_LOCAL)

            # 0a7. Two slice coordinates are exact and one is not. The grid is uniform in
            # time: the migration invariant carries each particle's own beta, and
            # z = -beta*c*(t-t_ref), so at a grid point the beta cancels and the arrival-time
            # separation is ct_slice/c with no beta anywhere. t_slice must therefore be
            # -ct_slice/c exactly. A spurious factor beta0 would put it off by 3.9e-9. z_slice
            # needs a reference, so it equals beta0*ct_slice only to the rounding of two ways
            # of forming beta0.
            c_light = 299792458.0
            p0c = float(st.run["p0c"])
            beta0 = p0c / np.sqrt(p0c**2 + M_ELECTRON**2)
            ct = st.ct_slice
            check("stats: t_slice is -ct_slice/c exactly (abs)",
                  float(np.max(np.abs(st.t_slice + ct / c_light))), 1e-30, why=T_SLICE)
            rel = np.abs(st.z_slice[1:] / (beta0 * ct[1:]) - 1)
            check("stats: z_slice is beta0*ct_slice", float(np.max(rel)), 1e-15,
                  note=f"[beta0 = 1 - {1 - beta0:.3e}]", why=Z_SLICE)
            check("stats: the slice axis is the index", abs(len(st.slice) - nslice), 0.5,
                  note=f"[{nslice} slices, positions ct_slice, t_slice, z_slice on it]", why=SLICE_AXIS)

            # 0a8. The envelope data are the particles'. rel_max and rel_min are order
            # statistics relative to the stored centroid. The dump at the UND end holds the
            # same particles the record saw, so the position entries must match to the bit:
            # the file stores x verbatim, and IEEE subtraction of the same centroid is
            # deterministic. The momentum entries cross the dump's unit round trip
            # (px*p0c on write, /p0c on read), so they get an ulp-scale tolerance.
            irec = int(np.flatnonzero(st.at_end)[0])
            rel_hi = st["beam/slice/rel_max"][irec]
            rel_lo = st["beam/slice/rel_min"][irec]
            cen_r = st["beam/slice/centroid"][irec]
            dump_sl = read_slices(wd / "dg-at1-UND.beam.h5", wavelength=1e-10)
            p0_mc_l = float(st.run["p0c"]) / M_ELECTRON
            worst_pos, worst_mom = 0.0, 0.0
            for isl, sd in enumerate(dump_sl):
                if sd["n"] == 0:
                    continue
                for j, arr in ((0, sd["x"]), (2, sd["y"])):
                    worst_pos = max(worst_pos,
                                    abs(np.max(arr - cen_r[isl, j]) - rel_hi[isl, j]),
                                    abs(np.min(arr - cen_r[isl, j]) - rel_lo[isl, j]))
                for j, arr in ((1, sd["px"] / p0_mc_l), (3, sd["py"] / p0_mc_l),
                               (5, sd["pz"])):
                    sc = max(abs(rel_hi[isl, j]), abs(rel_lo[isl, j]), 1e-30)
                    worst_mom = max(worst_mom,
                                    abs(np.max(arr - cen_r[isl, j]) - rel_hi[isl, j]) / sc,
                                    abs(np.min(arr - cen_r[isl, j]) - rel_lo[isl, j]) / sc)
            check("envelope: position extremes vs the dump's particles, exactly (abs)",
                  worst_pos, 1e-30, note=f"[{len(dump_sl)} slices, stored centroid]",
                  why=ENVELOPE_POSITION)
            check("envelope: momentum extremes across the dump's unit round trip",
                  worst_mom, 1e-12, why=ENVELOPE_MOMENTUM)

            # And the time entry is the z entry through the exact map t - <t> =
            # -(z - <z>)/(beta0 c): the largest time offset is the smallest z one.
            beta0_l = p0_mc_l / np.sqrt(p0_mc_l**2 + 1)
            c_l = 299792458.0
            rmx = st["beam/slice/rel_max"]
            rmn = st["beam/slice/rel_min"]
            fin = np.isfinite(rmx[..., 6])
            worst_t = float(np.max(np.abs(rmx[..., 6][fin] +
                                          rmn[..., 4][fin] / (beta0_l * c_l))))
            worst_t = max(worst_t, float(np.max(np.abs(rmn[..., 6][fin] +
                                                       rmx[..., 4][fin] / (beta0_l * c_l)))))
            check("envelope: the t entry is the z entry through -dz/(beta0 c), exactly (abs)",
                  worst_t, 1e-30, why=ENVELOPE_TIME)

            # 0b. The join. at_element_end selects the element-end rows, and every record
            # sits inside the element its ix_ele names. An off-by-one in either would break
            # every layout plot and no physics check would see it.
            n_end = int(st.at_end.sum())
            check("stats: at_element_end selects exactly the element ends",
                  abs(n_end - int(st.run["n_element_end"])), 0.5,
                  note=f"[{n_end} of {len(st.s)} records]", why=AT_END_COUNT)
            check("stats: element-end arrays are aligned with the mask",
                  abs(st["beam/bunch/centroid"].shape[0] - n_end), 0.5, why=AT_END_ALIGNED)
            s1, s2 = st["lattice/s_start"], st["lattice/s_end"]
            ix = st.ix_ele
            outside = int(np.sum((st.s < s1[ix] - 1e-9) | (st.s > s2[ix] + 1e-9)))
            check("stats: every record sits inside the element ix_ele names", outside, 0.5,
                  note=f"[{len(st.s)} records against {len(s1)} lattice rows]", why=RECORD_IN_ELEMENT)

    with group("stats-moments", "The moments of the stats file by a second route",
               MOMENTS_PART), \
            read_stats(wd / "dg.stats.h5") as st:
        # 1. Reconstruction at the element end, which is the last record. The entry is an
        # index into the group's own axis, looked up rather than assumed. That lookup is
        # all that stands between a reader and a silent transposition. The projected
        # planes and the normal modes are separate groups over separate axes, because an
        # eigen-emittance and a projected emittance are different quantities.
        plane = {name: i for i, name in enumerate(st.coord("plane"))}
        mode = {name: i for i, name in enumerate(st.coord("mode"))}
        worst = 0.0
        for isl in range(nslice):
            bp = bunch_params_at(st, -1, isl)
            for m in ("x", "y", "z"):
                for pn in ("beta", "alpha", "emit", "norm_emit", "sigma", "sigma_p", "eta", "etap"):
                    stored = st[f"beam/slice_twiss/twiss/{pn}"][0, isl, plane[m]]
                    worst = max(worst, abs(bp[m][pn] - stored) / max(abs(stored), 1e-30))
            # Bmad's mat_eigen labels modes by eigenvector structure rather than by
            # magnitude, which coords/mode says, so this compares them as a sorted set.
            modes = sorted(st["beam/slice_twiss/modes/emit"][0, isl, mode[m]]
                           for m in ("a", "b", "c"))
            mine = sorted(bp[m]["emit"] for m in ("a", "b", "c"))
            for s0, m0 in zip(modes, mine):
                worst = max(worst, abs(m0 - s0) / max(abs(s0), 1e-30))
        # numpy's eig and mat_eigen differ by 4.6e-8. The projected planes agree exactly.
        check("stats: bunch_params reconstruction vs stored calc_bunch_params", worst, 1e-6,
              why=BUNCH_PARAMS)

        # 1b. The whole-window row is assembled from the per-slice moments by the
        # pooled-covariance identity rather than summed over particles. The identity is
        # re-implemented here, independently, with the local-to-global z map: a shift of
        # beta*(is-1)*spacing, plus the pz shear the map carries because beta is the
        # particle's own. Against the particle sum the row agrees to 4.0e-12 on this
        # configuration and to 5.0e-11 on the 96-slice SASE example.
        spacing = float(st.run["slice_spacing"])
        p0_mc = float(st.run["p0c"]) / M_ELECTRON
        worst_pool = 0.0
        worst_nobg = 0.0
        for ie in range(st["beam/bunch/sigma"].shape[0]):
            cen = st["beam/slice_twiss/centroid"][ie]
            sig = st["beam/slice_twiss/sigma"][ie]
            wsl = st["beam/slice_twiss/charge_live"][ie]
            wtot = wsl.sum()
            if wtot <= 0:
                continue
            pmc = p0_mc * (1.0 + cen[:, 5])
            beta = pmc / np.sqrt(pmc**2 + 1)
            ell = np.arange(len(wsl)) * spacing
            shear = ell * p0_mc / np.sqrt(pmc**2 + 1)**3
            cg = cen.copy()
            cg[:, 4] = cg[:, 4] + beta * ell
            m = (wsl[:, None] * cg).sum(0) / wtot
            pooled = np.zeros((6, 6))
            nobg = np.zeros((6, 6))
            for isl in range(len(wsl)):
                s6 = sig[isl].copy()
                k = shear[isl]
                s0 = sig[isl]
                s6[4, 4] = s0[4, 4] + 2 * k * s0[4, 5] + k * k * s0[5, 5]
                for j in range(6):
                    if j == 4:
                        continue
                    s6[4, j] = s0[4, j] + k * s0[5, j]
                    s6[j, 4] = s6[4, j]
                d = cg[isl] - m
                pooled += wsl[isl] * (s6 + np.outer(d, d))
                nobg += wsl[isl] * s6
            pooled /= wtot
            nobg /= wtot
            st_c = st["beam/bunch/centroid"][ie]
            st_s = st["beam/bunch/sigma"][ie]
            den = np.maximum(np.abs(st_s), np.abs(pooled))
            worst_pool = max(worst_pool, float(np.max(np.where(den > 0, np.abs(st_s - pooled) / np.where(den > 0, den, 1), 0.0))))
            dc = np.maximum(np.abs(st_c), np.abs(m))
            worst_pool = max(worst_pool, float(np.max(np.where(dc > 0, np.abs(st_c - m) / np.where(dc > 0, dc, 1), 0.0))))
            den = np.maximum(np.abs(st_s), np.abs(nobg))
            worst_nobg = max(worst_nobg, float(np.max(np.where(den > 0, np.abs(st_s - nobg) / np.where(den > 0, den, 1), 0.0))))
        check("stats: whole-window row vs the pooled-covariance identity", worst_pool, 1e-9,
              why=POOLED)
        # Dropping the between-group term (m_s - m)(m_s - m)^T, which makes the identity
        # exact, must be caught and not absorbed. Without the term sigma(5,5) collapses
        # from the window length squared to a slice length squared.
        check("stats: the between-group term is load-bearing (0 = confirmed)",
              0.0 if worst_nobg > 1e-3 else 1.0, 0.5,
              note=f"[dropping it moves the row by {worst_nobg:.2e}]", why=BETWEEN_GROUP)

        # 1c. The element-end twiss rests on the record's own moments. At an element end
        # beam/slice_twiss/centroid and sigma must equal beam/slice/centroid and sigma at
        # the record the mask selects. They agree exactly, since one is written from the
        # other.
        worst_ef = float(np.max(np.abs(st["beam/slice/centroid"][st.at_end] -
                                      st["beam/slice_twiss/centroid"])))
        worst_ef = max(worst_ef, float(np.max(np.abs(st["beam/slice/sigma"][st.at_end] -
                                                    st["beam/slice_twiss/sigma"]))))
        check("stats: the element-end moments ARE the record's (abs)", worst_ef, 1e-30,
              why=END_MOMENTS)

        # The field's theta moments are computed where the file says they are: (nz, ns)
        # per slice, at every element end that has field, plus the initial record. The
        # walk takes the initial record with angles so the starting state is complete.
        # An empty slice has no moments to compute and says so.
        valid = st["field/x/angle_moments_valid"].astype(bool)
        has_field = st["field/x/power"] > 0
        rows = np.zeros(len(st.s), bool)
        rows[0] = True
        rows |= st.at_end
        want = has_field & rows[:, None]
        check("stats: angle moments valid exactly where they were computed",
              int(np.sum(valid != want)), 0.5,
              note=f"[{int(valid.sum())} of {valid.size} slice-records]", why=ANGLE_VALID)

        # Everywhere else the moments are NaN rather than a zero that reads as an answer.
        # NaN lets a consumer tell an empty slice's missing moments from a real value.
        cen = st["field/x/centroid"]
        check("stats: theta moments are NaN where they were not computed",
              0.0 if np.all(np.isnan(cen[..., 1][~valid])) else 1.0, 0.5, why=ANGLE_NAN)
        check("stats: and finite where they were",
              0.0 if np.all(np.isfinite(cen[..., 1][valid])) else 1.0, 0.5, why=ANGLE_FINITE)

        f_cen = st["field/x/centroid"][-1]
        f_sig = st["field/x/sigma"][-1]
        f_en = st["field/total/energy"][-1]

    with group("bank-energy", "The energy of the bank, of the ledger and of the pulse", BANK_PART):
        # 2. Banked energy == ledger U_escaped. The escaped file is read through the package's
        # reader, so the validation suite exercises it on a file the program wrote.
        led = np.loadtxt(wd / "dg.ledger.txt")
        esc = read_escaped(wd / "dg-escaped.wf.h5")
        nb, pms, zt = esc.wavefront.nz, esc.params, esc.z_transmit
        e_banked = pms[:, 20].sum()
        check("bank: banked slice energies vs ledger U_escaped, rel",
              abs(e_banked / led[-1, 4] - 1), 1e-12, why=BANK_LEDGER)

        # 2b. The pulse record. The window is fixed and light leaves it at the head, so the
        # window's energy alone falls as the pulse slips out; escaped_energy is the light that
        # left and pulse_energy the whole pulse. Each record's pulse is the window's energy
        # plus the escaped light, the escaped light at the exit is the bank's and the
        # ledger's, and with the gain still growing over this one seeded segment the pulse
        # never falls where the window does.
        with read_stats(wd / "dg.stats.h5") as st:
            e_win = np.nansum(st["field/total/energy"], axis=1)
            e_esc = st["field/total/escaped_energy"]
            e_pul = st["field/total/pulse_energy"]
        check("pulse: pulse_energy vs window energy + escaped_energy, every record, max rel",
              float(np.max(np.abs(e_pul - (e_win + e_esc)) / np.maximum(e_pul, 1e-300))), 1e-12,
              why=PULSE_SUM)
        check("pulse: escaped_energy at the exit vs the banked slices' energies, rel",
              abs(e_esc[-1] / e_banked - 1), 1e-12, why=PULSE_BANK)
        check("pulse: escaped_energy at the exit vs the ledger's U_escaped, rel",
              abs(e_esc[-1] / led[-1, 4] - 1), 1e-12, why=PULSE_LEDGER)
        falls = int(np.sum(np.diff(e_win) < 0))
        check("pulse: the largest fall of pulse_energy between records, rel (the window falls)",
              float(max(0.0, -np.min(np.diff(e_pul) / np.maximum(e_pul[:-1], 1e-300)))), 1e-12,
              note=f"[the window's energy falls at {falls} of {len(e_win) - 1} steps]",
              why=PULSE_MONOTONE)
        if falls == 0:
            check("pulse: the window's energy falls somewhere, so the check above is not empty", 1.0, 0.5,
                  why=PULSE_WINDOW_FALLS)

        # run/ holds the window's energy and the pulse's at the exit, each as the last record
        # holds it.
        with h5py.File(wd / "dg.stats.h5", "r") as f:
            w_run, p_run = float(f["run/exit_window_energy"][()]), float(f["run/exit_pulse_energy"][()])
        check("pulse: run/exit_window_energy vs the last record's, rel", abs(w_run / e_win[-1] - 1), 1e-12,
              note=f"[{w_run:.4e} J]", why=EXIT_WINDOW)
        check("pulse: run/exit_pulse_energy vs the last record's pulse_energy, rel", abs(p_run / e_pul[-1] - 1), 1e-12,
              note=f"[{p_run:.4e} J]", why=EXIT_PULSE)

    with group("pulse-alone", "The pulse file alone and the stated bytes of the bank", PULSE_ALONE_PART):
        # 2c. The pulse alone. Without run.write_escaped the banked planes stream into the
        # pulse alone, so the directory holds the one file and the stats file lists it alone. The
        # pulse's lucifer/pulse group holds the rows of the escaped file's lucifer/escaped, so
        # the one file keeps all the escaped file holds but the raw planes: its rows equal
        # those of dg, the same run with the escaped file written, and of dg's own escaped
        # file, exactly. Writing the escaped file beside it changes nothing in the pulse, and
        # the two pulses are identical.
        r_dgp = run(exe, wd, "dgp", NML.format(lat="dg_wrap.bmad", root="dgp", extra="").replace(
            "  write_escaped = T\n", ""))
        left = sorted(f.name for f in wd.glob("dgp-*.wf.h5") if "-escaped" in f.name or "-pulse" in f.name)
        check("pulse alone: a default run keeps the pulse file and no escaped file (0 = yes)",
              0.0 if left == ["dgp-pulse.wf.h5"] else 1.0, 0.5, note=f"[{left}]", why=ALONE_FILES)
        with h5py.File(wd / "dgp.stats.h5", "r") as f:
            listed = [x.decode() for x in f["run"].attrs["files"]]
        check("pulse alone: the stats file lists the pulse and no escaped file (0 = yes)",
              0.0 if "dgp-pulse.wf.h5" in listed and not any("escaped" in x for x in listed) else 1.0, 0.5,
              why=ALONE_LISTED)
        # An empty plane has no moments, and its row is NaN in every file. NaN equals NaN here.
        worst_rows = 0.0
        with h5py.File(wd / "dgp-pulse.wf.h5") as hp, h5py.File(wd / "dg-pulse.wf.h5") as hq, \
                h5py.File(wd / "dg-escaped.wf.h5") as he:
            for name in ("zTransmit", "wavefrontParams"):
                rows_e = he["lucifer/escaped/" + name][...]
                for h in (hp, hq):
                    rows_p = h["lucifer/pulse/" + name][...]
                    if not np.array_equal(rows_p, rows_e, equal_nan=True):
                        worst_rows = max(worst_rows, float(np.nanmax(np.abs(rows_p - rows_e)))
                                         if rows_p.shape == rows_e.shape else float("inf"))
                        worst_rows = worst_rows or float("inf")
            n_rows = len(he["lucifer/escaped/zTransmit"])
            n_nan = int(np.isnan(he["lucifer/escaped/wavefrontParams"][:, 20]).sum())
        check("pulse alone: lucifer/pulse rows of dgp and dg vs dg's lucifer/escaped, max abs",
              worst_rows, 0.0, note=f"[{n_rows} rows, {n_nan} of them an empty plane's]", why=ALONE_ROWS)
        check("pulse alone: dgp's pulse identical to dg's (0 = yes)",
              0.0 if h5_identical(wd / "dgp-pulse.wf.h5", wd / "dg-pulse.wf.h5") else 1.0, 0.5,
              why=ALONE_IDENTICAL)

        # 2d. The stats file states the bank's bytes before the run tracks: per member the files
        # the run keeps, which are also the peak on disk, since the banked planes stream into
        # them and into nothing else. dg keeps both, so its statement is the two files. dgp
        # keeps the pulse, and its peak is the pulse alone. The estimate counts planes and
        # rows, and HDF5's headers are the rest.
        n_dg, st_dg = bank_bytes.stated(wd / "dg.stats.h5")
        n_dgp, st_dgp = bank_bytes.stated(wd / "dgp.stats.h5")
        on_dg = sum(bank_bytes.kept(wd, "dg", 1))
        on_dgp = bank_bytes.kept(wd, "dgp", 1)[0]
        if 1 in st_dg and 1 in st_dgp:
            check("bank bytes: dg's stated pulse and escaped files vs on disk, rel",
                  abs(st_dg[1][0] / on_dg - 1), bank_bytes.TOLERANCE,
                  note=f"[{n_dg} slices, {st_dg[1][0]:.4e} stated, {on_dg} on disk]", why=BANK_BYTES_BOTH)
            check("bank bytes: dgp's stated pulse file vs on disk, rel",
                  abs(st_dgp[1][0] / on_dgp - 1), bank_bytes.TOLERANCE,
                  note=f"[{st_dgp[1][0]:.4e} stated, {on_dgp} on disk]", why=BANK_BYTES_PULSE)
            check("bank bytes: dgp's stated peak vs its pulse alone, rel",
                  abs(st_dgp[1][1] / on_dgp - 1), bank_bytes.TOLERANCE,
                  note=f"[{st_dgp[1][1]:.4e} stated, {on_dgp} on disk]", why=BANK_BYTES_PEAK)
        else:
            check("bank bytes: dg and dgp state the bank in the header (0 = yes)", 1.0, 0.5,
                  why=BANK_BYTES_MISSING)

    with group("derived-window", "A derived window, which no light leaves", WINDOW_PART):
        # A derived window has room ahead of the bunch for all the slippage the run applies,
        # so it keeps the light the bunch makes: escaped_energy is zero at every record, and
        # with nothing banked neither the escaped nor the pulse file is written. The headroom
        # is the schedule's own sum, the one segment's 266 periods at the lattice's detuning
        # and the end-of-lattice +1, in whole slices beyond the bunch's 8. The run is unseeded,
        # since a seed fills the whole window, the empty slices ahead of the bunch included,
        # and that seed light does slip out. A chicane line adds the interludes' and the
        # chicane's rotations, 3 for a delay of 3.5 wavelengths, to the same sum.
        for tag, lat, extra in (("dgw", "aramis_1seg.bmad", ""), ("dgc", "chic.bmad", "  interlude_model = 'bmad'\n")):
            if tag == "dgc":
                (wd / "chic.bmad").write_text(CHIC_LAT)
            r = run(exe, wd, tag, NML.format(lat=lat, root=tag, extra=extra).replace(
                "  window_length = 8e-10\n", "").replace("seed_power = 1e4", "seed_power = 0"))
            with read_stats(wd / f"{tag}.stats.h5") as st:
                esc_w = float(np.max(st["field/total/escaped_energy"]))
                n_slice_w = len(st.coord("slice"))
            files_w = sorted(f.name for f in wd.glob(f"{tag}-escaped*.wf.h5")) + sorted(f.name for f in wd.glob(f"{tag}-pulse*.wf.h5"))
            check(f"window: {tag}'s derived window loses no light, escaped_energy max [J]", esc_w, 0.0,
                  note=f"[{n_slice_w} slices; field files {files_w or 'none'}]", why=WINDOW_NO_ESCAPE)
            check(f"window: {tag} writes no escaped or pulse file (count)", float(len(files_w)), 0.0,
                  why=WINDOW_NO_FILES)
            check(f"window: {tag}'s header states no bank (slices)", float(bank_bytes.stated(wd / f"{tag}.stats.h5")[0]), 0.0,
                  why=WINDOW_NO_BANK)
            headroom_checks(tag, wd / f"{tag}.stats.h5", 1, chicane=3 if tag == "dgc" else 0)

    with group("bank-propagation", "The banked planes at the exit by two routes", PROPAGATION_PART):
        # 3. Analytic (moment-map) vs numerical (FFT) propagation to the exit plane. The
        # pulse file is read with h5py alone, independent of the package's reader.
        with h5py.File(wd / "dg-pulse.wf.h5") as h5:
            m = h5[fieldio.MESH_PATH]
            n_all = m["x"].shape[0]
            nx = m["x"].shape[2]
            dx = float(np.atleast_1d(m.attrs["gridSpacing"])[2])
            nlive = n_all - nb
            ax = (np.arange(nx) - 0.5 * (nx - 1)) * dx
            sxx_num, syy_num, w_num = [], [], []
            cx_num, cy_num = [], []
            for j in range(nlive, n_all):
                u = m["x"][j]                              # (y, x) complex: x fastest, columns = x.
                I = np.abs(u) ** 2
                w = I.sum()
                w_num.append(w)
                if w == 0:
                    sxx_num.append(0); syy_num.append(0); cx_num.append(0); cy_num.append(0)
                    continue
                cx = (I * ax[None, :]).sum() / w
                cy = (I * ax[:, None]).sum() / w
                cx_num.append(cx); cy_num.append(cy)
                sxx_num.append((I * (ax[None, :] - cx) ** 2).sum() / w)
                syy_num.append((I * (ax[:, None] - cy) ** 2).sum() / w)
        # Pulse plane nlive+i holds escaped plane i: both files run along the pulse in
        # increasing position, tail to head, and so does zt, read from the escaped file above.
        sxx_num = np.array(sxx_num)
        syy_num = np.array(syy_num)
        w_num = np.array(w_num)

        z_end = led[-1, 0]  # Ledger rows end at the segment exit for this one-element line.
        dz = z_end - zt
        # Flattened 4x4 column-major: (i,j) -> 4*(j-1)+(i-1).
        s11, s21, s22 = pms[:, 4 + 0], pms[:, 4 + 1], pms[:, 4 + 5]
        s33, s43, s44 = pms[:, 4 + 10], pms[:, 4 + 11], pms[:, 4 + 15]
        sxx_ana = s11 + 2 * dz * s21 + dz**2 * s22
        syy_ana = s33 + 2 * dz * s43 + dz**2 * s44
        m = w_num > 1e-6 * w_num.max()
        rel = np.abs(np.sqrt(sxx_num[m] / sxx_ana[m]) - 1)
        rel = np.maximum(rel, np.abs(np.sqrt(syy_num[m] / syy_ana[m]) - 1))
        # The largest difference is 8.4e-3, from the grid-edge wrap of the FFT route on
        # divergent noise slices.
        check("bank: analytic vs FFT-propagated rms at exit, max rel", rel.max(), 2e-2,
              why=PROPAGATION_RMS)

        # 4. Pulse pooling: the pooled per-slice params against pulse moments computed
        # directly. The banked side is the params propagated analytically to the exit. The
        # live side is the last stats record, where the angles are valid. sigma_xx of the
        # pooled result is compared against pooling the pulse file's numerically computed
        # per-slice moments.
        cen_b = np.stack([pms[:, 0] + dz * pms[:, 1], pms[:, 1],
                          pms[:, 2] + dz * pms[:, 3], pms[:, 3]], axis=1)
        sig_b = np.zeros((nb, 4, 4))
        sig_b[:, 0, 0] = sxx_ana;  sig_b[:, 2, 2] = syy_ana
        en_b = pms[:, 20]
        cen_l = f_cen;  sig_l = f_sig;  en_l = f_en
        _, pooled_ana, _ = pool_wavefront(np.vstack([cen_l, cen_b]),
                                          np.vstack([sig_l.reshape(-1, 16), sig_b.reshape(-1, 16)]),
                                          np.concatenate([en_l, en_b]))
        # Numerical pooling over the same banked slices, from the pulse file.
        cen_n = np.stack([np.array(cx_num), np.zeros(nb), np.array(cy_num), np.zeros(nb)], axis=1)
        sig_n = np.zeros((nb, 4, 4))
        sig_n[:, 0, 0] = sxx_num;  sig_n[:, 2, 2] = syy_num
        en_n = w_num * (en_b.sum() / max(w_num.sum(), 1e-300))   # Same total, per-slice proportional.
        _, pooled_num, _ = pool_wavefront(np.vstack([cen_l, cen_n]),
                                          np.vstack([sig_l.reshape(-1, 16), sig_n.reshape(-1, 16)]),
                                          np.concatenate([en_l, en_n]))
        check("pulse: pooled sigma_xx analytic vs numerical routes, rel",
              abs(pooled_ana[0, 0] / pooled_num[0, 0] - 1), 2e-2, why=POOLED_SIGMA)

    with group("threads", "The number of threads", THREADS_PART):
        # 5. Thread invariance. Every dataset of the three files is identical at 1 and 8
        # threads. The comparison is by dataset rather than by raw bytes, since HDF5 object
        # headers embed creation times and two files with bit-identical data differ as byte
        # streams. The invariance holds for the data and not for the container metadata.
        run(exe, wd, "dg1", NML.format(lat="dg_wrap.bmad", root="dg1", extra=""), threads="1")

        same = all(h5_identical(wd / f"dg{s}", wd / f"dg1{s}")
                   for s in (".stats.h5", "-escaped.wf.h5", "-pulse.wf.h5"))
        check("thread invariance: stats/escaped/pulse data identical 1 vs 8 (0 = yes)",
              0.0 if same else 1.0, 0.5, why=THREADS)

    with group("bank-blocks", "The bank in blocks", BLOCKS_PART):
        # 5b. The bank in blocks. The planes that leave are held in a block of as many planes
        # as the run has threads. When the block is full, the moments of its planes are taken, a
        # plane to a thread, and the block is written. At the end the planes are read, drifted
        # to the exit and exchanged, a block from each end of the banked planes at a time
        # (fel_flush_bank, fel_finish_pulse). LUCIFER_BANK_BLOCK sets another number of planes.
        # dg banks an odd number of planes at 8 threads, so that one plane is left in the middle.
        # With blocks of 1 plane, of 5, which leaves a part of a block at each end of the count,
        # and of 1000, which holds every plane to the end, the stats file, the escaped file and
        # the pulse must be those of dg, dataset for dataset.
        worst_block = 0.0
        for nb in ("1", "5", "1000"):
            run(exe, wd, f"dgb{nb}", NML.format(lat="dg_wrap.bmad", root=f"dgb{nb}", extra=""),
                env={"LUCIFER_BANK_BLOCK": nb})
            if not all(h5_identical(wd / f"dg{s}", wd / f"dgb{nb}{s}")
                       for s in (".stats.h5", "-escaped.wf.h5", "-pulse.wf.h5")):
                worst_block = 1.0
        with h5py.File(wd / "dg-pulse.wf.h5") as h5:
            n_dg = len(h5["lucifer/pulse/zTransmit"])
        check("bank blocks: stats/escaped/pulse data identical with blocks of 1, 5 and 1000 planes (0 = yes)",
              worst_block, 0.5, note=f"[{n_dg} banked planes, the block of the run 8]", why=BLOCKS_SAME)
        check("bank blocks: dg banks an odd number of planes, so a plane is left in the middle (0 = yes)",
              0.0 if n_dg % 2 == 1 else 1.0, 0.5, why=BLOCKS_ODD)

        # Each banked plane of the pulse is the escaped file's plane, as it was when it left,
        # carried through free space from where it left to the exit. The transform here is
        # numpy's and the propagator is written out, so that the place of each plane in the
        # mesh, its transmission position and its drift are held together, plane by plane.
        esc = fieldio.read_field(wd / "dg-escaped.wf.h5")
        pul = fieldio.read_field(wd / "dg-pulse.wf.h5")
        with h5py.File(wd / "dg-pulse.wf.h5") as h5:
            zt_p = h5["lucifer/pulse/zTransmit"][...]
        n_b = esc["u"].shape[0]
        n_w = pul["u"].shape[0] - n_b
        kx = 2 * np.pi * np.fft.fftfreq(esc["u"].shape[2], esc["dx"])
        ky = 2 * np.pi * np.fft.fftfreq(esc["u"].shape[1], esc["dy"])
        k2 = ky[:, None] ** 2 + kx[None, :] ** 2
        worst_drift, far = 0.0, 0.0
        for i in range(n_b):
            phase = -(pul["s_position"] - zt_p[i]) * esc["wavelength"] * k2 / (4 * np.pi)
            want = np.fft.ifft2(np.fft.fft2(esc["u"][i]) * np.exp(1j * phase))
            scale = np.max(np.abs(want))
            if scale > 0:
                worst_drift = max(worst_drift, float(np.max(np.abs(pul["u"][n_w + i] - want)) / scale))
                far = max(far, float(np.max(np.abs(esc["u"][i] - want)) / scale))
        check("pulse file: each banked plane vs the escaped plane drifted to the exit by numpy, max rel",
              worst_drift, 1e-12, note=f"[{n_b} planes]", why=DRIFT_PLANE)
        check("pulse file: the drift to the exit changes a plane, so the check above is not empty (0 = yes)",
              0.0 if far > 0.1 else 1.0, 0.5, note=f"[by up to {far:.2f} of the plane's peak]",
              why=DRIFT_MOVES)

        # A window whose head is empty. The bunch fills the tail half of the window and no
        # seed fills the rest, so the planes that leave first are all zero. They are counted as
        # they leave and are written when the first plane with light has left. Their rows of
        # params are NaN in the angles, their planes are zero in both files, they are the last
        # planes of the mesh, which runs from the tail, and the files do not depend on the block.
        dark = NML.format(lat="dg_wrap.bmad", root="{root}", extra="").replace(
            "beam.z_max = 4e-10", "beam.z_max = 0").replace("seed_power = 1e4", "seed_power = 0")
        run(exe, wd, "dgd", dark.format(root="dgd"))
        with h5py.File(wd / "dgd-pulse.wf.h5") as hp, h5py.File(wd / "dgd-escaped.wf.h5") as he:
            rows = hp["lucifer/pulse/wavefrontParams"][...]
            empty = np.isnan(rows[:, 1])
            n_empty = int(empty.sum())
            last = bool(n_empty) and bool(np.all(empty[-n_empty:])) and bool(np.all(rows[-n_empty:, 21] == 0))
            m_p, m_e = hp[fieldio.MESH_PATH]["x"], he[fieldio.MESH_PATH]["x"]
            zero_p = float(np.max(np.abs(np.asarray(m_p[m_p.shape[0] - n_empty:], dtype=complex)))) if n_empty else 1.0
            zero_e = float(np.max(np.abs(np.asarray(m_e[m_e.shape[0] - n_empty:], dtype=complex)))) if n_empty else 1.0
            lit_e = float(np.max(np.abs(np.asarray(m_e[:m_e.shape[0] - n_empty], dtype=complex))))
        check("empty head: the planes that left first are empty, the last rows of the mesh (0 = yes)",
              0.0 if last else 1.0, 0.5, note=f"[{n_empty} of {len(rows)} planes empty]", why=EMPTY_LAST)
        check("empty head: those planes of the pulse and of the escaped file are zero, max abs [V/m]",
              max(zero_p, zero_e), 0.0, note=f"[the planes after them reach {lit_e:.3e} V/m]",
              why=EMPTY_ZERO)
        worst_dark = 0.0
        for nb in ("1", "1000"):
            run(exe, wd, f"dgd{nb}", dark.format(root=f"dgd{nb}"), env={"LUCIFER_BANK_BLOCK": nb})
            if not all(h5_identical(wd / f"dgd{s}", wd / f"dgd{nb}{s}")
                       for s in (".stats.h5", "-escaped.wf.h5", "-pulse.wf.h5")):
                worst_dark = 1.0
        check("empty head: stats/escaped/pulse data identical with blocks of 1 and 1000 planes (0 = yes)",
              worst_dark, 0.5, why=EMPTY_BLOCKS)

    with group("zero-length-wake", "Elements of zero length with a wake", ZERO_LENGTH_PART):
        # 5a. Zero-length wake elements of both polarities. This lattice gives the
        # repeated-s check of 0a3 a real repeat. On a lattice without one that check sees
        # zero repeats and tests nothing. WKF can kick, so it is tracked and its record
        # lands on the plane where UND ended, repeating coords/s. The two WKT pipes cannot
        # kick, so they are skipped and the file must be identical to one whose zero-length
        # pipes carry no wake at all.
        (wd / "zlw.bmad").write_text(ZL_WAKE.format(wkt=WKT_WAKE))
        (wd / "zlwn.bmad").write_text(ZL_WAKE.format(wkt=WKT_NONE))
        run(exe, wd, "zlw", NML.format(lat="zlw.bmad", root="zlw", extra=""), threads="4")
        run(exe, wd, "zlwn", NML.format(lat="zlwn.bmad", root="zlwn", extra=""), threads="4")

        with read_stats(wd / "zlw.stats.h5") as st:
            ds = np.diff(st.s)
            dup = np.flatnonzero(ds == 0)
            unexplained = [int(i) for i in dup if st.ix_ele[i] == st.ix_ele[i + 1]]
            names = st.ele_name
            check("zero-length wake: coords/s repeats where one CAN kick", 1.0 / max(len(dup), 1) - 1.0,
                  0.5, note=f"[{len(dup)} repeat(s), at " +
                            ", ".join(f"{names[i]}->{names[i+1]}" for i in dup) + "]",
                  why=ZERO_LENGTH_REPEAT)
            check("zero-length wake: and every repeat straddles an element boundary",
                  len(unexplained), 0.5, why=REPEAT_BOUNDARY)
            check("zero-length wake: s is still non-decreasing", int(np.sum(ds < 0)), 0.5, why=S_MONOTONE)

        same = h5_identical(wd / "zlw.stats.h5", wd / "zlwn.stats.h5")
        check("zero-length wake: one that CANNOT kick leaves the file unchanged (0 = yes)",
              0.0 if same else 1.0, 0.5, why=ZERO_LENGTH_SAME)

    with group("environment", "The record of the environment", ENVIRONMENT_PART):
        # 5b. The environment switch: opt-in, so the fields appear only when asked for.
        run(exe, wd, "dgenv", NML.format(lat="dg_wrap.bmad", root="dgenv",
            extra="  run.record_environment = T\n"), threads="2")
        with read_stats(wd / "dgenv.stats.h5") as st:
            got = sorted(k for k in st.meta if k in ("user", "cwd"))
        check("provenance: run.record_environment restores user and cwd",
              abs(len(got) - 2), 0.5, note=f"[{', '.join(got) if got else 'neither'}]", why=ENVIRONMENT)

    with group("output-refusals", "Two refusals of a request for output", REFUSALS_PART):
        # 6. Refusal of a dump list entry that matches nothing.
        (wd / "dg_bad.toml").write_text(to_groups(NML.format(lat="dg_wrap.bmad", root="dg_bad",
                                                 extra='  dump_beam_at(2) = "NO_SUCH_ELEMENT"\n')))
        r = subprocess.run([str(exe), "dg_bad.toml"], cwd=wd, capture_output=True, text=True,
                           env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        refused = r.returncode != 0 and "NO_SUCH_ELEMENT" in (r.stdout + r.stderr)
        check("refusal: unknown dump_beam_at element refused (0 = yes)",
              0.0 if refused else 1.0, 0.5, why=REFUSE_DUMP)

        # The escaped file is the bank's, so asking for it with the bank off is refused.
        (wd / "dg_noesc.toml").write_text(to_groups(NML.format(lat="dg_wrap.bmad", root="dg_noesc", extra="").replace(
            "keep_escaped_field = T", "keep_escaped_field = F")))
        r = subprocess.run([str(exe), "dg_noesc.toml"], cwd=wd, capture_output=True, text=True,
                           env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        refused = r.returncode != 0 and "WRITE_ESCAPED = T KEEPS THE ESCAPED FILE" in (r.stdout + r.stderr)
        check("refusal: write_escaped with keep_escaped_field = F refused (0 = yes)",
              0.0 if refused else 1.0, 0.5, why=REFUSE_ESCAPED)

    with group("pre-run", "What a run records before and after it tracks", PRE_RUN_PART):
        # 7. The pre-run (docs/run.md). The input file loads 512 macroparticles per slice in
        # beamlets of 8, which is 64 beamlets and half the measured floor, so the load
        # standing and the thin-slice list both have something to report. The count is
        # arithmetic and is checked as arithmetic. The estimate is one machine's, and is
        # checked only for being present and positive and for naming the machine.

        run(exe, wd, "pre", PRE_NML.format(root="pre", extra=""), threads="4")
        s = setup_values(wd / "pre.stats.h5")
        nstep, npart, pstep = s["n_fel_step"], s["n_macroparticle"], s["particle_steps"]
        check("pre-run: particle-steps is the product of the two counts",
              abs(pstep - nstep * npart) / max(pstep, 1.0), 1e-12, note=f"[{nstep} steps, {npart} macroparticles]",
              why=PRE_PRODUCT)
        tm = setup_values(wd / "pre.stats.h5", "timing")
        check("pre-run: the walk is estimated before tracking and the machine named",
              0.0 if (tm["estimate_walk"] > 0 and "M3 Max" in tm["estimate_machine"]) else 1.0, 0.5,
              note=f"[{tm['estimate_walk']:.3g} s, {tm['estimate_machine']}]", why=PRE_ESTIMATE)
        check("pre-run: 64 beamlets in a slice, under the 128 the printout warns below",
              abs(s["beamlets_per_slice"] - 64), 0.5, why=PRE_BEAMLETS)
        with h5py.File(wd / "pre.stats.h5", "r") as f:
            thin, walk = int(f["run/n_thin_slice"][()]), float(f["timing/walk"][()])
        check("pre-run: the run counts its thin slices", 0.0 if thin > 0 else 1.0, 0.5, note=f"[{thin}]",
              why=PRE_THIN)
        check("pre-run: the run records the walk's clock beside the estimate", 0.0 if walk > 0 else 1.0, 0.5,
              note=f"[{walk:.3g} s]", why=PRE_CLOCK)

    with group("mode-peak", "The mode peak on a plateau", MODE_PEAK_PART):
        # 7a. The mode peak on a plateau. The record is recomputed here from the power inside
        # the split angle at every record: the first within PEAK_REL_TOL of the largest. The
        # strict maximum among records that agree to rounding is chosen by the last bit.

        (wd / "peak_tail.bmad").write_text(PEAK_TAIL)
        run(exe, wd, "peak", PRE_NML.format(root="peak", extra="").replace('"aramis_1seg.bmad"', '"peak_tail.bmad"')
            .replace("seed_power = 1e4", "seed_power = 0"), threads="4")
        with h5py.File(wd / "peak.stats.h5", "r") as f:
            s_rec = f["coords/s"][()]
            inside = f["field/total/power_inside_angle"][()]
            z_peak = float(f["run/z_mode_peak"][()])
        have = np.isfinite(inside)
        took = np.nonzero(have.any(axis=1))[0]
        mode = np.array([np.sum(inside[i][have[i]]) for i in took])
        plateau = took[mode >= mode.max() * (1 - PEAK_REL_TOL)]
        check("mode peak: the power inside the split angle is the same to 1e-12 at the element ends "
              "from the undulator's on (records short of 3)", max(0, 3 - len(plateau)), 0.5,
              note=f"[{len(plateau)} records, s = {s_rec[plateau[0]]:.2f} to {s_rec[plateau[-1]]:.2f} m, "
                   f"spread {1 - mode[mode >= mode.max() * (1 - PEAK_REL_TOL)].min() / mode.max():.1e}]",
              why=MODE_PLATEAU)
        check("mode peak: run/z_mode_peak is the first of those records, the undulator's end (m)",
              abs(z_peak - s_rec[plateau[0]]), 1e-9, note=f"[z_mode_peak {z_peak:.2f} m]", why=MODE_FIRST)

    with group("step-slip", "The step and the spacing of the slices", STEP_PART):
        # 7b. The step against the slice (run.step_slip_max). The pre-run's window is slices of
        # one wavelength and the segment's step is three periods, so a step slips the field by
        # three slices and a start from noise is three times too strong. That is refused. The
        # same input at a step of one period is accepted, a step that the lattice does not state
        # is derived within the bound, and a quiet load is accepted with a line of the header's
        # warnings. The last three stop after the header, which is where the setup is recorded.

        def step_run(root, lat, quiet=False):
            text = PRE_NML.format(root=root, extra="  load_only = T\n").replace("  step_slip_max = 0\n", "")
            if quiet:
                text = text.replace("  shot_noise = T\n", "  shot_noise = F\n")
            (wd / f"{root}.toml").write_text(to_groups(text.replace('"aramis_1seg.bmad"', f'"{lat}"')))
            r = subprocess.run([str(exe), f"{root}.toml"], cwd=wd, capture_output=True, text=True,
                               env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
            return r.returncode, r.stdout + r.stderr

        seg = (latdir / "aramis_1seg.bmad").read_text()
        (wd / "step_one.bmad").write_text(seg.replace("ds_step = 0.045", "ds_step = 0.015"))
        (wd / "step_unset.bmad").write_text(seg.replace(", ds_step = 0.045", ""))

        rc, out = step_run("step3", "aramis_1seg.bmad")
        m = re.search(r"SLIPS THE FIELD BY\s+([0-9.]+)\s+PLANES", out)
        refused = rc != 0 and m is not None and abs(float(m.group(1)) - 2.99) < 0.006 and "ds_step AT OR BELOW" in out
        check("step: a step of three slices from noise is refused, with the slippage in the message (0 = yes)",
              0.0 if refused else 1.0, 0.5, note=f"[{m.group(1) if m else 'no message'} planes]",
              why=STEP_REFUSED)

        rc, out = step_run("step1", "step_one.bmad")
        slip1 = setup_values(wd / "step1.stats.h5").get("step_slip", 99.0) if rc == 0 else 99.0
        check("step: the same input at a step of one period is accepted, its slippage in planes", slip1, 1.05,
              why=STEP_ONE)

        rc, out = step_run("stepd", "step_unset.bmad")
        sd = setup_values(wd / "stepd.stats.h5") if rc == 0 else {}
        check("step: a step that the lattice does not state is derived within the bound, its slippage in planes",
              sd.get("step_slip", 99.0), 1.05, note=f"[step {sd.get('step', 0.0):.3f} m]",
              why=STEP_DERIVED)
        check("step: the stats file says the slice set that step (0 = yes)",
              0.0 if sd.get("step_from") == "slice" else 1.0, 0.5, note=f"[{sd.get('step_from', 'no record')}]",
              why=STEP_FROM)

        rc, out = step_run("stepq", "aramis_1seg.bmad", quiet=True)
        warned = rc == 0 and re.search(r"! step slippage / plane = 2\.99, above 1\.05", out) is not None
        check("step: a quiet load at three slices a step is accepted, with the warning (0 = yes)",
              0.0 if warned else 1.0, 0.5, why=STEP_QUIET)

        # The derived step on segments of other lengths, and the two counts of the refusal. A
        # segment that is no whole number of the largest accepted step takes one step more.

        def length_run(root, periods, n_wl, bound="1.05", lam=1e-10, ds=None):
            text = PRE_NML.format(root=root, extra="  load_only = T\n")
            for old, new in (("step_slip_max = 0", f"step_slip_max = {bound}"), ("aramis_1seg", root),
                             ("lambda0 = 1e-10", f"lambda0 = {lam!r}"),
                             ("  n_wavelength = 1\n", f"  n_wavelength = {n_wl}\n"),
                             ("window_length = 8e-10", "window_length = 24e-10")):
                text = text.replace(old, new)
            (wd / f"{root}.bmad").write_text(
                seg.replace("l = 3.99", f"l = {periods} * 0.015")
                .replace(", ds_step = 0.045", f", ds_step = {ds}" if ds else ""))
            (wd / f"{root}.toml").write_text(to_groups(text))
            r = subprocess.run([str(exe), f"{root}.toml"], cwd=wd, capture_output=True, text=True,
                               env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
            out = r.stdout + r.stderr
            m = re.search(r"SLIPS THE FIELD BY.*ds_step AT OR BELOW\s+(\S+) m.*AT OR ABOVE\s+(\d+)", out, re.S)
            if r.returncode != 0 and m is None:
                print(f"FAIL: {root} exited {r.returncode}:\n{out[-2000:]}")
                sys.exit(1)
            return (setup_values(wd / f"{root}.stats.h5") if r.returncode == 0 else None), m

        def fewest(periods, limit):
            return -(-periods // limit)

        def steps_of(su, periods):
            return round(periods * 0.015 / su["step"])

        lengths = (4, 5, 6, 7, 8, 9, 10, 13, 17, 21, 25, 266)
        got = {n: length_run(f"len{n}", n, 4)[0] for n in lengths}
        refused = [n for n in lengths if got[n] is None]
        check("derived step: runs refused, of twelve lengths at 4 wavelengths a slice", len(refused), 0.5,
              note=f"[periods {refused}]" if refused else "", why=DERIVED_REFUSED)
        check("derived step: largest slippage of a step in those runs, in planes",
              max(su["step_slip"] if su else 99.0 for su in got.values()), 1.05, why=DERIVED_SLIP)

        def limit_of(su, n_wl):
            by_slip = int(1.05 * n_wl / slip1 + 1e-9)
            return max(1, min(by_slip, int(su["gain_length_1d"] / 20 / 0.015)))

        runs = [(n, 4, su) for n, su in got.items()]
        runs += [(n, 8, length_run(f"gain{n}", n, 8)[0]) for n in (4, 5, 9, 13, 17, 22, 266)]
        off = [(n, w) for n, w, su in runs if su is None or steps_of(su, n) != fewest(n, limit_of(su, w))]
        by_gain = sum(1 for n, w, su in runs if w == 8 and su and su["step_from"] == "gain")
        check("derived step: runs whose steps are not the fewest within the bounds", len(off) + (7 - by_gain), 0.5,
              note=f"[periods, wavelengths a slice {off}, {by_gain} by the gain]", why=DERIVED_FEWEST)

        lam_1 = 1e-10 * slip1 * (1 - 1e-12)
        off = []
        for n_wl in (2, 3, 4):
            for n in (8, 12, 30, 41):
                su, _ = length_run(f"whole{n}_{n_wl}", n, n_wl, "1.0", lam_1)
                if su is None or steps_of(su, n) != fewest(n, n_wl):
                    off.append((n, n_wl))
        check("derived step: such runs at run.step_slip_max = 1, met by whole periods", len(off), 0.5, note=f"[periods, wavelengths a slice {off}]",
              why=DERIVED_WHOLE)

        wrong = []
        for i, (n, n_wl, bound, lam, k, counts) in enumerate((
                (266, 1, "1.05", 1e-10, 3, (254, 3)), (42, 2, "1.05", 1e-10, 4, (21, 4)),
                (40, 2, "1.0", lam_1, 4, (20, 4)), (40, 4, "1.0", lam_1, 8, (10, 8)))):
            _, m = length_run(f"msg{i}", n, n_wl, bound, lam, f"{k} * 0.015")
            if m is None:
                wrong.append((i, "accepted"))
                continue
            n_step = round(n * 0.015 / float(m.group(1)))
            n_min = int(m.group(2))
            if (n_step, n_min) != counts:
                wrong.append((i, n_step, n_min))
            tries = (("step", True, n_wl, m.group(1)), ("one step fewer", False, n_wl, repr(n * 0.015 / (n_step - 1))),
                     ("spacing", True, n_min, f"{k} * 0.015"),
                     ("one wavelength fewer", False, n_min - 1, f"{k} * 0.015"))
            for j, (what, accepted, w, ds) in enumerate(tries):
                if (length_run(f"msg{i}_{j}", n, w, bound, lam, ds)[0] is not None) != accepted:
                    wrong.append((i, what))
        check("step: runs and messages in which a value that the refusal advises is not the limit", len(wrong), 0.5, note=f"[{wrong}]", why=STEP_COUNTS)

    with group("load-only", "A run that stops after its setup, and a harmonic without shot noise",
               LOAD_ONLY_PART):
        # load_only records the same setup and stops: the pre-run is the setup without the
        # tracking, so the two setup/ groups have to agree value for value, and the estimate
        # with them.

        run(exe, wd, "pre2", PRE_NML.format(root="pre2", extra="  load_only = T\n"), threads="4")
        s2 = setup_values(wd / "pre2.stats.h5")
        tm2 = setup_values(wd / "pre2.stats.h5", "timing")
        # init_beam and init_field are clocks of the two files' setup, which differ from run
        # to run, so they are held to being present and are left out of the comparison.
        clocks = ("init_beam", "init_field")
        same = (s == s2 and all(tm2[k] == tm[k] for k in tm2 if k not in clocks)
                and all(k in tm and k in tm2 for k in clocks))
        check("pre-run: load_only records the same setup and estimate as the run does", 0.0 if same else 1.0, 0.5,
              note=f"[{len(s2)} values of setup/, {len(tm2)} of timing/]", why=LOAD_ONLY_SAME)
        with h5py.File(wd / "pre2.stats.h5", "r") as f:
            check("pre-run: load_only tracks nothing (records)", float(f["run/n_record"][()]), 0.5,
                  why=LOAD_ONLY_RECORDS)

        # The refusal: a harmonic above (beamlet_size - 1)/2 has no shot noise at its own
        # frequency, so a dark-start run there would report a number with no startup behind
        # it. The message names the beamlet size that would carry it.

        (wd / "pre_h.toml").write_text(to_groups(PRE_NML.format(root="pre_h",
                                      extra="  harmonics = 1, 5\n")))
        r3 = subprocess.run([str(exe), "pre_h.toml"], cwd=wd, capture_output=True, text=True,
                            env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        said = r3.stdout + r3.stderr
        refused = r3.returncode != 0 and "BEAMLET_SIZE TO 11" in said
        check("refusal: harmonic 5 on beamlets of 8 refused, naming the size that carries it",
              0.0 if refused else 1.0, 0.5, why=HARMONIC_REFUSED)

    with group("frames", "The frame series", G_FRAMES):
        # 8. The frame series (docs/reading-output.md). The input file migrates, so labels have to
        # survive particles changing slice, and its comb is coarse enough to keep the frame
        # count small. The element-end dump is asked for by name so the two writers can be
        # compared on one position.

        fr_extra = ('  run.dump_at_comb = T\n  run.comb_ds_save = 1.0\n'
                    '  run.migrate = T\n  run.dump_beam_at = "UND"\n')
        r = run(exe, wd, "fr", FRAME_NML.format(root="fr", extra=fr_extra), threads="4")
        frames = sorted(wd.glob("fr-[0-9]*.beam.h5"))
        wframes = sorted(wd.glob("fr-[0-9]*.wf.h5"))
        with read_stats(wd / "fr.stats.h5") as st:
            nrec = len(st.s)
        check("frames: one beam frame per stats record", abs(len(frames) - nrec), 0.5,
              note=f"[{len(frames)} frames, {nrec} records]",
              why=W_FR_COUNT)
        check("frames: one field frame per stats record", abs(len(wframes) - nrec), 0.5,
              why=W_FR_COUNT)

        # Setup counts them before the run, from the schedule alone.
        n_stated = setup_values(wd / "fr.stats.h5").get("n_frame", -1)
        check("frames: setup's count matches the files written", abs(n_stated - len(frames)), 0.5,
              note=f"[setup {n_stated}]",
              why=W_FR_SETUP)

        # A frame at an element end and that element's own dump are one writer at one state.
        end_dump = wd / "fr-at1-UND.beam.h5"
        same = any(h5_identical(f, end_dump) for f in frames) if end_dump.exists() else False
        check("frames: a frame at an element end equals that element's own dump (0 = yes)",
              0.0 if same else 1.0, 0.5,
              why=W_FR_END)

        # Labels: unique inside a frame, and no label appears that was not there before.
        def labels(path):
            with h5py.File(path) as h:
                g = h[f"data/{list(h['data'])[0]}/particles/electron"]
                ids = g["id"][()]
                npart = g["particlePatches/numParticles"][()]
                slot, k = {}, 0
                for islice, cnt in enumerate(npart):
                    for _ in range(int(cnt)):
                        slot[int(ids[k])] = islice
                        k += 1
                return ids, slot

        dup = 0
        for f in frames:
            ids, _ = labels(f)
            dup += len(ids) - len(set(ids.tolist()))
        check("frames: every label appears once in every frame", dup, 0.5,
              why=W_FR_UNIQUE)

        _, first = labels(frames[0])
        _, last = labels(frames[-1])
        moved = sum(1 for i in first if i in last and first[i] != last[i])
        check("frames: no label appears that the first frame did not carry",
              len(set(last) - set(first)), 0.5,
              note=f"[{moved} labels changed slice, {len(set(first) - set(last))} left the window]",
              why=W_FR_NEW)
        check("frames: migration moved labels between slices, so the check has something to see",
              0.0 if moved > 0 else 1.0, 0.5,
              why=W_FR_MOVED)

        # The attributes say where the frame was taken. The element the run reports for a
        # record is the element the frame must name.
        with read_stats(wd / "fr.stats.h5") as st:
            names = [n.strip() for n in st.ele_name]
            s_rec = np.asarray(st.s).copy()
        bad_attr = 0
        for i, f in enumerate(frames):
            with h5py.File(f) as h:
                got = h["lucifer/frame"].attrs["elementName"]
                got = got.decode() if isinstance(got, bytes) else str(got)
                spos = float(np.ravel(h["lucifer/frame"].attrs["sPosition"])[0])
            if got.strip() != names[i] or abs(spos - s_rec[i]) > 1e-9:
                bad_attr += 1
        check("frames: each frame names the element and s the stats row carries", bad_attr, 0.5,
              why=W_FR_ATTR)

        # An FEL frame carries the undulator a reader rebuilds the wiggle from.
        with h5py.File(frames[-1]) as h:
            has_und = all(k in h["lucifer/frame"].attrs for k in ("aw", "ku", "helical", "tilt", "felMethod"))
        check("frames: an FEL frame carries aw, ku and the method (0 = yes)",
              0.0 if has_und else 1.0, 0.5,
              why=W_FR_UND)

        # A run that writes frames must equal the same run without them. Writing a frame
        # must not change the state it records, which is why the field's rotation is put
        # back.
        run(exe, wd, "nofr", FRAME_NML.format(root="nofr",
            extra='  run.comb_ds_save = 1.0\n  run.migrate = T\n'), threads="4")
        check("frames: the run is identical to the same run without them (0 = yes)",
              0.0 if h5_identical(wd / "fr.stats.h5", wd / "nofr.stats.h5") else 1.0, 0.5,
              why=W_FR_SAME)

        # The unaveraged method, written and named. A frame inside an unaveraged segment is
        # taken where px carries the resolved undulator oscillation. The writer allows that
        # chart because the frame names its method. A chart assertion inside the
        # slice-to-bunch conversion would refuse the whole segment interior, and an
        # unaveraged run could then finish only with dump_at_comb = F.

        (wd / "dg_unavg.bmad").write_text(WRAP)
        ua_extra = ('  run.dump_at_comb = T\n  run.comb_ds_save = 1.0\n'
                    '  run.device = "off"\n')
        # Run it without run()'s own exit, so that a mode which cannot write a frame is a
        # named failing check here rather than an abort with the reason buried in a log.
        ua_text = (FRAME_NML.format(root="ua", extra=ua_extra)
                   .replace('lattice = "aramis_1seg.bmad"', 'lattice = "dg_unavg.bmad"'))
        (wd / "ua.toml").write_text(to_groups(ua_text))
        r = subprocess.run([str(exe), "ua.toml"], cwd=wd, capture_output=True, text=True,
                           env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        ua_frames = sorted(wd.glob("ua-[0-9]*.beam.h5"))
        check("frames: an unaveraged run writes them at all (exit 0)", float(r.returncode), 0.5,
              note="" if r.returncode == 0 else f"[{r.stdout.strip().splitlines()[-1][:70]}]",
              why=W_UA_EXIT)
        check("frames: the unaveraged run wrote a series",
              0.0 if len(ua_frames) > 1 else 1.0, 0.5, note=f"[{len(ua_frames)} frames]",
              why=W_UA_SERIES)

        if len(ua_frames) > 1:
            def method_of(f):
                with h5py.File(f) as h:
                    m = h["lucifer/frame"].attrs.get("felMethod", b"")
                    return m.decode() if isinstance(m, bytes) else str(m)
            bad_name = sum(1 for f in ua_frames[1:] if method_of(f) != "Unaveraged")
            check("frames: every unaveraged frame names its method", bad_name, 0.5,
                  why=W_UA_METHOD)

        # Restarting from a frame needs no check of its own. A frame at an element end is
        # dataset-identical to that element's dump, which the check above holds, and
        # check_program holds the windowed composition for those dumps. A frame taken inside
        # an element is not a restart point at all, since run.track_start names elements
        # and not positions.
        #
        # What needs a check is that frames land inside an element, which is the reason for
        # the series. A comb that fired only at element ends would pass every check above
        # and give a movie with one frame per undulator.
        inside = 0
        for i, f in enumerate(frames):
            with h5py.File(f) as h:
                spos = float(np.ravel(h["lucifer/frame"].attrs["sPosition"])[0])
                nm = h["lucifer/frame"].attrs["elementName"]
                nm = (nm.decode() if isinstance(nm, bytes) else str(nm)).strip()
            if nm == "UND" and 0.0 < spos < 3.99:
                inside += 1
        check("frames: the series lands inside the undulator, not only at its ends",
              0.0 if inside >= 2 else 1.0, 0.5, note=f"[{inside} of {len(frames)} inside UND]",
              why=W_FR_INSIDE)

    with group("frame-row", "A frame compared with its record of the stats file", G_FRAME_ROW):
        # 9. A frame against its stats row. These three identities pin the phase convention,
        # the time-order rotation and the slice indexing end to end: a picture drawn from a
        # frame and a number read from the row have to be the same run.

        rr_extra = ('  run.dump_at_comb = T\n  run.comb_ds_save = 1.0\n'
                    '  run.dump_reduced = T\n')
        run(exe, wd, "id", FRAME_NML.format(root="id", extra=rr_extra), threads="4")
        idf = particle_frames(wd, "id")
        idw = sorted(wd.glob("id-[0-9]*.wf.h5"))

        with read_stats(wd / "id.stats.h5") as st:
            b_row = np.asarray(st["beam/slice/bunching"]).copy()
            c_row = np.asarray(st["beam/slice/centroid"]).copy()
            p_row = np.asarray(st["field/total/power"]).copy()
            spacing = float(np.ravel(st.run["slice_spacing"])[0])
            p0_mc_id = float(st.run["p0c"]) / M_ELECTRON

        # Bunching per slice, from the frame's own particles, with no conversion between the
        # frame and the row: the frame holds the coordinates the tracker held, so a reduction
        # over it is the row's reduction.
        worst_b = 0.0
        for i, f in enumerate(idf):
            sl = read_slices(f, wavelength=1e-10, spacing=spacing)
            for isl, s in enumerate(sl):
                if s["n"] == 0:
                    continue
                w = np.asarray(s["weight"])
                th = np.asarray(s["theta"])
                b = abs((w * np.exp(1j * th)).sum() / w.sum())
                worst_b = max(worst_b, abs(b - b_row[i, isl]))
        check("frame vs row: per-slice bunching from the frame's particles", worst_b, 2e-12,
              note=f"[{len(idf)} frames]",
              why=W_FV_BUNCH)

        # The transverse centroid per slice, the frame's weighted mean against the row's in the
        # chart's own units, x and y in meters and px and py over p0. The frame holds the
        # coordinates the tracker held, inside the undulator included, so nothing is converted
        # and the two agree at the rounding of a weighted mean.
        worst_c = 0.0
        for i, f in enumerate(idf):
            sl = read_slices(f, wavelength=1e-10, spacing=spacing)
            for isl, s in enumerate(sl):
                if s["n"] == 0:
                    continue
                w = np.asarray(s["weight"])
                got = np.array([np.average(s["x"], weights=w), np.average(s["px"], weights=w) / p0_mc_id,
                                np.average(s["y"], weights=w), np.average(s["py"], weights=w) / p0_mc_id])
                worst_c = max(worst_c, float(np.max(np.abs(got - c_row[i, isl, :4]))))
        check("frame vs row: per-slice transverse centroid from the frame's particles, no conversion",
              worst_c, 1e-14, note=f"[{len(idf)} frames, x and y in m, px and py over p0]",
              why=W_FV_CENTROID)

        # Power per slice, from the raw field frame.
        Z0 = 1.25663706127e-6 * 299792458.0   # mu_0 * c, Bmad's own constants.
        worst_p = 0.0
        for i, f in enumerate(idw):
            with h5py.File(f) as h:
                it = list(h["data"])[0]
                m = h[f"data/{it}/meshes/electricField"]
                E = m["x"][()]
                dx = float(np.ravel(m.attrs["gridSpacing"])[2])
                dy = float(np.ravel(m.attrs["gridSpacing"])[1])
            e2 = E["r"] ** 2 + E["i"] ** 2 if E.dtype.names else np.abs(E) ** 2
            pw = e2.sum(axis=(1, 2)) * dx * dy / (2 * Z0)
            rel = np.abs(pw - p_row[i]) / np.maximum(p_row[i], 1e-30)
            worst_p = max(worst_p, float(np.max(rel)))
        check("frame vs row: per-slice power from the field frame", worst_p, 1e-10,
              why=W_FV_POWER)

        # The reduced projections integrate to the row's power, the identity that F16 of
        # BMAD-STATS-EXT-FEL.md states.
        with h5py.File(wd / "id.stats.h5") as h:
            gx = h["coords/grid_x"][()]
            gy = h["coords/grid_y"][()]
            xy = h["field/x/reduced/xy_intensity"][()]
            sx = h["field/x/reduced/slice_x_intensity"][()]
            pwx = h["field/x/power"][()]
        dxg = float(gx[1] - gx[0]);  dyg = float(gy[1] - gy[0])
        tot = xy.sum(axis=(1, 2)) * dxg * dyg
        rel_xy = np.abs(tot - pwx.sum(axis=1)) / np.maximum(pwx.sum(axis=1), 1e-30)
        check("frame vs row: the transverse projection integrates to the record's power",
              float(np.max(rel_xy)), 1e-10,
              why=W_FV_XY)
        per = sx.sum(axis=2) * dxg * dyg
        rel_sx = np.abs(per - pwx) / np.maximum(pwx, 1e-30)
        check("frame vs row: the slice projection integrates to each slice's power",
              float(np.max(rel_sx)), 1e-10,
              why=W_FV_SX)

    with group("slice-range", "A range of slices in the frames", G_RANGE):
        # A slice range cuts both files and says which slices it carried.
        run(exe, wd, "rg", FRAME_NML.format(root="rg",
            extra='  run.dump_at_comb = T\n  run.comb_ds_save = 1.0\n'
                  '  run.dump_slice_first = 3\n  run.dump_slice_last = 5\n'), threads="4")
        rgf = sorted(wd.glob("rg-[0-9]*.beam.h5"))
        rgw = sorted(wd.glob("rg-[0-9]*.wf.h5"))
        with h5py.File(rgf[-1]) as h:
            it = list(h["data"])[0]
            npatch = h[f"data/{it}/particles/electron/particlePatches/numParticles"].shape[0]
            s1 = int(np.ravel(h["lucifer/frame"].attrs["sliceFirst"])[0])
            s2 = int(np.ravel(h["lucifer/frame"].attrs["sliceLast"])[0])
        with h5py.File(rgw[-1]) as h:
            it = list(h["data"])[0]
            nsf = h[f"data/{it}/meshes/electricField/x"].shape[0]
            off_cut = np.ravel(h[f"data/{it}/meshes/electricField"].attrs["gridGlobalOffset"])
            dz_cut = float(np.ravel(h[f"data/{it}/meshes/electricField"].attrs["gridSpacing"])[0])
        with h5py.File(wframes[-1]) as h:
            it = list(h["data"])[0]
            off_all = np.ravel(h[f"data/{it}/meshes/electricField"].attrs["gridGlobalOffset"])
        check("range: the beam frame's patch count is the range", abs(npatch - 3), 0.5,
              note=f"[slices {s1} to {s2}, {npatch} patches]",
              why=W_RG_COUNT)
        check("range: the field frame carries the range's slices", abs(nsf - 3), 0.5,
              why=W_RG_COUNT)
        # The cut field keeps its place. A mesh that started at zero whatever the range would
        # put the cut field at the head of the window in a standard reader, while the cut
        # beam's timeOffset kept each slice where it was.
        check("range: the cut field's mesh starts at its first slice's z [m]",
              abs(off_cut[0] - (off_all[0] + (s1 - 1) * dz_cut)), 1e-18,
              note=f"[{off_cut[0]:.3e} against {(s1 - 1) * dz_cut:.3e}]",
              why=W_RG_Z)
        check("range: and its transverse origin is the whole window's [m]",
              float(np.max(np.abs(off_cut[1:] - off_all[1:]))), 1e-18,
              why=W_RG_XY)

        # The range is refused where it leaves the window.
        (wd / "rgbad.toml").write_text(to_groups(FRAME_NML.format(root="rgbad",
            extra='  run.dump_slice_first = 4\n  run.dump_slice_last = 99\n')))
        r4 = subprocess.run([str(exe), "rgbad.toml"], cwd=wd, capture_output=True, text=True,
                            env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        check("refusal: a slice range outside the window refused (0 = yes)",
              0.0 if (r4.returncode != 0 and "INSIDE THE WINDOW" in (r4.stdout + r4.stderr)) else 1.0, 0.5,
              why=W_RG_REFUSE)

    interludes(exe, wd)
    with group("refposition", "The origin of the pulse file and of the escaped file along the pulse",
               G_REFPOSITION):
        refposition_checks(exe, pathlib.Path(args.genesis).resolve(), wd)
    with group("grid-parity", "The parity of the transverse grid", G_GRID_PARITY):
        grid_parity(exe, wd, pathlib.Path(args.examples).resolve())

    if FAILED:
        print("diagnostic checks: FAIL")
        sys.exit(1)
    print("diagnostic checks: PASS")


if __name__ == "__main__":
    sys.exit(main())
