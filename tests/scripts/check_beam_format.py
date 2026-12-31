#!/usr/bin/env python3
"""
Checks of the particle dump format (manual sec-import).

Most claims here are a round trip against the beam that was written. A round trip shows
that this program agrees with itself. It does not show that the file says what it
means: a wrong convention that is self-consistent survives every round trip. Section 8
therefore reads a dump with openPMD-beamphysics, which knows the standard and nothing
about this program.

1. The file round trip is exact. A run writes .beam.h5, a second run reads it back and
   writes it again, and every dataset of the two files must be bit-identical. This is the
   claim the format exists for: the file is a faithful container.

2. The state round trip. The file stores absolute momenta and a time where the tracker
   keeps packed (px, py) and a lag, so those pass through P/p0 and -beta*c*dt on the way
   out and back, while x and y are untouched. The state is read out here through the
   converter, in Genesis's chart, the one other view of the beam the validation suite has: theta
   and gamma instead of a time and a momentum. Every column comes back exact on this
   configuration, so the levels bound what the chart could cost and are not expected
   values. Which coordinate pays is fixed. Whether it pays depends on the configuration.

3. The phase survives. A dump carries the particle lag, and a reader restarts the
   reference phase phi0 at zero, so the writer folds phi0 into the lag. theta must
   therefore come back with *no* offset at all, constant or otherwise. Without the fold
   the restarted beam sits at a different phase against the field. That is a real change
   of state and not a bookkeeping one: 2.1e-2 on the windowed-composition check.

4. Weights survive, which the Genesis format cannot do. The split-weight instrument makes
   every particle two coincident copies of w/3 and 2w/3, so the file's weight record is a
   real dataset of two distinct values. It must come back bit-identical. Converting that
   beam to a Genesis .par.h5 must be refused, since that format carries one
   current per slice and a read-back would silently return a uniform beam.

5. An empty slice survives. Every slice is a particlePatch, in window order, and an empty
   slice is a patch of no particles, so the patch list is the window. A bunch over three
   quarters of the window, tracked with migration on, has no particles in the slices
   beyond it. The restored beam must have the same per-slice counts, empty slice included,
   and the file must hold one patch per slice.

6. Refusals. A beam file that is not openPMD, where the message names the converter. A
   file whose patch count disagrees with the window the input file states. A file that carries
   no charge.

7. A converted Genesis dump reads as its slices. The converter writes the
   patchesAreBunches mark and pads each patch extent as Bmad's writer does, and Bmad's
   reader returns one bunch per slice, in the dump's order.

8. openPMD-beamphysics reads a dump. The slice placement rides timeOffset, so
   consecutive slices sit one spacing apart and the bunch spans its window. The reader
   sees every particle and the whole charge. A frame cut to a slice range places its
   slices where the whole window does.

9. Where a frame was written decides whether a run can start from it. A frame taken inside
   an undulator holds the coordinates the selected tracking method produced there. That
   is not a state a run starts from, so both loading paths refuse the frame by its own
   record of the position and never by its momenta. The check takes a frame where the
   undulator phase crosses zero as well as one at a crest of it, and the mean px of the
   two frames is the same. A frame at an element face still initializes a run, and its records
   come back through it as in 1. A file with no such record is an external bunch and
   loads as before. A continuation is a different question and keeps its own refusal, on
   the checkpoint it needs.

The field file is also read as an import. Samples with a unitSI factor and a grid with a
gridUnitSI factor must read as the plain file, a y component shaped unlike x is refused,
and the source filter acts on an imported field whose input file states no grid.

Usage: check_beam_format.py --exe <lucifer> --workdir <dir>
The workdir must hold aramis.bmad. Exit 0 only if all pass.
"""

from __future__ import annotations

import argparse
import pathlib
import shutil
import subprocess
import sys

import h5py
import numpy as np

import lucifer.beam as beamio
import convert_genesis
from checkrec import group, purpose, record
from lucifer.flat import to_toml as to_groups

FAILED = False

LAMBDA0 = 1e-10
SAMPLE = 3
SPACING = SAMPLE * LAMBDA0

PURPOSE = (
    'The section checks the particle dump, the openPMD file that holds the beam in slices '
    '([](#sec-pardump)), and the field file as a run reads it. Most rows compare a file with the '
    'file that a second run writes after it has read the first, which shows that the program agrees '
    'with itself. A convention that is wrong and consistent passes such a comparison, so that one '
    'part reads a dump with openPMD-beamphysics, which follows the standard and has none of the '
    'conventions of this program. Every run is of Lucifer alone, on the Aramis line with a window of '
    '16 slices of 3 wavelengths at 0.1 nm, or on a line of two short undulators. Genesis4 enters '
    'through the format of its particle file alone, which `tests/scripts/convert_genesis.py` reads '
    'and writes. The script is `tests/scripts/check_beam_format.py`.')

G_ROUND = (
    'A run along the Aramis line writes its final beam and field. A second run reads both, loads the '
    'beam and stops, `run.load_only = true`, and writes the beam and the field that it loaded, '
    '`run.write_initial = true`. The rows compare the two particle files record by record.')

G_FIELD = (
    'A field file that another program wrote may state its samples in a unit other than V/m with '
    'the factor in `unitSI`, state its grid with a factor in `gridUnitSI`, and hold a `y` component '
    'of another shape than `x`. The writer of this program does none of these. Three runs read '
    'copies of the final field of the first run that are altered in these ways, and load and stop. '
    'Three more runs take the beam and the field of the first run through the first undulator with '
    'the source filter on ([](#sec-source-filter)), at two values of `run.source_filter_angle`, with '
    'and without the keys of the grid in the input file.')

G_STATE = (
    'The two particle files of the file round trip are written in the `.par.h5` format of Genesis4 '
    'by `tests/scripts/convert_genesis.py`. The rows compare the first slice of the two in the '
    'coordinates of that format, $x$, $y$, $p_x$, $p_y$, $\\gamma$ and $\\theta$, and its current. An '
    'openPMD file stores absolute momenta and a time, so that the momenta and the phase are '
    'transformed when a dump is written and again when it is read, whereas $x$, $y$ and the weights '
    'are stored as they are ([](#sec-pardump)).')

G_WEIGHTS = (
    'A run with `beam.split_weights = true` divides every particle into two coincident particles, '
    'of one third and of two thirds of its weight, so that its beam has unequal weights. A second '
    'run reads its final dump, loads the beam and stops, and writes the beam that it loaded. The '
    'format of Genesis4 has one current per slice and no weight per particle ([](#sec-pardump)).')

G_EMPTY = (
    'The bunch of the first run extends over three quarters of the window, so that the slices beyond '
    'it have no charge and are loaded with no particles, and the run has slice migration on, '
    '`run.migrate = true`. A second run reads its final dump, loads the beam and stops, and writes '
    'the beam that it loaded. The slices of a dump are the patches of `particlePatches`, one per '
    'slice in the order of the window, and an empty slice is a patch of no particles '
    '([](#sec-pardump)).')

G_GENESIS = (
    'The final beam of the run with an empty slice is written as a `.par.h5` file of Genesis4 and '
    'converted to openPMD again by `tests/scripts/convert_genesis.py to-openpmd`. The reader of Bmad '
    'returns one bunch per patch only for a group of patches that has the attribute '
    '`patchesAreBunches`, and reads a group without the attribute as one bunch. A run reads the '
    'converted file through that reader, loads the beam and stops, and writes the beam that it '
    'loaded.')

G_REFUSE = (
    'Each run names as `beam.file` a file that the program must refuse, with the final field of the '
    'first run beside it, and is to load the beam and stop. A refusal passes when the program exits '
    'with an error and its output contains the text that the statement of the row gives.')

G_READER = (
    'A general reader of the standard, here openPMD-beamphysics, reads the records of the particles '
    'and not the partition `particlePatches`, so that the position of each slice in the bunch must '
    'be in those records. The time of a particle is the sum of `time` and `timeOffset` in openPMD, '
    'and a dump writes the phase of the particle in `time` and the position of its slice in '
    '`timeOffset`. The rows read the `timeOffset` of each patch that holds particles, in the final '
    'dump of the run of the file round trip and in the last frames of two frame series, '
    '`run.dump_at_comb = true`, of which one is restricted to slices 4 to 9 by '
    '`run.dump_slice_first` and `run.dump_slice_last`.')

G_FRAMES = (
    'A frame that was written inside an undulator holds the coordinates that the tracking method '
    'produced there and is not a state from which a run starts, whereas a frame at the end of an '
    'element is one. The line of these runs is two undulators of 20 periods in the averaged mode '
    'with a pipe between them, the beam is a steady state, and the first run writes a frame series '
    'with four frames per undulator period. The program refuses a frame by the position that the '
    'frame records, `sElement` and `elementLength` of its group `lucifer/frame`, and makes no use of '
    'the momenta. A refusal passes when the program exits with an error and its output contains the '
    'text that the statement of the row gives.')

W_FILE = (
    "The value is 0 when every record of the particle file that the second run writes is identical "
    "bit for bit to the record of the file that it read, and 1 otherwise, and the bound of 0.5 "
    "separates the two values. A constant record is compared as the array for which it stands. "
    "Three records that state where the beam is, `timeOffset`, `sPosition` and `elementIndex`, are "
    "not compared, since the second run places the beam at the start of the line. The group "
    "`lucifer`, which holds what this program adds to the records of the standard, is not compared.")

ROUNDING = (
    "`timeOffset` is an absolute time, of which a double-precision number resolves "
    "$2.6\\times 10^{-5}$ of the time of one slice on this line, so that the bound is a floor of "
    "rounding.")

W_PLACE = (
    "The value is the largest difference between the two files of `timeOffset` measured from its "
    "largest value in the file, in units of the time of one slice, $\\Delta/c$ for a slice of length "
    "$\\Delta$. " + ROUNDING)

W_UNIT = (
    "The copy has its samples doubled and `unitSI = 0.5`, so that it states the field of the "
    "original. The value is 0 when every dataset of the field file that a run writes after reading "
    "the copy is identical bit for bit to the dataset of the file that a run writes after reading "
    "the original, and 1 otherwise, and the bound of 0.5 separates the two values.")

W_GRIDUNIT = (
    "The copy has its `gridSpacing` halved and its `gridUnitSI` multiplied by 2, so that it states "
    "the grid of the original. The value is 0 when every dataset and the `gridSpacing` of the field "
    "file that a run writes after reading the copy are identical bit for bit to those of the file "
    "that a run writes after reading the original, and 1 otherwise, and the bound of 0.5 separates "
    "the two values.")

W_YSHAPE = (
    "The copy has a `y` component of twice the extent of `x` along one axis. The reader allocates "
    "its buffer from the shape of `x`, so that a `y` of another shape must be refused before it is "
    "read. The row passes when the program exits with an error and the message contains "
    "`COMPONENT y IS SHAPED`.")

W_FILTER_ACTS = (
    "The value is $10^{-6}$ divided by the largest difference between the final fields of two runs, "
    "at `run.source_filter_angle` of $10^{-6}$ rad and of $10^{-5}$ rad, relative to the largest "
    "magnitude of a sample, so that the row passes when the two fields differ by more than "
    "$10^{-6}$ of that magnitude. Neither input file states a grid. The conversion of the angle to "
    "a cutoff on the grid is taken from the spacing of the field that was read, whereas a "
    "conversion from the keys of the input file would give no cutoff and two identical fields.")

W_FILTER_GRID = (
    "The value is the largest difference between the final field of a run whose input file states "
    "the grid of the field file, `field.grid_n_pts` and `field.grid_half_width`, and the final field "
    "of the run that states neither key, both at an angle of $10^{-5}$ rad, relative to the largest "
    "magnitude of a sample. Both runs take the conversion of the angle from the field that was "
    "read.")

W_RESTART = (
    "The value is the largest difference of one column of the first slice between the two converted "
    "files, relative to the largest magnitude of the column. The bound of $10^{-16}$, for $x$, $y$ "
    "and the current, is below one unit in the last place of the largest element, since these "
    "columns are stored as they are. The bound of $10^{-15}$, for $p_x$, $p_y$ and $\\gamma$, is a "
    "few units in the last place, the rounding of a column that is formed again from the absolute "
    "momenta.")

W_THETA_ABS = (
    "The value is the largest difference, in radians, of the phase $\\theta$ of a particle of the "
    "first slice between the two converted files. A dump writes the phase with the reference phase "
    "included in the time of the file ([](#sec-pardump)), so that a file that is read and written "
    "again returns the phase with no offset.")

W_THETA_SPREAD = (
    "The value is the difference between the largest and the smallest of the differences of "
    "$\\theta$ between the two converted files, over the particles of the first slice, in radians. "
    "An offset of the phase that is not the same for every particle appears in this row.")

W_WSTORED = (
    "The value is 0 when the weight record of the final dump is a dataset of one value per particle "
    "that holds exactly two distinct values, and 1 otherwise, and the bound of 0.5 separates the "
    "two values. A weight record that is written as one constant cannot hold these weights.")

W_WBIT = (
    "The value is 0 when the weights of the file that the second run writes are identical bit for "
    "bit, particle by particle, to the weights of the dump that it read, and 1 otherwise, and the "
    "bound of 0.5 separates the two values.")

W_WGENESIS = (
    "The converter is asked to write the beam of unequal weights as a `.par.h5` file of Genesis4. A "
    "reader of that format divides the current of a slice equally among its particles, so that the "
    "file would return a beam of equal weights. The row passes when the converter exits with an "
    "error and its output contains `GENESIS FORMAT CANNOT CARRY PER-PARTICLE WEIGHTS`.")

W_EMPTIES = (
    "The value is 0 when at least one slice of the final dump holds no particles, and 1 otherwise, "
    "and the bound of 0.5 separates the two values. The row shows that the other rows of this part "
    "are of a beam with an empty slice.")

W_COUNTS = (
    "The value is 0 when the numbers of particles per slice of the file that the second run writes "
    "equal those of the dump that it read, slice by slice and with the empty slices in their "
    "places, and 1 otherwise, and the bound of 0.5 separates the two values.")

W_PATCHES = (
    "The value is 0 when the number of patches of the final dump equals the number of slices that "
    "`lucifer.beam.read_slices` returns for it, and 1 otherwise, and the bound of 0.5 separates the "
    "two values. That reader takes one slice from each patch, an empty patch included.")

W_CONV_RUNS = (
    "The value is the exit status of the conversion to openPMD, which is 0 where the conversion "
    "succeeded and positive where the converter reported an error, and the bound of 0.5 separates "
    "the two.")

W_MARK = (
    "The value is $|m - 1|$, where $m$ is the attribute `patchesAreBunches` of the group of patches "
    "in the converted file, or 0 where the group has no such attribute. The bound of 0.5 admits "
    "$m = 1$ alone.")

W_PATCH_SLICES = (
    "The value is 0 when the numbers of particles of the patches of the converted file equal the "
    "numbers of particles per slice of the beam that was converted, in the order of the slices and "
    "with a patch of no particles for each empty slice, and 1 otherwise, and the bound of 0.5 "
    "separates the two values.")

W_ENCLOSE = (
    "The value is the number of failures, over the patches and the three coordinates, of two "
    "conditions: that the extent of the patch is positive, and that the positions of its particles "
    "lie from its offset up to, and not as far as, its offset plus its extent. The bound of 0.5 "
    "admits no failure. The converter enlarges each extent, as the writer of Bmad does, so that the "
    "conditions hold for a patch of one particle and for a patch of equal positions.")

W_BMAD_READS = (
    "The value is 0 when the numbers of particles per slice of the file that the run writes after "
    "reading the converted file equal those of the beam that was converted, slice by slice, and 1 "
    "otherwise, and the bound of 0.5 separates the two values.")

W_ORDER = (
    "The value is the largest absolute difference of $x$, $y$, $\\gamma\\beta_x$ and $\\gamma\\beta_y$, "
    "particle by particle within each slice, between the converted file and the file that the run "
    "writes after reading it, with the positions in metres. Particles that returned in another "
    "order would differ by the size of the beam.")

W_NOT_OPENPMD = (
    "The file is a `.par.h5` file of Genesis4, written by the converter from a dump. The program "
    "reads a beam in slices in the openPMD format alone ([](#sec-pardump)). The row passes when the "
    "program exits with an error and the message contains `BEAM FILE IS NOT openPMD`.")

W_WINDOW = (
    "The input file states a window of 4.5 nm with `window.window_length`, which is 15 slices, and "
    "the file has 16 patches. A dump has one patch per slice, so that the input file and the file "
    "state different windows. The row passes when the program exits with an error and the message "
    "contains `PARTICLE PATCHES BUT THE INPUT FILE`.")

W_NO_CHARGE = (
    "The file is a dump in which every weight and the attribute `totalCharge` are set to zero. A "
    "beam of no charge would be tracked and would radiate nothing. The row passes when the program "
    "exits with an error and the message contains `FILE CARRIES NO CHARGE`.")

W_STEP = (
    "The value is the largest difference between the distance of consecutive patches, $-c$ times "
    "the difference of their `timeOffset`, and the length of a slice, relative to that length. "
    + ROUNDING)

W_SPAN = (
    "The value is the difference between $c$ times the range of `timeOffset` over the patches and "
    "the length of a slice multiplied by the number of patches less one, relative to the latter. "
    "Without the position of the slices in `timeOffset` the bunch would be read as one slice long. "
    + ROUNDING)

W_ALL = (
    "The value is the difference between the number of particles that openPMD-beamphysics returns "
    "for the dump and the number of particles in the file, and the bound of 0.5 admits no "
    "difference.")

W_CHARGE = (
    "The value is the difference between the charge that openPMD-beamphysics returns for the dump "
    "and the sum of the weights of the file, relative to that sum.")

W_RANGE_N = (
    "The value is the difference between the number of patches of the restricted frame and 6, the "
    "number of slices from 4 to 9, and the bound of 0.5 admits no difference.")

W_RANGE_PLACE = (
    "The value is the largest difference, in units of the length of a slice, between $c$ times the "
    "`timeOffset` of patch $k$ of the restricted frame and that of patch $k + 3$ of the unrestricted "
    "frame, which is the same slice of the window at the same position along the line. " + ROUNDING)

W_CREST = (
    "The run names as `beam.file` the frame, among those more than two periods from either end of "
    "an undulator, whose position $s$ in the undulator is nearest a maximum of "
    "$|\\cos(2\\pi s/\\lambda_u)|$. The row passes when the program exits with an error and the "
    "message contains `NOT A PLACE A RUN STARTS`.")

W_ZERO = (
    "The run names as `beam.position_file` the frame, among those more than two periods from either "
    "end of an undulator, whose position $s$ in the undulator is nearest a zero of "
    "$\\cos(2\\pi s/\\lambda_u)$. The row passes when the program exits with an error and the message "
    "contains `NOT A PLACE A RUN STARTS`.")

W_FACE = (
    "The run names as `beam.file` the frame at the downstream end of the first undulator, loads it "
    "and writes the beam that it loaded. The value is 0 when every record of that file is identical "
    "bit for bit to the record of the frame, apart from the four records that state where the beam "
    "is, `timeOffset`, `sPosition`, `elementIndex` and `locationInElement`, and 1 otherwise, and the "
    "bound of 0.5 separates the two values.")

W_CONT = (
    "The value is the largest difference of $x$, $y$, $p_x$, $p_y$, $\\gamma$ and $\\theta$ between "
    "the final dump of a continuation, `run.continuation = true`, that starts at the pipe from the "
    "frame at the end of the first undulator, and the final dump of the run that wrote the frame, "
    "relative to the largest magnitude of each coordinate. The continuation takes the reference "
    "phase and the coordinates $z$ from the group `lucifer/checkpoint` of the frame "
    "([](#sec-pardump)).")

BASE = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "aramis.bmad"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 1024
  beam.bunch_charge = 4.803322970853e-14
  beam.z_distribution = "GRID"
  beam.z_min = -2.4e-9
  beam.z_max = 2.4e-9
  beam.sig_pz = {sig_pz}
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  seed_power = 0
  grid_n_pts = 64
  grid_half_width = 2e-4
  beamlet_size = 8
  shot_noise = F
  window_length = 4.8e-9
  n_wavelength = 3
  ran_seed = 777
  write_diag = T
{extra}&end
"""


def run(exe, wd, root, text, expect_fail=False):
    (wd / (root + ".toml")).write_text(to_groups(text))
    r = subprocess.run([str(exe), root + ".toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": "8", "PATH": "/usr/bin:/bin"})
    if expect_fail:
        return r.returncode, r.stdout
    if r.returncode != 0:
        print(f"FAIL: {root}.toml exited {r.returncode}:\n{r.stdout[-2000:]}")
        sys.exit(1)
    return r.returncode, r.stdout


def check(label, value, level, why=None):
    global FAILED
    ok = value <= level
    FAILED = FAILED or not ok
    print(f"--- {label}: {value:.3e} (check {level:.0e}) {'ok' if ok else '** FAIL **'}")
    record(label, value, level, "max", ok, why)


def refused(label, code, out, phrase, name=None, why=None):
    global FAILED
    ok = code != 0 and phrase in out
    FAILED = FAILED or not ok
    print(f"--- refusal {label}: {'ok' if ok else '** FAIL **'}")

    # A label that carries a measured number is printed as it is. The record takes the
    # name the caller gives instead, so the two builds' records pair by it.

    record(f"refusal {name or label}", None, None, "bool", ok, why)


def datasets(fn):
    """Every record of an openPMD particle file, by path, constant ones expanded.

    A constant record is a group carrying value and shape rather than a dataset.
    Collecting only shaped datasets would leave those out of the comparison, and
    timeOffset is one such record when every particle shares it.
    """
    out = {}

    def take(name, obj):
        # The checkpoint group is the tracker's own split of the phase, phi0 beside each z.
        # An initialization refolds it with phi0 at zero, so the group's z is the records'
        # time again and not the writer's z. The standard records are the round trip. The
        # continuations of the program-structure check compare the group.
        if name.startswith("lucifer"):
            return
        if isinstance(obj, h5py.Dataset) and obj.shape:
            out[name] = obj[...]
        elif isinstance(obj, h5py.Group) and "value" in obj.attrs and "shape" in obj.attrs:
            n = int(np.ravel(obj.attrs["shape"])[0])
            out[name] = np.full(n, np.ravel(obj.attrs["value"])[0])

    with h5py.File(fn) as h5:
        h5.visititems(take)
    return out


def weights(fn):
    """The weight record, whether stored as a dataset or as a constant pseudo-dataset."""
    with h5py.File(fn) as h5:
        w = h5["data/00001/particles/electron/weight"]
        if isinstance(w, h5py.Dataset) and w.shape:
            return w[...], "dataset"
        return np.full(int(w.attrs["shape"][0]), float(w.attrs["value"][0])), "constant"


def as_genesis(wd, src, dst):
    """The same beam in Genesis's chart, through the converter. This is the second view
    of the state that a check can compare against."""
    slices = beamio.read_slices(wd / src, LAMBDA0, SPACING)
    convert_genesis.write_genesis_par(wd / dst, slices, LAMBDA0, SPACING)
    return wd / dst


def par_field(fn, key, islice=1):
    with h5py.File(fn) as h5:
        return h5[f"slice{islice:06d}/{key}"][...]


def slice_counts(fn):
    return [sl["n"] for sl in beamio.read_slices(fn, LAMBDA0, SPACING)]


def patch_count(fn):
    with h5py.File(fn) as h5:
        g = h5["data/00001/particles/electron/particlePatches/numParticles"]
        return np.atleast_1d(g[...]).size


def restart(root, source, field, extra=""):
    """A load_only run that reads `source` and re-dumps its initial state. The driver
    requires a field beside a beam, so the source run's own field dump is read too."""
    return BASE.format(root=root, sig_pz="5.282703940115e-03",
                       extra=f'  beam.file = "{source}"\n  field.file = "{field}"\n'
                             f"  load_only = T\n  write_initial = T\n{extra}")


def main():
    global FAILED
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("--exe", required=True)
    p.add_argument("--workdir", required=True)
    a = p.parse_args()
    wd = pathlib.Path(a.workdir)
    wd.mkdir(parents=True, exist_ok=True)
    exe = pathlib.Path(a.exe).resolve()
    purpose(PURPOSE)

    # ------------------------------------------------------------------
    # A tracked beam, dumped, read back and dumped again.

    with group("round-trip", "The file round trip", G_ROUND):
        print("== the file round trip ==")
        run(exe, wd, "bf1", BASE.format(root="bf1", sig_pz="5.282703940115e-03", extra=""))
        run(exe, wd, "bfp", restart("bfp", "bf1-final.beam.h5", "bf1-final.wf.h5"))

        a1, a2 = datasets(wd / "bf1-final.beam.h5"), datasets(wd / "bfp-initial.beam.h5")

        # Three records say where the beam is rather than what it is. A restart that
        # re-emits the beam at the start of the line rather than at the plane it was dumped
        # from may move all three: the element it sits in, the path length there, and the
        # arrival time.
        #
        # What must survive is the placement, which is timeOffset measured against its own
        # head. It survives to a few ulps of the absolute time rather than bit for bit, since
        # a double at 1.9e-7 s resolves 2.6e-23 s and a slice step here is 1.0e-18 s.
        WHERE = ["data/00001/particles/electron/" + k
                 for k in ("timeOffset", "sPosition", "elementIndex")]
        same = sorted(a1) == sorted(a2) and \
               all(np.array_equal(a1[k], a2[k]) for k in a1 if k not in WHERE)
        check("file datasets bit-identical (write, read, write)", 0.0 if same else 1.0, 0.5, W_FILE)

        toff = "data/00001/particles/electron/timeOffset"
        pa, pb = a1[toff] - a1[toff].max(), a2[toff] - a2[toff].max()
        check("the slice placement survives the round trip",
              float(np.max(np.abs(pa - pb))) / (SPACING / 2.99792458e8), 1e-4, W_PLACE)

    # ------------------------------------------------------------------
    # The field file read as an import. A file written elsewhere may do three things
    # that this writer never does. It may state its samples in a unit other than V/m
    # with unitSI carrying the factor. It may state its grid with gridUnitSI carrying
    # the factor. It may carry a y component shaped unlike x. The first two must read as
    # the file this writer would have written for the same field. The third is refused
    # before the buffer is written past.

    with group("field-import", "The field file as an import", G_FIELD):
        print("== the field file as an import ==")

        def mesh(h5):
            """The one mesh record of a field file, whichever iteration holds it."""
            return h5["data"][sorted(h5["data"])[0]]["meshes/electricField"]

        def field_arrays(fn):
            """Every dataset of a field file, by path."""
            out = {}
            with h5py.File(fn) as h5:
                h5.visititems(lambda n, o: out.__setitem__(n, o[...])
                              if isinstance(o, h5py.Dataset) else None)
            return out

        def scaled_copy(src, dst, sample_factor, unit, grid_factor):
            shutil.copy(src, dst)
            with h5py.File(dst, "r+") as h5:
                m = mesh(h5)
                for comp in ("x", "y"):
                    if comp in m:
                        m[comp][...] = m[comp][...] * sample_factor
                        m[comp].attrs["unitSI"] = np.array([unit])
                m.attrs["gridSpacing"] = np.ravel(m.attrs["gridSpacing"]) / grid_factor
                m.attrs["gridUnitSI"] = np.ravel(m.attrs["gridUnitSI"]) * grid_factor

        plain = field_arrays(wd / "bfp-initial.wf.h5")
        scaled_copy(wd / "bf1-final.wf.h5", wd / "unit_half.wf.h5", 2.0, 0.5, 1.0)
        run(exe, wd, "bfun", restart("bfun", "bf1-final.beam.h5", "unit_half.wf.h5"))
        got = field_arrays(wd / "bfun-initial.wf.h5")
        same = sorted(got) == sorted(plain) and all(np.array_equal(got[k], plain[k]) for k in plain)
        check("unitSI = 0.5 on doubled samples reads as the plain file (0 = yes)",
              0.0 if same else 1.0, 0.5, W_UNIT)

        scaled_copy(wd / "bf1-final.wf.h5", wd / "grid_unit.wf.h5", 1.0, 1.0, 2.0)
        run(exe, wd, "bfgu", restart("bfgu", "bf1-final.beam.h5", "grid_unit.wf.h5"))
        got = field_arrays(wd / "bfgu-initial.wf.h5")
        with h5py.File(wd / "bfgu-initial.wf.h5") as h5:
            sp_got = np.ravel(mesh(h5).attrs["gridSpacing"])
        with h5py.File(wd / "bfp-initial.wf.h5") as h5:
            sp_plain = np.ravel(mesh(h5).attrs["gridSpacing"])
        same = sorted(got) == sorted(plain) and all(np.array_equal(got[k], plain[k]) for k in plain)
        check("gridUnitSI = 2 on a halved spacing reads as the plain file (0 = yes)",
              0.0 if (same and np.array_equal(sp_got, sp_plain)) else 1.0, 0.5, W_GRIDUNIT)

        shutil.copy(wd / "bf1-final.wf.h5", wd / "ey_wide.wf.h5")
        with h5py.File(wd / "ey_wide.wf.h5", "r+") as h5:
            m = mesh(h5)
            x = m["x"]
            wide = np.concatenate([x[...], x[...]], axis=2)
            y = m.create_dataset("y", data=wide)
            for k, v in x.attrs.items():
                y.attrs[k] = v
        code, out = run(exe, wd, "bfey", restart("bfey", "bf1-final.beam.h5", "ey_wide.wf.h5"),
                        expect_fail=True)
        refused("a y component shaped unlike x", code, out, "COMPONENT y IS SHAPED", why=W_YSHAPE)

        # The source filter on an imported field. Its angle is converted to a cutoff on the
        # grid, and the conversion comes from the field's own spacing, so an input file without the
        # grid keys filters as one with them. An input file that imports its field need not state
        # the grid. Taken from the input file's grid, the cutoff was infinite and every mode passed
        # while the header named the angle asked for.
        nogrid = BASE.replace("  grid_n_pts = 64\n", "").replace("  grid_half_width = 2e-4\n", "")
        load = ('  beam.file = "bf1-final.beam.h5"\n  field.file = "bf1-final.wf.h5"\n'
                '  run.track_end = "UND##1"\n  source_filter = T\n')
        for root, input_text, ang in (("bff6", nogrid, "1e-6"), ("bff5", nogrid, "1e-5"), ("bffg", BASE, "1e-5")):
            run(exe, wd, root, input_text.replace("  source_filter = F\n", "").format(
                root=root, sig_pz="5.282703940115e-03",
                extra=load + f"  run.source_filter_angle = {ang}\n"))
        def x_field(fn):
            with h5py.File(fn) as h5:
                return mesh(h5)["x"][...]
        f6, f5, fg = (x_field(wd / f"{r}-final.wf.h5") for r in ("bff6", "bff5", "bffg"))
        scale = float(np.max(np.abs(f5)))
        check("the filter angle acts on an imported field with no grid in the input file (relative move)",
              1.0 / max(float(np.max(np.abs(f6 - f5))) / scale, 1e-300) * 1e-6, 1.0, W_FILTER_ACTS)
        check("and the input file with the grid keys filters as the input file without them",
              float(np.max(np.abs(fg - f5))) / scale, 1e-9, W_FILTER_GRID)

    # ------------------------------------------------------------------
    with group("state", "The state in the coordinates of Genesis4", G_STATE):
        print("== the state round trip, seen in the other chart ==")

        g0 = as_genesis(wd, "bf1-final.beam.h5", "bf1-conv.par.h5")
        g1 = as_genesis(wd, "bfp-initial.beam.h5", "bfp-conv.par.h5")

        for key, level in (("x", 1e-16), ("y", 1e-16), ("px", 1e-15), ("py", 1e-15),
                           ("gamma", 1e-15), ("current", 1e-16)):
            u, v = par_field(g0, key), par_field(g1, key)
            scale = np.max(np.abs(u)) or 1.0
            check(f"restart, {key}", float(np.max(np.abs(u - v))) / scale, level, W_RESTART)

        # theta with the reference phase folded in: no offset, and not even a constant one.
        u, v = par_field(g0, "theta"), par_field(g1, "theta")
        check("restart, theta absolute [rad]", float(np.max(np.abs(u - v))), 1e-9, W_THETA_ABS)
        check("restart, theta offset spread [rad]", float(np.ptp(u - v)), 1e-9, W_THETA_SPREAD)

    # ------------------------------------------------------------------
    with group("weights", "The weights", G_WEIGHTS):
        print("== weights, which only openPMD carries ==")

        run(exe, wd, "bfw", BASE.format(root="bfw", sig_pz="5.282703940115e-03",
            extra="  split_weights = T\n"))
        run(exe, wd, "bfwr", restart("bfwr", "bfw-final.beam.h5", "bfw-final.wf.h5"))

        w0, kind0 = weights(wd / "bfw-final.beam.h5")
        w1, kind1 = weights(wd / "bfwr-initial.beam.h5")
        nd = np.unique(w0).size
        print(f"    written as a {kind0} of {w0.size} weights, {nd} distinct, "
              f"total {w0.sum():.6e} C")
        check("split weights are stored per particle",
              0.0 if (kind0 == "dataset" and nd == 2) else 1.0, 0.5, W_WSTORED)
        check("split weights bit-identical through the round trip",
              0.0 if np.array_equal(w0, w1) else 1.0, 0.5, W_WBIT)

        r = subprocess.run([sys.executable,
                            str(pathlib.Path(__file__).resolve().parent / "convert_genesis.py"),
                            "to-genesis", "bfw-final.beam.h5", "bfw-conv.par.h5",
                            "--wavelength", str(LAMBDA0), "--sample", str(SAMPLE)],
                           cwd=wd, capture_output=True, text=True)
        refused("nonuniform weights to Genesis format", r.returncode, r.stdout,
                "GENESIS FORMAT CANNOT CARRY PER-PARTICLE WEIGHTS", why=W_WGENESIS)

    # ------------------------------------------------------------------
    with group("empty-slice", "An empty slice", G_EMPTY):
        print("== an empty slice survives ==")

        # A bunch over three quarters of the window, so the slices beyond it hold no charge
        # and are loaded with no particles.
        run(exe, wd, "bfe", BASE.format(root="bfe", sig_pz="8.804506566858e-05",
            extra="  migrate = T\n").replace("beam.z_max = 2.4e-9", "beam.z_max = 1.2e-9"))
        run(exe, wd, "bfer", restart("bfer", "bfe-final.beam.h5", "bfe-final.wf.h5"))

        c0 = slice_counts(wd / "bfe-final.beam.h5")
        c1 = slice_counts(wd / "bfer-initial.beam.h5")
        n_empty = sum(1 for c in c0 if c == 0)
        print(f"    {len(c0)} slices, {n_empty} empty, counts {c0}")
        check("the configuration actually empties a slice", 0.0 if n_empty > 0 else 1.0, 0.5, W_EMPTIES)
        check("per-slice counts restored, empty slice included", 0.0 if c0 == c1 else 1.0, 0.5, W_COUNTS)
        check("one patch per slice, empty ones included",
              0.0 if patch_count(wd / "bfe-final.beam.h5") == len(c0) else 1.0, 0.5, W_PATCHES)

    # ------------------------------------------------------------------
    # 7. A Genesis dump converted to openPMD is the tiers' starting beam. Bmad's reader
    # restores one bunch per patch only under the patchesAreBunches mark. An unmarked patch
    # group is another writer's partition and reads as one bunch. The converter writes the
    # mark and pads each extent as Bmad's writer does, so the upper bound strictly encloses
    # the patch's particles, a singleton or an all-zero z included. The same beam with its
    # empty slice goes out as a Genesis dump, comes back through the converter, and loads.
    with group("genesis-dump", "A converted Genesis4 dump", G_GENESIS):
        print("== a converted Genesis dump reads as its slices ==")

        as_genesis(wd, "bfe-final.beam.h5", "bfe-conv.par.h5")
        r = subprocess.run([sys.executable,
                            str(pathlib.Path(__file__).resolve().parent / "convert_genesis.py"),
                            "to-openpmd", "bfe-conv.par.h5", "bfe-conv.beam.h5"],
                           cwd=wd, capture_output=True, text=True)
        check("the converter runs (exit 0)", float(r.returncode), 0.5, W_CONV_RUNS)
        with h5py.File(wd / "bfe-conv.beam.h5") as h5:
            it = sorted(h5["data"].keys())[0]       # the converter numbers its iteration 1, not 00001
            sp = h5[f"data/{it}/particles/electron"]
            pp = sp["particlePatches"]
            mark = int(np.atleast_1d(pp.attrs.get("patchesAreBunches", 0))[0])
            n_pat = np.atleast_1d(pp["numParticles"][...]).astype(int)
            off = np.atleast_1d(pp["numParticlesOffset"][...]).astype(int)
            pos = {c: np.asarray(sp["position"][c][...] if isinstance(sp["position"][c], h5py.Dataset)
                                 else np.full(int(n_pat.sum()), float(sp["position"][c].attrs["value"][0])))
                   for c in ("x", "y", "z")}
            lo = {c: np.atleast_1d(pp["offset"][c][...]) for c in ("x", "y", "z")}
            ex = {c: np.atleast_1d(pp["extent"][c][...]) for c in ("x", "y", "z")}
        check("the patch group carries patchesAreBunches = 1", abs(mark - 1), 0.5, W_MARK)
        check("one patch per Genesis slice, the empty one a zero-count patch",
              0.0 if list(n_pat) == c0 else 1.0, 0.5, W_PATCH_SLICES)
        outside = 0
        for k, n in enumerate(n_pat):
            for c in ("x", "y", "z"):
                seg = pos[c][off[k]:off[k] + n]
                if n and not (lo[c][k] <= seg.min() and seg.max() < lo[c][k] + ex[c][k]):
                    outside += 1
                if ex[c][k] <= 0:
                    outside += 1
        check("every patch's bounds strictly enclose its particles, every extent positive", outside, 0.5,
              W_ENCLOSE)

        # The tracker loads the file through Bmad's reader. The slices come back as the
        # window, with the counts and order the dump had.
        run(exe, wd, "bfc", restart("bfc", "bfe-conv.beam.h5", "bfe-final.wf.h5"))
        c2 = slice_counts(wd / "bfc-initial.beam.h5")
        check("Bmad's reader returns one bunch per slice of the converted file", 0.0 if c2 == c0 else 1.0, 0.5,
              W_BMAD_READS)
        s_src = beamio.read_slices(wd / "bfe-conv.beam.h5", LAMBDA0, SPACING)
        s_got = beamio.read_slices(wd / "bfc-initial.beam.h5", LAMBDA0, SPACING)
        worst = 0.0
        for sa, sb in zip(s_src, s_got):
            if sa["n"] == 0:
                continue
            for key in ("x", "y", "px", "py"):
                worst = max(worst, float(np.max(np.abs(np.asarray(sa[key]) - np.asarray(sb[key])))))
        check("the particles come back in the converted file's order, slice by slice [m or gamma beta]", worst, 1e-12,
              W_ORDER)

    # ------------------------------------------------------------------
    with group("refusals", "The beam files that are refused", G_REFUSE):
        print("== refusals ==")

        # Not openPMD: a Genesis dump, which the message must name the converter for.
        convert_genesis.write_genesis_par(wd / "asgenesis.par.h5",
                                          beamio.read_slices(wd / "bf1-final.beam.h5",
                                                             LAMBDA0, SPACING),
                                          LAMBDA0, SPACING)
        code, out = run(exe, wd, "bfng", restart("bfng", "asgenesis.par.h5", "bf1-final.wf.h5"),
                        expect_fail=True)
        refused("a beam file that is not openPMD", code, out, "BEAM FILE IS NOT openPMD", why=W_NOT_OPENPMD)

        # A window the file does not have: the input file states one slice fewer than the file holds.
        code, out = run(exe, wd, "bfnw",
                        restart("bfnw", "bf1-final.beam.h5", "bf1-final.wf.h5",
                                extra="  window_length = 4.5e-9\n"), expect_fail=True)
        refused("patch count against the input file's window", code, out, "PARTICLE PATCHES BUT THE INPUT FILE",
                why=W_WINDOW)

        # A file with no charge, every weight zeroed, would track and radiate nothing.
        shutil.copy(wd / "bf1-final.beam.h5", wd / "noq.beam.h5")
        with h5py.File(wd / "noq.beam.h5", "r+") as h5:
            g = h5["data/00001/particles/electron"]
            w = g["weight"]
            if isinstance(w, h5py.Dataset) and w.shape:
                w[...] = 0.0
            else:
                w.attrs["value"] = np.array([0.0])
            g.attrs["totalCharge"] = np.array([0.0])
        code, out = run(exe, wd, "bfnq", restart("bfnq", "noq.beam.h5", "bf1-final.wf.h5"),
                        expect_fail=True)
        refused("a file that carries no charge", code, out, "FILE CARRIES NO CHARGE", why=W_NO_CHARGE)

    # 8. The file read by a reader that shares none of this program's conventions.
    # particlePatches partitions the window and a general reader does not walk it, so the
    # placement of a slice in the bunch has to be in the particle data. openPMD's time and
    # timeOffset sum to a particle's time. The lag rides time and the slice's own offset
    # rides timeOffset. Without the offset every slice lands on one place and the bunch
    # reads one slice long.
    #
    # The placement is checked on the per-patch offset and not on the spread of t. With
    # migration off a particle whose phase leaves its slice keeps going, so the lag is not
    # bounded by the slice width and the spread of t is a property of the physics. The
    # offset is a property of the format.
    #
    # The level is 1e-4, a floor of the standard's own arithmetic and not of this writer.
    # timeOffset is an absolute time, and the ratio of a beamline's arrival time to one
    # slice spacing is 1.9e11 here, 1.9e-7 s over 1.0e-18 s, so a double leaves about five
    # digits for the slice structure. The ulp at t_ref is 2.6e-5 of a slice step. That is
    # enough to place the slices in a plot. The exact partition stays in particlePatches.

    with group("standard-reader", "The dump read by openPMD-beamphysics", G_READER):
        print("== the file as openPMD, read by a reader that knows nothing of this program ==")
        convert_genesis._beamphysics()
        from beamphysics import ParticleGroup

        C_LIGHT = 2.99792458e8

        def patch_offsets(path):
            """Each patch's own time offset, which is what places its slice in the bunch."""
            with h5py.File(path) as h5:
                g = h5["data/00001/particles/electron"]
                n = g["particlePatches/numParticles"][()]
                off = g["particlePatches/numParticlesOffset"][()]
                to = g["timeOffset"]
                n_tot = g["id"].shape[0]
                tov = to[()] if isinstance(to, h5py.Dataset) else \
                      np.full(n_tot, float(np.ravel(to.attrs["value"])[0]))
            return np.array([tov[off[k]] for k in range(len(n)) if n[k] > 0]), n, n_tot

        tos, n_patch, n_file = patch_offsets(wd / "bf1-final.beam.h5")
        P = ParticleGroup(str(wd / "bf1-final.beam.h5"))

        # Consecutive slices are one spacing apart in light-travel distance, toward the head.
        step = -C_LIGHT * np.diff(tos)
        print(f"    slice step {step.mean():.6e} m over {len(tos)} patches, spacing {SPACING:.6e} m")
        check("consecutive slices sit one spacing apart in the file",
              float(np.max(np.abs(step - SPACING))) / SPACING, 1e-4, W_STEP)
        span = C_LIGHT * (tos.max() - tos.min())
        check("the bunch spans its window and not one slice",
              abs(span - (len(tos) - 1) * SPACING) / ((len(tos) - 1) * SPACING), 1e-4, W_SPAN)
        check("the reader sees every particle", abs(len(P) - n_file), 0.5, W_ALL)
        with h5py.File(wd / "bf1-final.beam.h5") as h5:
            w = h5["data/00001/particles/electron/weight"]
            q_file = float(np.sum(w[()])) if isinstance(w, h5py.Dataset) \
                     else n_file * float(np.ravel(w.attrs["value"])[0])
        check("the reader sees the whole charge",
              abs(P.charge - q_file) / max(abs(q_file), 1e-30), 1e-12, W_CHARGE)

        # A frame cut to a range places the slices it carries at their true window positions.
        # Two runs at one comb, one whole and one cut, so the same frame is compared with and
        # without the range and the reference time is the same on both sides.

        frame_extra = "  dump_at_comb = T\n  comb_ds_save = 2.0\n"
        run(exe, wd, "bffull", BASE.format(root="bffull", sig_pz="8.8045e-5", extra=frame_extra))
        run(exe, wd, "bfrng", BASE.format(root="bfrng", sig_pz="8.8045e-5",
            extra=frame_extra + "  dump_slice_first = 4\n  dump_slice_last = 9\n"))
        full = sorted(wd.glob("bffull-[0-9]*.beam.h5"))
        rng = sorted(wd.glob("bfrng-[0-9]*.beam.h5"))
        if not full or not rng:
            check("a frame cut to a range places its slices where the whole window does", 1.0, 0.5, W_RANGE_PLACE)
        else:
            to_f = patch_offsets(full[-1])[0]
            to_r, nr, _ = patch_offsets(rng[-1])
            print(f"    range: {len(nr)} patches against {len(to_f)} in the whole window")
            check("a range carries the slices it asked for",
                  abs(len(nr) - 6), 0.5, W_RANGE_N)
            # Patch k of the range is window slice k + 3, so it must carry that slice's offset.
            worst = max(abs(C_LIGHT * (to_r[k] - to_f[k + 3])) / SPACING for k in range(len(to_r)))
            check("a frame cut to a range places its slices where the whole window does",
                  worst, 1e-4, W_RANGE_PLACE)

    # ------------------------------------------------------------------
    # Where a frame was written, against what its momenta look like.

    with group("frames", "A frame as the start of a run", G_FRAMES):
        print("== a frame is a starting point only at a face ==")

        # The device steps at a quarter period, so the series samples the undulator phase four
        # times a period, and a frame lands on a zero of it as well as on a crest. The run is
        # steady state, so every frame is one patch and reaches the bunch path too.
        lam_w, l_und, l_ramp = 0.015, 0.30, 0.03
        (wd / "qframe.bmad").write_text(f"""no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 8.53711
beginning[alpha_a] = -0.703306
beginning[beta_b] = 17.3899
beginning[alpha_b] = 1.40348
QU: wiggler, l = {l_und}, l_period = {lam_w}, field_calc = planar_model, &
    b_max = sqrt(2) * 0.84853 * (twopi / {lam_w}) * m_electron / c_light, &
    fel_method = averaged, ds_step = {lam_w / 4}
QD: pipe, l = 0.1
QL: line = (QU, QD, QU)
use, QL
""")
        qbase = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "qframe.bmad"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 256
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-05
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beamlet_size = 8
  seed_power = 0
  grid_n_pts = 32
  grid_half_width = 2e-4
  ran_seed = 4242
{extra}&end
"""
        run(exe, wd, "qf", qbase.format(root="qf", extra="  dump_at_comb = T\n"))

        def frame_where(f):
            """Where a frame says it was written, and the mean of its px over p0."""
            with h5py.File(f) as h5:
                fr = h5.get("lucifer/frame")
                if fr is None or "sElement" not in fr.attrs:
                    return None
                s_ele = float(np.atleast_1d(fr.attrs["sElement"])[0])
                g = h5["data"]
                g = g[sorted(g.keys())[0]]["particles"]
                g = g[sorted(g.keys())[0]]
                p0c = float(np.atleast_1d(g["totalMomentumOffset"].attrs["value"])[0])
                return s_ele, float(np.mean(g["momentum"]["x"][...])) / p0c

        body, faces = {}, []
        for f in sorted(wd.glob("qf-0*.beam.h5")):
            w = frame_where(f)
            if w is None:
                continue
            if l_ramp + 1e-9 < w[0] < l_und - l_ramp - 1e-9:
                body[f] = w
            elif abs(w[0] - l_und) < 1e-9:
                faces.append(f)
        at_zero = min(body, key=lambda f: abs(np.cos(2 * np.pi * body[f][0] / lam_w)))
        at_crest = max(body, key=lambda f: abs(np.cos(2 * np.pi * body[f][0] / lam_w)))
        boundary = faces[0]

        # The two paths, by location. The crest frame goes to the dump path and the zero to the
        # bunch path, and neither refusal reads a momentum.
        code, out = run(exe, wd, "qf_bf", qbase.format(root="qf_bf",
                        extra=f'  beam.file = "{at_crest.name}"\n  field.file = "qf-final.wf.h5"\n'
                              "  load_only = T\n"), expect_fail=True)
        refused(f"beam.file, a frame {body[at_crest][0]:.5f} m into the device at a crest of the "
                f"undulator phase (mean px {body[at_crest][1]:.2e} of p0)", code, out, "NOT A PLACE A RUN STARTS",
                name="beam.file, a frame into the device at a crest of the undulator phase", why=W_CREST)
        code, out = run(exe, wd, "qf_pf", qbase.format(root="qf_pf",
                        extra=f'  beam.position_file = "{at_zero.name}"\n'
                              "  load_only = T\n"), expect_fail=True)
        refused(f"beam.position_file, a frame {body[at_zero][0]:.5f} m in where the undulator "
                f"phase crosses zero (mean px {body[at_zero][1]:.2e} of p0)", code, out,
                "NOT A PLACE A RUN STARTS",
                name="beam.position_file, a frame into the device where the undulator phase crosses zero",
                why=W_ZERO)

        # A file that says nothing about a device is an external bunch. The absence of the
        # group lucifer is that assumption and not a proof of a boundary.
        shutil.copy(at_crest, wd / "qf_ext.beam.h5")
        with h5py.File(wd / "qf_ext.beam.h5", "r+") as h5:
            del h5["lucifer"]
        run(exe, wd, "qf_ext", qbase.format(root="qf_ext",
            extra='  beam.file = "qf_ext.beam.h5"\n  field.file = "qf-final.wf.h5"\n'
                  "  load_only = T\n  write_initial = T\n"))
        print("--- an external bunch, the same records with no device on them, loads: ok")

        # A face is a starting point, and its records come back through it as in 1.
        run(exe, wd, "qf_ok", qbase.format(root="qf_ok",
            extra=f'  beam.file = "{boundary.name}"\n  field.file = "qf-final.wf.h5"\n'
                  "  load_only = T\n  write_initial = T\n"))
        b1, b2 = datasets(boundary), datasets(wd / "qf_ok-initial.beam.h5")
        # The same three records as the round trip above, and a fourth of the same kind. The
        # frame sits at a device's downstream face and the run it starts places the beam at an
        # upstream one. sPosition says that in meters and locationInElement says it as a face.
        place = WHERE + ["data/00001/particles/electron/locationInElement"]
        same = sorted(b1) == sorted(b2) and all(np.array_equal(b1[k], b2[k]) for k in b1 if k not in place)
        check("a frame at the device's end initializes, every record identical but the four that place a beam",
              0.0 if same else 1.0, 0.5, W_FACE)

        # And a continuation from that same face still holds, on the checkpoint it needs.
        run(exe, wd, "qf_cont", qbase.format(root="qf_cont",
            extra=f'  beam.file = "{boundary.name}"\n'
                  f'  field.file = "{boundary.name.replace(".beam.h5", ".wf.h5")}"\n'
                  '  continuation = T\n  track_start = "QD"\n'))
        pa = beamio.read_slices(wd / "qf-final.beam.h5", 1e-10, 1e-10)[0]
        pb = beamio.read_slices(wd / "qf_cont-final.beam.h5", 1e-10, 1e-10)[0]
        worst = max(float(np.max(np.abs(pa[k] - pb[k])) / max(float(np.max(np.abs(pa[k]))), 1e-300))
                    for k in ("x", "y", "px", "py", "gamma", "theta"))
        check("a continuation from that face composes with the run it continues", worst, 1e-10, W_CONT)

    print("checks: " + ("FAIL" if FAILED else "PASS"))
    sys.exit(1 if FAILED else 0)


if __name__ == "__main__":
    main()
