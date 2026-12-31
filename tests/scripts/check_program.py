#!/usr/bin/env python3
"""
Checks of the program's structure (docs/developing.md): the library contract, the comb,
and the tracking window.

  1. Library. lucifer_smoke_test drives the tracker with *no* input file anywhere, its
     structs filled in code, and runs twice in one process. Pass 1 must reproduce an
     input-driven run of the same configuration dataset-identically, since the
     library is the program. Pass 2 must reproduce pass 1 bit-for-bit. That is,
     twice in one process equals two processes.
  2. Library errors return. lucifer_smoke_test on a lattice with no beginning Twiss
     functions must print its proof-of-return line and exit with its own code 2. The
     library returns and the program decides, with no exit inside the library.
  3. Refusals. A key in the wrong table and a key no table has are each refused, with
     the table it belongs in or the keys the table has, so a stale input file cannot run on
     defaults. A string longer than its component, a list longer than its array and a
     list entry longer than an element are refused, where they had been cut to fit and
     the shorter text checked or used. An unknown device is refused as a name before any
     configuration check quotes it as a device.
  4. The comb (run.comb_ds_save, with Bmad's ds_save semantics verbatim). A comb > 0
     run's per-record rows must be exactly the every-record run's rows at the comb
     positions, a dataset-equal subset, with the element ends always present. comb < 0
     keeps *no* per-record rows, and the element-end arrays and dumps remain. The
     precomputed nrec is exact in every mode, since the arrays are sized once and
     never grown.
  5. The window (run.track_start and track_end, Tao's names). The schedule is built
     on the full lattice, so a windowed run composes exactly. Run A = [start, D] dumps
     its final state, and run B = [after D, end] imports it. A's finals must be
     dataset-identical to the full run's mid-line dumps at D. B's finals must agree with
     the one-shot full run's finals to 1e-10 of each quantity, since B's state passes
     through the dump format once more.
  6. Shipped text cites only what ships. No file this program ships references the
     design repository's numbered findings, which a reader of this tree cannot follow.
  7. A restart across migration and the chamber wake. A beam migrates and drops through
     three undulators and is checkpointed after two events with a residual. Every later
     decision clears its recorded margin by 100x the phase error the continuation has
     propagated. Then ids, populations and membership are identical at every frame,
     events match by position and moves, the wake table is rebuilt from the surviving
     charge and refreshed at every later event, and since the checkpoint the moves agree
     exactly and the dropped charge and the escaped energy to 1e-10 of themselves. A
     separate case shifts the restarted phases past the smallest margin and shows one
     decision flip.
  8. A restart across a Bmad element wake. Checkpoints sit immediately before and after
     the passage that applies the kick, which the check reads from the runs rather than
     assuming. The case runs once on the element itself and once on a wake that a
     superimposed marker has split onto a lord. Each is judged against a wake-off
     history run from the same initial state, and the wake's own effect is the scale: a
     kick omitted or applied twice would move it by order one.
  9. A continuation across an unaveraged segment boundary. The entry and exit
     conversions are scratch of the segment, so an element-boundary dump carries the
     averaged chart and the plane field, and continuations from both boundaries hold at
     the floor. The one before the segment holds because the checkpoint group carries
     phi0 and every z as the tracker holds them, rebuilt bit for bit before any advance.
     From the folded records alone, an entry state bit-identical in every record
     amplifies to 6.5e-8 through the segment. Frames from inside the segment and from
     inside an averaged undulator carry no group and are refused. An undulator cut by a
     superimposed marker is refused at setup, so no run dumps a sliced endpoint inside
     one. An incomplete or inconsistent group and a continuation point that does not
     follow the checkpoint are refused as well. The same checkpoint loaded as an
     initialization folds the records and starts the residual at zero.
 10. A continuation across a slippage residual. The window check above is steady state,
     where slippage is a no-op, so a time-dependent pair follows it. The continuous run
     dumps at a pipe whose accumulated slip leaves half a slice of residual, and the
     dump's slippageResidual attribute carries it. The continuation must reproduce the
     continuous run's frames, field slice by slice and particles by id, to the same
     floor. A continuation from the dump with the attribute stripped is refused, and so
     is an impossible residual.
 11. The version. CMake writes it into the build directory beside bin/, and --version
     and the stats file's meta/lucifer_version both carry that string.
 12. The command line. -V and -h print what --version and --help print. With no argument
     the program prints a summary of use that names its version and exits with 2, and in
     a directory holding lucifer.toml it runs nothing.
 13. The undulator key. Bmad's undulator has the wiggler's attributes and tracking, so
     the library-contract twin with its segment written as an undulator is the twin's
     run in every file and dataset but lattice/key, which names the key.
 14. The method column. On the line of check 9, which holds an averaged segment, an
     unaveraged segment and two pipes, lattice/fel_method names each element's
     fel_method as the lattice file sets it, Off on an element that carries none,
     lattice/is_fel is one where the column is not Off, and lattice/tracking_method
     is Bmad_Standard on every element, the segments included.
 15. The order of the input. An input file with [beam.resample] above [beam], or with a
     dotted key of it inside [beam], and every order of three overrides must give the
     resolved input file of the usual order. The reader once ran over the list of keys of
     the sub-table after it returned to [beam].
 16. The refusals of setup. One of the two cuts of the source filter alone is refused and
     the message names the other. bmad.radiation_fluctuations_on is refused with
     run.migrate where the lattice sets the switch, and a lattice that clears the switch
     is accepted.

Run by the validation suite. Exits nonzero on failure. No Genesis run is involved.
"""

from __future__ import annotations

import argparse
import contextlib
import gc
import io
import itertools
import os
import pathlib
import re
import shutil
import subprocess
import sys

import h5py
import numpy as np

import lucifer.beam as beamio
from lucifer import Input, LuciferError
from lucifer import run as run_lucifer
from lucifer.flat import to_toml
from lucifer import schema as lucifer_schema
import fieldio
from checkrec import group, purpose, record
from lucifer.stats import read_stats, same_data

FAILED = False

LAMBDA0 = 1e-10          # the wavelength both input files below state
KS_C = 2 * np.pi / LAMBDA0 * 2.99792458e8      # phase per second of the file's time

# What the citation check below walks: the text this program ships.
SOURCE_SUFFIXES = {".f90", ".mm", ".h", ".c", ".py", ".sh", ".md", ".bmad", ".lat", ".in",
                   ".toml", ".yml", ".yaml", ".txt"}

LAT1 = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 15
beginning[beta_b] = 15
UND: wiggler, l = 0.45, l_period = 0.015, field_calc = helical_model, &
      b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light, &
      fel_method = averaged, ds_step = 0.015
SEG: line = (UND)
use, SEG
"""

LAT2 = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 15
beginning[beta_b] = 15
UND: wiggler, l = 0.45, l_period = 0.015, field_calc = helical_model, &
      b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light, &
      fel_method = averaged, ds_step = 0.015
UND2: UND
D: pipe, l = 0.30
SEG: line = (UND, D, UND2)
use, SEG
"""

# The input file twin of lucifer_smoke_test's in-code configuration (same values).
# grid_n_pts is 63 here on purpose. Most input files of the validation suite run a
# power-of-two grid, which is what the Metal field solver takes, so an input file moves
# between the backends unchanged. This pair is one of the few with an odd grid. It holds the
# odd-grid path on the CPU, which has to keep working: a user writing a Genesis-style odd
# count gets one, and an imported Genesis field can carry one. The value has to match
# lucifer_smoke_test.f90, since the check below compares the two runs byte for byte.

NML_TWIN = """[run]
  lattice = "smoke.bmad"
  run.out_root = "{root}"
  run.source_filter = F
  run.interlude_model = "genesis"
  run.transport_model = "genesis"
  run.write_diag = T
  run.ran_seed = 777
{extra}/
[beam]
  beam.n_particle = 2048
  beam.beamlet_size = 8
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
{bextra}/
[field]
  field.lambda0 = 1e-10
  field.seed_power = 1e7
  field.seed_waist_size = 30e-6
  field.grid_n_pts = 63
  field.grid_half_width = 2e-4
/
"""

# A key in the wrong table, and a key no table has. The reader must refuse both and name
# the table the first belongs in and the keys of the second's table.
WRONG_TABLE = """lattice = "smoke.bmad"
[beam]
n_particle = 1024
lambda0 = 1e-10
"""
NO_SUCH_KEY = """lattice = "smoke.bmad"
[run]
out_root = "old"
wake_on = true
"""


# One input whose tables and overrides are given in several orders. The three keys of
# ORDER_KEYS include one of the sub-table [beam.resample], and none of them is a default.
ORDER_HEAD = """lattice = "smoke.bmad"
[run]
out_root = "order"
load_only = true
[field]
lambda0 = 1e-10
grid_n_pts = 64
grid_half_width = 2e-4
"""
ORDER_BEAM = """[beam]
beamlet_size = 8
current = 3000.0
a_norm_emit = 4e-7
b_norm_emit = 4e-7
"""
ORDER_KEYS = ["beam.n_particle=512", "beam.sig_pz=8.8e-5", "beam.resample.n_slice=4"]

# The paragraphs and the statements that the page of levels prints for this section.
# The paragraph of the section, and the paragraph of each part.
PURPOSE = (
    "This section checks properties of the program that do not depend on the physics of a run. "
    "The tracker called as a library gives the run of the program, an input that the program "
    "cannot apply is refused with a message that names the fault, the command line and the Python "
    "package give the program's results and messages unchanged, the records of a stats file "
    "follow `run.comb_ds_save`, and a run that is stopped at an element boundary and continued "
    "from its dumps reproduces the run that was not stopped. No row records a number. Each row is "
    "an assertion, and a tolerance that belongs to an assertion is given in its note. Genesis4 is "
    "not run.")
G_LIBRARY = (
    "The program `lucifer_smoke_test` fills the input structures in its own code, reads no input "
    "file, and calls the tracker twice in one process on a lattice of one helical undulator in "
    "steady state. The program `lucifer` runs the same configuration from an input file. The "
    "transverse grid of the configuration has 63 points, so these rows also run a grid with an "
    "odd number of points.")
G_INPUT = (
    "With one exception, which compares this script with the schema, each row runs `lucifer` on "
    "an input that the reader of the input file must refuse, and passes when the exit status is "
    "not zero and the output contains the text that names the fault. Without the refusal the run "
    "would proceed on a default value, or on a shortened value, that the user did not state.")
G_COMMAND = (
    "The rows of this part run `lucifer` with an option, with keys set on the command line after "
    "the input file, and with no argument.")
G_PACKAGE = (
    "The rows of this part run the program through the Python package `python/lucifer`. An input "
    "is built from the models of the package, and `lucifer.run` writes it and runs it on the "
    "lattice of the library rows.")
G_PAGE = (
    "The code blocks of `docs/python.md` that run the program are regions of this script, which "
    "`tests/scripts/check_python_page.py` compares with the page byte for byte. The regions are "
    "executed here, in a directory of their own that contains the input file of the library "
    "configuration, and the first eight rows assert what the page says of each example. The rows "
    "on the dumps, on the object `Lucifer` and on the plots use further runs of the same input, "
    "which the page does not show.")
G_COMB = (
    "The library configuration is run three times: without the key `run.comb_ds_save`, which "
    "keeps every record, with a comb of 0.05 m, and with a comb of $-1$ m. The undulator of 0.45 "
    "m is integrated in 30 steps of one period each.")
G_WINDOW = (
    "A lattice of two undulators with a pipe `D` between them is run in steady state three times: "
    "whole, with dumps at `D`, then from the start to `D`, and then from the second undulator to "
    "the end as a continuation from the final dumps of the second run. The schedule of a run, "
    "which includes the slippage and the phase between the segments, is computed on the whole "
    "lattice whatever `run.track_start` and `run.track_end` select.")
G_RESIDUAL = (
    "The rows of the tracking window run in steady state, where the field record is not rotated "
    "by slippage. The rows of this part are time dependent, with four wavelengths in a slice. A "
    "dump of the field has the attribute `slippageResidual`, the slippage in wavelengths that the "
    "record has accumulated and not yet rotated, and a continuation takes it from the file. Two "
    "undulators with a pipe between them are run whole and as a continuation from the dumps at "
    "the pipe, once with a pipe of 0.30 m, which leaves a residual near half a slice, and once "
    "with a pipe of 0.35 m, which leaves a residual near zero. The beam and the field of the runs "
    "that are compared are imported from files, and the imported field increases from slice to "
    "slice, so that a rotation of the record at a different step changes the result.")
G_MIGRATION = (
    "A beam of large energy spread, with `run.migrate` set, moves particles between slices and "
    "drops particles through three undulators with two pipes between them. The run is made whole "
    "and as a continuation from the dumps at the end of the first pipe, at $s = 0.75$ m, once "
    "with migration alone and once with the chamber wake added. Migration computes the "
    "destination of a particle from its whole phase, which the dump folds into the time of the "
    "file, so a decision is the same after a restart unless a particle lies nearer to a slice "
    "boundary than the error of its reconstructed phase. The migration file records the smallest "
    "such distance at each event, which is called the margin below.")
G_ELEMENT_WAKE = (
    "A short-range longitudinal wake of Bmad on the pipe between two undulators is applied once "
    "in each passage of the whole window through the element. A continuation from a checkpoint "
    "before the element must apply the kick, and a continuation from a checkpoint after it must "
    "not apply the kick a second time. The rows are recorded for a wake on the pipe itself and "
    "for a pipe that a superimposed marker divides, so that the wake belongs to a lord. In each "
    "case the line is run whole with the wake and without it from one initial state. The change "
    "of the momenta that the wake causes is the scale of the comparison, since a kick that is "
    "omitted or applied twice changes that effect by a quantity of order one, which the total "
    "momentum of the beam would conceal.")
G_UNAVERAGED = (
    "A line of an averaged undulator, a pipe, an unaveraged undulator, a pipe and an averaged "
    "undulator is run whole, time dependent with four wavelengths in a slice, and is continued "
    "from the dumps at the two boundaries of the unaveraged segment. The conversions that the "
    "unaveraged model makes at its entrance and at its exit do not persist beyond the segment, so "
    "a dump at an element boundary contains the field on its plane and the particles in the "
    "coordinates of the averaged model. A dump at such a boundary also contains the checkpoint "
    "group, with the reference phase and the $z$ of every particle as the tracker has them. A "
    "continuation, which `run.continuation` declares, restores both from the group. The standard "
    "records fold the reference phase into the time of each particle, and a phase rebuilt from "
    "them differs from that of the tracker in its last bits, a difference that the gain of the "
    "segment amplifies.")
G_METHOD = (
    "The stats file of the whole run of the line with both models is read through "
    "`lucifer.stats.read_stats`, and its lattice table is compared with the lattice file.")
G_CITATIONS = (
    "Every file under the root of the repository that has one of the fourteen suffixes of source "
    "code, scripts, pages, lattices and input files is read, outside the directories `generated`, "
    "`_build`, `__pycache__` and `.pytest_cache`.")

# The tracker called as a library.
LIB_TWIN = (
    "The diagnostic text file of the first pass of `lucifer_smoke_test` is compared byte for "
    "byte, and the final dumps of its beam and of its field dataset by dataset outside `meta/` "
    "and `timing/`, with those of the run of `lucifer` from the input file of the same "
    "configuration. The row passes when every byte and every dataset is equal, since the program "
    "is the library preceded by the reader of the input file.")
LIB_REENTRANT = (
    "The second pass of `lucifer_smoke_test` is compared with the first: the diagnostic text file "
    "byte for byte, and the final dumps and the stats file dataset by dataset outside `meta/` and "
    "`timing/`, which contain the date of the run and its timers. Equality shows that the tracker "
    "keeps no state from one call to the next.")
LIB_UNDULATOR = (
    "The run from the input file is repeated on a lattice whose segment is written with Bmad's "
    "key `undulator` in place of `wiggler`. The row passes when the diagnostic text file is equal "
    "byte for byte, every dataset of the dumps and of the stats file is equal except "
    "`lattice/key`, and `lattice/key` names `Undulator` where that of the first run names "
    "`Wiggler`. Bmad gives the undulator the attributes and the tracking of the wiggler, so the "
    "two lattices describe one run.")
LIB_ERROR = (
    "`lucifer_smoke_test` is run on the lattice with its beginning Twiss functions removed. The "
    "row passes when the program exits with status 2, prints the line that it prints only after "
    "the library has returned an error, and the output contains `NO BEGINNING TWISS`. The status "
    "and the line belong to the calling program, so they show that the library returned the error "
    "to its caller and did not stop the process.")

# The refusals of the input file.
REF_WRONG_TABLE = (
    "The input file states `lambda0` in the table `[beam]`. The message must say that `lambda0` "
    "is not a key of `[beam]` and that it belongs in `[field]`.")
REF_NO_KEY = (
    "The input file states `wake_on` in the table `[run]`, and no table has a key of that name. "
    "The message must say that `wake_on` is not a key of `[run]` and must continue with the keys "
    "of that table, of which the check matches the first.")
REF_LONG_STRING = (
    "`run.track_end` is set on the command line to a string of 61 characters, one more than the "
    "60 characters of the component that receives it. The message must give both numbers. Without "
    "the refusal the string would be cut to the length of the component, and the run would use a "
    "name that the user did not write.")
REF_LONG_LIST = (
    "`run.dump_beam_at` is set on the command line to a list of 41 entries, one more than the 40 "
    "elements of the array that receives it. The message must give both numbers. Without the "
    "refusal the entries beyond the array would be omitted without notice.")
REF_LONG_ENTRY = (
    "The second entry of `run.dump_field_at` is set on the command line to a string of 61 "
    "characters, one more than the 60 characters of an element of the array. The message must "
    "name the entry and give both numbers.")
REF_SET_COVER = (
    "The keys for which this script has a value outside the set of names are compared with the "
    "keys to which the schema of the input file, `python/lucifer/schema.json`, gives a set of "
    "names. The row passes when the two lists are equal, so that a key that gains a set of names "
    "in the key table of `src/fel_schema_mod.f90` fails here until it has a row below.")
REF_SET = (
    "The key is set on the command line to a value outside its set of names. The message must "
    "state the table, the key and the value, and must list the set as the schema gives it, "
    "followed by the words `IN ANY CASE` where the key accepts either case, so that the program "
    "is compared with the key table and not with a list kept in this script. The output must not "
    "contain `DOES NOT COVER`, the words with which the program says that one setting does not "
    "cover another, since a misspelled name is refused as a name before any such message quotes "
    "it.")
REF_NGRID = (
    "`space_charge.ngrid` is set on the command line to 1. A radial grid of one point has no "
    "width between its points. The message must be that of the reader, which states the value and "
    "the least value accepted.")

# The order of the input.
G_ORDER = (
    "The order of the tables in an input file, of the keys in a table and of the overrides on the "
    "command line has no meaning. One input is given in several orders with `run.load_only`, and "
    "the resolved input file that each run writes, `<out_root>.resolved.toml`, is compared with "
    "that of the order in which the table `[beam]` precedes its sub-table `[beam.resample]`.")
ORDER_FILE = (
    "The order in the name of the row is that of the input file. The row passes when the run "
    "exits with status zero and its resolved input file is equal to that of the usual order in "
    "every byte, and when that file contains the three values.")
ORDER_COMMAND = (
    "The keys `beam.n_particle`, `beam.sig_pz` and `beam.resample.n_slice` are set on the command "
    "line in each of their six orders. The row passes when the six runs exit with status zero and "
    "their resolved input files are equal in every byte and contain the three values.")

# The refusals of setup.
G_SETUP = (
    "Setup refuses a combination of settings that the reader of the input file accepts key by "
    "key. Each run stops after its header (`run.load_only`). A run that must be refused passes "
    "when the exit status is not zero and the output contains the text that names the fault.")
SETUP_CUT = (
    "One of the two cuts of the source filter is set on the command line to 1, with the filter "
    "on, and the other is left at zero. The message must name the key that is missing. A cut of "
    "zero removes the whole source.")
SETUP_FLUCT = (
    "`run.migrate` is set, the input file does not state `bmad.radiation_fluctuations_on`, and "
    "the lattice contains `bmad_com[radiation_fluctuations_on] = T`. The message must name both "
    "settings. A lattice takes precedence over the table `[bmad]`, so the switch has its final "
    "value only after the lattice has been read.")
SETUP_FLUCT_OFF = (
    "`run.migrate` and `bmad.radiation_fluctuations_on` are both set in the input, and the "
    "lattice contains `bmad_com[radiation_fluctuations_on] = F`. The row passes when the run exits "
    "with status zero and its resolved input file states that the switch is false.")

# The version and the command line.
VERSION = (
    "The version that `cmake/LuciferVersion.cmake` writes into `generated/fel_version_mod.f90` of "
    "the build directory is compared with the version that `lucifer --version` prints and with "
    "`meta/lucifer_version` of the stats file of a run. The row passes when the three strings are "
    "equal, `--version` exits with status zero, and its output consists of three lines: the "
    "version of Lucifer, the version of Bmad and the device backend.")
OVERRIDE = (
    "Three keys are set on the command line after the input file: `run.out_root`, "
    "`beam.n_particle` and `run.ran_seed`. The row passes when the run writes its stats file "
    "under the new root and none under the root of the input file, `params/` contains the two "
    "numbers with the origin `command line` while `beam.current` keeps the origin `input file`, "
    "and the input echo in `meta/input_echo` contains the three values.")
CMD_REFUSAL = (
    "The argument in the name of the row follows the input file on the command line. The row "
    "passes when the exit status is not zero, the output contains the text that names the fault, "
    "and no stats file is written. An argument that the program cannot apply therefore stops the "
    "run and is not passed over.")
SHORT_OPTION = (
    "The output of the short option is compared with the output of the long option. The row "
    "passes when both exit with status zero and the two outputs are equal and not empty.")
NO_ARGUMENT = (
    "`lucifer` is run with no argument in the directory that the name of the row states. The row "
    "passes when the exit status is 2, the output begins with the name and the version of the "
    "program, contains the usage line and the reference to `lucifer --help`, and the directory "
    "contains no HDF5 file afterwards. The program reads only an input file that the command line "
    "names, so a directory that contains `lucifer.toml` receives the same summary and no run.")

# The Python package.
PKG_ECHO = (
    "An `Input` is built from the keys of the library configuration, with `beam.n_particle`, "
    "`field.harmonics` and `run.dump_beam_at` set through the models, and `lucifer.run` runs it. "
    "The row passes when the run returns status zero under the stated root, every key that the "
    "`Input` sets has the same value in the `Input` read from `meta/input_echo`, and the list of "
    "files of the result contains the stats file and at least five files. The echo is the "
    "resolved input file, which also contains the values that setup derived, so the comparison is "
    "made over the keys that were set.")
PKG_OVERRIDE = (
    "`lucifer.run` is given two overrides, `run.out_root` and `run.ran_seed`. The row passes when "
    "the result names the new root and `params/run/ran_seed` of its stats file contains the new "
    "seed.")
PKG_REFUSAL = (
    "`lucifer.run` is given the override `beam.n_particle=-5`, which the program refuses. The row "
    "passes when `LuciferError` is raised with an exit status that is not zero and its message "
    "contains the text of the program, `n_particle = -5 IS OUTSIDE ITS RANGE`.")

# The examples of docs/python.md.
PAGE_RUN = (
    "The example reads the input file, sets `beam.n_particle` and `run.out_root`, and runs. The "
    "row passes when the result names the root `n1024`, the stats file exists, "
    "`field/total/power` has two dimensions, and the `Input` read from the echo contains the two "
    "values that were set.")
PAGE_SCAN = (
    "The example makes three runs through overrides of `beam.n_particle` and `run.out_root`. The "
    "row passes when the three stats files exist and `params/beam/n_particle` of the last one is "
    "2048.")
PAGE_REFUSAL = (
    "The example runs with the override `beam.n_particle=-5` and prints the message of the "
    "`LuciferError` that is raised. The row passes when the printed text contains `n_particle = "
    "-5 IS OUTSIDE ITS RANGE`.")
PAGE_STATS = (
    "The example reads nine members of a stats file through `lucifer.stats.read_stats`. The row "
    "passes when the unit of `beam/slice/t` is `s` and `params/run/ran_seed` is 777, the seed of "
    "the input file. The other seven members are read and are not compared.")
PAGE_BEAM = (
    "The example reads the final dump of the beam into slices with `lucifer.beam.read_slices`. "
    "The row passes when the count of the first slice and the length of its $x$ coordinates are "
    "both 1024, the number of particles of the run.")
PAGE_FIELD = (
    "A time-dependent run of the same input has a bunch of 5 slices in a window of 6, and the "
    "slippage of its segment transmits the seed out of the window, so that the run writes a pulse "
    "file. The row passes when the pulse read by `lucifer.field.read_pulse` has the number of "
    "window slices of the stats file, a number of planes equal to the slices of the window plus "
    "the banked planes, and 25 parameters for each banked plane, and when the field files of the "
    "run are the final field and the pulse alone.")
PAGE_DUMPS = (
    "The example reads the final dumps of the last run of the object through the mappings of its "
    "output. The row passes when the beam contains 1024 particles, the field is a `Wavefront`, "
    "slice 0 read from its patch contains 1024 particles, and the mapping reports the final dump "
    "as the only dump that is loaded.")
PAGE_COMPARE = (
    "The example draws `lucifer.plot.compare` for two runs on one lattice. The row passes when "
    "the figure has four blocks with the letters (a) to (d) and nine axes, and its legend names "
    "the two runs by the stems of their stats files.")
DUMPS_LISTED = (
    "A time-dependent run writes every kind of dump: the initial state, the beam and the field at "
    "the end of the undulator, a frame at every record, the pulse and the escaped field. The HDF5 "
    "files that the result lists, which it reads from the stats file, are compared with the HDF5 "
    "files of the run in the directory. The row passes when the two sets are equal.")
DUMPS_KEYS = (
    "The keys of the mappings of the beam files and of the field files of that run are compared "
    "with the expected lists: `initial`, `at1-UND`, `final` and the number of each record for its "
    "frame, with `escaped` and `pulse` added for the field. The row passes when both lists are "
    "equal in content and in order.")
DUMPS_LAZY = (
    "The row passes when the mapping of the beam dumps of that run reports no dump as loaded "
    "before one is requested, and its printed form contains the words `on disk` and the name of "
    "the first frame. The sizes and the other keys of the printed form are not compared.")
DUMPS_SLICE = (
    "Slice 2 of the final dump of the beam is read from its particle patch alone and is compared "
    "with the corresponding rows of the whole dump in nine records: `x`, `px`, `y`, `py`, `z`, "
    "`pz`, `t`, `weight` and `id`. The row passes when the number of particles is that of the "
    "slice and every record is equal.")
DUMPS_ARCHIVE = (
    "The object is archived with its dumps and is restored from the archive. The row passes when "
    "the restored object lists the final dump of the beam and of the field, and the restored beam "
    "contains 1024 particles.")
DUMPS_TEMP = (
    "A run in a temporary directory is requested to load every dump at the run. The row passes "
    "when the result reports the final beam and the final field as loaded, the directory exists "
    "after the object that made the run is deleted, and the directory no longer exists after the "
    "result is deleted.")
OBJ_TEMP = (
    "The object `Lucifer` runs an input file in a temporary directory. The row passes when the "
    "run finished without error in a directory under the temporary directory of the system, the "
    "input file that the object wrote names the lattice by its absolute path, and the stats file "
    "exists.")
OBJ_ARCHIVE = (
    "The object is archived without its dumps and is restored from the archive. The row passes "
    "when the restored object has `beam.n_particle` of 1024 in its input, names the archive as "
    "its stats file, is marked as finished, and returns a figure from its plot.")
OBJ_OWN = (
    "The object is constructed with `use_temp_dir=False`. The row passes when the run finished in "
    "the directory of the input file and wrote its stats file there.")
PLOT_TWO = (
    "`lucifer.plot.plot` draws `field/total/power` and `beam/slice/bunching` of one run on two "
    "axes. The row passes when the labels are $P$ in MW, $|b|$ without a unit and $s$ in m, which "
    "are the names and the units of the file with the prefix that the values take, the layout "
    "axis contains one element, and the PNG file of the figure is not empty.")
PLOT_COMPONENT = (
    "`lucifer.plot.plot` draws `beam/bunch/twiss/norm_emit[x]`, one component of a dataset on the "
    "axis of the element ends. The row passes when the label of the axis is the normalized "
    "emittance in $x$ in nm rad.")
SUMMARY = (
    "`lucifer.plot.summary` is drawn for one run and written to a PNG file. The row passes when "
    "the figure has the number of axes that follows from the content of the stats file, 14 with "
    "one more for a second field component and one more for harmonics, and the image is higher "
    "than it is wide.")
PLOT_REFUSAL = (
    "The plot is requested for `field/total/powr`, a dataset that the stats file does not "
    "contain. The row passes when `PlotError` is raised and its message says that the file has no "
    "such dataset and lists the datasets of `field/total`, among them `power`.")

# The comb of records.
RECORD_AXIS = (
    "The path length $s$ of the run that keeps every record must not decrease from one record to "
    "the next, and two consecutive records with equal $s$ must belong to two different elements. "
    "The comparisons of this script match the records of two runs by $s$, which is valid only "
    "while no value of $s$ is repeated inside one element.")
COMB_POSITIVE = (
    "The records of the run with a comb of 0.05 m are compared with the records at the same $s$ "
    "of the run that keeps every record. The row passes when every $s$ of the first run is an $s$ "
    "of the second, the power and the bunching of every slice are equal there, the last record of "
    "both runs is at the same $s$, and consecutive records of the first run before the last are "
    "at least 0.05 m apart. The comb selects records and does not change them.")
COMB_NEGATIVE = (
    "The row passes when every record of the run with a negative comb is marked as an element "
    "end, the number of records and their $s$ are those of the element ends of the run that keeps "
    "every record, and the power of every slice is equal there. A stats file has one axis of "
    "records and marks the element ends on it, so the records of the element ends remain under a "
    "negative comb, with which Bmad's `ds_save` keeps no comb.")
NREC = (
    "The number of records of the run that keeps every record must be 31, the 30 steps and the "
    "initial record, and that of the run with a negative comb must equal the number of element "
    "ends of the first run. The arrays of a stats file are given their length once, before the "
    "walk, by the rule that the walk follows, so a wrong count would leave a dataset with unused "
    "or missing records. The run with a positive comb is not counted in this row.")

# The tracking window.
WINDOW_FIRST = (
    "The final dumps of the beam and of the field of the run from the start to `D` are compared "
    "dataset by dataset with the dumps of the whole run at `D`. The row passes when every dataset "
    "is equal, since both files are written from the same state in memory.")
WINDOW_SECOND = (
    "The final beam and field of the run from the second undulator to the end are compared with "
    "those of the whole run. The value is the largest difference in the energy, the phase, the "
    "transverse coordinates and momenta and the weight of the particles and in the field, each "
    "relative to the largest magnitude of its quantity, and the row passes when the value does "
    "not exceed $10^{-10}$. The state of the continued run passes through the dump format once "
    "more than that of the whole run, a packing and an unpacking of every coordinate, so the "
    "difference is the rounding of that conversion and is not zero.")

# A continuation across a slippage residual.
RESID_HALF = (
    "The attribute `slippageResidual` of the field dump at the pipe of 0.30 m must have a "
    "magnitude between 0.5 and 3.2 wavelengths. The upper limit is 0.8 of the four wavelengths of "
    "a slice, the accumulated slippage at which the record is rotated by one slice. A value in "
    "the range shows that the dump was written with a part of a slice accumulated.")
RESID_ZERO = (
    "The attribute `slippageResidual` of the field dump at the pipe of 0.35 m must have a "
    "magnitude below $10^{-3}$ wavelengths, since the slippage accumulated at the end of that "
    "pipe is a whole number of slices.")
RESID_EQUAL = (
    "The continuation from the dumps at the pipe is compared with the whole run at every frame "
    "that the two share. The value is the largest difference of the field, of the time, the "
    "momentum and the weight of the particles matched by id, and of the power of every slice in "
    "the stats file, each relative to the largest magnitude of its quantity. The row passes when "
    "the value does not exceed $10^{-10}$ and the ids and the populations of the slices are "
    "identical. The bound admits the rounding of one passage through the dump format.")
RESID_STRIPPED = (
    "The attribute `slippageResidual` is removed from a copy of the field dump, and a "
    "continuation is started from the copy. The row passes when the exit status is not zero and "
    "the output contains `NO slippageResidual`. The residual is a part of the state of the field, "
    "and a continuation that started it at zero would rotate the record at other steps than the "
    "run that it continues.")
RESID_ESCAPED = (
    "The escaped energy `run/escaped_energy_h1` of the whole run, less that of a run that stops "
    "at the pipe, is compared with the escaped energy of the continuation, whose sum starts at "
    "zero. The row passes when the two differ by at most $10^{-5}$ of the escaped energy of the "
    "whole run.")
RESID_BAD = (
    "The attribute `slippageResidual` of a copy of the field dump is set to 7 wavelengths, and a "
    "run is started from the copy at the second undulator. The row passes when the exit status is "
    "not zero and the output contains `slippageResidual`. The magnitude of a residual that the "
    "program writes remains below the four wavelengths of a slice, since the record is rotated at "
    "0.8 of a slice, so the value is refused and is not read as absent.")

# A continuation across migration and the chamber wake.
MIG_CHECKPOINT = (
    "The row passes when the migration file of the whole run records at least one event up to the "
    "checkpoint, the moves and the dropped charge of those events both sum to more than zero, and "
    "the attribute `slippageResidual` of the field dump at the checkpoint has a magnitude between "
    "0.5 and 3.2 wavelengths of the four in a slice. The continuation then starts from a state "
    "that migration and slippage have both changed.")
MIG_MARGIN = (
    "For each migration event of the continuation, the margin that the migration file records is "
    "compared with the largest difference of phase, by id, between the continuation and the whole "
    "run at the last frame before the event. The row passes when the continuation and the part of "
    "the whole run after the checkpoint each record three events, one at the end of each element, "
    "and every margin exceeds 100 times that difference of phase.")
MIG_IDENTITY = (
    "The continuation is compared with the whole run at every frame that the two share. The row "
    "passes when the ids, the populations of the slices and the slice of every particle are "
    "identical, and the field and the momentum differ by at most $10^{-10}$ of their largest "
    "magnitudes. Identity is required in place of a tolerance, since one particle in another "
    "slice changes the current from which a wake is computed, and one dropped particle changes "
    "the charge.")
MIG_EVENTS = (
    "The events in the migration file of the continuation are compared with the events of the "
    "whole run after the checkpoint. The row passes when the positions and the numbers of moves "
    "are equal and the dropped charge of each event agrees within $10^{-10}$ of its value.")
MIG_TOTALS = (
    "The totals of the whole run, less those of a run that stops at the checkpoint, are compared "
    "with the totals of the continuation, which start at zero. The row passes when the numbers of "
    "moves are equal, and the dropped charge and the escaped energy `run/escaped_energy_h1` each "
    "agree within $10^{-10}$ of their value.")
WAKE_REBUILT = (
    "With the chamber wake on, the first block of the wake file of the continuation is compared "
    "with the block of the whole run that is in force at the checkpoint. The row passes when the "
    "largest difference of the energy loss does not exceed $10^{-10}$ of its largest magnitude. "
    "The continuation computes the table from the charge of the slices that it loads, so the row "
    "shows that the dump contains what the table depends on.")
WAKE_REFRESH = (
    "The later blocks of the wake file of the continuation are compared with the blocks of the "
    "whole run after the checkpoint. The row passes when the whole run has three such blocks, the "
    "positions of the blocks of the two runs are equal, and the energy loss of each block differs "
    "by at most $10^{-10}$ of its largest magnitude. The table is computed again after each event "
    "that moves or drops particles.")
MIG_SENSITIVITY = (
    "In the case of migration alone, every phase of the checkpoint is shifted, in the time "
    "records and in the reference phase of the checkpoint group alike, by 0.9 and by 1.1 of the "
    "smallest margin that the later events record. The row passes when the continuation with the "
    "smaller shift has the ids, the populations and the slice of every particle of the whole run "
    "at every frame, and the continuation with the larger shift does not. The row shows that the "
    "recorded margin is the shift at which a decision changes. It shows nothing about the "
    "agreement of a continuation with the whole run.")

# A continuation across a Bmad element wake.
EW_APPLIED = (
    "The frames of the run with the wake are compared with those of the run without it in the "
    "order of $s$, and the first frame at which the momenta differ by more than $10^{-12}$ of "
    "their largest magnitude names the element that applies the kick. The row passes when the "
    "difference at that frame exceeds $10^{-6}$. The element is read from the runs and is not "
    "assumed, since for a wake on a lord the element is one of the slaves of the lord. That the "
    "kick is applied once is shown by the two rows that follow, and not by this one.")
EW_RESTART = (
    "A continuation with the wake is started from the dump before or after the element that "
    "applies the kick, as the name of the row states, and is compared with the whole run with the "
    "wake at every shared frame. The row passes when the ids, the populations and the slice of "
    "every particle are identical, the wake changes the momenta by more than $10^{-6}$ of their "
    "magnitude, the continuation reproduces that change, taken as the difference from the run "
    "without the wake, within $10^{-6}$ of it, and the field, the momentum and the phase agree "
    "within $10^{-10}$, the phase in radians.")
EW_OFF = (
    "The run without the wake is continued from its own dump at the end of the first undulator "
    "and is compared with the whole run without the wake. The row passes when the largest "
    "difference of the momenta over the shared frames does not exceed $10^{-10}$ of their "
    "magnitude, which shows that a continuation reproduces the run that serves as the reference "
    "of the two rows above.")

# A continuation across the boundary of an unaveraged segment.
UV_RESIDUALS = (
    "The attribute `slippageResidual` of the field dumps at the two boundaries of the unaveraged "
    "segment must each have a magnitude between 0.5 and 3.2 wavelengths of the four in a slice, "
    "so that both continuations start with a part of a slice accumulated. The row does not "
    "examine the files from which the whole run was started.")
UV_GROUP = (
    "The row passes when the beam dumps at the two boundaries contain the checkpoint group, six "
    "frames of the whole run contain it, which are the frame at the entry face and the frames at "
    "the five element ends, and the last frame inside the first averaged undulator and the last "
    "frame inside the unaveraged segment do not contain it.")
UV_AFTER = (
    "The continuation from the dumps at the exit of the unaveraged segment is compared with the "
    "whole run at every shared frame, through the pipe and the averaged undulator that follow. "
    "The row passes when the ids, the populations and the slice of every particle are identical "
    "and the field, the momentum and the phase agree within $10^{-10}$, the phase in radians.")
UV_BITS = (
    "The first frame of the continuation from the dumps before the unaveraged segment is written "
    "before any conversion or step. The row passes when its checkpoint group has the reference "
    "phase, every $z$, the ids and the slice counts of the checkpoint, its residual is that of "
    "the checkpoint, its records of time, id, momentum, $x$ and $y$ are equal to those of the "
    "checkpoint, and its field differs from the field of the checkpoint by exactly zero. A "
    "difference at a later frame is then an effect of the tracking and not of the loading.")
UV_BEFORE = (
    "The continuation from the dumps before the unaveraged segment is compared with the whole run "
    "at every shared frame, through the unaveraged segment, the pipe and the averaged undulator "
    "that follow. The row passes when the ids, the populations and the slice of every particle "
    "are identical and the field, the momentum and the phase agree within $10^{-10}$, the phase "
    "in radians.")
UV_BOTH_WAYS = (
    "The checkpoint before the unaveraged segment is also loaded without `run.continuation`, as "
    "an initialization that stops after its initial dump. The row passes when the group of that "
    "dump has a reference phase of zero and values of $z$ that differ from those of the "
    "checkpoint, the residual of its field is zero, and the continuation of the row on the first "
    "frame restored the group and the residual exactly. The key `run.continuation`, and not the "
    "content of the files, therefore determines how a checkpoint is loaded.")
UV_REF_INSIDE = (
    "A continuation is started from a frame of the whole run that was written inside an "
    "undulator. The row passes when the exit status is not zero and the output contains `NO "
    "CHECKPOINT GROUP`. The group is written only at an element boundary outside every undulator "
    "or at the physical end of an undulator, so a frame from inside an element has none, and the "
    "refusal follows from its absence.")
UV_REF_INIT = (
    "The frame from inside the unaveraged segment is given to a run without `run.continuation`. "
    "The row passes when the exit status is not zero and the output contains `NOT A PLACE A RUN "
    "STARTS`. The refusal of an initialization refers to the position at which the frame was "
    "written and not to the model that wrote it.")
UV_REF_SPLIT = (
    "The first undulator of the line is divided by a superimposed marker, and a dump is requested "
    "at the end of its first part. The row passes when the exit status is not zero and the output "
    "contains `SUPER_SLAVE`. The parts of a divided undulator refer to their lord for the field "
    "model, and the lattice is refused at setup, so no run writes a frame at such an end.")
UV_REF_FILES = (
    "The files of the checkpoint before the unaveraged segment are altered or paired as the name "
    "of the row states, and a continuation is started from them. The row passes when the exit "
    "status is not zero and the output contains the text that names the condition. A continuation "
    "takes its state from a checkpoint only when the group is complete, of a known version and in "
    "agreement with the records, and when the beam file and the field file were written at one "
    "position and the field file has its residual.")
UV_REF_START = (
    "A continuation from the checkpoint before the unaveraged segment is started at the second "
    "pipe, one element beyond the element that follows the checkpoint. The row passes when the "
    "exit status is not zero and the output contains `CONTINUATION POINT DOES NOT FOLLOW`. The "
    "checkpoint group records the element that the checkpoint completed, and a run started at a "
    "later element would omit the element between.")

# The method column of the lattice table, and the citations of the text.
METHOD_COLUMN = (
    "The row passes when `lattice/fel_method` contains `Averaged`, `Off`, `Unaveraged`, `Off` and "
    "`Averaged` for the five elements of the line and `Off` for its two ends, as the lattice file "
    "sets the attribute, `lattice/is_fel` is one exactly where the method is not `Off`, "
    "`lattice/tracking_method` contains `Bmad_Standard` for every element, and the attribute "
    "`fel_version` of the file is at least 1.2, the version that added the column. The model of "
    "an FEL segment is the attribute `fel_method` of its element, and the tracking method of the "
    "element remains Bmad's.")
CITATIONS = (
    "The lines that contain the name of the file of numbered findings of the design repository "
    "are collected, and the row passes when there is none. That file is not distributed with the "
    "program, so a reader of this tree cannot follow a reference to it.")


def check(name, ok, note="", why=None):
    """Print and record one check. A check of this script has no number, and why is its
    statement for the page of levels."""
    global FAILED
    print(f"--- {name}: {note} {'ok' if ok else '** FAIL **'}")
    record(name, None, None, "bool", ok, why=why)
    if not ok:
        FAILED = True


def run(cmd, wd, threads="4"):
    # A refusal that quotes a malformed file can carry bytes that are not text, and the
    # check reads the message rather than dying on it.
    return subprocess.run(cmd, cwd=wd, capture_output=True, text=True, errors="replace",
                          env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})


def run_nml(exe, wd, root, nml_text):
    (wd / f"{root}.toml").write_text(to_toml(nml_text))
    r = run([str(exe), f"{root}.toml"], wd)
    if r.returncode != 0:
        print(f"FAIL: {root} exited {r.returncode}:\n{r.stdout[-2000:]}")
        sys.exit(1)
    return r


def h5_identical(fa, fb, exclude=()):
    # meta/ is excluded. Provenance is held in datasets, since HDF5 caps an attribute at
    # 64 kB (manual sec-meta), and meta/timestamp differs between any two runs.
    # Nothing in meta/ is physics, and timing/ is the wall clock. exclude names further
    # datasets a comparison expects to differ.
    with h5py.File(fa) as a, h5py.File(fb) as b:
        na, nb = [], []
        keep = lambda n, o: (isinstance(o, h5py.Dataset) and not n.startswith(("meta/", "timing/"))
                             and n not in exclude)
        a.visititems(lambda n, o: na.append(n) if keep(n, o) else None)
        b.visititems(lambda n, o: nb.append(n) if keep(n, o) else None)
        if sorted(na) != sorted(nb):
            return False
        return all(same_data(a[n][()], b[n][()]) for n in na)


def stats_of(path):
    """The comb-relevant content of a stats file: path length, two per-record
    quantities, and the element-end mask that selects the ends out of the record axis."""
    with read_stats(path) as st:
        return {"s": st.s, "power": st["field/total/power"],
                "bunching": st["beam/slice/bunching"], "at_end": st.at_end,
                "ix_ele": st.ix_ele}


def page_examples(exe, wd):
    """The examples on docs/python.md that run the program, as the page shows them: in a
    directory of their own holding the input file, with LUCIFER_EXE naming the program.
    Each region between "# example: <name>" and "# end example: <name>" is one block on the
    page, which tests/scripts/check_python_page.py holds byte for byte. The checks after
    the regions say what the page's prose says each example does."""
    page = wd / "page"
    page.mkdir(exist_ok=True)
    (page / "smoke.bmad").write_text(LAT1)
    (page / "lucifer.toml").write_text(to_toml(NML_TWIN.format(root="page", extra="", bextra="")))
    said = io.StringIO()
    old_exe = os.environ.get("LUCIFER_EXE")
    os.environ["LUCIFER_EXE"] = str(exe)
    # The plots draw into files, never a window.
    os.environ.setdefault("MPLBACKEND", "Agg")
    try:
        with contextlib.chdir(page), contextlib.redirect_stdout(said):
            # example: run
            from lucifer import Input, run

            inp = Input.read("lucifer.toml")
            inp["beam.n_particle"] = 1024
            inp.run.out_root = "n1024"
            result = run(inp, threads=4, name="n1024.toml")

            with result.stats as st:
                power = st["field/total/power"]            # (nz, ns) W, record by slice
                echo = Input.loads(st.meta["input_echo"])  # the input file the run read
            # end example: run

            # example: scan
            for n in (512, 1024, 2048):
                run("lucifer.toml", threads=4, overrides=[f"beam.n_particle={n}", f"run.out_root=scan{n}"])
            # end example: scan

            # example: refusal
            from lucifer import LuciferError

            try:
                run("lucifer.toml", overrides=["beam.n_particle=-5"])
            except LuciferError as err:
                print(err.message)
            # end example: refusal

            # example: stats
            from lucifer.stats import read_stats

            with read_stats("n1024.stats.h5") as st:
                st.s                          # (nz,) path length, a variable on the record axis
                st.record                     # (nz,) the record axis itself
                st["beam/slice/current"]      # (nz, ns) amperes, as the file states them
                st.coord("plane")             # ('x', 'y', 'z')
                st.dim_coords("beam/slice/sigma")   # the coordinate of each dimension, in order
                st.units["beam/slice/t"]      # 's'
                st.run["p0c"]                 # what the run produced
                st.params["run"]["ran_seed"]  # what the user set
                st.ele_name                   # (nz,) element name per record, gathered through ix_ele
            # end example: stats

            # example: beam
            from lucifer.beam import read_slices

            slices = read_slices("n1024-final.beam.h5", wavelength=inp.field.lambda0)
            slices[0]["n"], slices[0]["x"]    # the first slice's particle count and x [m]
            # end example: beam

            # example: object
            from lucifer import Lucifer

            L = Lucifer("lucifer.toml", threads=4)
            L.input.beam.n_particle = 1024
            L.run()
            L.plot(y="field/total/power", yscale="log")
            # end example: object

            # example: archive
            L.archive("page-run.h5")
            R = Lucifer.from_archive("page-run.h5")
            R.input.beam.n_particle
            # end example: archive
            restored_plot = R.plot(return_figure=True)

            # A time-dependent run of the same input, a bunch of 5 slices in a window of
            # 6, whose seed light slips out of the window, so the run banks and writes the
            # pulse. The segment's 30 periods slip 31 planes past the head.
            run("lucifer.toml", threads=4, overrides=[
                "beam.z_distribution=GRID", "beam.z_min=-2.5e-10", "beam.z_max=2.5e-10",
                "beam.shot_noise=true", "window.window_length=6e-10", "window.n_wavelength=1",
                "run.out_root=td"])
            # example: field
            from lucifer.field import read_pulse

            pulse = read_pulse("td-pulse.wf.h5")   # the whole pulse at the exit
            pulse.wavefront.Ex.shape               # (nx, ny, nz), the window's planes and then the banked
            pulse.z_transmit                       # (n,) where along the lattice each banked plane left [m]
            pulse.params[:, 20]                    # each banked plane's energy when it left [J]
            # end example: field
            td_left = sorted(f.name for f in pathlib.Path(".").glob("td-*.wf.h5"))

            # example: dumps
            L.output.particle_files              # {'final': PosixPath('.../page-final.beam.h5')}
            L.output.particles                   # every dump, its file size, and whether it is loaded
            P = L.output.particles["final"]      # a ParticleGroup, read now and kept
            W = L.output.fields["final"]         # a Wavefront
            one = L.output.load_particles_by_key("final", slice=0)   # one slice, from its patch alone
            # end example: dumps

            # A time-dependent run with every kind of dump: the initial state, the beam and
            # the field at the end of the undulator, a frame at every record, and the pulse
            # with the escaped file beside it.
            every = run("lucifer.toml", threads=4, overrides=[
                "beam.z_distribution=GRID", "beam.z_min=-2.5e-10", "beam.z_max=2.5e-10",
                "beam.shot_noise=true", "window.window_length=6e-10", "window.n_wavelength=1",
                "run.write_initial=true", 'run.dump_beam_at=["UND"]', 'run.dump_field_at=["UND"]',
                "run.dump_at_comb=true", "run.comb_ds_save=0.1", "run.write_escaped=true",
                "run.out_root=every"])
            every_repr = repr(every.particles)
            every_loaded_before = list(every.particles.loaded)
            every_whole = every.particles["final"]
            every_one = every.load_particles_by_key("final", slice=2)
            every_one_rows = read_slices("every-final.beam.h5", wavelength=1e-10)

            # The archive with its dumps, and the object that comes back from it.
            L.archive("page-dumps.h5", include_dumps=True)
            A = Lucifer.from_archive("page-dumps.h5")
            archived = (list(A.output.particle_files), list(A.output.field_files), len(A.output.particles["final"]))

            # A run in a temporary directory keeps its files while its Result lives, and
            # loads every dump when asked to at the run.
            T = Lucifer("lucifer.toml", threads=4)
            kept = T.run(load_particles=True, load_fields=True)
            kept_dir = kept.cwd
            kept_loaded = (kept.particles.loaded, kept.fields.loaded)
            del T
            gc.collect()
            kept_alive = kept_dir.is_dir()
            del kept
            gc.collect()
            kept_gone = not kept_dir.exists()
            own = Lucifer("lucifer.toml", threads=4, use_temp_dir=False)
            own.run()

            # The plots of the smoke run, checked below. The page's plotting examples run on
            # the sase example in tests/scripts/python_page_figures.py.
            from lucifer.plot import plot

            fig = plot("n1024.stats.h5", y="field/total/power", y2="beam/slice/bunching",
                       yscale="log", return_figure=True)
            fig.savefig("n1024-power.png")

            plot("n1024.stats.h5", y=["beam_size_x", "beam_size_y"])    # from the sigma matrix
            plot("n1024.stats.h5", y="beam/bunch/twiss/norm_emit[x]")   # one plane, at element ends
            import matplotlib.pyplot as plt
            fig_emit = plt.gcf()

            from lucifer.plot import summary

            summary("n1024.stats.h5", return_figure=True).savefig("n1024.png")

            # example: compare
            from lucifer.plot import compare

            compare("n1024.stats.h5", "scan2048.stats.h5")
            # end example: compare
            fig_compare = plt.gcf()
    finally:
        if old_exe is None:
            os.environ.pop("LUCIFER_EXE")
        else:
            os.environ["LUCIFER_EXE"] = old_exe

    ok = (result.out_root == "n1024" and (page / "n1024.stats.h5").exists()
          and power.ndim == 2 and echo.beam.n_particle == 1024 and echo.run.out_root == "n1024")
    check("the page's run example: an input file read, varied, run, and read back from its echo", ok,
          note=f"[power {power.shape}]", why=PAGE_RUN)
    ok = all((page / f"scan{n}.stats.h5").exists() for n in (512, 1024, 2048))
    if ok:
        with read_stats(page / "scan2048.stats.h5") as st:
            ok = int(st.params["beam"]["n_particle"]) == 2048
    check("the page's scan example: three runs through overrides, each with its own root", ok,
          why=PAGE_SCAN)
    ok = "n_particle = -5 IS OUTSIDE ITS RANGE" in said.getvalue()
    check("the page's refusal example: LuciferError carries the program's message", ok,
          why=PAGE_REFUSAL)
    with read_stats(page / "n1024.stats.h5") as st:
        ok = st.units["beam/slice/t"] == "s" and st.params["run"]["ran_seed"] == 777
    check("the page's stats example: units and inputs as the page states them", ok, why=PAGE_STATS)
    ok = slices[0]["n"] == 1024 and len(slices[0]["x"]) == 1024
    check("the page's beam example: the final dump read into slices", ok, note=f"[{slices[0]['n']} particles]",
          why=PAGE_BEAM)
    with read_stats(page / "td.stats.h5") as st:
        n_window = len(st.coord("slice"))
    n_banked = len(pulse.z_transmit)
    ok = (pulse.n_window == n_window and pulse.wavefront.nz == n_window + n_banked
          and pulse.params.shape == (n_banked, 25) and td_left == ["td-final.wf.h5", "td-pulse.wf.h5"])
    check("the page's field example: the pulse holds the window and the banked planes, alone", ok,
          note=f"[{n_window} in the window, {n_banked} banked, field files {td_left}]", why=PAGE_FIELD)
    ok = len(P) == 1024 and type(W).__name__ == "Wavefront" and len(one) == 1024 and list(L.output.particles.loaded) == ["final"]
    check("the page's dumps example: the final dumps read on first access, one slice from its patch", ok,
          note=f"[{len(P)} particles, field {W.Ex.shape}]", why=PAGE_DUMPS)
    # The two runs share their lattice, so they are differenced: four lettered blocks, each
    # with its difference axes, and the legend names the two stats files by their stems.
    letters = sorted(x.get_text() for a in fig_compare.axes for x in a.texts if x.get_text().startswith("("))
    legend = [x.get_text() for x in fig_compare.axes[0].get_legend().get_texts()]
    ok = letters == ["(a)", "(b)", "(c)", "(d)"] and legend == ["scan2048", "n1024"] and len(fig_compare.axes) == 9
    check("the page's compare example: four lettered blocks with their differences, the runs named by their stems",
          ok, note=f"[{letters}, legend {legend}, {len(fig_compare.axes)} axes]", why=PAGE_COMPARE)

    # Every dump the run wrote is in the stats file's list and every file the list names is on
    # disk, frames expanded from their brace range.
    on_disk = {f.name for f in page.glob("every*.h5")}
    listed = {f.name for f in every.files if f.suffix == ".h5"}
    with read_stats(page / "every.stats.h5") as st:
        nrec = len(st.record)
    check("dumps: the stats file lists every file the run wrote, and only those", on_disk == listed,
          note=f"[{len(listed)} files, {len(on_disk ^ listed)} apart]", why=DUMPS_LISTED)
    want_p = ["initial", "at1-UND", "final", *range(1, nrec + 1)]
    want_f = ["initial", "at1-UND", "final", "escaped", "pulse", *range(1, nrec + 1)]
    ok = list(every.particle_files) == want_p and list(every.field_files) == want_f
    check("dumps: the keys are the writers' names, each frame by its record", ok,
          note=f"[{len(want_p)} beam, {len(want_f)} field, {nrec} records]", why=DUMPS_KEYS)
    ok = every_loaded_before == [] and "on disk" in every_repr and "every-000001.beam.h5" in every_repr
    check("dumps: the mapping lists every key with its size and reads no file until asked", ok,
          why=DUMPS_LAZY)
    start = sum(s["n"] for s in every_one_rows[:2])
    ok = len(every_one) == every_one_rows[2]["n"] and all(
        np.array_equal(getattr(every_one, k), getattr(every_whole, k)[start:start + len(every_one)])
        for k in ("x", "px", "y", "py", "z", "pz", "t", "weight", "id"))
    check("dumps: one slice read from its patch is those rows of the whole dump", ok,
          note=f"[slice 2, {len(every_one)} particles]", why=DUMPS_SLICE)
    ok = archived == (["final"], ["final"], 1024)
    check("dumps: an archive with its dumps restores them, and they load", ok, note=f"[{archived}]",
          why=DUMPS_ARCHIVE)
    ok = kept_alive and kept_gone and kept_loaded == (["final"], ["final"])
    check("dumps: a temporary run's files live as long as its Result, loaded at the run when asked", ok,
          why=DUMPS_TEMP)

    # The object. The run happened in a temporary directory, from an input file that names
    # its lattice by an absolute path, and the archive restored the input and the output.
    import tempfile
    written = pathlib.Path(L.input_file).read_text()
    ok = (L.finished and not L.error and str(pathlib.Path(L.path).resolve()).startswith(
              str(pathlib.Path(tempfile.gettempdir()).resolve()))
          and f'lattice = "{(page / "smoke.bmad").resolve()}"' in written and L.output.stats_path.is_file())
    check("Lucifer: an input file run in a temporary directory, its lattice by an absolute path", ok,
          note=f"[{L!r}]", why=OBJ_TEMP)
    ok = (R.input.beam.n_particle == 1024 and R.output.stats_path == (page / "page-run.h5").resolve()
          and restored_plot is not None and R.finished)
    check("Lucifer: archived, restored from the archive with its input and output, and plotted", ok,
          note=f"[{R!r}]", why=OBJ_ARCHIVE)
    ok = own.path == str(page.resolve()) and (page / "page.stats.h5").is_file() and own.finished
    check("Lucifer: an input file run in its own directory without a temporary one", ok, note=f"[{own!r}]",
          why=OBJ_OWN)

    # The plots. The smoke run's power is about 10 MW and its bunching dimensionless, so the
    # labels carry the file's long names and units with the prefix the values take.
    from lucifer.plot import PlotError
    main_ax, layout_ax, twin_ax, k1_ax = fig.axes
    labels = (main_ax.get_ylabel(), twin_ax.get_ylabel(), layout_ax.get_xlabel())
    ok = (labels == ("$P$ (MW)", "$|b|$", "$s$ (m)") and len(layout_ax.patches) == 1
          and (page / "n1024-power.png").stat().st_size > 0)
    check("plot: power and bunching on two axes, the file's units with their prefix, the layout under them",
          ok, note=f"[{' | '.join(labels)}; {len(layout_ax.patches)} element drawn]", why=PLOT_TWO)
    ok = fig_emit.axes[0].get_ylabel() == r"$\epsilon_{n, x}$ (nm rad)"
    check("plot: a component of a dataset on the element-end axis, in its unit", ok,
          note=f"[{fig_emit.axes[0].get_ylabel()}]", why=PLOT_COMPONENT)
    with read_stats(page / "n1024.stats.h5") as st:
        n_axes = 14 + ("y" in st.components) + bool(st.harmonics)   # ten panels, two layouts and their k1 axes
    import matplotlib.image as mpimg
    from lucifer.plot import summary
    shape = mpimg.imread(page / "n1024.png").shape
    got = len(summary(page / "n1024.stats.h5", return_figure=True).axes)
    check("summary: every panel and the layout, written to PNG", got == n_axes and shape[0] > shape[1] > 0,
          note=f"[{got} axes of {n_axes}, image {shape[1]}x{shape[0]}]", why=SUMMARY)
    try:
        plot(page / "n1024.stats.h5", y="field/total/powr")
        ok, note = False, "[no refusal]"
    except PlotError as err:
        ok = "has no dataset field/total/powr" in str(err) and "field/total holds:" in str(err) and "power" in str(err)
        note = f"[{str(err)[:90]}]"
    check("plot: a dataset the file does not have is refused, naming the group's datasets", ok, note=note,
          why=PLOT_REFUSAL)
    plt.close("all")


def main():
    global FAILED
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir")
    ap.add_argument("--exe", required=True)
    ap.add_argument("--smoke", required=True)
    args = ap.parse_args()
    wd = pathlib.Path(args.workdir)
    wd.mkdir(parents=True, exist_ok=True)
    exe = pathlib.Path(args.exe).resolve()
    smoke = pathlib.Path(args.smoke).resolve()

    purpose(PURPOSE)

    (wd / "smoke.bmad").write_text(LAT1)
    (wd / "twoseg.bmad").write_text(LAT2)

    # ------------------------------------------------------------------
    with group("library", "The tracker called as a library", G_LIBRARY):
        print("== the library contract ==")

        r = run([str(smoke), "smoke.bmad", "sp1", "sp2"], wd)
        if r.returncode != 0:
            print(f"FAIL: lucifer_smoke_test exited {r.returncode}:\n{r.stdout[-2000:]}")
            sys.exit(1)
        r_snml = run_nml(exe, wd, "snml", NML_TWIN.format(root="snml", extra="", bextra=""))

        same = (wd / "sp1.diag.txt").read_bytes() == (wd / "snml.diag.txt").read_bytes()
        for s in ("-final.beam.h5", "-final.wf.h5"):
            same = same and h5_identical(wd / f"sp1{s}", wd / f"snml{s}")
        check("library run with no input file == input-file run (diag byte, dumps dataset)", same,
              why=LIB_TWIN)

        same = (wd / "sp1.diag.txt").read_bytes() == (wd / "sp2.diag.txt").read_bytes()
        for s in ("-final.beam.h5", "-final.wf.h5", ".stats.h5"):
            same = same and h5_identical(wd / f"sp1{s}", wd / f"sp2{s}")
        check("re-entrant: twice in one process bit-identical (pass 2 == pass 1)", same, why=LIB_REENTRANT)

        # Bmad's undulator is a key of its own with the wiggler's attributes and the same
        # tracking. The twin with its segment written as an undulator is the twin's run in
        # every dataset but lattice/key, which names the key of each element.
        (wd / "smoke_und.bmad").write_text(LAT1.replace("UND: wiggler,", "UND: undulator,"))
        run_nml(exe, wd, "snmu", NML_TWIN.format(root="snmu", extra="", bextra="").replace(
            'lattice = "smoke.bmad"', 'lattice = "smoke_und.bmad"'))
        same = (wd / "snml.diag.txt").read_bytes() == (wd / "snmu.diag.txt").read_bytes()
        for s in ("-final.beam.h5", "-final.wf.h5", ".stats.h5"):
            same = same and h5_identical(wd / f"snml{s}", wd / f"snmu{s}", exclude=("lattice/key",))
        with h5py.File(wd / "snml.stats.h5") as a, h5py.File(wd / "snmu.stats.h5") as b:
            keys = [k.decode() for k in a["lattice/key"][()]], [k.decode() for k in b["lattice/key"][()]]
        same = same and "Wiggler" in keys[0] and keys[1] == [k.replace("Wiggler", "Undulator") for k in keys[0]]
        check("an FEL segment written as an undulator runs as the wiggler, lattice/key apart", same,
              note=f"[{', '.join(keys[1])}]", why=LIB_UNDULATOR)

        (wd / "bad.bmad").write_text(LAT1.replace(
            "beginning[beta_a] = 15\nbeginning[beta_b] = 15\n", ""))
        r = run([str(smoke), "bad.bmad", "se1", "se2"], wd)
        ok = (r.returncode == 2 and "the library returned an error" in r.stdout
              and "NO BEGINNING TWISS" in r.stdout)
        check("a library error RETURNS (no beginning Twiss -> err to the program, exit 2)", ok,
              note=f"[exit {r.returncode}]", why=LIB_ERROR)

    # ------------------------------------------------------------------
    with group("input-refusals", "The refusals of the input file", G_INPUT):
        print("== the input file's refusals ==")
        (wd / "wrong_table.toml").write_text(WRONG_TABLE)
        r = run([str(exe), "wrong_table.toml"], wd)
        ok = (r.returncode != 0 and "lambda0 IS NOT A KEY OF [beam]" in r.stdout
              and "belongs in [field]" in r.stdout)
        check("a key in the wrong table is refused, naming the table it belongs in", ok,
              why=REF_WRONG_TABLE)
        (wd / "no_such_key.toml").write_text(NO_SUCH_KEY)
        r = run([str(exe), "no_such_key.toml"], wd)
        ok = (r.returncode != 0 and "wake_on IS NOT A KEY OF [run]" in r.stdout
              and "The keys there are: out_root" in r.stdout)
        check("a key no table has is refused, naming the table's keys", ok, why=REF_NO_KEY)

        (wd / "long.toml").write_text(to_toml(NML_TWIN.format(root="long", extra="", bextra="")))
        r = run([str(exe), "long.toml", 'run.track_end="' + "U" * 61 + '"'], wd)
        ok = (r.returncode != 0
              and "track_end IS 61 CHARACTERS AND AT MOST 60 ARE TAKEN" in r.stdout)
        check("a string longer than its component is refused, 61 characters in track_end", ok,
              note=f"[exit {r.returncode}]", why=REF_LONG_STRING)
        many = "[" + ",".join(['"SEG"'] * 41) + "]"
        r = run([str(exe), "long.toml", f"run.dump_beam_at={many}"], wd)
        ok = (r.returncode != 0
              and "dump_beam_at HOLDS 41 ENTRIES AND AT MOST 40 ARE TAKEN" in r.stdout)
        check("a list longer than its array is refused, 41 dump_beam_at entries", ok,
              note=f"[exit {r.returncode}]", why=REF_LONG_LIST)
        r = run([str(exe), "long.toml", 'run.dump_field_at=["SEG", "' + "U" * 61 + '"]'], wd)
        ok = (r.returncode != 0
              and "dump_field_at ENTRY 2 IS 61 CHARACTERS AND AT MOST 60 ARE TAKEN" in r.stdout)
        check("a list entry longer than an element is refused, 61 characters in dump_field_at", ok,
              note=f"[exit {r.returncode}]", why=REF_LONG_ENTRY)

        # A key with a set of names refuses any other as the input file is read, and the message
        # carries the set. The set each message must carry is the schema's, written from the key
        # table, so the check holds the program to the table and not to a list of its own. The
        # bank is on by default, and the device block once noted that the device does not cover
        # it before the name was checked, so no device message may quote the misspelt name.
        names = {}
        for table, props in lucifer_schema.keys(lucifer_schema.load()).items():
            for key, prop in props.items():
                if "enum" in prop:
                    names[f"{table}.{key}"] = prop
        bad = {"run.interlude_model": "bamd", "run.transport_model": "genesys", "run.source_model": "deposits",
               "run.fp32_check": "on", "run.device": "metl",
               "run.device_stats": "gpu", "run.fft_plan": "patient", "beam.z_distribution": "gauss",
               "beam.load_mode": "all", "field.seed_polarization": "z", "wake.model": "mine",
               "wake.material": "FE", "space_charge.model": "mine", "field.propagator": "spectra",
               "beam.shot_noise_method": "second_order"}
        check("every key with a set of names has a refusal check here", sorted(bad) == sorted(names),
              note=f"[{len(names)} keys with a set]", why=REF_SET_COVER)
        for key in sorted(names):
            prop = names[key]
            listed = [n for n in prop["enum"] if not prop.get("x-any-case") or n == n.upper()]
            text = ", ".join(f'"{n}"' for n in listed) + (" IN ANY CASE" if prop.get("x-any-case") else "")
            table, name = key.rsplit(".", 1)
            r = run([str(exe), "long.toml", f'{key}="{bad[key]}"'], wd)
            ok = (r.returncode != 0 and f'[{table}] {name} = "{bad[key]}" IS NOT ONE OF {text}.' in r.stdout
                  and "DOES NOT COVER" not in r.stdout)
            check(f"a name outside the set is refused with the set, {key} = \"{bad[key]}\"", ok,
                  note=f"[exit {r.returncode}]", why=REF_SET)

        r = run([str(exe), "long.toml", "space_charge.ngrid=1"], wd)
        ok = r.returncode != 0 and "[space_charge] ngrid = 1 IS OUTSIDE ITS RANGE" in r.stdout
        check("a radial grid of one point is refused by the reader, space_charge.ngrid=1", ok,
              note=f"[exit {r.returncode}]", why=REF_NGRID)

    # ------------------------------------------------------------------
    with group("input-order", "The order of the input", G_ORDER):
        print("== the order of the tables, the keys and the overrides ==")

        def resolved(text, overrides=()):
            """The resolved input file of a run of text, and '' where the run fails."""
            (wd / "order.toml").write_text(text)
            out = wd / "order.resolved.toml"
            out.unlink(missing_ok=True)
            r = run([str(exe), "order.toml", *overrides], wd)
            return out.read_text() if r.returncode == 0 and out.exists() else ""

        beam_keys = "n_particle = 512\nsig_pz = 8.8e-5\n"
        sub = "[beam.resample]\nn_slice = 4\n"
        values = ("n_particle = 512", "sig_pz = 8.8", "n_slice = 4")
        usual = resolved(ORDER_HEAD + ORDER_BEAM + beam_keys + sub)
        held = all(v in usual for v in values)
        for what, text in (("[beam.resample] above [beam]", ORDER_HEAD + sub + ORDER_BEAM + beam_keys),
                           ("resample.n_slice as the first key of [beam]",
                            ORDER_HEAD + ORDER_BEAM.replace("[beam]\n", "[beam]\nresample.n_slice = 4\n") + beam_keys)):
            got = resolved(text)
            check(f"{what} gives the resolved input of the usual order", held and got == usual,
                  note="" if got else "[the run failed]", why=ORDER_FILE)
        texts = [resolved(ORDER_HEAD + ORDER_BEAM, order) for order in itertools.permutations(ORDER_KEYS)]
        n_fail = texts.count("")
        check("every order of three overrides gives one resolved input",
              all(v in texts[0] for v in values) and len(set(texts)) == 1,
              note=f"[{len(texts)} orders, {n_fail} failed]", why=ORDER_COMMAND)

    # ------------------------------------------------------------------
    with group("setup-refusals", "The refusals of setup", G_SETUP):
        print("== the refusals of setup ==")
        (wd / "setup.toml").write_text(ORDER_HEAD.replace('"order"', '"setup"') + ORDER_BEAM + beam_keys)
        for cut, other in (("xcut", "ycut"), ("ycut", "xcut")):
            r = run([str(exe), "setup.toml", f"run.source_filter_{cut}=1"], wd)
            ok = r.returncode != 0 and f"RUN.SOURCE_FILTER_{other.upper()} IS NOT SET" in r.stdout
            check(f"run.source_filter_{cut} without run.source_filter_{other} is refused", ok,
                  note=f"[exit {r.returncode}]", why=SETUP_CUT)
        for state in "TF":
            (wd / f"fluct_{state}.bmad").write_text(LAT1.replace(
                "use, SEG\n", f"use, SEG\nbmad_com[radiation_fluctuations_on] = {state}\n"))
        r = run([str(exe), "setup.toml", "lattice=fluct_T.bmad", "run.migrate=true"], wd)
        ok = (r.returncode != 0 and "BMAD.RADIATION_FLUCTUATIONS_ON" in r.stdout
              and "RUN.MIGRATE" in r.stdout)
        check("radiation fluctuations that the lattice turns on are refused with run.migrate", ok,
              note=f"[exit {r.returncode}]", why=SETUP_FLUCT)
        out = wd / "setup.resolved.toml"
        out.unlink(missing_ok=True)
        r = run([str(exe), "setup.toml", "lattice=fluct_F.bmad", "run.migrate=true",
                 "bmad.radiation_fluctuations_on=true"], wd)
        ok = r.returncode == 0 and "radiation_fluctuations_on = false" in out.read_text()
        check("radiation fluctuations that the lattice turns off are accepted with run.migrate", ok,
              note=f"[exit {r.returncode}]", why=SETUP_FLUCT_OFF)

    # ------------------------------------------------------------------
    with group("command-line", "The version and the command line", G_COMMAND):
        print("== the version ==")

        # cmake/LuciferVersion.cmake writes the version into generated/ beside bin/. The
        # program prints it for --version and in the header, and records it in meta/.
        gen = exe.parent.parent / "generated" / "fel_version_mod.f90"
        m = re.search(r"lucifer_version\$ = '([^']*)'", gen.read_text()) if gen.is_file() else None
        built = m.group(1) if m else None
        r = run([str(exe), "--version"], wd)
        m = re.fullmatch(r"Lucifer version (\S+)\nBmad version \S+\nDevice backend: [^\n]+\n", r.stdout)
        printed = m.group(1) if m else None
        with h5py.File(wd / "snml.stats.h5") as h5:
            stored = h5["meta/lucifer_version"][()].decode() if "meta/lucifer_version" in h5 else None
        ok = r.returncode == 0 and built is not None and printed == stored == built
        check("--version and meta/lucifer_version carry the version CMake wrote", ok,
              note=f"[{built} from {gen.parent.parent.name}/generated, --version {printed}, "
                   f"meta {stored}, exit {r.returncode}]", why=VERSION)

        # ------------------------------------------------------------------
        print("== the overrides on the command line ==")

        # Three keys set after the input file, two of them in one table and one a string the shell
        # has stripped the quotes from. The run writes under the overridden root, the echo
        # carries every value and params/ the particle count and the seed.
        (wd / "ovr.toml").write_text(to_toml(NML_TWIN.format(root="ovr", extra="", bextra="")))
        r = run([str(exe), "ovr.toml", "run.out_root=ovr2", "beam.n_particle=512", "run.ran_seed=778"], wd)
        ok = (r.returncode == 0 and (wd / "ovr2.stats.h5").exists()
              and not (wd / "ovr.stats.h5").exists())
        if ok:
            with h5py.File(wd / "ovr2.stats.h5") as h5:
                echo = h5["meta/input_echo"][()].decode()
                ok = (int(h5["params/beam/n_particle"][()]) == 512
                      and h5["params/beam/n_particle"].attrs["origin"].decode() == "command line"
                      and h5["params/run/ran_seed"].attrs["origin"].decode() == "command line"
                      and h5["params/beam/current"].attrs["origin"].decode() == "input file"
                      and int(h5["params/run/ran_seed"][()]) == 778
                      and 'out_root = "ovr2"' in echo and "n_particle = 512" in echo
                      and "ran_seed = 778" in echo)
        check("run.out_root, run.ran_seed and beam.n_particle overridden: root, echo and params/ follow",
              ok, note=f"[exit {r.returncode}]", why=OVERRIDE)

        # The input file's own refusals, reached from the command line: a key no table has, a key
        # in the wrong table, a value outside its bounds, and an argument that is not
        # key=value.
        cases = [("run.wake_on=true", "wake_on IS NOT A KEY OF [run]", "a key no table has"),
                 ("beam.lambda0=1e-10", "belongs in [field]", "a key in the wrong table"),
                 ("window.current=3000", "current IS NOT A KEY OF [window]. It belongs in [beam].",
                  "the current stated in the window table"),
                 ("beam.n_particle=-5", "OUTSIDE ITS RANGE", "a value outside its bounds"),
                 ("beam.n_particle", "IS NOT key=value", "an argument without ="),
                 ("n_particle=512", "NAMES NO TABLE", "a key without its table")]
        for arg, text, what in cases:
            r = run([str(exe), "ovr.toml", arg], wd)
            ok = r.returncode != 0 and text in r.stdout and not (wd / "ovr.stats.h5").exists()
            check(f"{what} on the command line is refused ({arg})", ok, note=f"[{text}]", why=CMD_REFUSAL)

        # ------------------------------------------------------------------
        print("== the command line with a short option or no argument ==")

        # The short options print what the long ones print.
        for short, long in (("-V", "--version"), ("-h", "--help")):
            rs, rl = run([str(exe), short], wd), run([str(exe), long], wd)
            ok = rs.returncode == 0 and rl.returncode == 0 and rs.stdout == rl.stdout and rs.stdout != ""
            check(f"{short} prints what {long} prints", ok, note=f"[exit {rs.returncode}]",
                  why=SHORT_OPTION)

        # No argument is an error of use: a summary of use, which names the version, the usage
        # and the help, and the exit status 2. The program reads no input file it is not given,
        # so a directory holding lucifer.toml gets the same summary and no run.
        r = run([str(exe), "--version"], wd)
        m = re.match(r"Lucifer version (\S+)\n", r.stdout)
        version = m.group(1) if m else None
        bare = wd / "bare"
        bare.mkdir(exist_ok=True)
        (bare / "smoke.bmad").write_text(LAT1)
        (bare / "lucifer.toml").write_text(to_toml(NML_TWIN.format(root="bare", extra="", bextra="")))
        for where, d in (("an empty directory", wd / "nodflt"), ("a directory holding lucifer.toml", bare)):
            d.mkdir(exist_ok=True)
            r = run([str(exe)], d)
            ok = (r.returncode == 2 and version is not None
                  and r.stdout.startswith(f"Lucifer {version}\nA Bmad-based program for simulating ")
                  and "\nUsage: lucifer [options] <input.toml>" in r.stdout and '"lucifer --help"' in r.stdout
                  and not any(d.glob("*.h5")))
            check(f"no argument, in {where}, prints the summary of use, runs nothing and exits with 2", ok,
                  note=f"[exit {r.returncode}]", why=NO_ARGUMENT)

    # ------------------------------------------------------------------
    with group("package", "The Python package", G_PACKAGE):
        print("== the package: an input file from the models, through the runner ==")

        # An Input built from the models, written by the runner and run on the smoke lattice:
        # every key set away from a default comes back from the echo in meta/input_echo. The
        # echo is the resolved input file, so it also carries what setup derived, n_wavelength
        # here, and is read as an Input without being equal to the one written.
        inp = Input.from_flat(NML_TWIN.format(root="pkg", extra="", bextra=""))
        inp["beam.n_particle"] = 1024
        inp.field.harmonics = [1, 3]
        inp.run.dump_beam_at = ["UND"]
        try:
            res = run_lucifer(inp, cwd=wd, exe=exe, threads=4, name="pkg.toml")
            with h5py.File(res.stats_path) as h5:
                echo = Input.loads(h5["meta/input_echo"][()].decode())
            ok = (res.returncode == 0 and res.out_root == "pkg" and res.stats_path.exists()
                  and all(echo[k] == v for k, v in inp.items())
                  and res.stats_path in res.files and len(res.files) >= 5)
            note = f"[{len(inp.items())} keys set, {len(res.files)} files]"
        except LuciferError as err:
            ok, note = False, f"[LuciferError: {err.message[:200]}]"
        check("an Input from the models runs through lucifer.run and echoes every set key", ok, note=note,
              why=PKG_ECHO)

        # An override through the runner lands in params/, and a refusal through it raises
        # with the program's message.
        try:
            res = run_lucifer("pkg.toml", cwd=wd, exe=exe, threads=4,
                              overrides=["run.out_root=pkg2", "run.ran_seed=779"])
            with h5py.File(res.stats_path) as h5:
                ok = res.out_root == "pkg2" and int(h5["params/run/ran_seed"][()]) == 779
        except LuciferError:
            ok = False
        check("an override through lucifer.run lands in params/ and names the new root", ok,
              why=PKG_OVERRIDE)
        try:
            run_lucifer("pkg.toml", cwd=wd, exe=exe, threads=4, overrides=["beam.n_particle=-5"])
            ok, note = False, "[no error raised]"
        except LuciferError as err:
            ok = "n_particle = -5 IS OUTSIDE ITS RANGE" in err.message and err.returncode != 0
            note = f"[exit {err.returncode}: {err.message.splitlines()[0][:80]}]"
        check("a refusal through lucifer.run raises LuciferError with the program's message", ok, note=note,
              why=PKG_REFUSAL)

    # ------------------------------------------------------------------
    with group("python-page", "The examples of the page on the Python package", G_PAGE):
        print("== the examples on docs/python.md ==")
        page_examples(exe, wd)

    # ------------------------------------------------------------------
    with group("comb", "The comb of records", G_COMB):
        print("== the comb (run.comb_ds_save) ==")

        # Every-record baseline (comb 0, the default), a spaced comb, and no comb.
        run_nml(exe, wd, "cb0", NML_TWIN.format(root="cb0", extra="", bextra=""))
        run_nml(exe, wd, "cbp", NML_TWIN.format(root="cbp",
                extra="  run.comb_ds_save = 0.05\n", bextra=""))
        run_nml(exe, wd, "cbn", NML_TWIN.format(root="cbn",
                extra="  run.comb_ds_save = -1\n", bextra=""))

        s0, sp, sn = stats_of(wd / "cb0.stats.h5"), stats_of(wd / "cbp.stats.h5"), \
                     stats_of(wd / "cbn.stats.h5")

        # First, what the comparison below rests on. The record number is the axis and s is
        # a variable on it (manual sec-stats). Matching rows by s holds only while s
        # does not repeat, and s can repeat: a zero-length element that applies a wake kick
        # sits at the plane where the element before it ended. Every repeat must therefore
        # straddle an element boundary. A repeat inside one element would be a defect in the
        # walk, and every s-keyed comparison in this file would then pick the wrong row.
        ds = np.diff(s0["s"])
        dup = np.flatnonzero(ds == 0)
        ok = bool(np.all(ds >= 0))
        ok = ok and not any(s0["ix_ele"][i] == s0["ix_ele"][i + 1] for i in dup)
        check("the record axis: s non-decreasing, every repeat at an element boundary", ok,
              note=f"[{len(dup)} repeats in {len(s0['s'])} rows over 3 elements]", why=RECORD_AXIS)

        # comb > 0: the rows are a subset of the every-record run's rows, dataset-equal at
        # the matching s. The element ends are always present, here the final record.
        idx = np.searchsorted(s0["s"], sp["s"])
        ok = bool(np.array_equal(s0["s"][idx], sp["s"]))
        ok = ok and np.array_equal(s0["power"][idx, :], sp["power"])
        ok = ok and np.array_equal(s0["bunching"][idx, :], sp["bunching"])
        ok = ok and sp["s"][-1] == s0["s"][-1]
        # The spacing rule itself: consecutive rows at least comb apart, the ends exempt.
        ok = ok and bool(np.all(np.diff(sp["s"][:-1]) >= 0.05 - 1e-12))
        check("comb > 0: rows == every-record rows at the comb positions (subset)", ok,
              note=f"[{len(sp['s'])} of {len(s0['s'])} rows]", why=COMB_POSITIVE)

        # comb < 0: the element ends, and nothing else. Bmad's comb semantics drop the comb
        # there. This tracker always keeps the element ends, because the stats file carries
        # one record axis and marks the ends inside it (manual sec-stats). So a
        # comb < 0 run is a file whose every record is an element end, at the positions where
        # the every-record run put them.
        ok = bool(np.all(sn["at_end"])) and len(sn["s"]) == int(s0["at_end"].sum())
        ok = ok and bool(np.array_equal(sn["s"], s0["s"][s0["at_end"]]))
        ok = ok and bool(np.array_equal(sn["power"], s0["power"][s0["at_end"]]))
        check("comb < 0: the rows are exactly the element ends", ok,
              note=f"[{len(sn['s'])} rows, all element ends]", why=COMB_NEGATIVE)

        # nrec is exact. The arrays are sized by the same rule the walk replays, full and
        # never padded, so the HDF5 dataset lengths are nrec.
        ok = len(s0["s"]) == 31 and len(sn["s"]) == int(s0["at_end"].sum())
        check("nrec exact in every mode (sized once, never grown)", ok,
              note=f"[comb0 {len(s0['s'])} rows = 30 steps + initial, "
                   f"comb<0 {len(sn['s'])} ends]", why=NREC)

        # Comb 0 is the default, and it writes what a run wrote before the comb existed, to
        # the bit. cb0 above ran with no comb key at all and fed every comparison.

    # ------------------------------------------------------------------
    with group("window", "The tracking window", G_WINDOW):
        print("== the tracking window (run.track_start/track_end) ==")

        two = NML_TWIN.replace('lattice = "smoke.bmad"', 'lattice = "twoseg.bmad"')
        run_nml(exe, wd, "wfull", two.format(root="wfull",
                extra='  run.dump_beam_at = "D"\n  run.dump_field_at = "D"\n', bextra=""))
        run_nml(exe, wd, "wa", two.format(root="wa",
                extra='  run.track_end = "D"\n', bextra=""))

        # A = [start, D]: its finals equal the full run's mid-line dumps at D.
        ok = h5_identical(wd / "wa-final.beam.h5", wd / "wfull-at2-D.beam.h5")
        ok = ok and h5_identical(wd / "wa-final.wf.h5", wd / "wfull-at2-D.wf.h5")
        check("windowed [start, D] finals == full run's dumps at D", ok, why=WINDOW_FIRST)

        # B = [after D, end] from A's finals: composes to the full run's finals.
        run_nml(exe, wd, "wb", two.format(root="wb",
                extra='  run.continuation = T\n  run.track_start = "UND2"\n', bextra="""  beam.file = "wa-final.beam.h5"
""").replace("[field]\n", """[field]
  field.file = "wa-final.wf.h5"
"""))
        # B's state passes through the dump format once more than the full run's, a pack and
        # an unpack of every coordinate. The composition therefore sits at the conversion
        # floor of the dump round trip rather than at zero: 2.6e-13 rad in theta, 3e-14 of
        # the field scale and 7e-18 in px. The walk itself is bit-for-bit. Check A above is
        # exact, since both sides dump the same in-memory state.
        #
        # theta is the sharpest column here. A dump carries the particle lag and the reader
        # restarts the reference phase at zero, so a restart reproduces the absolute phase only
        # if the writer folded the reference in. Nothing else in this check can see that, and
        # the beam's phase against the field's is what the next segment's gain is made of.
        worst = 0.0
        pa = beamio.read_slices(wd / "wb-final.beam.h5", LAMBDA0, LAMBDA0)[0]
        pb = beamio.read_slices(wd / "wfull-final.beam.h5", LAMBDA0, LAMBDA0)[0]
        for k in ("gamma", "theta", "x", "y", "px", "py", "weight"):
            scale = max(float(np.max(np.abs(pb[k]))), 1e-300)
            worst = max(worst, float(np.max(np.abs(pa[k] - pb[k])) / scale))
        fa = fieldio.read_field(wd / "wb-final.wf.h5")["u"]
        fb = fieldio.read_field(wd / "wfull-final.wf.h5")["u"]
        worst = max(worst, float(np.max(np.abs(fa - fb))) / max(float(np.max(np.abs(fb))), 1e-300))
        check("windowed [after D, end] from A's dumps == full run's finals (composition)",
              worst <= 1e-10,
              note=f"[max rel {worst:.2e} vs 1e-10; the dump round-trip's floor, measured 3e-13]",
              why=WINDOW_SECOND)

    # ------------------------------------------------------------------
    print("== a restart across a slippage residual (time dependent) ==")

    # The composition check above runs steady state, where slippage is a no-op, so it
    # cannot see the one piece of the field's state a dump did not carry: the slip the
    # record has accumulated and not yet rotated, fel_slip_struct%accuslip. A restart
    # that started it at zero would rotate on a different schedule from the run it
    # continues. The case has two undulators with a pipe between and four wavelengths a
    # slice. The seed is deterministic and ramped slice by slice, so a rotation in the
    # wrong place shows. The beam and field are both imported, so no loader noise enters.
    # The residual at the boundary is read from the dump's own slippageResidual
    # attribute. One pipe leaves half a slice of residual and the other leaves a residual
    # near zero. A continuation from a dump stripped of the attribute is refused: the
    # residual is part of the field's state, and a continuation takes nothing from a
    # file that lacks it.

    rs_nml = """[run]
  lattice = "{lat}"
  run.out_root = "{root}"
  run.source_filter = F
  run.interlude_model = "genesis"
  run.transport_model = "genesis"
  run.write_diag = T
  run.ran_seed = 777
  window.n_wavelength = 4
{extra}/
[beam]
{beam}/
[field]
  field.lambda0 = 1e-10
{field}/
"""
    gen_beam = """  beam.n_particle = 1024
  beam.beamlet_size = 8
  beam.shot_noise = F
  beam.bunch_charge = 2.401661485427e-14
  beam.z_distribution = "GRID"
  beam.z_min = -1.2e-9
  beam.z_max =  1.2e-9
  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
"""
    gen_field = """  field.seed_power = 1e7
  field.seed_waist_size = 30e-6
  field.grid_n_pts = 63
  field.grid_half_width = 2e-4
"""
    def rs_lat(pipe):
        return LAT2.replace("l = 0.30", f"l = {pipe}").replace("D: pipe", "D: pipe")

    def frames_by_s(root):
        out = {}
        for f in sorted(wd.glob(f"{root}-0*.wf.h5")):
            with h5py.File(f) as h5:
                out[round(float(np.atleast_1d(h5["lucifer/frame"].attrs["sPosition"])[0]), 9)] = f
        return out

    def beam_by_id(path):
        with h5py.File(path) as h5:
            name = sorted(h5["data"].keys())[0]
            sp = h5[f"data/{name}/particles"]
            g = sp[sorted(sp.keys())[0]]
            n = int(np.atleast_1d(g.attrs["numParticles"])[0])

            # A component every particle shares is an openPMD constant, a group holding the
            # value. The weight is one when every slice with particles has the same charge.
            def rec(k):
                obj = g[k]
                if isinstance(obj, h5py.Group):
                    return np.full(n, float(np.atleast_1d(obj.attrs["value"])[0]))
                return obj[...] if obj.shape else np.full(n, obj[()])

            ids = rec("id")
            order = np.argsort(ids)
            pops = np.atleast_1d(g["particlePatches/numParticles"][...])
            off = np.atleast_1d(g["particlePatches/numParticlesOffset"][...])
            slice_of = np.zeros(n, int)
            for k, (o0, c) in enumerate(zip(off, pops)):
                slice_of[o0:o0 + c] = k
            return dict(id=ids[order], w=rec("weight")[order], t=rec("time")[order],
                        pz=rec("totalMomentum")[order], sl=slice_of[order], pops=pops)

    def compare_runs(full, other):
        """Worst relative differences over the frames the two runs share, and the s of the
        first frame whose field differs by more than the composition floor."""
        ff, fo = frames_by_s(full), frames_by_s(other)
        common = sorted(set(ff) & set(fo))
        worst = dict(field=0.0, theta=0.0, pz=0.0, weight=0.0)
        ids_ok = pops_ok = True
        first = None
        for s in common:
            uf = fieldio.read_field(ff[s])["u"]
            uo = fieldio.read_field(fo[s])["u"]
            d = float(np.max(np.abs(uf - uo))) / max(float(np.max(np.abs(uf))), 1e-300)
            worst["field"] = max(worst["field"], d)
            if first is None and d > 1e-10:
                first = s
            bf = beam_by_id(str(ff[s]).replace(".wf.h5", ".beam.h5"))
            bo = beam_by_id(str(fo[s]).replace(".wf.h5", ".beam.h5"))
            ids_ok = ids_ok and np.array_equal(bf["id"], bo["id"])
            pops_ok = pops_ok and np.array_equal(bf["pops"], bo["pops"])
            for k, key in (("t", "theta"), ("pz", "pz"), ("w", "weight")):
                scale = max(float(np.max(np.abs(bf[k]))), 1e-300)
                worst[key] = max(worst[key], float(np.max(np.abs(bf[k] - bo[k]))) / scale)
        with read_stats(wd / f"{full}.stats.h5") as a, read_stats(wd / f"{other}.stats.h5") as b:
            ia = {round(float(s), 9): i for i, s in enumerate(a.s)}
            pa, pb = a["field/total/power"], b["field/total/power"]
            dp = 0.0
            for j, s in enumerate(b.s):
                i = ia.get(round(float(s), 9))
                if i is not None:
                    dp = max(dp, float(np.max(np.abs(np.asarray(pa[i]) - np.asarray(pb[j]))))
                             / max(float(np.max(np.abs(pa[i]))), 1e-300))
        worst["power"] = dp
        return worst, len(common), ids_ok, pops_ok, first

    def escaped_of(root):
        with h5py.File(wd / f"{root}.stats.h5", "r") as h5:
            return float(h5["run/escaped_energy_h1"][()])

    def rs_run(root, nml_text, expect_fail=False, fragment=""):
        (wd / f"{root}.toml").write_text(to_toml(nml_text))
        r = run([str(exe), f"{root}.toml"], wd)
        (wd / f"{root}.out").write_text(r.stdout + r.stderr)
        if expect_fail:
            ok = r.returncode != 0 and fragment in r.stdout + r.stderr
            return ok
        if r.returncode != 0:
            print(f"FAIL: {root} exited {r.returncode}:\n{r.stdout[-2000:]}")
            sys.exit(1)
        return True

    def residual_of(path):
        with h5py.File(path) as h5:
            return (float(np.atleast_1d(h5["lucifer/field"].attrs["slippageResidual"])[0])
                    if "lucifer/field" in h5 and "slippageResidual" in h5["lucifer/field"].attrs else None)

    with group("residual", "A continuation across a slippage residual", G_RESIDUAL):
        # The starting state: one seeded run through the first undulator, its final dumps
        # taken as the imported beam and, ramped, the imported field.
        (wd / "rs.bmad").write_text(rs_lat(0.30))
        rs_run("rsprep", rs_nml.format(lat="rs.bmad", root="rsprep",
               extra='  window.window_length = 4.8e-9\n  run.track_end = "UND"\n',
               beam=gen_beam, field=gen_field))
        shutil.copy(wd / "rsprep-final.wf.h5", wd / "rsramp.wf.h5")
        with h5py.File(wd / "rsramp.wf.h5", "r+") as h5:
            m = h5[fieldio.MESH_PATH]
            u = m["x"][...]
            m["x"][...] = u * (1.0 + 0.5 * np.arange(u.shape[0]) / u.shape[0])[:, None, None]
            if "lucifer/field" in h5 and "slippageResidual" in h5["lucifer/field"].attrs:
                del h5["lucifer/field"].attrs["slippageResidual"]      # the seed starts every run from zero
        imp = dict(beam='  beam.file = "rsprep-final.beam.h5"\n', field='  field.file = "rsramp.wf.h5"\n')

        for pipe, tag, kind in ((0.30, "rsh", "half a slice"), (0.35, "rsz", "near zero")):
            lat = f"rs_{tag}.bmad"
            (wd / lat).write_text(rs_lat(pipe))
            full, rest, bare, toD = f"{tag}full", f"{tag}rest", f"{tag}bare", f"{tag}toD"
            rs_run(full, rs_nml.format(lat=lat, root=full,
                   extra='  run.dump_beam_at = "D"\n  run.dump_field_at = "D"\n  run.dump_at_comb = T\n', **imp))
            rs_run(toD, rs_nml.format(lat=lat, root=toD, extra='  run.track_end = "D"\n', **imp))
            dump_b, dump_f = f"{full}-at2-D.beam.h5", f"{full}-at2-D.wf.h5"
            resid = residual_of(wd / dump_f)
            # The continuation carrying the residual, and one from the same dump with the
            # residual stripped, as in a file written without the attribute.
            rs_run(rest, rs_nml.format(lat=lat, root=rest,
                   extra='  run.continuation = T\n  run.track_start = "UND2"\n  run.dump_at_comb = T\n',
                   beam=f'  beam.file = "{dump_b}"\n', field=f'  field.file = "{dump_f}"\n'))
            shutil.copy(wd / dump_f, wd / f"{tag}bare.wf.h5")
            with h5py.File(wd / f"{tag}bare.wf.h5", "r+") as h5:
                del h5["lucifer/field"].attrs["slippageResidual"]
            stripped = rs_run(bare, rs_nml.format(lat=lat, root=bare,
                   extra='  run.continuation = T\n  run.track_start = "UND2"\n  run.dump_at_comb = T\n',
                   beam=f'  beam.file = "{dump_b}"\n', field=f'  field.file = "{tag}bare.wf.h5"\n'),
                   expect_fail=True, fragment="NO slippageResidual")

            w_rest, n_rest, ids_r, pops_r, first_r = compare_runs(full, rest)
            worst_rest = max(w_rest.values())
            if kind == "half a slice":
                check(f"the dump at the pipe carries a residual of half a slice ({pipe} m pipe)",
                      resid is not None and 0.5 < abs(resid) < 3.2,
                      note=f"[slippageResidual {resid} wavelengths of 4 a slice]", why=RESID_HALF)
            else:
                check(f"the dump at the pipe carries a residual near zero ({pipe} m pipe)",
                      resid is not None and abs(resid) < 1e-3,
                      note=f"[slippageResidual {resid} wavelengths, pipe slip is whole]", why=RESID_ZERO)
            check(f"continuation carrying the residual == continuous, {kind}: field, phase, energy, weight, "
                  f"power at {n_rest} frames", worst_rest <= 1e-10 and ids_r and pops_r,
                  note=f"[worst rel {worst_rest:.2e} vs 1e-10; ids and populations identical: "
                       f"{ids_r and pops_r}; field {w_rest['field']:.1e} theta {w_rest['theta']:.1e} "
                       f"pz {w_rest['pz']:.1e} power {w_rest['power']:.1e}]", why=RESID_EQUAL)
            check(f"a continuation from the dump with the residual stripped is refused, {kind}, and the "
                  "message names slippageResidual", stripped, why=RESID_STRIPPED)
            e_full, e_toD, e_rest = escaped_of(full), escaped_of(toD), escaped_of(rest)
            check(f"escaped energy: the continuous run's increment past the pipe == the restart's total, "
                  f"{kind}", abs((e_full - e_toD) - e_rest) <= 1e-5 * e_full,
                  note=f"[continuous {e_full:.6e} J less {e_toD:.6e} J at the pipe = "
                       f"{e_full - e_toD:.3e} J; restart {e_rest:.3e} J; within 1e-5]", why=RESID_ESCAPED)

        # A present but impossible residual is refused, never read as absent: the magnitude
        # can never reach n_wavelength, since the threshold is 0.8 of it.
        shutil.copy(wd / "rshfull-at2-D.wf.h5", wd / "rsbad.wf.h5")
        with h5py.File(wd / "rsbad.wf.h5", "r+") as h5:
            h5["lucifer/field"].attrs["slippageResidual"] = np.array([7.0])
        ok = rs_run("rsbad", rs_nml.format(lat="rs_rsh.bmad", root="rsbad",
                    extra='  run.track_start = "UND2"\n',
                    beam='  beam.file = "rshfull-at2-D.beam.h5"\n', field='  field.file = "rsbad.wf.h5"\n'),
                    expect_fail=True, fragment="slippageResidual")
        check("a residual of 7 wavelengths at 4 a slice is refused, and the message names slippageResidual", ok,
              why=RESID_BAD)

    # ------------------------------------------------------------------
    print("== a restart across migration, then with the chamber wake ==")

    # The residual case above migrates nothing. Here the beam migrates and drops through
    # three undulators. The checkpoint is the first pipe's end, after two events, and
    # the continuation holds three more. Migration derives a destination from the whole
    # phase, phi0 + ks z/beta, floored over the window's 2 pi n_wavelength. The dump
    # folds exactly that phase into the file's time, so a decision carries across a
    # restart unless a particle sits nearer a boundary than the error in its
    # reconstructed phase. The migration file records that margin per event, over every
    # particle examined with the dropped ones included, which no frame after the event
    # can show. The margin is compared against the phase error the continuation has
    # propagated to the frame before each event, read by id, and not against the file's
    # bound alone. With the margin cleared, exact identity is required: one particle in
    # another slice changes the current every wake is built from, and one drop changes
    # the source charge. A separate case shifts every restarted phase by a little less
    # and a little more than the smallest recorded margin. The first shift flips
    # nothing and the second flips a decision, which is what the margin means. That case
    # establishes nothing about equivalence.

    mw_lat = LAT2.replace("SEG: line = (UND, D, UND2)",
                          "UND3: UND\nD2: pipe, l = 0.30\nSEG: line = (UND, D, UND2, D2, UND3)")
    (wd / "mw.bmad").write_text(mw_lat)
    mw_beam = """  beam.n_particle = 1024
  beam.beamlet_size = 8
  beam.shot_noise = F
  beam.bunch_charge = 2.401661485427e-14
  beam.z_distribution = "RAN_GAUSS"
  beam.sig_z = 1.0e-9
  beam.sig_pz = 5.282703940115e-03
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
"""
    wake_extra = """  wake.on = T
  wake.radius = 2.5e-3
  wake.conductivity = 5.813e7
  wake.relaxation = 8.1e-6
  wake.gap = 0.5e-3
  wake.lgap = 0.015
  wake.hrough = 100e-9
  wake.lrough = 100e-6
"""
    mig_extra = "  run.migrate = T\n  run.migrate_check = T\n"

    def mig_events(root):
        """[(s, moved, dropped charge, margin)] per event, and the summary totals."""
        rows, moved, dropped = [], None, None
        for ln in (wd / f"{root}.migration.txt").read_text().splitlines():
            if ln.startswith("#") or not ln.strip():
                continue
            f = ln.split()
            if f[0] == "moved":
                moved = int(f[1])
            elif f[0] == "charge_dropped_total":
                dropped = float(f[1])
            elif f[0] == "worst_bunching_deviation":
                pass
            else:
                rows.append((float(f[0]), int(f[1]), float(f[2]), float(f[4])))
        return rows, moved, dropped

    def wake_table(root):
        """[(z, eloss array)] per z-stamped block of <root>.wake.txt."""
        blocks, z, vals = [], None, []
        for ln in (wd / f"{root}.wake.txt").read_text().splitlines():
            m = re.match(r"# z =\s+(\S+)", ln)
            if m:
                if z is not None:
                    blocks.append((z, np.array(vals)))
                z, vals = float(m.group(1)), []
            elif ln.strip() and not ln.startswith("#"):
                vals.append(float(ln.split()[1]))
        if z is not None:
            blocks.append((z, np.array(vals)))
        return blocks

    def identity_and_floor(full, other):
        """Exact identity of ids, populations and membership over the shared frames, the
        field's worst relative difference, and the largest absolute phase difference [rad]
        by id at each shared s."""
        ff, fo = frames_by_s(full), frames_by_s(other)
        common = sorted(set(ff) & set(fo))
        exact = True
        w_field = w_pz = 0.0
        dtheta = {}
        for s in common:
            bf = beam_by_id(str(ff[s]).replace(".wf.h5", ".beam.h5"))
            bo = beam_by_id(str(fo[s]).replace(".wf.h5", ".beam.h5"))
            same = (np.array_equal(bf["id"], bo["id"]) and np.array_equal(bf["pops"], bo["pops"])
                    and np.array_equal(bf["sl"], bo["sl"]))
            exact = exact and same
            uf = fieldio.read_field(ff[s])["u"]
            uo = fieldio.read_field(fo[s])["u"]
            w_field = max(w_field, float(np.max(np.abs(uf - uo))) / max(float(np.max(np.abs(uf))), 1e-300))
            if same:
                dtheta[s] = float(np.max(np.abs(bf["t"] - bo["t"]))) * KS_C
                w_pz = max(w_pz, float(np.max(np.abs(bf["pz"] - bo["pz"]))) / max(float(np.max(np.abs(bf["pz"]))), 1e-300))
        return exact, w_field, w_pz, dtheta, common

    with group("migration", "A continuation across migration and the chamber wake", G_MIGRATION):
        (wd / "mw.bmad").write_text(mw_lat)
        rs_run("mwprep", rs_nml.format(lat="mw.bmad", root="mwprep",
               extra=mig_extra + '  window.window_length = 4.8e-9\n  run.track_end = "UND"\n',
               beam=mw_beam, field=gen_field))
        shutil.copy(wd / "mwprep-final.wf.h5", wd / "mwramp.wf.h5")
        with h5py.File(wd / "mwramp.wf.h5", "r+") as h5:
            m = h5[fieldio.MESH_PATH]
            u = m["x"][...]
            m["x"][...] = u * (1.0 + 0.5 * np.arange(u.shape[0]) / u.shape[0])[:, None, None]
            if "lucifer/field" in h5 and "slippageResidual" in h5["lucifer/field"].attrs:
                del h5["lucifer/field"].attrs["slippageResidual"]
        mw_imp = dict(beam='  beam.file = "mwprep-final.beam.h5"\n', field='  field.file = "mwramp.wf.h5"\n')
        s_ckpt = 0.75

        for tag, wake, what in (("mwm", "", "migration alone"), ("mww", wake_extra, "with the chamber wake")):
            full, toD, rest = f"{tag}full", f"{tag}toD", f"{tag}rest"
            rs_run(full, rs_nml.format(lat="mw.bmad", root=full,
                   extra=mig_extra + wake + '  run.dump_beam_at = "D"\n  run.dump_field_at = "D"\n  run.dump_at_comb = T\n', **mw_imp))
            rs_run(toD, rs_nml.format(lat="mw.bmad", root=toD, extra=mig_extra + wake + '  run.track_end = "D"\n', **mw_imp))
            rs_run(rest, rs_nml.format(lat="mw.bmad", root=rest,
                   extra=mig_extra + wake + '  run.continuation = T\n  run.track_start = "UND2"\n  run.dump_at_comb = T\n',
                   beam=f'  beam.file = "{full}-at2-D.beam.h5"\n', field=f'  field.file = "{full}-at2-D.wf.h5"\n'))
            resid = residual_of(wd / f"{full}-at2-D.wf.h5")
            ev_full, mv_full, dr_full = mig_events(full)
            ev_toD, mv_toD, dr_toD = mig_events(toD)
            ev_rest, mv_rest, dr_rest = mig_events(rest)
            before = [e for e in ev_full if e[0] <= s_ckpt + 1e-9]
            after = [e for e in ev_full if e[0] > s_ckpt + 1e-9]
            check(f"{what}: the checkpoint follows actual moves and drops and carries a residual",
                  len(before) >= 1 and sum(e[1] for e in before) > 0 and sum(e[2] for e in before) > 0
                  and resid is not None and 0.5 < abs(resid) < 3.2,
                  note=f"[{sum(e[1] for e in before)} moves and {sum(e[2] for e in before):.3e} C dropped before "
                       f"s = {s_ckpt}; slippageResidual {resid}]", why=MIG_CHECKPOINT)

            exact, w_field, w_pz, dtheta, common = identity_and_floor(full, rest)
            # The margin at every later event against the phase error propagated to the frame
            # before it. The event count is the element ends of the continuation, so no
            # decision went unrecorded.
            n_ends_after = 3
            margins_ok = len(ev_rest) == n_ends_after and len(after) == n_ends_after
            worst_ratio = float("inf")
            for s_ev, _, _, mg in ev_rest:
                prev = max((x for x in common if x < s_ev - 1e-9), default=None)
                err = dtheta.get(prev, float("nan"))
                ratio = mg / err if err and err > 0 else float("inf")
                worst_ratio = min(worst_ratio, ratio)
                margins_ok = margins_ok and err == err and mg > 100 * err
            check(f"{what}: every later decision clears its margin by 100x the propagated phase error",
                  margins_ok,
                  note=f"[{len(ev_rest)} events after the checkpoint, margins "
                       f"{', '.join(f'{e[3]:.1e}' for e in ev_rest)} rad against propagated errors "
                       f"{', '.join(f'{dtheta.get(max((x for x in common if x < e[0] - 1e-9), default=None), float(chr(110)+chr(97)+chr(110))):.1e}' for e in ev_rest)} rad; smallest ratio {worst_ratio:.1e}]",
                  why=MIG_MARGIN)
            check(f"{what}: identity of ids, populations and membership at every frame, field and energy at the floor",
                  exact and w_field <= 1e-10 and w_pz <= 1e-10,
                  note=f"[{len(common)} frames; identical {exact}; field {w_field:.2e}, energy {w_pz:.2e}, "
                       f"phase {max(dtheta.values()) if dtheta else float(chr(110)+chr(97)+chr(110)):.2e} rad vs 1e-10]",
                  why=MIG_IDENTITY)
            events_ok = ([(round(e[0], 9), e[1]) for e in after] == [(round(e[0], 9), e[1]) for e in ev_rest]
                         and all(abs(a[2] - r[2]) <= 1e-10 * max(abs(a[2]), 1e-300) for a, r in zip(after, ev_rest)))
            check(f"{what}: every later migration event matches, position and moves exactly, dropped charge at the floor",
                  events_ok, note=f"[{[(round(e[0], 3), e[1]) for e in ev_rest]}]", why=MIG_EVENTS)
            e_full, e_toD, e_rest = escaped_of(full), escaped_of(toD), escaped_of(rest)
            inc = e_full - e_toD
            check(f"{what}: since the checkpoint, moves exact, dropped charge and escaped energy at the floor",
                  mv_full - mv_toD == mv_rest
                  and abs((dr_full - dr_toD) - dr_rest) <= 1e-10 * max(abs(dr_rest), 1e-300)
                  and abs(inc - e_rest) <= 1e-10 * max(abs(inc), 1e-300),
                  note=f"[moves {mv_full - mv_toD} vs {mv_rest}; dropped {dr_full - dr_toD:.6e} vs {dr_rest:.6e} C; "
                       f"escaped {inc:.6e} vs {e_rest:.6e} J, differing by {abs(inc - e_rest):.1e}]",
                  why=MIG_TOTALS)

            if wake:
                bf_, br_ = wake_table(full), wake_table(rest)
                in_force = [b for b in bf_ if b[0] <= s_ckpt + 1e-9][-1]
                d0 = float(np.max(np.abs(in_force[1] - br_[0][1]))) / max(float(np.max(np.abs(in_force[1]))), 1e-300)
                later_f = [b for b in bf_ if b[0] > s_ckpt + 1e-9]
                later_r = br_[1:]
                pos_ok = [round(b[0], 9) for b in later_f] == [round(b[0], 9) for b in later_r]
                d_later = max((float(np.max(np.abs(a[1] - r[1]))) / max(float(np.max(np.abs(a[1]))), 1e-300)
                               for a, r in zip(later_f, later_r)), default=0.0)
                check("the restart rebuilds the wake table in force at the checkpoint from the surviving charge",
                      d0 <= 1e-10, note=f"[rel {d0:.2e} vs 1e-10; block at z = {in_force[0]:.3f} m]",
                      why=WAKE_REBUILT)
                check("the wake refreshes after every later move or drop: events by count and position, then block by block",
                      pos_ok and len(later_f) == n_ends_after and d_later <= 1e-10,
                      note=f"[{len(later_r)} refreshes at z = {[round(b[0], 3) for b in later_r]}; worst rel {d_later:.2e}]",
                      why=WAKE_REFRESH)

        # Boundary sensitivity, on the migration-alone case: shift every restarted phase by a
        # little less and a little more than the smallest margin any later event recorded. The
        # shift goes into the records' time and into the group's phi0 alike, so the checkpoint
        # stays consistent with its records and the shift is the whole of what changes.
        ev_rest, _, _ = mig_events("mwmrest")
        m_min = min(e[3] for e in ev_rest)
        s_min = [e[0] for e in ev_rest if e[3] == m_min][0]
        outcome = {}
        for side, factor in (("below", 0.9), ("above", 1.1)):
            delta = factor * m_min
            root = f"mwsens_{side}"
            shutil.copy(wd / "mwmfull-at2-D.beam.h5", wd / f"{root}.beam.h5")
            with h5py.File(wd / f"{root}.beam.h5", "r+") as h5:
                name = sorted(h5["data"].keys())[0]
                g = h5[f"data/{name}/particles"]
                g = g[sorted(g.keys())[0]]
                g["time"][...] = g["time"][...] - delta / KS_C
                ck = h5["lucifer/checkpoint"]
                ck.attrs.modify("phi0", np.atleast_1d(ck.attrs["phi0"]) + delta)
            rs_run(root, rs_nml.format(lat="mw.bmad", root=root,
                   extra=mig_extra + '  run.continuation = T\n  run.track_start = "UND2"\n  run.dump_at_comb = T\n',
                   beam=f'  beam.file = "{root}.beam.h5"\n', field='  field.file = "mwmfull-at2-D.wf.h5"\n'))
            exact, w_field, _, _, common = identity_and_floor("mwmfull", root)
            ev, _, _ = mig_events(root)
            outcome[side] = (exact, w_field, [(round(e[0], 3), e[1]) for e in ev])
        check("boundary sensitivity: a phase shift below the smallest recorded margin flips no decision, one above flips one",
              outcome["below"][0] and not outcome["above"][0],
              note=f"[margin {m_min:.3e} rad at s = {s_min:.3f}; below: identical {outcome['below'][0]}, "
                   f"field {outcome['below'][1]:.1e}, events {outcome['below'][2]}; above: identical {outcome['above'][0]}, "
                   f"field {outcome['above'][1]:.1e}, events {outcome['above'][2]}. This case establishes no equivalence]",
              why=MIG_SENSITIVITY)

    # ------------------------------------------------------------------
    print("== a restart across a Bmad element wake ==")

    # An element wake acts once per passage through the whole window: the concatenation
    # adds each particle's slice offset to its longitudinal coordinate at its own entry
    # beta, Bmad kicks that bunch, and the split subtracts the offsets back. All of it is
    # scratch of one passage, so a checkpoint at an element end carries what the next
    # passage needs. What a restart has to get right is the placement: a checkpoint before
    # the wake element must apply the kick, and one after it must not apply it again, the
    # dump already holding it. Both checkpoints are judged against a wake-off history run
    # from the same initial state and never from a wake-on dump, which holds the kick that
    # no continuation can undo. The wake's own effect is the scale the agreement is
    # judged on: a kick omitted or applied twice moves that effect by order one, where
    # the beam's total energy would hide it.

    ew_wake = (", sr_wake = {amp_scale = 1, scale_with_length = T, "
               "longitudinal = {1e17, 0, 0, 0.25, none}}")

    def ew_lat(wake, lord):
        mk = "\nMK: marker, superimpose, ref = PW" if lord else ""
        return (LAT2.replace("D: pipe, l = 0.30", f"PW: pipe, l = 0.30{wake}{mk}")
                    .replace("SEG: line = (UND, D, UND2)", "SEG: line = (UND, PW, UND2)"))

    def ew_frames(root):
        """{s: (field file, element name)} over a run's frame series."""
        out = {}
        for f in sorted(wd.glob(f"{root}-0*.wf.h5")):
            with h5py.File(f) as h5:
                name = np.atleast_1d(h5["lucifer/frame"].attrs["elementName"])[0]
                out[round(float(np.atleast_1d(h5["lucifer/frame"].attrs["sPosition"])[0]), 9)] = (
                    f, name.decode() if isinstance(name, bytes) else str(name))
        return out

    ew_beam = """  beam.n_particle = 1024
  beam.beamlet_size = 8
  beam.shot_noise = F
  beam.bunch_charge = 2.401661485427e-14
  beam.z_distribution = "RAN_GAUSS"
  beam.sig_z = 1.0e-9
  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
"""
    with group("element-wake", "A continuation across an element wake of Bmad", G_ELEMENT_WAKE):
        # One starting state for both cases: the run to the first undulator's end is the same
        # line either way, and its field is ramped slice by slice as the residual case does.
        (wd / "ew_n.bmad").write_text(ew_lat("", False))
        rs_run("ewprep", rs_nml.format(lat="ew_n.bmad", root="ewprep",
               extra='  window.window_length = 4.8e-9\n  run.track_end = "UND"\n',
               beam=ew_beam, field=gen_field))
        shutil.copy(wd / "ewprep-final.wf.h5", wd / "ewramp.wf.h5")
        with h5py.File(wd / "ewramp.wf.h5", "r+") as h5:
            m = h5[fieldio.MESH_PATH]
            u = m["x"][...]
            m["x"][...] = u * (1.0 + 0.5 * np.arange(u.shape[0]) / u.shape[0])[:, None, None]
            if "lucifer/field" in h5 and "slippageResidual" in h5["lucifer/field"].attrs:
                del h5["lucifer/field"].attrs["slippageResidual"]
        ew_imp = dict(beam='  beam.file = "ewprep-final.beam.h5"\n', field='  field.file = "ewramp.wf.h5"\n')

        for lord, what in ((False, "on the element itself"), (True, "resolved through a split lord")):
            tag = "lw" if lord else "ew"
            (wd / f"{tag}_w.bmad").write_text(ew_lat(ew_wake, lord))
            (wd / f"{tag}_n.bmad").write_text(ew_lat("", lord))
            dumps = '  run.dump_beam_at = "UND,PW*"\n  run.dump_field_at = "UND,PW*"\n  run.dump_at_comb = T\n'
            rs_run(f"{tag}on", rs_nml.format(lat=f"{tag}_w.bmad", root=f"{tag}on", extra=dumps, **ew_imp))
            rs_run(f"{tag}off", rs_nml.format(lat=f"{tag}_n.bmad", root=f"{tag}off", extra=dumps, **ew_imp))

            # Which passage applies the kick is read from the runs rather than assumed: the
            # first frame whose beam differs from the wake-off history names the element,
            # which for a split lord is the slave holding the lord's midpoint.
            fon, foff = ew_frames(f"{tag}on"), ew_frames(f"{tag}off")
            shared = sorted(set(fon) & set(foff))
            applied_at = None
            for s in shared:
                bo = beam_by_id(str(fon[s][0]).replace(".wf.h5", ".beam.h5"))
                bf = beam_by_id(str(foff[s][0]).replace(".wf.h5", ".beam.h5"))
                d = float(np.max(np.abs(bo["pz"] - bf["pz"]))) / max(float(np.max(np.abs(bf["pz"]))), 1e-300)
                if d > 1e-12:
                    applied_at = (s, fon[s][1], d)
                    break
            # The continuation opens at the element right after the one the checkpoint completed,
            # which for the split lord is the superimposed marker between its two slaves.
            after = {"PW": "UND2", "PW#1": "MK"}.get(applied_at[1] if applied_at else "", "UND2")
            if applied_at is None:
                # A wake that never acts leaves no passage to restart around, so the case ends
                # with this failure rather than with an error in the note.
                check(f"the wake {what} acts once, and the passage that applies it is read from the run",
                      False, note="[no frame's beam differs from the wake-off history]", why=EW_APPLIED)
                continue
            check(f"the wake {what} acts once, and the passage that applies it is read from the run",
                  applied_at[2] > 1e-6,
                  note=f"[first change at s = {applied_at[0]} m in {applied_at[1]}, "
                       f"relative energy change {applied_at[2]:.2e}; the continuation restarts at {after}]",
                  why=EW_APPLIED)
            apply_ele = applied_at[1]

            def ew_restart(root, src, start, wake):
                text = rs_nml.format(lat=f"{tag}_{'w' if wake else 'n'}.bmad", root=root,
                                     extra=f'  run.continuation = T\n  run.track_start = "{start}"\n  run.dump_at_comb = T\n',
                                     beam=f'  beam.file = "{src}.beam.h5"\n',
                                     field=f'  field.file = "{src}.wf.h5"\n')
                rs_run(root, text)

            ew_restart(f"{tag}rA", f"{tag}on-at1-UND", apply_ele, True)
            ew_restart(f"{tag}rB", f"{tag}on-at2-{apply_ele}", after, True)
            ew_restart(f"{tag}rOff", f"{tag}off-at1-UND", apply_ele, False)

            for label, root in ((f"before the wake, restarting at {apply_ele}", f"{tag}rA"),
                                (f"after the wake, restarting at {after}", f"{tag}rB")):
                fr = ew_frames(root)
                common = sorted(set(fon) & set(fr))
                exact = True
                w_field = w_pz = w_theta = 0.0
                effect = w_effect = 0.0
                pz_scale = 1.0
                for s in common:
                    bo = beam_by_id(str(fon[s][0]).replace(".wf.h5", ".beam.h5"))
                    br = beam_by_id(str(fr[s][0]).replace(".wf.h5", ".beam.h5"))
                    bf = beam_by_id(str(foff[s][0]).replace(".wf.h5", ".beam.h5"))
                    same = (np.array_equal(bo["id"], br["id"]) and np.array_equal(bo["pops"], br["pops"])
                            and np.array_equal(bo["sl"], br["sl"]))
                    exact = exact and same
                    uo = fieldio.read_field(fon[s][0])["u"]
                    ur = fieldio.read_field(fr[s][0])["u"]
                    w_field = max(w_field, float(np.max(np.abs(uo - ur))) / max(float(np.max(np.abs(uo))), 1e-300))
                    if same:
                        scale = max(float(np.max(np.abs(bo["pz"]))), 1e-300)
                        w_pz = max(w_pz, float(np.max(np.abs(bo["pz"] - br["pz"]))) / scale)
                        w_theta = max(w_theta, float(np.max(np.abs(bo["t"] - br["t"]))) * KS_C)
                        # Both in energy units, and divided only at the end: at a frame
                        # before the kick the effect is zero, and a per-frame ratio there
                        # says nothing.
                        d_cont = bo["pz"] - bf["pz"]
                        d_rest = br["pz"] - bf["pz"]
                        effect = max(effect, float(np.max(np.abs(d_cont))))
                        w_effect = max(w_effect, float(np.max(np.abs(d_cont - d_rest))))
                        pz_scale = scale
                rel_effect = effect / pz_scale
                reproduced = w_effect / max(effect, 1e-300)
                check(f"a checkpoint {label}: the kick is neither omitted nor applied twice",
                      exact and rel_effect > 1e-6 and reproduced <= 1e-6 and w_pz <= 1e-10
                      and w_field <= 1e-10 and w_theta <= 1e-10,
                      note=f"[{len(common)} frames; identical {exact}; the wake moves the energies by "
                           f"{rel_effect:.2e} and the restart reproduces that to {reproduced:.2e} of it; "
                           f"field {w_field:.1e}, energy {w_pz:.1e}, phase {w_theta:.1e} rad vs 1e-10]",
                      why=EW_RESTART)

            fr = ew_frames(f"{tag}rOff")
            common = sorted(set(foff) & set(fr))
            w_off = 0.0
            for s in common:
                bf = beam_by_id(str(foff[s][0]).replace(".wf.h5", ".beam.h5"))
                bo = beam_by_id(str(fr[s][0]).replace(".wf.h5", ".beam.h5"))
                w_off = max(w_off, float(np.max(np.abs(bf["pz"] - bo["pz"]))) / max(float(np.max(np.abs(bf["pz"]))), 1e-300))
            check(f"the wake-off history restarted from its own checkpoint reproduces itself ({what})",
                  w_off <= 1e-10, note=f"[{len(common)} frames; worst energy {w_off:.2e} vs 1e-10]",
                  why=EW_OFF)



    # ------------------------------------------------------------------
    print("== a continuation across an unaveraged segment boundary ==")

    # An unaveraged segment converts on entry and exit: it asserts the averaged chart,
    # marks that px is now the kinetic momentum, jumps the ramp phase and carries the
    # entry field a half substep to the midpoint the record advances, and undoes all of
    # it at the last step. None of that outlives the segment, so an element-boundary dump
    # holds the field on its plane and the particles in the averaged chart, and a
    # continuation there runs the conversions once. Both boundaries are taken, before and
    # after the segment, and both hold at the floor. The boundary before the segment
    # needs the checkpoint group. The standard records fold phi0 into each particle's
    # time, and a reader rebuilds an equal phase at another magnitude, off by phi0 times
    # the machine epsilon. From an entry state bit-identical in every record, the
    # segment's gain amplifies that to 6.5e-8 (docs/validation.md,
    # val-the-programs-own-identities). The group carries phi0 and each z as the tracker
    # holds them. The continuation rebuilds the split to the bit before any conversion or
    # advance, which is checked first, so a later disagreement could only be
    # amplification. A frame from inside the segment or from inside an averaged undulator
    # carries no group and is refused. An undulator cut by a superimposed marker is
    # refused at setup, so no frame from a sliced endpoint inside one exists. Every
    # incomplete or inconsistent group is refused as well, and so is a continuation point
    # that does not follow the checkpoint. The same checkpoint loaded without the switch
    # is an initialization: the records are folded and the residual starts at zero.

    uv_lat = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 8.53711
beginning[alpha_a] = -0.703306
beginning[beta_b] = 17.3899
beginning[alpha_b] = 1.40348
UNDA: wiggler, l = 0.6, l_period = 0.015, field_calc = helical_model, &
      b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light, &
      fel_method = averaged, ds_step = 0.015
UNDB: UNDA, fel_method = unaveraged
P1: pipe, l = 0.21
SEG: line = (UNDA, P1, UNDB, P1, UNDA)
use, SEG
"""
    (wd / "uvsand.bmad").write_text(uv_lat)
    # The same line with the first undulator cut in two by a superimposed marker, so a dump
    # at the cut is a sliced endpoint inside a physical undulator.
    (wd / "uvsplit.bmad").write_text(uv_lat.replace("UNDB: UNDA, fel_method = unaveraged\n",
                                                    "UNDB: UNDA, fel_method = unaveraged\nUNDS: UNDA\nMK: marker, superimpose, ref = UNDS\n")
                                           .replace("SEG: line = (UNDA, P1, UNDB, P1, UNDA)", "SEG: line = (UNDS, P1, UNDB, P1, UNDA)"))
    uv_beam = """  beam.n_particle = 1024
  beam.beamlet_size = 8
  beam.shot_noise = F
  beam.bunch_charge = 2.401661485427e-14
  beam.z_distribution = "RAN_GAUSS"
  beam.sig_z = 1.0e-9
  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
"""
    CONT = '  run.continuation = T\n'

    def uv_frames(root):
        out = {}
        for f in sorted(wd.glob(f"{root}-0*.wf.h5")):
            with h5py.File(f) as h5:
                out[round(float(np.atleast_1d(h5["lucifer/frame"].attrs["sPosition"])[0]), 9)] = f
        return out

    def raw_field(path):
        return fieldio.read_field(path)["u"]

    def raw_beam(path):
        with h5py.File(path) as h5:
            n0 = sorted(h5["data"].keys())[0]
            g = h5[f"data/{n0}/particles"]
            g = g[sorted(g.keys())[0]]
            n = int(np.atleast_1d(g.attrs["numParticles"])[0])

            # A component every particle shares is an openPMD constant, a group holding the
            # value. The weight is one when every slice with particles has the same charge.
            def rec(k):
                obj = g[k]
                if isinstance(obj, h5py.Group):
                    return np.full(n, float(np.atleast_1d(obj.attrs["value"])[0]))
                return obj[...] if obj.shape else np.full(n, obj[()])

            ids = rec("id")
            o = np.argsort(ids)
            return {"time": rec("time")[o], "id": ids[o], "pz": rec("totalMomentum")[o],
                    "x": rec("position/x")[o], "y": rec("position/y")[o]}

    def group_of(path):
        """The checkpoint group's members, or None where the frame carries none."""
        if not pathlib.Path(path).exists():
            return None
        with h5py.File(path) as h5:
            g = h5.get("lucifer/checkpoint")
            if g is None:
                return None
            return {"phi0": float(np.atleast_1d(g.attrs["phi0"])[0]),
                    "s": float(np.atleast_1d(g.attrs["sPosition"])[0]),
                    "z": g["z"][...], "id": g["id"][...], "counts": g["sliceCount"][...]}

    def floor_of(full, other):
        """Shared frames by position: identity of ids, populations and membership, and the
        worst field, energy and phase differences by id."""
        fon, fr = uv_frames(full), uv_frames(other)
        common = sorted(set(fon) & set(fr))
        exact = True
        w_field = w_pz = w_theta = 0.0
        for sc in common:
            bo = beam_by_id(str(fon[sc]).replace(".wf.h5", ".beam.h5"))
            br = beam_by_id(str(fr[sc]).replace(".wf.h5", ".beam.h5"))
            same = (np.array_equal(bo["id"], br["id"]) and np.array_equal(bo["pops"], br["pops"])
                    and np.array_equal(bo["sl"], br["sl"]))
            exact = exact and same
            w_field = max(w_field, float(np.max(np.abs(raw_field(fon[sc]) - raw_field(fr[sc])))) / max(float(np.max(np.abs(raw_field(fon[sc])))), 1e-300))
            if same:
                w_pz = max(w_pz, float(np.max(np.abs(bo["pz"] - br["pz"]))) / max(float(np.max(np.abs(bo["pz"]))), 1e-300))
                w_theta = max(w_theta, float(np.max(np.abs(bo["t"] - br["t"]))) * KS_C)
        return len(common), exact, w_field, w_pz, w_theta

    with group("unaveraged-boundary", "A continuation across the boundary of an unaveraged segment",
               G_UNAVERAGED):
        # The prepared inputs, an initialization as before: the beam from one run's final
        # dump and its field ramped slice by slice with the residual stripped, neither a
        # checkpoint pair.
        rs_run("uvprep", rs_nml.format(lat="uvsand.bmad", root="uvprep",
               extra='  window.window_length = 4.8e-9\n  run.track_end = "UNDA##1"\n',
               beam=uv_beam, field=gen_field))
        shutil.copy(wd / "uvprep-final.wf.h5", wd / "uvramp.wf.h5")
        with h5py.File(wd / "uvramp.wf.h5", "r+") as h5:
            m = h5[fieldio.MESH_PATH]
            u = m["x"][...]
            m["x"][...] = u * (1.0 + 0.5 * np.arange(u.shape[0]) / u.shape[0])[:, None, None]
            if "lucifer/field" in h5 and "slippageResidual" in h5["lucifer/field"].attrs:
                del h5["lucifer/field"].attrs["slippageResidual"]
        uv_imp = dict(beam='  beam.file = "uvprep-final.beam.h5"\n', field='  field.file = "uvramp.wf.h5"\n')

        rs_run("uvfull", rs_nml.format(lat="uvsand.bmad", root="uvfull",
               extra='  run.dump_beam_at = "P1,UNDB"\n  run.dump_field_at = "P1,UNDB"\n  run.dump_at_comb = T\n', **uv_imp))
        r_before = residual_of(wd / "uvfull-at2-P1.wf.h5")
        r_after = residual_of(wd / "uvfull-at3-UNDB.wf.h5")
        check("both unaveraged-boundary checkpoints carry a residual off a whole-slice boundary, and the "
              "prepared inputs initialized as before",
              r_before is not None and 0.5 < abs(r_before) < 3.2 and r_after is not None and 0.5 < abs(r_after) < 3.2,
              note=f"[before {r_before}, after {r_after}, of 4 a slice]", why=UV_RESIDUALS)

        fon = uv_frames("uvfull")
        ckb = group_of(wd / "uvfull-at2-P1.beam.h5")
        cka = group_of(wd / "uvfull-at3-UNDB.beam.h5")
        interior_b = max((sc for sc in fon if 0.81 + 1e-9 < sc < 1.41 - 1e-9), default=None)
        interior_a = max((sc for sc in fon if 1e-9 < sc < 0.6 - 1e-9), default=None)
        n_grp = sum(1 for sc in fon if group_of(str(fon[sc]).replace(".wf.h5", ".beam.h5")) is not None)
        check("the checkpoint group rides the boundary dumps and the element-end frames, and no interior frame",
              ckb is not None and cka is not None and n_grp == 6
              and group_of(str(fon[interior_b]).replace(".wf.h5", ".beam.h5")) is None
              and group_of(str(fon[interior_a]).replace(".wf.h5", ".beam.h5")) is None,
              note=f"[{n_grp} of {len(fon)} frames carry it: the entry face and five element ends; "
                   f"none at s = {interior_a} (averaged) or s = {interior_b} (unaveraged)]", why=UV_GROUP)

        rs_run("uvrafter", rs_nml.format(lat="uvsand.bmad", root="uvrafter",
               extra=CONT + '  run.track_start = "P1##2"\n  run.dump_at_comb = T\n',
               beam='  beam.file = "uvfull-at3-UNDB.beam.h5"\n', field='  field.file = "uvfull-at3-UNDB.wf.h5"\n'))
        n_a, exact_a, wf_a, wp_a, wt_a = floor_of("uvfull", "uvrafter")
        check("continuation after the segment: field and particles at the floor through the averaged segment",
              exact_a and wf_a <= 1e-10 and wp_a <= 1e-10 and wt_a <= 1e-10,
              note=f"[{n_a} frames; identical {exact_a}; field {wf_a:.1e}, energy {wp_a:.1e}, phase {wt_a:.1e} rad vs 1e-10]",
              why=UV_AFTER)

        # Before the segment. The internal state first: the continuation's first frame is
        # written before any entrance conversion or advance, and its group and records are
        # the checkpoint's to the bit, so whatever follows is the segment's doing.
        rs_run("uvrbefore", rs_nml.format(lat="uvsand.bmad", root="uvrbefore",
               extra=CONT + '  run.track_start = "UNDB"\n  run.dump_at_comb = T\n',
               beam='  beam.file = "uvfull-at2-P1.beam.h5"\n', field='  field.file = "uvfull-at2-P1.wf.h5"\n'))
        frb = uv_frames("uvrbefore")
        entry = round(0.81, 9)
        g0 = group_of(str(frb[entry]).replace(".wf.h5", ".beam.h5"))
        same_state = (g0 is not None and g0["phi0"] == ckb["phi0"] and np.array_equal(g0["z"], ckb["z"])
                      and np.array_equal(g0["id"], ckb["id"]) and np.array_equal(g0["counts"], ckb["counts"]))
        same_resid = residual_of(frb[entry]) == r_before
        be = raw_beam(str(wd / "uvfull-at2-P1.beam.h5"))
        bc = raw_beam(str(frb[entry]).replace(".wf.h5", ".beam.h5"))
        same_records = all(np.array_equal(be[k], bc[k]) for k in ("time", "id", "pz", "x", "y"))
        same_field = float(np.max(np.abs(raw_field(wd / "uvfull-at2-P1.wf.h5") - raw_field(frb[entry])))) == 0.0
        check("continuation before the segment: phi0, every z, the residual, the records and the field are the "
              "checkpoint's bit for bit before any conversion or advance",
              same_state and same_resid and same_records and same_field,
              note=f"[phi0 {ckb['phi0']:.9f} rad over {len(ckb['z'])} particles; group {same_state}, residual {same_resid}, "
                   f"records {same_records}, field {same_field}]", why=UV_BITS)
        n_b, exact_b, wf_b, wp_b, wt_b = floor_of("uvfull", "uvrbefore")
        check("continuation before the segment: field and particles at the floor through the unaveraged segment "
              "and the averaged one after it",
              exact_b and wf_b <= 1e-10 and wp_b <= 1e-10 and wt_b <= 1e-10,
              note=f"[{n_b} frames; identical {exact_b}; field {wf_b:.1e}, energy {wp_b:.1e}, phase {wt_b:.1e} rad vs 1e-10; "
                   f"the folded records alone reached 6.5e-8 here]", why=UV_BEFORE)

        # The same checkpoint loaded the other way, an initialization, stopped after its
        # initial dump: the records are folded, phi0 and the residual start at zero.
        rs_run("uvinit", rs_nml.format(lat="uvsand.bmad", root="uvinit",
               extra='  run.track_start = "UNDB"\n  run.load_only = T\n  run.write_initial = T\n',
               beam='  beam.file = "uvfull-at2-P1.beam.h5"\n', field='  field.file = "uvfull-at2-P1.wf.h5"\n'))
        gi = group_of(wd / "uvinit-initial.beam.h5")
        ri = residual_of(wd / "uvinit-initial.wf.h5")
        dz_init = float(np.max(np.abs(gi["z"] - ckb["z"]))) if gi is not None else -1.0
        check("one checkpoint loaded both ways: the initialization folds the records with phi0 and the residual at "
              "zero, the continuation restores both exactly, so the declaration controls the loading",
              gi is not None and gi["phi0"] == 0.0 and dz_init > 0 and ri == 0.0 and same_state and same_resid,
              note=f"[initialization: phi0 0, every z moved by up to {dz_init:.2e} m, residual 0; "
                   f"continuation: phi0 {ckb['phi0']:.6f} rad, residual {r_before} wavelengths]",
              why=UV_BOTH_WAYS)

        # Refusals, each naming its condition.
        def refused(root, beam, field, start, fragment, lat="uvsand.bmad"):
            return rs_run(root, rs_nml.format(lat=lat, root=root,
                          extra=CONT + f'  run.track_start = "{start}"\n',
                          beam=f'  beam.file = "{beam}"\n', field=f'  field.file = "{field}"\n'),
                          expect_fail=True, fragment=fragment)

        def variant(name, src, edit):
            shutil.copy(wd / src, wd / name)
            with h5py.File(wd / name, "r+") as h5:
                edit(h5)
            return name

        fb = str(fon[interior_b]).replace(".wf.h5", ".beam.h5")
        check("a continuation from a frame inside the unaveraged segment is refused, no group",
              refused("uvr_inu", pathlib.Path(fb).name, fon[interior_b].name, "P1##2", "NO CHECKPOINT GROUP"),
              why=UV_REF_INSIDE)

        # The same frame as an initialization, which is a different question with a different
        # answer: a frame from inside a device is not a place a run starts, and this mode wrote
        # this one, so the refusal reads where it was taken and not which method took it.
        init_inu = rs_run("uvi_inu", rs_nml.format(lat="uvsand.bmad", root="uvi_inu",
                          extra='  run.track_start = "P1##2"\n  run.load_only = T\n',
                          beam=f'  beam.file = "{pathlib.Path(fb).name}"\n',
                          field=f'  field.file = "{fon[interior_b].name}"\n'),
                          expect_fail=True, fragment="NOT A PLACE A RUN STARTS")
        check("and as an initialization it is refused for where it was taken, this mode having written it",
              init_inu, why=UV_REF_INIT)
        # A frame inside an averaged undulator carries no checkpoint group, and a continuation
        # from it is refused for the group it lacks.
        fa = str(fon[interior_a]).replace(".wf.h5", ".beam.h5")
        check("a continuation from a frame inside an averaged undulator is refused, no group",
              refused("uvr_ina", pathlib.Path(fa).name, fon[interior_a].name, "P1##1", "NO CHECKPOINT GROUP"),
              why=UV_REF_INSIDE)

        # A superimposed element cannot cut an undulator this tracker tracks: the slaves refer
        # to their lord for the field model, and the FEL element assertion refuses the lattice
        # at setup. So no frame from a sliced endpoint inside an undulator exists to continue
        # from. fel_checkpoint_eligible keeps its guard against that boundary for a lattice
        # where one does.
        split_refused = rs_run("uvsplit", rs_nml.format(lat="uvsplit.bmad", root="uvsplit",
               extra='  run.track_end = "UNDS#2"\n  run.dump_beam_at = "UNDS#1"\n  run.dump_field_at = "UNDS#1"\n', **uv_imp),
               expect_fail=True, fragment="SUPER_SLAVE")
        check("an undulator cut by a superimposed marker is refused at setup, so no sliced endpoint inside one is "
              "ever dumped", split_refused,
              note="[UNDS cut at its middle: its slaves refer to the lord for the field model, and the message names the slave]",
              why=UV_REF_SPLIT)

        def del_z(h5): del h5["lucifer/checkpoint/z"]
        def del_group(h5): del h5["lucifer/checkpoint"]
        def del_resid(h5): del h5["lucifer/field"].attrs["slippageResidual"]
        def permute(h5): h5["lucifer/checkpoint/z"][...] = h5["lucifer/checkpoint/z"][...][::-1]
        def bad_version(h5): h5["lucifer/checkpoint"].attrs["checkpointFormat"] = np.bytes_("lucifer-checkpoint 9.9")
        check("a checkpoint with a member removed is refused",
              refused("uvr_member", variant("uvck_noz.beam.h5", "uvfull-at2-P1.beam.h5", del_z), "uvfull-at2-P1.wf.h5",
                      "UNDB", "CHECKPOINT MEMBER MISSING: z"), why=UV_REF_FILES)
        check("a checkpoint with the group removed is refused",
              refused("uvr_group", variant("uvck_nogrp.beam.h5", "uvfull-at2-P1.beam.h5", del_group), "uvfull-at2-P1.wf.h5",
                      "UNDB", "NO CHECKPOINT GROUP"), why=UV_REF_FILES)
        check("a checkpoint whose field file lacks the residual is refused",
              refused("uvr_resid", "uvfull-at2-P1.beam.h5", variant("uvck_nores.wf.h5", "uvfull-at2-P1.wf.h5", del_resid),
                      "UNDB", "NO slippageResidual"), why=UV_REF_FILES)
        check("a beam frame and a field frame from two positions are refused",
              refused("uvr_pos", "uvfull-at2-P1.beam.h5", "uvfull-at3-UNDB.wf.h5", "UNDB", "CHECKPOINT POSITIONS DISAGREE"),
              why=UV_REF_FILES)
        check("a checkpoint whose coordinates are permuted against its records is refused",
              refused("uvr_perm", variant("uvck_perm.beam.h5", "uvfull-at2-P1.beam.h5", permute), "uvfull-at2-P1.wf.h5",
                      "UNDB", "CHECKPOINT COORDINATES DISAGREE"), why=UV_REF_FILES)
        check("a checkpoint of a version this tracker does not know is refused",
              refused("uvr_ver", variant("uvck_ver.beam.h5", "uvfull-at2-P1.beam.h5", bad_version), "uvfull-at2-P1.wf.h5",
                      "UNDB", "CHECKPOINT VERSION NOT KNOWN"), why=UV_REF_FILES)
        check("a continuation point one element past the checkpoint's is refused",
              refused("uvr_start", "uvfull-at2-P1.beam.h5", "uvfull-at2-P1.wf.h5", "P1##2", "CONTINUATION POINT DOES NOT FOLLOW"),
              why=UV_REF_START)

    # ------------------------------------------------------------------
    with group("method-column", "The method column of the lattice table", G_METHOD):
        print("== the method column of the lattice table ==")

        # The model of an FEL segment is the element's fel_method, and its tracking_method
        # stays Bmad's own. The table holds both, so that a reader takes the model from
        # fel_method. The expectation is read from the lattice text above: UNDA sets
        # averaged, UNDB sets unaveraged, and the pipe and the two ends of the line carry
        # no fel_method.
        want_of = {"UNDA": "Averaged", "UNDB": "Unaveraged"}
        # The file is read through the package's reader, which reads every minor version of
        # the extension's major, so that the same lines hold the reader on a file of the
        # version that added the column.
        with read_stats(wd / "uvfull.stats.h5") as st:
            col = lambda k: [v.decode().strip() for v in st[f"lattice/{k}"]]
            names, got, tm = col("name"), col("fel_method"), col("tracking_method")
            is_fel = [int(v) for v in st["lattice/is_fel"]]
            version = st.fel_version
        want = [want_of.get(n, "Off") for n in names]
        ok = (got == want and names[1:6] == ["UNDA", "P1", "UNDB", "P1", "UNDA"]
              and is_fel == [int(g != "Off") for g in got]
              and all(t == "Bmad_Standard" for t in tm)
              and tuple(int(x) for x in version.split(".")) >= (1, 2))
        check("lattice/fel_method names each element's fel_method on a line of both methods, "
              "and tracking_method is Bmad's", ok,
              note=f"[{', '.join(f'{n} {g}' for n, g in zip(names, got))}; tracking_method "
                   f"{', '.join(sorted(set(tm)))}; fel_version {version}]", why=METHOD_COLUMN)

    # ------------------------------------------------------------------
    with group("citations", "The citations of the distributed text", G_CITATIONS):
        print("== committed prose cites committed artifacts ==")

        # The numbered findings live in the design repository and do not ship with this
        # program, so a reference to one dangles for every reader of this tree. A comment
        # states the fact, or points at the page here that records it. The generated pages
        # follow the headers they are built from, so they are not walked.
        lucifer = pathlib.Path(__file__).resolve().parents[2]
        skip = {"generated", "_build", "__pycache__", ".pytest_cache"}
        # Spelled in halves so this file is not its own offender. Naming the file as an
        # exception instead would blind the check to a real citation written here.
        token = "FIND" + "INGS"
        offenders = []
        for f in sorted(lucifer.rglob("*")):
            if not f.is_file() or f.suffix not in SOURCE_SUFFIXES:
                continue
            if skip & set(f.relative_to(lucifer).parts):
                continue
            try:
                text = f.read_text(errors="replace")
            except OSError:
                continue
            for i, line in enumerate(text.split("\n"), 1):
                if token in line:
                    offenders.append(f"{f.relative_to(lucifer.parent)}:{i}")
        check("no committed file cites the design repository's findings", not offenders,
              note=f"[{len(offenders)} reference(s)"
                   + (": " + ", ".join(offenders[:6]) if offenders else "") + "]", why=CITATIONS)

    print("checks: " + ("FAIL" if FAILED else "PASS"))
    sys.exit(1 if FAILED else 0)


if __name__ == "__main__":
    main()
