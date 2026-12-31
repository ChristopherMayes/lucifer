#!/usr/bin/env python3
"""
Checks of slice migration under weights, self-referenced with no Genesis run.

Genesis migrates only under one4one, so weighted migration has no reference.

1. Conservation. A beam with an energy spread of 60 in gamma, beam.sig_pz = 5.28e-3,
   tracked through the full line migrates heavily and loses charge off the window ends.
   At every diagnostic record, the in-window charge plus the charge dropped so far must
   equal the initial charge to 1e-10 relative. The in-window charge is the sum of the
   per-slice current column times spacing/c. The drops are the per-event rows of
   <out_root>.migration.txt, at full precision. The run must exercise migration, so more
   than 10000 moves and a nonzero drop are required.

2. Phase continuity. The same run sets migrate_check = T. At every migration the
   whole-beam weighted phasor must satisfy S_before = S_after + S_dropped. Every mover's
   phase shifts by an exact multiple of 2*pi*sample, and every drop removes exactly its
   own term. The reported worst deviation must be < 1e-10. Rounding gives about 7e-15
   (validation.md, val-slice-migration-under-weights).

3. Window residency. In the final dump of the same run every surviving particle's
   theta lies in its slice window [0, 2*pi*sample).

4. No-op. A frozen-phase configuration (energy spread near zero, negligible emittance,
   dark, no noise) run with migrate = T must report zero moves. It must reproduce the
   migrate = F run bit for bit, the diag byte-equal and the dumps dataset-equal.
   Migration must not fire spuriously, and its inactive presence must change nothing.

5. Migration against the restored phase. An element displaced by a full carrier turn of
   z_offset must keep every particle, move none, leave none outside its window, and
   give the same theta as the zero-offset run.

Usage: check_migration.py --exe <lucifer> --workdir <dir>
The workdir must hold aramis.bmad and aramis_1seg.bmad. Exit 0 only if all pass.
"""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

import h5py
import numpy as np

import lucifer.beam as beamio
from checkrec import purpose, record

from lucifer.flat import to_toml as to_groups

C_LIGHT = 2.99792458e8

PURPOSE = (
    "The section checks slice migration, `run.migrate` ([](#sec-migration)), on beams of weighted "
    "macroparticles. Genesis4 migrates only under its `one4one` load, so that no run of Genesis4 is "
    "involved and each row is an identity of the pass. The first run tracks a beam with an rms energy "
    "spread of 60 in $\\gamma$ through the line of `aramis.bmad`, in 16 slices of 3 wavelengths, with "
    "`run.migrate_check` on. The other runs are of a beam whose phases do not move through one "
    "undulator, and of a cold beam through an undulator that is displaced by its `z_offset`. The "
    "script is `tests/scripts/check_migration.py`.")

BASE = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = {npart}
  beam.bunch_charge = {q}
  beam.z_distribution = "GRID"
  beam.z_min = -{half}
  beam.z_max = {half}
  beam.sig_pz = {sig_pz}
  beam.a_norm_emit = {emit}
  beam.b_norm_emit = {emit}
  shot_noise = F
  seed_power = 0
  grid_n_pts = 64
  grid_half_width = 2e-4
  beamlet_size = 8
  window_length = {slen}
  n_wavelength = 3
  ran_seed = 777
  migrate = {mig}
  migrate_check = T
  write_diag = T
&end
"""


# A leading break of 0.1 m, which the offset must fit inside, and one averaged segment.
OFFSET_LAT = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 8.53711
beginning[alpha_a] = -0.703306
beginning[beta_b] = 17.3899
beginning[alpha_b] = 1.40348
D0: drift, l = 0.1
UND: wiggler, l = 0.45, l_period = 0.015, field_calc = helical_model,
     b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light,
     fel_method = averaged, ds_step = 0.015, z_offset = {zoff}
SEG: line = (D0, UND)
use, SEG
"""


def run(exe, wd, nml_name, text):
    (wd / nml_name).write_text(to_groups(text))
    r = subprocess.run([str(exe), nml_name], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": "8", "PATH": "/usr/bin:/bin"})
    if r.returncode != 0:
        print(f"FAIL: {nml_name} exited {r.returncode}:\n{r.stdout[-2000:]}")
        sys.exit(1)
    return r.stdout


def read_migration_file(wd, root):
    """Per-event migration rows and the summary from <out_root>.migration.txt. Program
    stdout is for humans and is deliberately not parsed (docs/printout.md).
    Returns (moved, worst_bunching_deviation, [(s, charge_dropped), ...])."""
    moved = 0
    bdev = 0.0
    drops = []
    for line in (pathlib.Path(wd) / (root + ".migration.txt")).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if f[0] == "moved":
            moved = int(f[1])
        elif f[0] == "worst_bunching_deviation":
            bdev = float(f[1])
        elif f[0] == "charge_dropped_total":
            pass
        else:
            drops.append((float(f[0]), float(f[2])))
    return moved, bdev, drops


def in_window_charge(diag_file):
    d = np.loadtxt(diag_file)
    ns = int(d[:, 1].max())
    d = d.reshape(-1, ns, d.shape[1])
    return d[:, 0, 0], d[:, :, 10].sum(axis=1) * 3e-10 / C_LIGHT


def dumps_equal(fa, fb):
    with h5py.File(fa) as a, h5py.File(fb) as b:
        names = []
        a.visit(lambda n: names.append(n) if isinstance(a[n], h5py.Dataset) else None)
        return all(np.array_equal(a[n][...], b[n][...]) for n in names)


OFFSET_KEPT = (
    "The value is the number of particles in the final dump of one of four runs of 8 slices of 128 "
    "particles each: the undulator at no offset and at a `z_offset` of one turn of the carrier, "
    "$2\\gamma^2\\lambda$, each without migration and with it. The displaced undulator returns its phase "
    "at its last step. A migration there that read the displaced phase would move every particle by "
    "one slice and drop the particles of the last slice.")
OFFSET_MOVES = (
    "The value is the number of moves in a run with migration, at no offset and at the offset of one "
    "turn. The beam is cold and its phases do not move, so that the pass must move no particle in "
    "either run.")
OFFSET_OUTSIDE = (
    "The value is the number of particles of the final dump whose phase lies outside the window of "
    "their slice, $[0, 2\\pi n)$ for a slice of $n = 3$ wavelengths, in a run with migration at no "
    "offset and at the offset of one turn.")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("--exe", required=True)
    p.add_argument("--workdir", required=True)
    a = p.parse_args()
    wd = pathlib.Path(a.workdir)
    exe = pathlib.Path(a.exe).resolve()
    ok = True
    purpose(PURPOSE)

    # 1 + 2: conservation and phase continuity under heavy migration.
    run(exe, wd, "migc.toml", BASE.format(lat="aramis.bmad", root="migc",
        sig_pz="5.282703940115e-03", emit="4e-7", npart=1024, slen="4.8e-9", q="4.803322970853e-14", half="2.4e-9", mig="T"))
    moved, bdev, drops = read_migration_file(wd, "migc")
    z, q_win = in_window_charge(wd / "migc.diag.txt")
    q0 = q_win[0]
    worst = max(abs(q_win[i] + sum(q for zd, q in drops if zd <= zr + 1e-9) - q0) / q0
                for i, zr in enumerate(z))
    tot_drop = sum(q for _, q in drops)
    c_ok = moved > 10000 and tot_drop > 0 and worst < 1e-10
    ok = ok and c_ok
    print(f"--- migration conservation: {moved} moves, {tot_drop:.3e} C dropped, "
          f"worst violation {worst:.2e} (tol 1e-10)  {'ok' if c_ok else 'FAIL'}")

    # A verdict of several terms is recorded one term at a time, each with its own result.
    record("migration conservation: moves", moved, 10000, "min", moved > 10000,
           why="The value is the number of moves of a particle to another slice over the run, from "
               "`<out_root>.migration.txt`. It must exceed 10000, so that the rows of this run are "
               "measured on a beam that migrates.")
    record("migration conservation: charge dropped", tot_drop, 0, "min", tot_drop > 0,
           why="The value is the total charge, in coulombs, of the particles that left the ends of the "
               "window and were dropped. It must be greater than zero, so that the row of conservation "
               "accounts for dropped charge.")
    record("migration conservation: worst violation", worst, 1e-10, "max", worst < 1e-10,
           why="The value is the largest relative difference, over the diagnostic records, between the "
               "initial charge and the sum of the charge in the window and the charge dropped before "
               "the record. The charge in the window is the sum of the currents of the slices "
               "multiplied by the slice spacing over $c$. A move transfers the weight of its particle "
               "and each drop is reported at full precision, so that the difference is the rounding of "
               "the sums. The bound exceeds that rounding by about four orders of magnitude.")
    p_ok = bdev < 1e-10
    ok = ok and p_ok
    print(f"--- migration phase continuity: worst phasor deviation {bdev:.2e} "
          f"(tol 1e-10)  {'ok' if p_ok else 'FAIL'}")
    record("migration phase continuity", bdev, 1e-10, "max", p_ok,
           why="The value is the largest deviation, over the passes of the same run, of the weighted "
               "phasor of the whole beam, $S = \\sum w\\,e^{i\\theta}$, from $S_\\text{before} = "
               "S_\\text{after} + S_\\text{dropped}$, divided by the sum of the weights, as "
               "`run.migrate_check` reports it. A move changes the phase of its particle by a multiple "
               "of $2\\pi$ times the number of wavelengths of a slice, and a drop removes its own term, "
               "so that the deviation is rounding. The bound exceeds that rounding by about four "
               "orders of magnitude.")

    # 3: window residency, the routine's postcondition. The final dump is written right
    # after the last migration, so every surviving particle's theta must lie in its slice
    # window [0, 2*pi*sample). A z left unadjusted on the move passes conservation, since
    # the cascade of drops is accounted, and fails this check.
    #
    # The window is the same [0, slen) for every slice, since theta is the phase inside a
    # slice and a move shifts z by exactly one spacing. The dump carries the lag rather
    # than the phase, and the writer folds the reference phase into it, so theta comes
    # back here as the absolute phase the tracker held.
    slen = 2 * np.pi * 3
    n_out = 0
    for sl in beamio.read_slices(wd / "migc-final.beam.h5", 1e-10, 3e-10):
        th = sl["theta"]
        n_out += int(np.sum((th < -1e-9) | (th >= slen + 1e-9)))
    w_ok = n_out == 0
    ok = ok and w_ok
    print(f"--- migration window residency: {n_out} particles outside their window "
          f"in the final dump  {'ok' if w_ok else 'FAIL'}")
    record("migration window residency", n_out, 0, "max", w_ok,
           why="The value is the number of particles of the final dump of the same run, which is "
               "written after the last pass, whose phase lies outside the window of their slice, $[0, "
               "2\\pi n)$ for a slice of $n = 3$ wavelengths. A pass that did not adjust the position "
               "of a moved particle satisfies the row of conservation, since the drops that follow are "
               "accounted for, and fails this row.")

    # 4: no-op bit identity on a frozen-phase beam.
    for mig, root in (("F", "mignf"), ("T", "mignt")):
        run(exe, wd, f"{root}.toml", BASE.format(lat="aramis_1seg.bmad", root=root,
            sig_pz="8.804506566858e-08", emit="1e-13", npart=256, slen="1.2e-9", q="1.200830742713e-14", half="6e-10", mig=mig))
    moved = read_migration_file(wd, "mignt")[0]
    diag_eq = (wd / "mignf.diag.txt").read_bytes() == (wd / "mignt.diag.txt").read_bytes()
    d_eq = all(dumps_equal(wd / f"mignf-final.{s}.h5", wd / f"mignt-final.{s}.h5")
               for s in ("wf", "beam"))
    n_ok = moved == 0 and diag_eq and d_eq
    ok = ok and n_ok
    print(f"--- migration no-op: {moved} moves, diag byte-equal {diag_eq}, "
          f"dumps dataset-equal {d_eq}  {'ok' if n_ok else 'FAIL'}")
    record("migration no-op: moves", moved, 0, "max", moved == 0,
           why="The value is the number of moves in a run with `run.migrate` on of a beam whose phases "
               "do not move: an energy spread near zero, a negligible emittance, no seed and no shot "
               "noise, through one undulator. The pass must move no particle of such a beam.")
    record("migration no-op: diag byte-equal", None, None, "bool", diag_eq,
           why="The diagnostic file of that run must be identical, byte for byte, with the file of the "
               "same run with `run.migrate` off, so that a pass that moves nothing changes nothing.")
    record("migration no-op: dumps dataset-equal", None, None, "bool", d_eq,
           why="The final dumps of the beam and of the field of the two runs must be identical, "
               "dataset for dataset.")

    # 5: migration against the restored phase. A displaced element carries its
    # z_offset phase inside and gives it back at its last step. A migration there that
    # read the displaced phase would, at a full carrier turn, move every particle one
    # slice and drop an eighth of the charge off the window. The survivors would sit
    # outside their new slices once the nominal phase returned. The beam is cold, nearly
    # chargeless and at the frozen-phase emittance of check 4. Nothing moves on its own,
    # and the offset run and the zero-offset run hold the same beam. n_particle is per slice.
    z_turn = 2 * 11357.82**2 * 1e-10
    runs = {}
    for tag, zoff, mig in (("zo0f", 0.0, "F"), ("zo1f", z_turn, "F"),
                           ("zo0t", 0.0, "T"), ("zo1t", z_turn, "T")):
        (wd / f"{tag}.bmad").write_text(OFFSET_LAT.format(zoff=zoff))
        run(exe, wd, f"{tag}.toml", BASE.format(lat=f"{tag}.bmad", root=tag,
            sig_pz="1e-8", emit="1e-13", npart=128, slen="2.4e-9", q="2.401661485427e-18",
            half="1.2e-9", mig=mig))
        sls = beamio.read_slices(wd / f"{tag}-final.beam.h5", 1e-10, 3e-10)
        th = np.concatenate([sl["theta"] for sl in sls])
        runs[tag] = dict(n=int(sum(sl["n"] for sl in sls)), theta=th,
                         out=int(np.sum((th < -1e-9) | (th >= slen + 1e-9))),
                         moved=read_migration_file(wd, tag)[0] if mig == "T" else 0)
    kept = all(r["n"] == 1024 for r in runs.values())
    still = runs["zo0t"]["moved"] == 0 and runs["zo1t"]["moved"] == 0
    inside = runs["zo0t"]["out"] == 0 and runs["zo1t"]["out"] == 0
    dth = float(np.max(np.abs(np.sort(runs["zo1t"]["theta"]) - np.sort(runs["zo0t"]["theta"]))))
    same = dth < 1e-9
    o_ok = kept and still and inside and same
    ok = ok and o_ok
    print(f"--- migration with a full-turn z_offset: particles kept "
          f"{[r['n'] for r in runs.values()]}, moves {runs['zo0t']['moved']} and "
          f"{runs['zo1t']['moved']}, outside their window {runs['zo0t']['out']} and "
          f"{runs['zo1t']['out']}, theta against zero offset {dth:.2e} rad  "
          f"{'ok' if o_ok else 'FAIL'}")
    for tag, r in runs.items():
        record(f"migration with a full-turn z_offset: particles kept, {tag}", r["n"], 1024,
               "equal", r["n"] == 1024, why=OFFSET_KEPT)
    for tag in ("zo0t", "zo1t"):
        record(f"migration with a full-turn z_offset: moves, {tag}", runs[tag]["moved"], 0, "max",
               runs[tag]["moved"] == 0, why=OFFSET_MOVES)
        record(f"migration with a full-turn z_offset: outside their window, {tag}",
               runs[tag]["out"], 0, "max", runs[tag]["out"] == 0, why=OFFSET_OUTSIDE)
    record("migration with a full-turn z_offset: theta against zero offset", dth, 1e-9, "max", same,
           why="The value is the largest difference, in radians, between the sorted phases of the "
               "final dumps of the two runs with migration, at the offset of one turn and at no "
               "offset. An offset of a whole turn of the carrier must return the phases of the run "
               "without an offset.")

    print("migration checks:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
