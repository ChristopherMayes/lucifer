#!/usr/bin/env python3
"""
Self-referenced checks of the collective terms, the wakes and space charge.
The tiers against Genesis are in compare_fel.py. validation.md
(val-wakes-and-space-charge) records the levels.

1. Energy bookkeeping. A dark, quiet, cold beam (no seed, no shot noise, negligible
   energy spread) tracked with all wake kernels on has exactly one energy channel: the
   applied eloss per slice. At every consecutive record pair, d<E> must equal
   eloss(slice)*dz in eV to the print resolution of the diagnostic, 1e-6 of the largest
   kick plus 1e-7 m_e c^2. sigma_E must stay within 1e-8 m_e c^2, since the kick is
   uniform within a slice.

2. Stale-wake structure. With migration on and a large energy spread, the current
   profile changes, and the wake convolution must follow. <out_root>.wake.txt must hold
   more than one z-stamped eloss block, and the blocks must differ. The mutation that
   removes the recompute at a migration stride leaves one block and fails. The check
   parses the driver's record of recomputes rather than reimplementing the convolution.

3. A stride that only drops. A particle dropped off the window's end changes the
   current profile as a move does. A recompute keyed on moves alone would leave the
   wake computed from charge no longer there after a stride that drops charge and moves
   nothing. The case is built: a cold beam confined to the head slice by editing a dump,
   detuned so it slips out of the window and never into another slice. Its migration
   record must show drops and no moves. The wake record must hold one block per stride
   beyond the first block, and each must differ from the first.

4. The charge representation. One particle split into 16 colocated copies, and every
   particle split in two, must leave the physical diagnostics within 1e-12 of the
   unsplit run, with space charge on and off.

5. The long-range kernel at zero width. A slice left with one particle must give the
   three nearest slices the field of a point charge, q / (4 pi eps0 d^2), within 5e-2.

6. The short-range solve on a collapsed slice. With no radial scale the run is refused,
   and so are space_charge.nphi and space_charge.ngrid outside their domains. With a
   scale, a lone particle and a slice with no charge take nothing from the solve, and a
   colocated pair opens a spread with its mean held.

7. The description of the chamber wake. A stated contribution turns the wake on, and gives
   the rates of the same input with wake.on = T. A stated wake.on = F is kept, and with no
   contribution or with every one at zero there is no wake. A key that asks for a wake with
   no contribution stated is refused, and so is a wall, a gap or a roughness without its
   radius or its period.

Usage: check_collective.py --exe <lucifer> --workdir <dir>
The workdir must hold aramis_1seg.bmad and aramis.bmad. Exit 0 only if all pass.
"""

from __future__ import annotations

import argparse
import math
import shutil
import pathlib
import re
import subprocess
import sys
import tomllib

import h5py
import numpy as np

from checkrec import group, purpose, record
from lucifer.flat import to_toml as to_groups

M_ELECTRON = 0.51099895069e6
EPS0 = 8.8541878128e-12
SPACING = 3e-10   # the probe input file's slice spacing, n_wavelength * lambda0

BASE = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 512
  beam.bunch_charge = 2.401661485427e-14
  beam.z_distribution = "GRID"
  beam.z_min = -1.200000e-09
  beam.z_max = 1.200000e-09
  beam.sig_pz = {sig_pz}
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  seed_power = 0
  grid_n_pts = 64
  grid_half_width = 2e-4
  beamlet_size = 8
  shot_noise = F
  window_length = 2.4e-9
  n_wavelength = 3
  ran_seed = 555
  wake_on = T
  wake_radius = 2.5e-3
  wake_conductivity = 5.813e7
  wake_relaxation = 8.1e-6
  wake_gap = 0.5e-3
  wake_lgap = 0.015
  wake_hrough = 100e-9
  wake_lrough = 100e-6
  write_diag = T
{extra}&end
"""

PURPOSE = (
    "The section checks the collective terms of the averaged model, the chamber wake of `wake.on` "
    "and the space charge ([](#sec-wakes), [](#sec-spacecharge)), in runs that are compared with "
    "one another or with a closed form. No run of Genesis4 is involved, and the comparison of the "
    "two terms with Genesis4 is in the tiers ([](#val-levels-tiers)). The beam is a uniform beam "
    "of 8 slices of 3 wavelengths at 1 Å with the resistive-wall, geometric and roughness kernels "
    "on, and the beams of the later parts are its dump with one slice edited. The script is "
    "`tests/scripts/check_collective.py`.")

ENERGY_PURPOSE = (
    "A cold beam with no seed and no shot noise is tracked through one undulator. The wake is then "
    "the only term that changes the energy of a slice, and the change between two records is "
    "determined by the rate of energy loss that the run writes to `<out_root>.wake.txt`.")
WHY_BOOKKEEPING = (
    "The value is the largest difference, in electron volts and over the slices and the pairs of "
    "consecutive records, between the change of the mean energy of a slice and the product of its "
    "rate of energy loss with the distance between the two records. The bound is $10^{-6}$ of the "
    "largest such product plus $10^{-7}\\,m_ec^2$, which is the resolution to which the "
    "diagnostic file prints the energy.")
WHY_SPREAD = (
    "The value is the largest change, in electron volts and over the slices and the pairs of "
    "consecutive records, of the rms energy spread of a slice. The wake gives every particle of a "
    "slice the same kick, which displaces the mean and leaves the spread unchanged. The bound is "
    "$10^{-8}\\,m_ec^2$.")

STALE_PURPOSE = (
    "The wake is the convolution of its kernels with the current of the window, and the "
    "convolution must be evaluated again wherever slice migration changes that current. Each "
    "evaluation appends a block of rates of energy loss, with its position, to "
    "`<out_root>.wake.txt`, and the checks read that record. The run is of a beam with a large "
    "energy spread through the whole line with `run.migrate` on.")
DROP_PURPOSE = (
    "A particle that leaves the window changes the current as a move between slices does. A cold "
    "beam at one hundredth of the charge is confined to the head slice by an edit of its dump and "
    "is detuned by 0.6 percent, so that it leaves the window through its head within two "
    "undulators and enters no other slice. The checks read the record of the migration and the "
    "record of the wake of that run.")
WHY_BLOCKS = (
    "The value is the number of blocks in the record of the wake of the run with the large energy "
    "spread. A run that evaluated the convolution once would write one block.")
WHY_CHANGED = (
    "At least one later block of that record must differ from the first, so that the convolution "
    "is shown to have followed the current.")
WHY_DROP_ONLY = (
    "The value is the number of passes of the migration, in the run of the beam confined to the "
    "head slice, that dropped charge from the window and moved no particle to another slice. At "
    "least one such pass is required, since it is the state that the check is built to reach.")
WHY_DROP_MOVED = (
    "The value is the number of passes of the migration in that run that moved a particle to "
    "another slice, which must be zero for the run to test a pass that only drops charge.")
WHY_DROP_REFRESHED = (
    "The record of the wake of that run must hold one block for each pass of the migration beyond "
    "its first block, and each later block must differ from the first. A convolution that was "
    "evaluated again only after a move would leave the wake of the charge that has left the "
    "window.")

CHARGE_PURPOSE = (
    "A particle that is replaced by coincident copies whose charges sum to its own describes the "
    "same distribution of charge, so that every field of the beam and every kick on it must be "
    "unchanged. The short-range solve centers its radial grid and its azimuthal basis on the "
    "centroid of a slice. With a centroid that is not weighted by the charge, the division of one "
    "particle displaces that origin. A seeded beam is tracked through one undulator from its own "
    "dump, from the dump with its first particle divided into 16 copies, and from the dump with "
    "every particle divided into 2, with the space charge on (`space_charge.nz = 2`, "
    "`space_charge.nphi = 1`) and off. The division of every particle leaves an unweighted "
    "centroid in place and is the control, as is the run with the space charge off.")
WHY_CHARGE = (
    "The value is the largest difference from the run of the undivided dump, over the records and "
    "over eight columns of the diagnostic file, each relative to the largest magnitude of its "
    "column over that run. The columns are the power, the intensity on the axis, the bunching, "
    "the mean and the spread of the energy, the two beam sizes and the current. The effective "
    "number of macroparticles and the phase of the bunching are left out, since the first is "
    "changed by the division and the second is an angle that wraps.")

LONGRANGE_PURPOSE = (
    "The long-range term of the space charge takes from a source slice of transverse area $A$ at "
    "the boosted separation $d$ the kernel $(1 - |d|/\\sqrt{d^2 + A})/A$, whose limit as $A$ "
    "vanishes is $1/2d^2$, the field of a point charge. Slice migration reaches that limit when it "
    "leaves one particle in a slice. The first slice of the dump is reduced to one particle with "
    "the charge of the slice, and the run has no seed, no wake and no short-range solve, so that "
    "the mean energy of a slice changes through the long-range term alone.")
WHY_LONGRANGE = (
    "The value is the largest relative difference, over the three slices nearest the slice of one "
    "particle, between the change of the mean energy of a slice that is due to that particle and "
    "the work of the field of a point charge, $q/(4\\pi\\varepsilon_0 d^2)$, over the length of "
    "the run. Here $d$ is the separation of the slices multiplied by $\\gamma_z = \\gamma/\\sqrt{1 "
    "+ a_w^2}$. The contribution of the particle is the difference from the same run with the "
    "charge of that particle set to zero.")

REFUSED_PURPOSE = (
    "The grid of the short-range solve requires a radial scale. `space_charge.rmax` is a lower "
    "limit of it, and a slice whose charge is at one transverse point provides none. The field of "
    "such a slice has no limit as the grid contracts onto it, so that the solve is refused where "
    "it has no scale. The first slice of the dump is reduced to one particle at the centroid of "
    "the slice for the first check, and the other two are of the unedited dump.")
COLLAPSED_PURPOSE = (
    "With a radial scale stated, `space_charge.rmax = 250e-6`, the solve must act correctly on a "
    "slice whose charge is at one transverse point. The first slice of the dump is reduced to one "
    "particle, to two particles, or to four particles of zero charge, at the centroid of the "
    "slice and with its mean transverse momentum, and each particle keeps its own phase. The runs "
    "have no seed and no wake.")
WHY_NOSCALE = (
    "The run of the slice of one particle with `space_charge.rmax = 0` must end with a nonzero "
    "status and the message `NO RADIAL SCALE`.")
WHY_DOMAIN = (
    "A run with `space_charge.nphi = -1`, or with `space_charge.ngrid = 1`, must end with a "
    "nonzero status, and its output must contain the name of the key. The input reader refuses "
    "both from the bounds of the keys.")
WHY_NOFORCE = (
    "The values are the changes, in electron volts over one undulator, of the mean energy (`dE`) "
    "and of the rms energy spread (`dsigma`) of the reduced slice, each as the difference between "
    "the run with the solve on and the same run with `bmad.csr_and_space_charge_on` off. A single "
    "particle is subject to its own field alone, whose harmonic sum cancels, and a slice of no "
    "charge has no source, so that neither value may exceed $10^{-6}$ eV.")
WHY_PAIR_SPREAD = (
    "The value is the change of the rms energy spread of the slice of two particles, in electron "
    "volts and as the difference between the run with the solve on and the run with it off. Two "
    "particles at one transverse point and at different phases repel each other, so that a spread "
    "of at least $10^{-3}$ eV must appear.")
WHY_PAIR_MEAN = (
    "The value is the change of the mean energy of the slice of two particles, taken as the "
    "spread of the same slice is taken, and the bound is 0.05 of that spread. The force between "
    "the two particles is equal and opposite, so that the mean is displaced only through the "
    "change of their phases within the step. A force that was common to the two would displace "
    "the mean and open no spread.")

DESCRIPTION_PURPOSE = (
    "The table `[wake]` states the contributions to the wake, which are `loss`, the resistive wall "
    "by `conductivity` or `material`, `gap` and `hrough`, and the lengths `radius`, `lgap` and "
    "`lrough` that describe the chamber ([](#input-wake)). Setup turns the wake "
    "on where a contribution acts and refuses a description that lacks a length. The input is that "
    "of the cold beam without its table `[wake]`, with the keys of each row, and every run stops "
    "after the load (`run.load_only`). The checks read the resolved input file, the record of the "
    "wake and the messages.")
WHY_SWITCH = (
    "The input states the contribution with the lengths that it requires, and does not state "
    "`wake.on`. The resolved input file must state that the switch is on, and the rates of energy "
    "loss must be nonzero and equal in every digit to those of the same input with `wake.on = true`.")
WHY_LOSS_ALONE = (
    "The input states `wake.loss = -1000` alone. Each slice must have that rate in every digit, and "
    "no length of the chamber is required.")
WHY_KEPT_FALSE = (
    "The input states a contribution without its radius and `wake.on = false`. The run must end with "
    "status zero and without a record of the wake, and its resolved input file must state that the "
    "switch is off.")
WHY_ZERO = (
    "The input states `wake.on = true` and a gap of zero, as the first point of a scan of the gap "
    "does. The run must end with status zero and without a wake.")
WHY_NO_TABLE = (
    "The input has no table `[wake]`. The resolved input file must state that the switch is off, and "
    "the header of the printout must have no part `wake`, which that of a run with a wake has.")
WHY_RADIUS_KEPT = (
    "The input states a radius of 2.5 mm, or of 0.5 mm, with a copper wall. The resolved input file "
    "must state that radius, and the two rates of energy loss must differ.")
WHY_RESOLVED = (
    "The resolved input file of a run with the three wakes and no `wake.on` is run. The two runs must "
    "have the same values of every key of `[wake]` in their resolved input files and the same rates "
    "of energy loss in every digit.")
WHY_ASKED = (
    "The input states the one key named and no contribution. The run must end with a nonzero status "
    "and with a message that names the key and says that no contribution is stated.")
WHY_LENGTH = (
    "The input states the contribution without the length named. The run must end with a nonzero "
    "status and with a message that names the key of the length.")


def run(exe, wd, name, text):
    (wd / name).write_text(to_groups(text))
    r = subprocess.run([str(exe), name], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": "8", "PATH": "/usr/bin:/bin"})
    if r.returncode != 0:
        print(f"FAIL: {name} exited {r.returncode}:\n{r.stdout[-2000:]}")
        sys.exit(1)
    return r.stdout


def migration_events(fn):
    """[(s, moved, charge_dropped)] per migration event, the per-event rows only."""
    events = []
    for line in pathlib.Path(fn).read_text().splitlines():
        f = line.split()
        if not f or line.startswith("#") or f[0] in ("moved", "charge_dropped_total",
                                                       "worst_bunching_deviation"):
            continue
        events.append((float(f[0]), int(f[1]), float(f[2])))
    return events


def split_particles(src, dst, parts, which=None):
    """Copy a beam dump, replacing particles by colocated copies of divided charge.

    The copies sit at the same coordinates and their weights sum to the original's, so
    the beam is the same physical charge distribution described with more macroparticles.
    Every field the slice produces, and every kick it receives, must be unchanged.

    which = None splits every particle, which preserves an unweighted centroid as well as
    a weighted one and is the control. An index splits that particle alone, which moves an
    unweighted centroid and leaves the weighted one where it was.
    """
    shutil.copy(src, dst)
    with h5py.File(dst, "r+") as h5:
        g = h5["data/00001/particles/electron"]
        n = g["particlePatches/numParticles"][()]
        off = g["particlePatches/numParticlesOffset"][()]
        n_tot = int(n.sum())
        take = np.arange(n_tot)
        reps = np.ones(n_tot, dtype=int)
        reps[take if which is None else [which]] = parts
        idx = np.repeat(take, reps)
        names = []
        g.visititems(lambda nm, o: names.append(nm)
                     if isinstance(o, h5py.Dataset) and o.shape and o.shape[0] == n_tot
                     and not nm.startswith("particlePatches") else None)
        for nm in names:
            data, attrs = g[nm][...][idx], dict(g[nm].attrs)
            del g[nm]
            d = g.create_dataset(nm, data=data)
            for key, val in attrs.items():
                d.attrs[key] = val

        # The charge each copy carries. The loop above has already repeated a shaped
        # weight record. A constant one becomes shaped here, since the copies no longer
        # carry what the rest of the beam carries.
        w = g["weight"]
        if isinstance(w, h5py.Dataset) and w.shape:
            wv = w[...] / reps[idx]
            w[...] = wv
        else:
            wv = np.full(len(idx), float(np.ravel(w.attrs["value"])[0])) / reps[idx]
            attrs = {k: v for k, v in w.attrs.items() if k not in ("value", "shape")}
            del g["weight"]
            d = g.create_dataset("weight", data=wv)
            for k, v in attrs.items():
                d.attrs[k] = v

        for nm, o in list(g.items()):
            if "shape" in o.attrs and int(np.ravel(o.attrs["shape"])[0]) == n_tot:
                o.attrs["shape"] = np.array([len(idx)], dtype=o.attrs["shape"].dtype)
        g.attrs["numParticles"] = np.array([len(idx)], dtype=g.attrs["numParticles"].dtype)
        new_n = np.array([int(reps[off[k]:off[k] + n[k]].sum()) for k in range(len(n))])
        g["particlePatches/numParticles"][...] = new_n
        g["particlePatches/numParticlesOffset"][...] = np.concatenate(
            [[0], np.cumsum(new_n)[:-1]]).astype(off.dtype)
    return len(idx)


def collapse_slice(src, dst, islice, keep, zero_charge=False):
    """Copy a beam dump, leaving `keep` particles of one slice at one transverse point.

    The kept particles take the slice's centroid in x, y, px and py, so they stay at one
    point through the element rather than re-spreading from their own transverse momenta,
    and they keep their own z, so they sit at different ponderomotive phases. keep = 1 is
    the state migration leaves behind. The charge is preserved, or zeroed on request.
    """
    shutil.copy(src, dst)
    with h5py.File(dst, "r+") as h5:
        g = h5["data/00001/particles/electron"]
        n = g["particlePatches/numParticles"][()]
        off = g["particlePatches/numParticlesOffset"][()]
        a, b = int(off[islice]), int(off[islice] + n[islice])
        n_tot = int(n.sum())
        idx = np.concatenate([np.arange(0, a + keep), np.arange(b, n_tot)])
        names = []
        g.visititems(lambda nm, o: names.append(nm)
                     if isinstance(o, h5py.Dataset) and o.shape and o.shape[0] == n_tot
                     and not nm.startswith("particlePatches") else None)
        w = g["weight"]
        wv = (w[...] if (isinstance(w, h5py.Dataset) and w.shape)
              else np.full(n_tot, float(np.ravel(w.attrs["value"])[0])))
        w_slice = wv[a:b].sum()
        mid = {nm: float(g[nm][a:b].mean()) for nm in
               ("position/x", "position/y", "momentum/x", "momentum/y")}
        for nm in names:
            data, attrs = g[nm][...][idx], dict(g[nm].attrs)
            del g[nm]
            d = g.create_dataset(nm, data=data)
            for k, v in attrs.items():
                d.attrs[k] = v
        for nm, v in mid.items():
            d = g[nm]
            arr = d[...]
            arr[a:a + keep] = v            # one transverse point, one transverse momentum
            d[...] = arr
        w = g["weight"]
        if not (isinstance(w, h5py.Dataset) and w.shape):
            attrs = {k: v for k, v in w.attrs.items() if k not in ("value", "shape")}
            del g["weight"]
            d = g.create_dataset("weight", data=wv[idx])
            for k, v in attrs.items():
                d.attrs[k] = v
        g["weight"][a:a + keep] = 0.0 if zero_charge else w_slice / keep
        for nm, o in list(g.items()):
            if "shape" in o.attrs and int(np.ravel(o.attrs["shape"])[0]) == n_tot:
                o.attrs["shape"] = np.array([len(idx)], dtype=o.attrs["shape"].dtype)
        g.attrs["numParticles"] = np.array([len(idx)], dtype=g.attrs["numParticles"].dtype)
        new_n = n.copy()
        new_n[islice] = keep
        g["particlePatches/numParticles"][...] = new_n
        g["particlePatches/numParticlesOffset"][...] = np.concatenate(
            [[0], np.cumsum(new_n)[:-1]]).astype(off.dtype)


def narrow_slice(src, dst, islice, factor=None, singleton=False):
    """Copy a beam dump, narrowing one slice: its spread scaled, or one particle left.

    Scaling shrinks the transverse spread about the slice's own centroid and keeps every
    particle. singleton keeps one particle carrying the slice's whole charge, which is
    the state migration reaches by moving particles out one at a time and is a slice of
    exactly zero width for as long as it lasts. Either way the charge and its place are
    what they were, so the long-range kernel sees the same source with a smaller area.
    """
    shutil.copy(src, dst)
    with h5py.File(dst, "r+") as h5:
        g = h5["data/00001/particles/electron"]
        n = g["particlePatches/numParticles"][()]
        off = g["particlePatches/numParticlesOffset"][()]
        a, b = int(off[islice]), int(off[islice] + n[islice])
        if not singleton:
            for nm in ("position/x", "position/y"):
                d = g[nm]
                v = d[...]
                mid = v[a:b].mean()
                v[a:b] = mid + (v[a:b] - mid) * factor
                d[...] = v
            return
        n_tot = int(n.sum())
        keep = np.concatenate([np.arange(0, a + 1), np.arange(b, n_tot)])
        names = []
        g.visititems(lambda nm, o: names.append(nm)
                     if isinstance(o, h5py.Dataset) and o.shape and o.shape[0] == n_tot
                     and not nm.startswith("particlePatches") else None)
        w = g["weight"]
        wv = (w[...] if (isinstance(w, h5py.Dataset) and w.shape)
              else np.full(n_tot, float(np.ravel(w.attrs["value"])[0])))
        w_slice = wv[a:b].sum()
        for nm in names:
            data, attrs = g[nm][...][keep], dict(g[nm].attrs)
            del g[nm]
            d = g.create_dataset(nm, data=data)
            for k, v in attrs.items():
                d.attrs[k] = v
        w = g["weight"]
        if not (isinstance(w, h5py.Dataset) and w.shape):
            attrs = {k: v for k, v in w.attrs.items() if k not in ("value", "shape")}
            del g["weight"]
            d = g.create_dataset("weight", data=wv[keep])
            for k, v in attrs.items():
                d.attrs[k] = v
        g["weight"][a] = w_slice          # the kept particle carries the slice's charge
        for nm, o in list(g.items()):
            if "shape" in o.attrs and int(np.ravel(o.attrs["shape"])[0]) == n_tot:
                o.attrs["shape"] = np.array([len(keep)], dtype=o.attrs["shape"].dtype)
        g.attrs["numParticles"] = np.array([len(keep)], dtype=g.attrs["numParticles"].dtype)
        new_n = n.copy()
        new_n[islice] = 1
        g["particlePatches/numParticles"][...] = new_n
        g["particlePatches/numParticlesOffset"][...] = np.concatenate(
            [[0], np.cumsum(new_n)[:-1]]).astype(off.dtype)


def keep_one_patch(src, dst, k):
    """Copy a beam dump keeping the particles of patch k only (-1 is the last, the head).

    A dump is one particlePatch per slice, so a beam confined to one slice is the dump
    with the other patches emptied: every per-particle record cut to the patch's range,
    the constant records' shape and the species' numParticles set to the count kept, and
    the patch table rewritten with one patch full and the offsets at zero.
    """
    shutil.copy(src, dst)
    with h5py.File(dst, "r+") as h5:
        g = h5["data/00001/particles/electron"]
        n = g["particlePatches/numParticles"][()]
        off = g["particlePatches/numParticlesOffset"][()]
        k = k % len(n)
        n_tot, a, b = int(n.sum()), int(off[k]), int(off[k] + n[k])
        names = []
        g.visititems(lambda nm, o: names.append(nm)
                     if isinstance(o, h5py.Dataset) and o.shape and o.shape[0] == n_tot
                     and not nm.startswith("particlePatches") else None)
        for nm in names:
            data, attrs = g[nm][a:b], dict(g[nm].attrs)
            del g[nm]
            d = g.create_dataset(nm, data=data)
            for key, val in attrs.items():
                d.attrs[key] = val
        def cut_shape(nm, o):
            if "shape" in o.attrs and int(np.ravel(o.attrs["shape"])[0]) == n_tot:
                o.attrs["shape"] = np.array([b - a], dtype=o.attrs["shape"].dtype)
        g.visititems(cut_shape)
        g.attrs["numParticles"] = np.array([b - a], dtype=g.attrs["numParticles"].dtype)
        kept = np.zeros_like(n)
        kept[k] = b - a
        g["particlePatches/numParticles"][...] = kept
        g["particlePatches/numParticlesOffset"][...] = np.zeros_like(off)
    return b - a


def wake_blocks(fn):
    """[(z, eloss array)] per z-stamped block."""
    blocks, z, vals = [], None, []
    for line in pathlib.Path(fn).read_text().splitlines():
        m = re.match(r"# z =\s+(\S+)", line)
        if m:
            if z is not None:
                blocks.append((z, np.array(vals)))
            z, vals = float(m.group(1)), []
        elif line.strip() and not line.startswith("#"):
            vals.append(float(line.split()[1]))
    if z is not None:
        blocks.append((z, np.array(vals)))
    return blocks


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("--exe", required=True)
    p.add_argument("--workdir", required=True)
    a = p.parse_args()
    wd = pathlib.Path(a.workdir)
    exe = pathlib.Path(a.exe).resolve()
    ok = True
    purpose(PURPOSE)

    # 1. Energy bookkeeping on a cold dark beam, one segment.
    run(exe, wd, "colle.toml", BASE.format(lat="aramis_1seg.bmad", root="colle",
                                          sig_pz="8.804506566858e-8", extra=""))
    eloss = wake_blocks(wd / "colle.wake.txt")[0][1]
    d = np.loadtxt(wd / "colle.diag.txt")
    ns = int(d[:, 1].max())
    d = d.reshape(-1, ns, d.shape[1])
    # The diag's energy columns are Bmad-convention eV, so the bookkeeping identity
    # is d<E> = eloss*dz directly (eloss is eV/m).
    z, me, se = d[:, 0, 0], d[:, :, 6], d[:, :, 7]
    dz = np.diff(z)
    de_meas = np.diff(me, axis=0)
    de_exp = eloss[None, :] * dz[:, None]
    err = np.abs(de_meas - de_exp).max()
    scale = np.abs(de_exp).max()
    e_ok = err < 1e-6 * scale + 1e-7 * M_ELECTRON
    ok = ok and e_ok
    print(f"--- collective energy bookkeeping: max |d<E> - eloss*dz| = {err:.2e} eV"
          f" against kicks of {scale:.2e} eV  {'ok' if e_ok else 'FAIL'}")
    with group("energy", "The energy of a cold beam under the wake", ENERGY_PURPOSE):
        record("collective energy bookkeeping", err, 1e-6 * scale + 1e-7 * M_ELECTRON, "max", e_ok,
               why=WHY_BOOKKEEPING)
        s_dev = np.abs(np.diff(se, axis=0)).max()
        s_ok = s_dev < 1e-8 * M_ELECTRON
        ok = ok and s_ok
        print(f"--- collective sigma_energy invariance under uniform kicks: {s_dev:.2e} eV  "
              f"{'ok' if s_ok else 'FAIL'}")
        record("collective sigma_energy invariance under uniform kicks", s_dev, 1e-8 * M_ELECTRON,
               "max", s_ok, why=WHY_SPREAD)

    # 2. Stale-wake structure: heavy migration must force recomputes that change eloss.
    run(exe, wd, "collm.toml", BASE.format(lat="aramis.bmad", root="collm",
        sig_pz="5.282703940115e-3", extra="  migrate = T\n"))
    blocks = wake_blocks(wd / "collm.wake.txt")
    changed = len(blocks) > 1 and any(
        not np.array_equal(blocks[0][1], b[1]) for _, b in [(None, blk) for _, blk in blocks[1:]])
    m_ok = len(blocks) > 1 and changed
    ok = ok and m_ok
    print(f"--- stale-wake structure: {len(blocks)} eloss blocks under heavy migration, "
          f"changed = {changed}  {'ok' if m_ok else 'FAIL'}")

    # A verdict of several terms is recorded one term at a time, each with its own result.
    with group("stale-wake", "The wake under slice migration", STALE_PURPOSE):
        record("stale-wake structure: eloss blocks", len(blocks), 2, "min", len(blocks) > 1,
               why=WHY_BLOCKS)
        record("stale-wake structure: blocks changed", None, None, "bool", changed, why=WHY_CHANGED)

    # 3. A stride that only drops. The source run writes the initial state at the detuned
    # wavelength, the dump is cut to its head slice, and the cut beam is loaded back with
    # the field the source wrote. Two segments: the first stride moves nothing, the
    # second drops most of the slice off the head and moves nothing, and the rest of the
    # beam is still there for the final dump. A cold beam at a low charge, so the slip is
    # the detuning's alone and no gain spreads it into both directions.
    drop_extra = ("  write_initial = T\n  load_only = T\n")
    src = BASE.format(lat="aramis.bmad", root="colld_src", sig_pz="1e-8", extra=drop_extra)
    src = src.replace("lambda0 = 1e-10", "lambda0 = 1.006e-10").replace(
        "bunch_charge = 2.401661485427e-14", "bunch_charge = 2.401661485427e-16")
    run(exe, wd, "colld_src.toml", src)
    n_head = keep_one_patch(wd / "colld_src-initial.beam.h5", wd / "colld_head.beam.h5", -1)
    text = BASE.format(lat="aramis.bmad", root="colld", sig_pz="1e-8",
                       extra='  migrate = T\n  beam.file = "colld_head.beam.h5"\n'
                             '  field.file = "colld_src-initial.wf.h5"\n  load_mode = "keep"\n'
                             '  run.track_end = "UND##2"\n')
    text = text.replace("lambda0 = 1e-10", "lambda0 = 1.006e-10").replace(
        "bunch_charge = 2.401661485427e-14", "bunch_charge = 2.401661485427e-16")
    run(exe, wd, "colld.toml", text)
    events = migration_events(wd / "colld.migration.txt")
    drop_only = [e for e in events if e[1] == 0 and e[2] > 0]
    with_moves = [e for e in events if e[1] > 0]
    blocks_d = wake_blocks(wd / "colld.wake.txt")
    refreshed = len(blocks_d) == 1 + len(events) and all(
        not np.array_equal(blocks_d[0][1], b) for _, b in blocks_d[1:])
    d_ok = len(drop_only) >= 1 and not with_moves and refreshed
    ok = ok and d_ok
    print(f"--- drop-only stride: {n_head} particles in the head slice, {len(drop_only)} stride(s) "
          f"dropped and moved nothing, {len(with_moves)} moved; {len(blocks_d)} eloss blocks "
          f"for {len(events)} stride(s), refreshed = {refreshed}  {'ok' if d_ok else 'FAIL'}")
    with group("drop-only", "A pass of the migration that only drops charge", DROP_PURPOSE):
        record("drop-only stride: strides that dropped and moved nothing", len(drop_only), 1, "min",
               len(drop_only) >= 1, why=WHY_DROP_ONLY)
        record("drop-only stride: strides that moved", len(with_moves), 0, "max", not with_moves,
               why=WHY_DROP_MOVED)
        record("drop-only stride: eloss blocks refreshed", None, None, "bool", refreshed,
               why=WHY_DROP_REFRESHED)

    # 4. The charge representation. Replacing a particle by colocated copies whose
    # charges sum to the original's is the same physical beam described with more
    # macroparticles, so every field it makes and every kick it takes must be unchanged.
    # The short-range solve centers its radial bins and its azimuthal basis on the slice
    # centroid, which must be charge weighted, as every source term is. With an
    # unweighted centroid, splitting one particle moves the origin and changes the field
    # at every physical point. Splitting every particle equally leaves an unweighted mean
    # where it was and cannot tell the two apart. The check splits one particle and keeps
    # the all-particle case as the control.
    sc_lat = (wd / "collsc.bmad")
    sc_lat.write_text("call, file = aramis_1seg.bmad\nwiggler::*[SPACE_CHARGE_METHOD] = slice\n")
    sc_on = ("  bmad.csr_and_space_charge_on = T\n  space_charge.nz = 2\n"
             "  space_charge.nphi = 1\n  space_charge.rmax = 250e-6\n")
    # Seeded, since a dark run's field is the numerical floor and comparing two floors
    # says nothing about the solve that feeds them.
    seeded = BASE.replace("seed_power = 0", "seed_power = 1e4\n  seed_waist_size = 30e-6")
    src = seeded.format(lat="collsc.bmad", root="collsc_src", sig_pz="8.804506566858e-08",
                        extra="  write_initial = T\n  load_only = T\n")
    run(exe, wd, "collsc_src.toml", src)
    split_particles(wd / "collsc_src-initial.beam.h5", wd / "collsc_sel.beam.h5", 16, which=0)
    split_particles(wd / "collsc_src-initial.beam.h5", wd / "collsc_all.beam.h5", 2)
    load = ('  beam.file = "{f}"\n  field.file = "collsc_src-initial.wf.h5"\n'
            '  load_mode = "keep"\n')
    with group("charge", "The division of a particle into copies", CHARGE_PURPOSE):
        for tag, extra in (("on", sc_on), ("off", "")):
            base_run = f"collsc_{tag}"
            for name, f in (("ref", "collsc_src-initial.beam.h5"), ("sel", "collsc_sel.beam.h5"),
                            ("all", "collsc_all.beam.h5")):
                run(exe, wd, f"{base_run}_{name}.toml",
                    seeded.format(lat="collsc.bmad", root=f"{base_run}_{name}",
                                  sig_pz="8.804506566858e-08", extra=load.format(f=f) + extra))
            ref = np.loadtxt(wd / f"{base_run}_ref.diag.txt")
            # The physical columns: power, on-axis intensity, bunching, the energy moments,
            # the beam sizes and the current. n_eff counts macroparticles and is meant to
            # move, and the bunching phase is an angle that wraps, so a difference across the
            # wrap says nothing that the bunching magnitude beside it does not say better.
            cols = [2, 3, 4, 6, 7, 8, 9, 10]
            # Each column against its own range over the run, so a quantity that passes
            # through zero is not compared against zero.
            scale = np.maximum(np.abs(ref).max(axis=0), 1e-30)
            worst = {}
            for name in ("sel", "all"):
                d = np.loadtxt(wd / f"{base_run}_{name}.diag.txt")
                worst[name] = float(np.max(np.abs(d[:, cols] - ref[:, cols]) / scale[cols]))
            s_ok = worst["sel"] < 1e-12 and worst["all"] < 1e-12
            ok = ok and s_ok
            print(f"--- charge representation, space charge {tag}: one particle split 16 ways "
                  f"{worst['sel']:.2e}, every particle split {worst['all']:.2e} "
                  f"(tol 1e-12)  {'ok' if s_ok else 'FAIL'}")
            record(f"charge representation, space charge {tag}: one particle split 16 ways",
                   worst["sel"], 1e-12, "max", worst["sel"] < 1e-12, why=WHY_CHARGE)
            record(f"charge representation, space charge {tag}: every particle split",
                   worst["all"], 1e-12, "max", worst["all"] < 1e-12, why=WHY_CHARGE)

    # 5. The long-range kernel at a vanishing source width, against the closed form it
    # becomes there. A source slice contributes (1 - |d|/sqrt(d^2 + A)) / A with A its
    # transverse area and d the boosted separation. That has a finite limit as A goes to
    # zero, 1 / 2 d^2, which carries the whole kernel to q / (4 pi eps0 d^2), the field of
    # a point charge. Written with the subtraction, the form loses every digit once A is
    # small against d^2, and it divides by a zero A. A guard that puts a square metre of
    # area in place of a zero A makes the field of a slice whose charge sits at one
    # transverse point orders too small. Migration reaches that state by moving particles
    # out of a slice one at a time until one is left, which is the input file here.
    #
    # The input file isolates the term: dark, so no gain, the chamber wake off and the radial
    # solve off, so a slice's mean energy moves only by the long-range term's work. The
    # source's own contribution is isolated by differencing against the same beam with
    # that slice's charge set to zero, which leaves every other source where it was.
    lr_only = ("  bmad.csr_and_space_charge_on = T\n  space_charge.nz = 0\n"
               "  space_charge.longrange = T\n  space_charge.rmax = 250e-6\n")
    dark = BASE.replace("wake_on = T", "wake_on = F")
    narrow_slice(wd / "collsc_src-initial.beam.h5", wd / "colllr_one.beam.h5", 0, singleton=True)
    narrow_slice(wd / "collsc_src-initial.beam.h5", wd / "colllr_nq.beam.h5", 0, singleton=True)
    with h5py.File(wd / "colllr_one.beam.h5") as h5:
        g = h5["data/00001/particles/electron"]
        q_one = float(g["weight"][int(g["particlePatches/numParticlesOffset"][()][0])])
    with h5py.File(wd / "colllr_nq.beam.h5", "r+") as h5:
        g = h5["data/00001/particles/electron"]
        g["weight"][int(g["particlePatches/numParticlesOffset"][()][0])] = 0.0
    got = {}
    for tag in ("one", "nq"):
        run(exe, wd, f"colllr_{tag}.toml",
            dark.format(lat="collsc.bmad", root=f"colllr_{tag}", sig_pz="8.804506566858e-08",
                        extra=load.format(f=f"colllr_{tag}.beam.h5") + lr_only))
        d = np.loadtxt(wd / f"colllr_{tag}.diag.txt")
        ns = int(d[:, 1].max())
        d = d.reshape(-1, ns, d.shape[1])
        got[tag] = (d[-1, :, 6] - d[0, :, 6], float(d[-1, 0, 0] - d[0, 0, 0]))
    dE, length = got["one"][0] - got["nq"][0], got["one"][1]
    # aw of the probe's wiggler, and the boost the kernel carries.
    gamma_z = 11357.82 / math.sqrt(1 + 0.84853**2)
    worst = 0.0
    for i in range(1, 4):                      # the three nearest, where the term dominates
        d_sep = i * SPACING * gamma_z
        want = q_one / (4 * math.pi * EPS0 * d_sep**2) * length
        worst = max(worst, abs(abs(dE[i]) / want - 1))
    p_ok = worst < 5e-2
    ok = ok and p_ok
    print(f"--- long-range kernel at zero width: a slice migration left one particle in, "
          f"its field on the three nearest slices against q / 4 pi eps0 d^2, worst "
          f"{worst:.2e} (tol 5e-2)  {'ok' if p_ok else 'FAIL'}")
    with group("long-range", "The long-range term for a slice of one particle", LONGRANGE_PURPOSE):
        record("long-range kernel at zero width", worst, 5e-2, "max", p_ok, why=WHY_LONGRANGE)

    # 6. What the short-range solve does with the states a run can reach. Its grid needs a
    # radial scale, and a slice whose charge sits at one transverse point offers none. The
    # cell volumes go as the cell width squared, so the field has no limit there. That is
    # not a zero. Particles at one transverse point and different ponderomotive phases
    # push each other, and only a lone particle feels nothing, its own harmonic sum
    # cancelling. So the solve refuses where it has no scale. Where it has one, it must
    # give the lone particle nothing and the pair their mutual push.
    sr_only = ("  bmad.csr_and_space_charge_on = T\n  space_charge.nz = 2\n"
               "  space_charge.nphi = 1\n")
    dark = BASE.replace("wake_on = T", "wake_on = F")

    def sc_run(root, beam_file, extra, expect_fail=False):
        text = dark.format(lat="collsc.bmad", root=root, sig_pz="8.804506566858e-08",
                           extra=load.format(f=beam_file) + sr_only + extra)
        (wd / f"{root}.toml").write_text(to_groups(text))
        r = subprocess.run([str(exe), f"{root}.toml"], cwd=wd, capture_output=True, text=True,
                           env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        if expect_fail:
            return r
        if r.returncode != 0:
            print(f"FAIL: {root} exited {r.returncode}:\n{r.stdout[-1500:]}")
            sys.exit(1)
        d = np.loadtxt(wd / f"{root}.diag.txt")
        ns = int(d[:, 1].max())
        return d.reshape(-1, ns, d.shape[1])

    collapse_slice(wd / "collsc_src-initial.beam.h5", wd / "collpc_one.beam.h5", 0, 1)
    collapse_slice(wd / "collsc_src-initial.beam.h5", wd / "collpc_two.beam.h5", 0, 2)
    collapse_slice(wd / "collsc_src-initial.beam.h5", wd / "collpc_nq.beam.h5", 0, 4,
                   zero_charge=True)

    # No radial scale to work from, and the solve says so rather than crashing or
    # returning a zero. The same beam with a scale stated runs.
    with group("refusals", "The solves that are refused", REFUSED_PURPOSE):
        r = sc_run("collpc_r0", "collpc_one.beam.h5", "  space_charge.rmax = 0\n", expect_fail=True)
        refused = r.returncode != 0 and "NO RADIAL SCALE" in (r.stdout + r.stderr)
        r_ok = refused
        print(f"--- short-range with no radial scale: refused (exit {r.returncode})  "
              f"{'ok' if r_ok else 'FAIL'}")
        record("short-range with no radial scale: refused", None, None, "bool", refused,
               why=WHY_NOSCALE)

        # The configuration domains, refused where they are stated.
        for tag, extra, phrase in (
                ("collpc_nphi", "  space_charge.rmax = 250e-6\n  space_charge.nphi = -1\n",
                 "NPHI"),
                ("collpc_ngrid", "  space_charge.rmax = 250e-6\n  space_charge.ngrid = 1\n",
                 "NGRID")):
            r = sc_run(tag, "collsc_src-initial.beam.h5", extra, expect_fail=True)
            # Both are refused by the input reader, from the schema's bounds. Setup has the same
            # refusals for a program that fills the structures in code.
            got = r.returncode != 0 and phrase in (r.stdout + r.stderr).upper()
            r_ok = r_ok and got
            print(f"--- {phrase.lower()} outside its domain: refused  "
                  f"{'ok' if got else 'FAIL'}")
            record(f"{phrase.lower()} outside its domain: refused", None, None, "bool",
                   got, why=WHY_DOMAIN)

    # Each case against itself with the solve off, so what is compared is this term's own
    # work and not the radiation the dark beam exchanges with its field either way.
    scale = "  space_charge.rmax = 250e-6\n"
    got = {}
    for tag, bf in (("one", "collpc_one.beam.h5"), ("two", "collpc_two.beam.h5"),
                    ("nq", "collpc_nq.beam.h5")):
        on = sc_run(f"collpc_{tag}", bf, scale)
        off = sc_run(f"collpc_{tag}f", bf,
                     scale + "  bmad.csr_and_space_charge_on = F\n")
        got[tag] = (float((on[-1, 0, 6] - on[0, 0, 6]) - (off[-1, 0, 6] - off[0, 0, 6])),
                    float((on[-1, 0, 7] - on[0, 0, 7]) - (off[-1, 0, 7] - off[0, 0, 7])))
    # The collapsed slice is slice 1. A lone particle feels its own field and nothing
    # else, and its harmonic sum cancels exactly. A slice with no charge has no source at
    # all. Neither moves in energy. Two colocated particles at different phases push each
    # other, equally and oppositely, so their mean holds while their spread opens.
    d_one, s_one = abs(got["one"][0]), abs(got["one"][1])
    d_nq, s_nq = abs(got["nq"][0]), abs(got["nq"][1])
    d_two, s_two = abs(got["two"][0]), abs(got["two"][1])
    # The pair's mean is not exactly still. The two exchange energy, which moves their
    # phases apart, so the push stops being exactly equal and opposite within the step.
    # The mean moves by a percent of the spread the pair opens, checked at 5e-2, which
    # says the force is mutual and not common (validation.md, val-wakes-and-space-charge).
    c_ok = (d_one < 1e-6 and s_one < 1e-6 and d_nq < 1e-6 and s_nq < 1e-6
            and s_two > 1e-3 and d_two < 5e-2 * s_two)
    ok = ok and r_ok and c_ok
    print(f"--- a collapsed slice on a grid with a scale, the solve's own work: lone "
          f"particle dE {d_one:.1e} eV and dsigma {s_one:.1e} eV, zero-charge slice dE "
          f"{d_nq:.1e} eV, colocated pair dsigma {s_two:.3e} eV against its mean "
          f"{d_two:.1e} eV  {'ok' if c_ok else 'FAIL'}")
    with group("collapsed", "The short-range solve on a slice at one transverse point",
               COLLAPSED_PURPOSE):
        record("a collapsed slice on a grid with a scale: lone particle dE", d_one, 1e-6, "max",
               d_one < 1e-6, why=WHY_NOFORCE)
        record("a collapsed slice on a grid with a scale: lone particle dsigma", s_one, 1e-6, "max",
               s_one < 1e-6, why=WHY_NOFORCE)
        record("a collapsed slice on a grid with a scale: zero-charge slice dE", d_nq, 1e-6, "max",
               d_nq < 1e-6, why=WHY_NOFORCE)
        record("a collapsed slice on a grid with a scale: zero-charge slice dsigma", s_nq, 1e-6,
               "max", s_nq < 1e-6, why=WHY_NOFORCE)
        record("a collapsed slice on a grid with a scale: colocated pair dsigma", s_two, 1e-3,
               "min", s_two > 1e-3, why=WHY_PAIR_SPREAD)
        record("a collapsed slice on a grid with a scale: colocated pair dE against its dsigma",
               d_two, 5e-2 * s_two, "max", d_two < 5e-2 * s_two, why=WHY_PAIR_MEAN)

    # 7. The description of the chamber wake. Each run stops after the load, and the table
    # [wake] of BASE is taken out so that a run has the keys of its own row alone.
    bare = re.sub(r"  wake_\w+ = .*\n", "", BASE)

    def described(root, keys, expect_fail=False):
        """One load with the keys of [wake] in keys: its output, its resolved [wake], its rates."""
        text = bare.format(lat="aramis_1seg.bmad", root=root, sig_pz="8.804506566858e-8",
                           extra="  load_only = T\n" + "".join(f"  wake.{k}\n" for k in keys))
        (wd / f"{root}.toml").write_text(to_groups(text))
        return loaded(root, f"{root}.toml", expect_fail)

    def loaded(root, name, expect_fail=False):
        rates, out = wd / f"{root}.wake.txt", wd / f"{root}.resolved.toml"
        rates.unlink(missing_ok=True)
        out.unlink(missing_ok=True)
        r = subprocess.run([str(exe), name], cwd=wd, capture_output=True, text=True,
                           env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        if expect_fail:
            return r
        wake = tomllib.loads(out.read_text())["wake"] if r.returncode == 0 else {}
        return r, wake, rates.read_text() if rates.exists() else ""

    def rates_of(text):
        return np.array([float(line.split()[1]) for line in text.splitlines()
                         if line.strip() and not line.startswith("#")])

    def held(name, good, why, note=""):
        nonlocal ok
        ok = ok and good
        print(f"--- {name}: {note} {'ok' if good else 'FAIL'}")
        record(name, None, None, "bool", good, why=why)

    wall, gap, rough = ['material = "CU"'], ["gap = 0.5e-3"], ["hrough = 100e-9"]
    radius, lgap, lrough = ["radius = 0.5e-3"], ["lgap = 0.015"], ["lrough = 100e-6"]
    with group("description", "The description of the chamber wake", DESCRIPTION_PURPOSE):
        for tag, keys in (("material", wall + radius),
                          ("conductivity", ["conductivity = 5.813e7"] + radius),
                          ("gap", gap + lgap + radius), ("hrough", rough + lrough + radius),
                          ("loss", ["loss = -1000.0"])):
            _, wake, rates = described(f"collw_{tag}", keys)
            _, _, stated = described(f"collw_{tag}_on", ["on = T"] + keys)
            good = bool(wake.get("on")) and rates != "" and rates == stated and np.any(rates_of(rates))
            held(f"a stated wake.{tag} turns the chamber wake on", good, WHY_SWITCH)
        v = rates_of(rates)
        held("wake.loss alone requires no length of the chamber", len(v) > 0 and np.all(v == -1000),
             WHY_LOSS_ALONE)

        r, wake, rates = described("collw_off", ["on = F"] + wall)
        held("a stated wake.on = false is kept with a contribution",
             r.returncode == 0 and wake["on"] is False and rates == "", WHY_KEPT_FALSE)
        r, wake, rates = described("collw_zero", ["on = T", "gap = 0"])
        held("a contribution stated as zero runs without a wake",
             r.returncode == 0 and wake["on"] is False and rates == "", WHY_ZERO)
        shown, whole, rates_whole = described("collw_all", wall + gap + rough + radius + lgap + lrough)
        r, wake, rates = described("collw_none", [])
        held("an input without [wake] has no wake and prints none",
             r.returncode == 0 and wake["on"] is False and rates == ""
             and "-- wake --" not in r.stdout and "-- wake --" in shown.stdout, WHY_NO_TABLE)
        _, wide, rates_wide = described("collw_wide", wall + ["radius = 2.5e-3"])
        _, narrow, rates_narrow = described("collw_narrow", wall + radius)
        held("a stated wake.radius is kept", wide.get("radius") == 2.5e-3
             and narrow.get("radius") == 0.5e-3 and rates_wide != rates_narrow, WHY_RADIUS_KEPT)

        shutil.copy(wd / "collw_all.resolved.toml", wd / "collw_again.toml")
        _, again, rates_again = loaded("collw_all", "collw_again.toml")
        held("the resolved input file gives the same chamber wake",
             rates_whole != "" and whole == again and rates_whole == rates_again, WHY_RESOLVED)

        for key, keys in (("on", ["on = T"]), ("radius", radius), ("relaxation", ["relaxation = 8.1e-6"]),
                          ("roundpipe", ["roundpipe = F"]), ("lgap", lgap), ("lrough", lrough),
                          ("write_kernels", ['write_kernels = "kern.txt"'])):
            r = described(f"collw_ask_{key}", keys, expect_fail=True)
            held(f"wake.{key} without a contribution is refused",
                 r.returncode != 0 and f"WAKE.{key.upper()} IS STATED WITHOUT A CONTRIBUTION" in r.stdout,
                 WHY_ASKED, note=f"(exit {r.returncode})")
        for what, keys, text in (
                ("a resistive wall without wake.radius", wall, "A RESISTIVE WALL AND NO WAKE.RADIUS"),
                ("a gap without wake.radius", gap + lgap, "A GAP AND NO WAKE.RADIUS"),
                ("a roughness without wake.radius", rough + lrough, "A ROUGHNESS AND NO WAKE.RADIUS"),
                ("wake.gap without wake.lgap", gap + radius, "WAKE.GAP IS STATED WITHOUT WAKE.LGAP"),
                ("wake.hrough without wake.lrough", rough + radius,
                 "WAKE.HROUGH IS STATED WITHOUT WAKE.LROUGH")):
            r = described("collw_length", keys, expect_fail=True)
            held(f"{what} is refused", r.returncode != 0 and text in r.stdout, WHY_LENGTH,
                 note=f"(exit {r.returncode})")

    print("collective checks:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
