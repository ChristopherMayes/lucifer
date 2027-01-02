#!/usr/bin/env python3
"""
Distribution-import checks: the resampler from a bunch_struct into FEL slices,
transcribed from Genesis's SDDSBeam.cpp and checked along the RNG boundary.

The driver generates a bunch from Bmad's beam_init_struct. The bunch is a Gaussian test
bunch of nm scale, sized to what the FEL time window can afford rather than to a
physical accelerator bunch. The driver writes the bunch as a Genesis DISTRIBUTION file
with its arrival times, so both codes bin the identical particle set identically. Lucifer
imports the file through the transcribed resampler, and Genesis imports the same file
through &importdistribution. Then:

exact, with no RNG, at a tolerance of roundoff except where stated:
  current   The per-slice current profile, Lucifer's against Genesis's beam dump.
            Window membership and the weighted sum contain no random numbers.
  time      The times of the distribution file are those of the openPMD file that Bmad writes
            for the same bunch.
  direction A bunch with a current that rises from head to tail, which openPMD-beamphysics
            writes in both formats, has the same current profile in Lucifer, from the
            openPMD file, and in Genesis, from the distribution file.
  moments   The generated bunch carries the specified emittance, within 10 percent.
            The matched generation comes from init_beam_distribution and the lattice
            Twiss, and the import has no match transform.
  split     Coincident w/3 + 2w/3 copies of every bunch particle before the import
            leave the moments unchanged, unweighted over the coincident copies. The
            current profile, a weighted sum, is unchanged too.
  openPMD   The same bunch written by hdf5_write_beam and read back through
            beam.position_file reproduces the moments and the current profile.
  refusal   A bunch with zero total charge is refused.
  threads   The same seed at 1 and 8 threads gives byte-identical diag output, since
            the import runs serially before tracking.
  quiet     The quiet-loaded current of the same Gaussian description matches the
            analytic Gaussian profile.

statistical, through the resampling and loading RNG:
  twiss     The per-slice Twiss and emittance of the imported dump, averaged over the
            central slices, must recover the lattice Twiss and the beam_init emittance
            within 5 percent in beta and emittance and 10 percent in alpha.
  startup   Dark-start SASE power after one segment, Lucifer's against Genesis's, each
            code resampling with its own RNG from the same file. The mean over seeds
            and slices must hold |ln ratio| < 0.30, the check of check_sase_startup.
  cross     The imported current matches the analytic Gaussian, in rms over the live
            slices.

Usage: check_import.py --exe <lucifer> --genesis <genesis4> --workdir <dir> [--seeds N]
The workdir must hold Aramis-1seg.lat and aramis_1seg.bmad. Exit 0 on pass.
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

import bunchfile
import lucifer.beam as beamio
from checkrec import purpose, record
from lucifer.flat import to_toml as to_groups

import pool

# The test bunch is Gaussian, with a peak current of about 3 kA at sigma_z = 1.2 nm and a
# charge of 30.1 fC, at the Benchmark1-SASE energy and emittance. The window is 24 slices
# of 3 wavelengths.
LAMBDA0 = 1e-10
SAMPLE = 3
SPACING = SAMPLE * LAMBDA0
NSLICE = 24
SLEN = NSLICE * SAMPLE * LAMBDA0
GAMMA0 = 11357.82
NORM_EMIT = 4e-7
SIG_PZ = 1 / GAMMA0            # gen_delgam = 1 in fractional momentum
# The lattices carry the matched FODO Twiss in their beginning statements, and
# init_beam_distribution generates matched bunches from them. The import has no match
# transform, since a Bmad lattice is the optics specification.
LATTICE_TWISS = dict(betax=8.53711, alphax=-0.703306, betay=17.3899, alphay=1.40348)
# The bunch whose current rises linearly from zero at the head to 3 kA at the tail: its length
# [m], its charge [C] and its number of particles.
RAMP_LENGTH = 6e-9
RAMP_CHARGE = 3.0e-14
RAMP_PARTICLES = 50000

PURPOSE = (
    "The section checks the resampler of a bunch into the slices of the window, `fel_import_mod`, "
    "which follows the `importdistribution` of Genesis4 ([](#sec-import)). The bunch is a Gaussian of "
    "50,000 particles with an rms length of 1.2 nm and a charge of 30.1 fC, which "
    "`init_beam_distribution` generates, and the window is 24 slices of 3 wavelengths at 0.1 nm with a "
    "sampling window of 0.01 of the length of the bunch. Lucifer writes the bunch as a distribution "
    "file of Genesis4, so that both programs import the same particles. One row takes a second bunch "
    "from openPMD-beamphysics, which writes it in the format of each program. The rows that no random number "
    "enters are held to rounding, and the rows that pass through the random numbers of the resampler "
    "and of the load are statistical. The script is `tests/scripts/check_import.py`.")

EMITTANCE = (
    "The value is the normalized rms emittance of the generated bunch in one transverse plane, in m, "
    "from `<out_root>.import.txt`. It is held within 10% of the emittance of the description, 0.4 µm. "
    "The resampler applies no matching transform, so that the row holds the bunch to its description "
    "before it is resampled.")
SPLIT = (
    "The value is the largest relative difference, in the moments of the bunch or in the currents of "
    "the slices as the row names, between the import of the bunch and the import with "
    "`beam.resample_split_weights`, which replaces every particle by two coincident copies of one "
    "third and of two thirds of its weight. The moments are taken over the coordinates, which the "
    "copies share, and the current is a sum of weights, so that neither changes and the bound is a "
    "floor of rounding.")
ROUND_TRIP = (
    "The value is the largest relative difference, in the moments of the bunch or in the currents of "
    "the slices as the row names, between the import of the generated bunch and the import of the same "
    "bunch after `hdf5_write_beam` has written it as an openPMD file, `beam.write_openpmd_file`, and "
    "`beam.position_file` has read it. The two are the routes by which a bunch reaches the resampler, "
    "and the bound is the precision of the file.")
TIMES = (
    "The value is the largest difference between the arrival times of the particles in the "
    "distribution file, `beam.write_genesis_dist`, and in the openPMD file that `hdf5_write_beam` writes "
    "for the same bunch, each relative to its mean, over the length of the bunch. Genesis4 reads the "
    "arrival time from the file, and a file of the opposite sign gives a value of one or more.")
DIRECTION = (
    "The value is the largest difference between the currents of the slices, relative to the peak "
    "current, for a bunch whose current rises linearly from zero at the head to 3 kA at the tail over 6 nm. "
    "openPMD-beamphysics writes the bunch as an openPMD file, which Lucifer imports, and as a "
    "distribution file, which Genesis4 imports, so that the order of the slices is compared with no "
    "file of Lucifer between the two. No random number enters, and the bound is a floor of rounding. An "
    "import in the reversed direction gives a value near one.")
TWISS = (
    "The value is the magnitude of the mean relative error of the quantity that the row names, "
    "$\\beta$, $\\alpha$ or the normalized emittance, in the dump of the imported beam, over both "
    "transverse planes and over the slices whose current exceeds one half of the peak current. The "
    "reference is the Twiss parameters at the start of the lattice and the emittance of the "
    "description. A slice has 256 beamlets with independent transverse coordinates, so that a quantity "
    "of one slice has a statistical error of about $1/\\sqrt{256}$, 6%. The mean over the slices is "
    "held, since the largest error among the slices would test the extreme of a sample.")

NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "aramis_1seg.bmad"
  out_root = "{root}"
  source_filter = F
  lambda0 = {lambda0}
  n_wavelength = {sample}
  beam.resample.n_particle_per_slice = 2048
  beam.resample.beamlet_size = 8
  shot_noise = T
  shot_noise_method = "first_order"
  beam.beamlet_min_electrons = 0
  ran_seed = {seed}
  seed_power = 0
  grid_n_pts = 256
  grid_half_width = 2e-4
{source}  beam.resample.n_slice = {nslice}
  beam.resample.slice_width = 0.01
  write_diag = T
{extra}&end
"""

GENESIS_WRITE_INPUT = """&setup
rootname={root}
lattice=Aramis-1seg.lat
beamline=SEG1
lambda0={lambda0}
gamma0={gamma0}
delz=0.045
shotnoise=1
npart = 2048
nbins = 8
&end

&time
slen = {slen}
sample = {sample}
&end

&importdistribution
file = {dist}
slicewidth = 0.01
{extra}&end

&write
beam = {root}-imp
&end
"""

GENESIS_TRACK_INPUT = """&setup
rootname={root}
lattice=Aramis-1seg.lat
beamline=SEG1
lambda0={lambda0}
gamma0={gamma0}
delz=0.045
shotnoise=1
npart = 2048
nbins = 8
beam_global_stat = true
field_global_stat = true
&end

&time
slen = {slen}
sample = {sample}
&end

&importdistribution
file = {dist}
slicewidth = 0.01
&end

&field
power=0
dgrid=2.000000e-04
ngrid=256
&end

&track
fft_fieldsolver = true
&end
"""


def run(cmd, log, env=None):
    with open(log, "w") as fh:
        r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env)
    if r.returncode != 0:
        print(f"FAIL: command exited {r.returncode}: {' '.join(str(c) for c in cmd)}")
        print(pathlib.Path(log).read_text()[-2000:])
        sys.exit(1)


BEAM_INIT_SOURCE = """  beam.resample.use_beam_init = T
  beam.n_particle = 50000
  beam.a_norm_emit = {emit}
  beam.b_norm_emit = {emit}
  beam.sig_z = 1.2e-9
  beam.sig_pz = {sig_pz}
  beam.bunch_charge = 3.01e-14
""".format(emit=NORM_EMIT, sig_pz=SIG_PZ)


def write_nml(path, root, seed, extra="", source=BEAM_INIT_SOURCE):
    path.write_text(to_groups(NML.format(root=root, seed=seed, lambda0=LAMBDA0,
                              sample=SAMPLE, nslice=NSLICE, source=source, extra=extra)))


def write_ramp(openpmd, dist):
    """A bunch whose current rises from head to tail, in both formats, by openPMD-beamphysics."""
    from beamphysics import ParticleGroup
    from beamphysics.interfaces.genesis import write_genesis4_distribution

    rng = np.random.default_rng(1)
    p0 = beamio.M_ELECTRON * math.sqrt(GAMMA0**2 - 1)
    n = RAMP_PARTICLES
    x, y, px, py, d = (s * rng.standard_normal(n) for s in (2e-5, 2e-5, 1e-6, 1e-6, SIG_PZ))
    p = ParticleGroup(data=dict(x=x, y=y, z=np.zeros(n), px=px * p0, py=py * p0, pz=p0 * (1 + d),
                                t=RAMP_LENGTH * np.sqrt(rng.random(n)) / beamio.C_LIGHT,
                                weight=np.full(n, RAMP_CHARGE / n), status=np.ones(n, int),
                                species="electron"))
    p.write(str(openpmd))
    write_genesis4_distribution(p, str(dist))


def read_import_file(wd, root):
    """The RNG-free quantities the exact checks read, the analysis moments and the
    per-slice current profile, from <out_root>.import.txt. Program stdout is for people
    to read and is not parsed (docs/printout.md)."""
    path = pathlib.Path(wd) / (root + ".import.txt")
    moments = None
    currents = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        if line.startswith("moments"):
            moments = np.array([float(v) for v in line.split()[1:]])
        elif line.startswith("current "):
            currents.append(float(line.split()[2]))
    if moments is None:
        raise RuntimeError(f"no moments row in {path}")
    return moments, np.array(currents)


# Both formats appear here. The tracker's dumps are openPMD, Genesis's are its own, and
# beamio reads either. beamio is told the window, which an openPMD dump does not carry and
# a Genesis dump states. For a Genesis file the arguments check what the input file asked for.


def load_dump_currents(fn):
    """Per-slice current [A] of a particle dump, either format."""
    return np.array([sl["current"] for sl in beamio.read_slices(fn, LAMBDA0, SPACING)])


def load_dump_slices(fn):
    """Per-slice particle arrays and per-slice current of a particle dump, either format."""
    slices = beamio.read_slices(fn, LAMBDA0, SPACING)
    return ([{k: sl[k] for k in ("gamma", "x", "y", "px", "py")} for sl in slices],
            np.array([sl["current"] for sl in slices]))


def final_powers(diag, nslice):
    d = np.loadtxt(diag)
    d = d.reshape(-1, nslice, d.shape[1])
    return d[-1, :, 2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--genesis", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--seeds", type=int, default=4)
    args = ap.parse_args()
    w = pathlib.Path(args.workdir)
    import os
    env1 = dict(os.environ, OMP_NUM_THREADS="1", FI_PROVIDER="tcp")
    env8 = dict(os.environ, OMP_NUM_THREADS="8", FI_PROVIDER="tcp")

    ok = True
    purpose(PURPOSE)

    # ---- The RNG-free runs: generate, write the shared file, import, dump and stop.
    write_nml(w/"imp_ref.toml", "impref", 1000,
              extra='  write_genesis_dist = "impdist.h5"\n'
                    '  write_openpmd_file = "impopmd.h5"\n  load_only = T\n')
    run([args.exe, "imp_ref.toml"], w/"imp_ref.log", env=env1)
    mom_ref, cur_ref = read_import_file(w, "impref")

    # moments: init_beam_distribution generates the bunch matched to the lattice Twiss.
    # The whole-bunch moments must carry the specified emittance, within 10 percent.
    ex, ey = mom_ref[5], mom_ref[6]
    print(f"bunch moments: normalized emittance ex = {ex:.6e}, ey = {ey:.6e} (spec {NORM_EMIT:.1e})")

    # A verdict of several terms is recorded one term at a time, each with its own result.
    record("bunch moments: normalized emittance ex", ex, [0.9*NORM_EMIT, 1.1*NORM_EMIT], "range",
           0.9*NORM_EMIT < ex < 1.1*NORM_EMIT, why=EMITTANCE)
    record("bunch moments: normalized emittance ey", ey, [0.9*NORM_EMIT, 1.1*NORM_EMIT], "range",
           0.9*NORM_EMIT < ey < 1.1*NORM_EMIT, why=EMITTANCE)
    if not (0.9*NORM_EMIT < ex < 1.1*NORM_EMIT and 0.9*NORM_EMIT < ey < 1.1*NORM_EMIT):
        print("FAIL: generated bunch does not carry the specified emittance")
        ok = False

    # current: Lucifer's import against Genesis's import of the same file, to roundoff.
    (w/"imp_gen_write.in").write_text(GENESIS_WRITE_INPUT.format(
        root="impgw", dist="impdist.h5", lambda0=LAMBDA0, gamma0=GAMMA0,
        slen=SLEN, sample=SAMPLE, extra=""))
    run([args.genesis, "imp_gen_write.in"], w/"imp_gen_write.log", env=env1)
    cur_gen = load_dump_currents(w/"impgw-imp.par.h5")
    cur_ours = load_dump_currents(w/"impref-initial.beam.h5")
    record("current exactness: slice count", len(cur_ours), len(cur_gen), "equal",
           len(cur_gen) == len(cur_ours),
           why="The value is the number of slices in the dump of the beam that Lucifer loads from the "
               "bunch, and the bound is the number in the dump of Genesis4 after its "
               "`importdistribution` of the same file.")
    if len(cur_gen) != len(cur_ours):
        print(f"FAIL: slice counts differ (ours {len(cur_ours)}, genesis {len(cur_gen)})")
        ok = False
    else:
        scale = max(cur_gen.max(), 1e-30)
        rel = np.abs(cur_ours - cur_gen).max() / scale
        print(f"current exactness: {len(cur_gen)} slices, peak {cur_gen.max():.4e} A, "
              f"max |diff|/peak = {rel:.3e}")
        record("current exactness", rel, 1e-10, "max", not (rel > 1e-10),
                   why="The value is the largest difference between the currents of the slices of the "
                       "two dumps, relative to the peak current. The current of a slice is the sum of "
                       "the weights of the particles within its sampling window, multiplied by $c$ and "
                       "divided by the length of that window. No random number enters it, so that the "
                       "bound is a floor of rounding.")
        if rel > 1e-10:
            print("FAIL: current profiles differ beyond roundoff")
            ok = False

    # time: the distribution file and Bmad's own openPMD file hold the same arrival times.
    with h5py.File(w/"impdist.h5") as h5:
        t_dist = h5["t"][()]
    t_bmad = bunchfile.read_bunch(w/"impopmd.h5")["t"]
    dt = np.abs((t_dist - t_dist.mean()) - (t_bmad - t_bmad.mean())).max() / np.ptp(t_bmad)
    print(f"distribution file: arrival times against the openPMD file, max |diff|/length = {dt:.3e}")
    record("distribution file: arrival times against the openPMD file", dt, 1e-10, "max",
           not (dt > 1e-10), why=TIMES)
    if dt > 1e-10:
        print("FAIL: the distribution file does not hold the arrival times of the bunch")
        ok = False

    # direction: a bunch without symmetry in time, from a writer that is part of neither code.
    write_ramp(w/"impramp.h5", w/"impramp-dist.h5")
    write_nml(w/"imp_ramp.toml", "impramp", 1000, extra="  load_only = T\n",
              source='  beam.position_file = "impramp.h5"\n')
    run([args.exe, "imp_ramp.toml"], w/"imp_ramp.log", env=env1)
    (w/"imp_ramp.in").write_text(GENESIS_WRITE_INPUT.format(
        root="imprg", dist="impramp-dist.h5", lambda0=LAMBDA0, gamma0=GAMMA0,
        slen=SLEN, sample=SAMPLE, extra=f"charge = {RAMP_CHARGE!r}\n"))
    run([args.genesis, "imp_ramp.in"], w/"imp_ramp_gen.log", env=env1)
    cur_g = load_dump_currents(w/"imprg-imp.par.h5")
    cur_o = load_dump_currents(w/"impramp-initial.beam.h5")
    rel = np.abs(cur_o - cur_g).max() / cur_g.max() if len(cur_o) == len(cur_g) else 99.0
    print(f"direction: slices with current {np.count_nonzero(cur_g)}, the first {cur_g[0]:.1f} A, "
          f"max |diff|/peak = {rel:.3e}")
    record("direction: currents of a bunch that is not symmetric in time", rel, 1e-10, "max",
           not (rel > 1e-10), why=DIRECTION)
    if rel > 1e-10:
        print("FAIL: the two codes load the bunch in different directions")
        ok = False

    # split: coincident copies leave the RNG-free outputs unchanged to roundoff.
    write_nml(w/"imp_split.toml", "impsplit", 1000,
              extra="  resample_split_weights = T\n  load_only = T\n")
    run([args.exe, "imp_split.toml"], w/"imp_split.log", env=env1)
    mom_s, cur_s = read_import_file(w, "impsplit")
    dm = np.abs(mom_s - mom_ref).max() / np.abs(mom_ref).max()
    dc = np.abs(cur_s - cur_ref).max() / max(cur_ref.max(), 1e-30)
    print(f"split-weight invariance: moments {dm:.3e}, currents {dc:.3e}")
    record("split-weight invariance: moments", dm, 1e-12, "max", not (dm > 1e-12), why=SPLIT)
    record("split-weight invariance: currents", dc, 1e-12, "max", not (dc > 1e-12), why=SPLIT)
    if dm > 1e-12 or dc > 1e-12:
        print("FAIL: split-weight invariance broken")
        ok = False

    # openPMD round trip: the same bunch written by Bmad's hdf5_write_beam and read back
    # through beam.position_file must reproduce the RNG-free outputs to file
    # precision. This runs the import's second input path end to end.
    write_nml(w/"imp_opmd.toml", "impopmd", 1000,
              extra='  load_only = T\n',
              source='  beam.position_file = "impopmd.h5"\n  beam.n_particle = 2048\n'
                     '  beamlet_size = 8\n')
    run([args.exe, "imp_opmd.toml"], w/"imp_opmd.log", env=env1)
    mom_o, cur_o = read_import_file(w, "impopmd")
    dm = np.abs(mom_o - mom_ref).max() / np.abs(mom_ref).max()
    dc = np.abs(cur_o - cur_ref).max() / max(cur_ref.max(), 1e-30)
    print(f"openPMD round trip (write_openpmd_file -> beam.position_file): moments {dm:.3e}, currents {dc:.3e}")
    record("openPMD round trip: moments", dm, 1e-10, "max", not (dm > 1e-10), why=ROUND_TRIP)
    record("openPMD round trip: currents", dc, 1e-10, "max", not (dc > 1e-10), why=ROUND_TRIP)
    if dm > 1e-10 or dc > 1e-10:
        print("FAIL: openPMD round trip does not reproduce the bunch")
        ok = False

    # zero-charge refusal: a chargeless bunch, as from openPMD without charge data and an
    # unset beam.bunch_charge, must be refused and not imported as a dark beam.
    write_nml(w/"imp_dark.toml", "impdark", 1000, extra='  load_only = T\n',
              source=BEAM_INIT_SOURCE.replace("bunch_charge = 3.01e-14", "bunch_charge = 0"))
    with open(w/"imp_dark.log", "w") as fh:
        rr = subprocess.run([args.exe, "imp_dark.toml"], stdout=fh, stderr=subprocess.STDOUT, env=env1)
    dark_log = (w/"imp_dark.log").read_text()
    refused = rr.returncode != 0 and "ZERO TOTAL CHARGE" in dark_log
    record("zero-charge refusal", None, None, "bool", refused,
           why="The same bunch with `beam.bunch_charge = 0` must end the run with an error whose "
               "message contains `ZERO TOTAL CHARGE`. A bunch without charge would otherwise be loaded "
               "as a beam without current.")
    if rr.returncode == 0 or "ZERO TOTAL CHARGE" not in dark_log:
        print(f"FAIL: zero-charge bunch not refused (exit {rr.returncode})")
        ok = False
    else:
        print("zero-charge refusal: refused")

    # twiss, statistical: the central slices of the imported dump recover the targets.
    # Each slice has npart/beamlet_size = 256 independent phase-space seeds, so a single
    # slice's Twiss carries about 1/sqrt(256) = 6% noise. A max over slices would check
    # order statistics, so the check is on the mean over the central slices.
    slices, cur = load_dump_slices(w/"impref-initial.beam.h5")
    central = [i for i in range(len(slices)) if cur[i] > 0.5*cur.max()]
    berr, aerr, eerr = [], [], []
    for i in central:
        s = slices[i]
        for (u, pu, bt, al) in (("x", "px", LATTICE_TWISS["betax"], LATTICE_TWISS["alphax"]),
                                ("y", "py", LATTICE_TWISS["betay"], LATTICE_TWISS["alphay"])):
            xx = s[u] - s[u].mean()
            xpp = s[pu]/s["gamma"] - (s[pu]/s["gamma"]).mean()   # slope = (gamma*beta_u)/gamma
            e_g = math.sqrt(abs((xx**2).mean()*(xpp**2).mean() - (xx*xpp).mean()**2))
            berr.append((xx**2).mean()/e_g / bt - 1)
            aerr.append(-(xx*xpp).mean()/e_g / al - 1)
            eerr.append(e_g * s["gamma"].mean()/NORM_EMIT - 1)
    bm, am, em = (abs(np.mean(v)) for v in (berr, aerr, eerr))
    print(f"twiss recovery (mean over {len(central)} central slices x 2 planes): "
          f"beta {bm:.3f}, alpha {am:.3f}, emittance {em:.3f} "
          f"(per-slice spread ~{1/math.sqrt(256):.2f})")
    record("twiss recovery: beta", bm, 0.05, "max", not (bm > 0.05), why=TWISS)
    record("twiss recovery: alpha", am, 0.10, "max", not (am > 0.10), why=TWISS)
    record("twiss recovery: emittance", em, 0.05, "max", not (em > 0.05), why=TWISS)
    if bm > 0.05 or am > 0.10 or em > 0.05:
        print("FAIL: imported slices do not recover the specified optics")
        ok = False

    # threads, exact: the same seed at 1 and 8 threads, tracked this time. The diag files
    # must be byte-equal.
    write_nml(w/"imp_t1.toml", "impt1", 1000)
    write_nml(w/"imp_t8.toml", "impt8", 1000)
    run([args.exe, "imp_t1.toml"], w/"imp_t1.log", env=env1)
    run([args.exe, "imp_t8.toml"], w/"imp_t8.log", env=env8)
    b1 = (w/"impt1.diag.txt").read_bytes()
    b8 = (w/"impt8.diag.txt").read_bytes()
    d1 = re.sub(rb"impt1", b"", b1); d8 = re.sub(rb"impt8", b"", b8)
    print(f"thread determinism: diag files {'byte-identical' if d1 == d8 else 'DIFFER'}")
    record("thread determinism", None, None, "bool", d1 == d8,
           why="The diagnostic files of two tracked runs of the imported beam with the same seed, at 1 "
               "thread and at 8, must be identical byte for byte once the name of the run is removed. "
               "The import is serial and precedes the tracking, whose result does not depend on the "
               "number of threads.")
    if d1 != d8:
        print("FAIL: import + tracking not thread-count independent")
        ok = False

    # startup, statistical: both codes resample the same file with their own RNG. Each
    # seed's pair is a chain, since the Lucifer run writes the distribution file its
    # Genesis twin imports. The chains are independent across seeds and go through the
    # pool.
    def seed_chain(k):
        seed = 2000 + 17*k
        dist = f"impdist_s{k}.h5"
        write_nml(w/f"imp_s{k}.toml", f"imps{k}", seed,
                  extra=f'  write_genesis_dist = "{dist}"\n')
        run([args.exe, f"imp_s{k}.toml"], w/f"imp_s{k}.log", env=env8)
        (w/f"imp_g{k}.in").write_text(GENESIS_TRACK_INPUT.format(
            root=f"impg{k}", dist=dist, lambda0=LAMBDA0, gamma0=GAMMA0,
            slen=SLEN, sample=SAMPLE))
        run([args.genesis, f"imp_g{k}.in"], w/f"imp_g{k}.log", env=env1)

    pool.run_all([lambda k=k: seed_chain(k) for k in range(args.seeds)], threads_per_job=8)
    ours, theirs = [], []
    for k in range(args.seeds):
        ours.append(final_powers(w/f"imps{k}.diag.txt", NSLICE))
        with h5py.File(w/f"impg{k}.out.h5") as h5:
            theirs.append(h5["Field/power"][-1, :])
    # Compare over slices that carry beam in both codes. The Gaussian tail slices are dark.
    po = np.concatenate(ours); pg = np.concatenate(theirs)
    m = (po > 0) & (pg > 0)
    lr = math.log(po[m].mean() / pg[m].mean())
    print(f"startup power ({args.seeds} seeds x {NSLICE} slices, {m.sum()} live): "
          f"ln(P_bmad/P_genesis) = {lr:+.3f} (check 0.30)")
    record("startup power", lr, [-0.30, 0.30], "range", not (abs(lr) > 0.30),
           why="The value is the logarithm of the ratio of the mean power of the slices after one "
               "undulator from a dark start, Lucifer over Genesis4, where each program resamples the "
               "same distribution file with its own random numbers. The mean is over the seeds and "
               "over the slices that radiate in both runs. The bound is that of the row of the section "
               "`sase-startup`, whose note gives the statistical error of such a ratio.")
    if abs(lr) > 0.30:
        print("FAIL: startup power after import disagrees between the codes")
        ok = False

    # ---- Cross-path equivalence through the beam_init interface. The same Gaussian
    # description is quiet-loaded directly, by analytic per-slice evaluation, and
    # imported, with real particles resampled. The quiet load must match the analytic
    # Gaussian profile exactly, and a dropped sqrt(2pi) in the driver's current
    # derivation fails here. The import must match the profile statistically.
    # The window is stated, so the bunch is centered in it and the comparison below is
    # against the Gaussian at the window's own center. The default window would also hold
    # the line's slippage and place the bunch low. That is a different geometry, and this
    # check measures the current derivation.
    (w/"imp_xq.toml").write_text(to_groups(NML.format(root="impxq", seed=1000, lambda0=LAMBDA0,
        sample=SAMPLE, nslice=NSLICE, extra=f'  load_only = T\n  n_slice = {NSLICE}\n',
        source="""  beam.n_particle = 512
  beam.a_norm_emit = {emit}
  beam.b_norm_emit = {emit}
  beam.sig_z = 1.2e-9
  beam.sig_pz = {sig_pz}
  beam.bunch_charge = 3.01e-14
""".format(emit=NORM_EMIT, sig_pz=SIG_PZ))))
    run([args.exe, "imp_xq.toml"], w/"imp_xq.log", env=env1)
    cur_q = load_dump_currents(w/"impxq-initial.beam.h5")
    sp = SAMPLE * LAMBDA0
    sig_z, q_charge = 1.2e-9, 3.01e-14
    n_q = len(cur_q)
    s_i = (np.arange(n_q) - (n_q - 1) / 2) * sp
    ana = q_charge * 2.99792458e8 / (math.sqrt(2*math.pi) * sig_z) * np.exp(-s_i**2 / (2*sig_z**2))
    dev_q = np.abs(cur_q - ana).max() / ana.max()
    print(f"cross-path: quiet-load current vs analytic Gaussian: {dev_q:.2e} of peak (check 1e-12)")
    record("cross-path: quiet-load current vs analytic Gaussian", dev_q, 1e-12, "max",
           not (dev_q > 1e-12),
           why="The value is the largest difference, relative to the peak, between the currents of the "
               "slices that the loader of a described bunch gives for the description of the same "
               "Gaussian and the current $Qc/(\\sqrt{2\\pi}\\,\\sigma_z)\\,e^{-s^2/2\\sigma_z^2}$ at the "
               "centers of the slices. The loader evaluates that expression, so that the bound is a "
               "floor of rounding. A factor $\\sqrt{2\\pi}$ omitted from the current fails the row by a "
               "factor of 2.5.")
    if dev_q > 1e-12:
        print("FAIL: the quiet-load's derived current is not the described Gaussian")
        ok = False
    # The import's profile is cur_ref, read earlier from the same description, on its
    # own slice centers with the bunch center fitted. The import min-shifts positions,
    # and beam.resample.n_slice truncates the +4 sigma tail, so the fit is over a clipped
    # profile and rms over the live slices is the statistic that applies. The mutations
    # this check exists to catch, a dropped sqrt(2pi) or dslen in place of the spacing,
    # sit at 0.65-1.5 of peak.
    si = np.arange(len(cur_ref)) * sp
    c0 = (cur_ref * si).sum() / cur_ref.sum()
    ana_i = q_charge * 2.99792458e8 / (math.sqrt(2*math.pi) * sig_z) * np.exp(-(si - c0)**2 / (2*sig_z**2))
    live = ana_i > 0.05 * ana_i.max()
    dev_i = math.sqrt((((cur_ref - ana_i) / ana_i.max())**2)[live].mean())
    print(f"cross-path: imported current vs the same Gaussian: rms {dev_i:.2e} of peak "
          f"over {live.sum()} live slices (check 7e-2, statistical)")
    record("cross-path: imported current vs the same Gaussian", dev_i, 7e-2, "max",
           not (dev_i > 7e-2),
           why="The value is the rms difference, relative to the peak, between the currents of the "
               "slices of the imported bunch and the same Gaussian about the fitted center of the "
               "bunch, over the slices whose current exceeds 5% of the peak. The comparison is "
               "statistical, since the import counts the 50,000 particles in a sampling window and its "
               "window of slices cuts the tail of the bunch. Over 24 values of `run.ran_seed` the "
               "level was 0.052 in the mean with a standard deviation of 0.02, and the row is one bunch of a "
               "fixed value. An omitted $\\sqrt{2\\pi}$ gives 1.5 of the peak.")
    if dev_i > 7e-2:
        print("FAIL: import and quiet-load disagree about the described bunch")
        ok = False

    print("import checks: " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
