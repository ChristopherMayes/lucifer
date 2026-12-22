#!/usr/bin/env python3
"""
Cross-code check of the shot-noise level from a dark start over one undulator segment.

There is no seed field, and each code generates its own noisy beam: Genesis with its
loader and random number generator, Lucifer with its weighted Fawley loader. The two
noise implementations are independent. SASE startup power is proportional to the
imposed <|b|^2>, and the tracking is validated elsewhere at 1e-6. Agreement of the mean
startup power therefore checks the noise level and nothing else.

Statistics: per side, the mean over slices and seeds of the final-record slice power.
Slice powers are near-exponentially distributed, so with n samples the mean carries a
relative sigma of about 1/sqrt(n). The check is |ln(P_bmad/P_genesis)| < 0.30. That is
roughly 3 sigma at the default 6 seeds x 32 slices per side, and far below the
factor-type errors a wrong noise normalization produces.

Usage: check_sase_startup.py --exe <lucifer> --genesis <genesis4> --workdir <dir> [--seeds N]
The workdir must hold Aramis-1seg.lat and aramis_1seg.bmad. Exit 0 on pass.
"""

from __future__ import annotations

import argparse
import os
import pathlib
import subprocess
import sys

import h5py
import numpy as np

from checkrec import purpose, record
from lucifer.flat import to_toml as to_groups

import pool

PURPOSE = (
    "The section compares the power at start-up from shot noise in Lucifer and in Genesis4, where each "
    "program loads its own beam with its own random numbers. The runs are of one undulator of the "
    "Benchmark1-SASE line from a dark start, in 32 slices of 3 wavelengths at 3000 A, and Lucifer "
    "takes the first-order kick, `beam.shot_noise_method = \"first_order\"`, which is the method of the "
    "load of Genesis4. The tracking of the two programs is compared by the tiers, so that the row is a "
    "test of the level of the loaded noise. The script is `tests/scripts/check_sase_startup.py`.")

GENESIS_INPUT = """&setup
rootname=SASE{seed}
lattice=Aramis-1seg.lat
beamline=SEG1
lambda0=1e-10
gamma0=11357.82
delz=0.045000
shotnoise=1
npart = 2048
nbins = 8
seed = {seed}
beam_global_stat = true
field_global_stat = true
&end

&time
slen = 9.6e-9
sample = 3
&end

&field
power=0
dgrid=2.000000e-04
ngrid=256
waist_size=30e-6
&end

&beam
current=3000
delgam=1.000000
ex=4.000000e-07
ey=4.000000e-07
&end

&track
fft_fieldsolver = true
&end
"""

BMAD_NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "aramis_1seg.bmad"
  out_root = "bsase{seed}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 2048
  beam.bunch_charge = 9.606645941707e-14
  beam.z_distribution = "GRID"
  beam.z_min = -4.800000e-09
  beam.z_max = 4.800000e-09
  beam.sig_pz = 8.804506566858e-05
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  seed_power = 0
  grid_n_pts = 256
  grid_half_width = 2e-4
  beamlet_size = 8
  window_length = 9.6e-9
  n_wavelength = 3
  shot_noise = T
  shot_noise_method = "first_order"
  ran_seed = {seed}
  write_diag = T
&end
"""


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    p.add_argument("--exe", required=True)
    p.add_argument("--genesis", required=True)
    p.add_argument("--workdir", required=True)
    p.add_argument("--seeds", type=int, default=6)
    a = p.parse_args()

    wd = pathlib.Path(a.workdir)
    exe = pathlib.Path(a.exe).resolve()
    env = dict(os.environ, FI_PROVIDER="tcp", OMP_NUM_THREADS="8")

    # Every seed's two runs are independent processes. The pool runs them all.
    def gen_one(seed):
        (wd / f"gsase{seed}.in").write_text(GENESIS_INPUT.format(seed=seed))
        r = subprocess.run([a.genesis, f"gsase{seed}.in"], cwd=wd, env=env,
                           capture_output=True, text=True)
        if r.returncode != 0:
            print(f"FAIL: Genesis seed {seed} exited {r.returncode}");  sys.exit(1)

    def bmad_one(seed):
        (wd / f"bsase{seed}.toml").write_text(to_groups(BMAD_NML.format(seed=seed)))
        r = subprocess.run([str(exe), f"bsase{seed}.toml"], cwd=wd, env=env,
                           capture_output=True, text=True)
        if r.returncode != 0:
            print(f"FAIL: lucifer seed {seed} exited {r.returncode}:\n{r.stdout[-1500:]}")
            sys.exit(1)

    seeds = [100000 + 991 * s for s in range(1, a.seeds + 1)]
    pool.run_all([lambda sd=sd: gen_one(sd) for sd in seeds]
                 + [lambda sd=sd: bmad_one(sd) for sd in seeds], threads_per_job=8)

    purpose(PURPOSE)
    gp, bp = [], []
    for seed in seeds:
        with h5py.File(wd / f"SASE{seed}.out.h5") as h5:
            gp.extend(h5["Field/power"][-1, :])
        d = np.loadtxt(wd / f"bsase{seed}.diag.txt")
        nslice = int(d[:, 1].max())
        bp.extend(d.reshape(-1, nslice, d.shape[1])[-1, :, 2])

    gp, bp = np.asarray(gp), np.asarray(bp)
    ratio = bp.mean() / gp.mean()
    n = min(len(gp), len(bp))
    bound = 0.30
    ok = abs(np.log(ratio)) < bound
    print(f"--- SASE startup, dark start, one segment, {a.seeds} seeds x {n // a.seeds} slices/side")
    print(f"    Genesis  <P>: {gp.mean():.4e} W   (slice spread {gp.std()/gp.mean():.2f})")
    print(f"    Bmad     <P>: {bp.mean():.4e} W   (slice spread {bp.std()/bp.mean():.2f})")
    print(f"    ln ratio: {np.log(ratio):+.3f}  (bound +-{bound})  {'ok' if ok else 'FAIL'}")
    record("SASE startup, dark start, one segment: ln ratio", np.log(ratio), [-bound, bound],
           "range", ok,
           why="The value is the logarithm of the ratio of the mean power of the slices at the end of "
               "the undulator, Lucifer over Genesis4, over all seeds. The power of a slice at start-up "
               "is distributed nearly exponentially, so that the mean of $n$ powers has a relative "
               "standard deviation of about $1/\\sqrt{n}$ and the logarithm of the ratio of two such "
               "means one of about $\\sqrt{2/n}$, which is 0.125 for the 4 seeds of 32 slices of the "
               "validation suite. The bound of 0.30 is 2.4 of those standard deviations. A wrong "
               "normalization of the noise changes the power by a factor and the logarithm by more "
               "than the bound.")
    print("sase startup cross-check:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
