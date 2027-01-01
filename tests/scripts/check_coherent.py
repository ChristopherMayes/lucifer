#!/usr/bin/env python3
"""
Checks of the coherent source (manual sec-coherent-source), implemented from
Tanaka, PRAB 27, 030703 (2024): SIMPLEX's coherent source driving Lucifer's field.

  1. Every other check in the validation suite leaves source_model at its default, the deposit,
     so the validation suite's tiers hold that path. Here a coherent run on the reference
     configuration runs clean.
  2. Limit identity. At large M on the seeded 6 GeV segment, the coherent and deposit
     |ln P| curves differ by the coherent Gaussian's own error in the lethargy regime,
     the regime where the low-M artifact is largest. The bias is 2.0e-2, checked at 5e-2.
  3. Variance reduction. At M = 128 the plain deposit fakes gain, ln P of +0.41 on a
     curve that absorbs, while the coherent source stays within the model bias of the
     large-M reference, at 0.05. The artifact must exceed 0.2 and the coherent error
     stay under 0.1. validation.md (val-the-coherent-source-simplex) records both.
  4. Moments extension. An offset and tilted Gaussian beam, written here as openPMD and
     imported, runs coherent and tracks its own deposit twin at the tolerance of 2. A
     double-horn beam is refused by the significance guard, the excess kurtosis
     against sqrt(24/m_ind).
  5. A dark start is refused. The coherent model drops the spontaneous, spatially
     incoherent emission that dominates SASE startup, and its startup comes out about
     175 times low. B(s) carries the physical Fawley noise, but that noise is not the
     dominant seed at startup.
  6. A coherent run is bit-identical at 1 and 8 threads.

Run by the validation suite. Exits nonzero on failure. No Genesis run is involved.
"""

from __future__ import annotations
from lucifer.flat import to_toml

import argparse
import pathlib
import subprocess
import sys

import h5py
import numpy as np

from checkrec import purpose, record
from pool import run_all
from lucifer.stats import read_stats

FAILED = False

TOL_LIMIT = 5e-2      # The coherent Gaussian's bias in lethargy is 2.0e-2.
TOL_CLAIM_COH = 0.1   # Coherent at M = 128 against the M = 8192 reference is 0.05.
MIN_CLAIM_DEP = 0.2   # The deposit's fake gain at M = 128 is 0.41 and must exceed this.

# What the section checks, for the page of levels (checkrec.purpose).

PURPOSE = (
    'The section compares the coherent source, `run.source_model = "coherent"` '
    '([](#sec-coherent-source)), with the deposit of the source by the particles, which is the '
    'default and the model of every other section. The runs are of one planar undulator of 3.96 m '
    'in the steady state at 3000 A, with a seed of 5 kW at 0.1 nm, and no run of Genesis4 is '
    'involved. $M$ is the number of macroparticles in the slice. The script is '
    '`tests/scripts/check_coherent.py`.')

LAT = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron
beginning[beta_a] = 15
beginning[beta_b] = 15
UNDP: wiggler, l = 3.96, l_period = 0.015, field_calc = planar_model, &
      b_max = sqrt(2) * 0.84853 * (twopi / 0.015) * m_electron / c_light, &
      fel_method = averaged, ds_step = 0.045
SEG: line = (UNDP)
use, SEG
"""

NML = """[run]
  lattice = "{lat}"
  run.out_root = "{root}"
  run.source_filter = F
  run.interlude_model = "genesis"
  run.transport_model = "genesis"
  run.ran_seed = {seed}
{extra}/
[beam]
  beam.n_particle = {m}
{zlines}  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
{bextra}/
[field]
  field.lambda0 = 1e-10
  field.seed_power = 5e3
  field.seed_waist_size = 30e-6
  field.grid_n_pts = 128
  field.grid_half_width = 2e-4
{wextra}/
"""

COHERENT = '  run.source_model = "coherent"\n'

SASE_B = """  beamlet_size = 8
  shot_noise = T
  shot_noise_method = "first_order"
  beam.beamlet_min_electrons = 0
  beam.z_distribution = "GRID"
  beam.z_min = -1.6e-9
  beam.z_max = 1.6e-9
"""
SASE_W = """  window.window_length = 3.2e-9
  window.n_wavelength = 1
"""


def check(name, value, tol, note="", low=None, why=None):
    global FAILED
    ok = value <= tol if low is None else (low <= value)
    lim = f"(check {tol:.0e})" if low is None else f"(must exceed {low:.0e})"
    print(f"--- {name}: {value:.3e} {lim} {note} {'ok' if ok else '** FAIL **'}")
    if low is None:
        record(name, value, tol, "max", ok, why)
    else:
        record(name, value, low, "min", ok, why)
    if not ok:
        FAILED = True


def run(exe, wd, root, m, coherent, seed=777, bextra="", wextra="", pextra="", threads="8",
        sase=False, expect_fail=None, sig_z=None, lat="coh.bmad"):
    extra = (COHERENT if coherent else "") + (SASE_W if sase else "") + pextra
    # The steady state is stated by its current. A bunch with a length states the charge
    # of one slice at that current.
    if sase:
        zlines = "  beam.bunch_charge = 1.000692285594e-15\n"
    elif sig_z is not None:
        zlines = f"  beam.bunch_charge = 1.000692285594e-15\n  beam.sig_z = {sig_z}\n"
    else:
        zlines = "  beam.current = 3000\n"
    text = NML.format(root=root, m=m, seed=seed, extra=extra, lat=lat, zlines=zlines,
                      bextra=(SASE_B if sase or "  beamlet_size" in bextra else "  beamlet_size = 8\n") + bextra,
                      wextra=wextra)
    if sase:
        text = text.replace("  field.seed_power = 5e3\n",
                            "  field.seed_power = 0\n")
    (wd / f"{root}.toml").write_text(to_toml(text))
    r = subprocess.run([str(exe), f"{root}.toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})
    if expect_fail is not None:
        return r.returncode != 0 and expect_fail in (r.stdout + r.stderr)
    if r.returncode != 0:
        print(f"FAIL: {root} exited {r.returncode}:\n{r.stdout[-1500:]}")
        sys.exit(1)


def curve(wd, root):
    with read_stats(wd / f"{root}.stats.h5") as st:
        return st.s, np.sum(st["field/total/power"], axis=1)   # window total


def sase_startup(wd, root):
    with read_stats(wd / f"{root}.stats.h5") as st:
        return float(np.mean(st["field/total/power"][-1, :]))


def main():
    global FAILED
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir")
    ap.add_argument("--exe", required=True)
    args = ap.parse_args()
    wd = pathlib.Path(args.workdir)
    wd.mkdir(parents=True, exist_ok=True)
    exe = pathlib.Path(args.exe).resolve()
    (wd / "coh.bmad").write_text(LAT)
    purpose(PURPOSE)

    # ------------------------------------------------------------------
    print("== limit identity and the variance-reduction claim ==")
    run_all([
        lambda: run(exe, wd, "cd8k", 8192, False),
        lambda: run(exe, wd, "cc8k", 8192, True),
        lambda: run(exe, wd, "cd128", 128, False),
        lambda: run(exe, wd, "cc128", 128, True),
    ], threads_per_job=8)
    z, ref = curve(wd, "cd8k")
    _, c8k = curve(wd, "cc8k")
    _, d128 = curve(wd, "cd128")
    _, c128 = curve(wd, "cc128")
    check("limit identity: |ln P| curve, coherent vs deposit at M=8192",
          float(np.max(np.abs(np.log(c8k / ref)))), TOL_LIMIT,
          note="[the model's measured lethargy bias]",
          why="The value is the largest magnitude along the undulator of the logarithm of the ratio of "
              "the power of the coherent run to the power of the deposit run, both at $M = 8192$. At "
              "that number the sampling noise of the deposit is small, and the two runs differ by the "
              "bias of the Gaussian model. The bound is 2.5 times the bias first measured.")
    dep_art = abs(float(np.log(d128[-1] / ref[-1])))
    coh_err = abs(float(np.log(c128[-1] / ref[-1])))
    check("the artifact: plain deposit at M=128 fakes energy exchange", dep_art,
          1e9, low=MIN_CLAIM_DEP, note="[|ln| vs the M=8192 reference]",
          why="The value is the magnitude of the logarithm of the ratio of the exit power of a deposit "
              "run at $M = 128$ to the exit power of the deposit run at $M = 8192$. The sampling noise "
              "in the cells of the grid raises the power of the run of few particles. The value must "
              "exceed the bound, which is half the level first measured, so that the following row is "
              "a comparison with an error that is present.")
    check("the claim: coherent at M=128 stays at the model bias", coh_err, TOL_CLAIM_COH,
          note=f"[reduction demonstrated: 64x fewer particles, error {coh_err:.3f} vs artifact {dep_art:.3f}]",
          why="The value is the quantity of the preceding row for the coherent run at $M = 128$, which "
              "has 64 times fewer particles than the reference. The coherent source omits the part of "
              "the bunching that carries the sampling noise, and the bound is twice the level first "
              "measured.")

    # ------------------------------------------------------------------
    print("== the moments extension (offset + tilted admitted; double horn refused) ==")

    # An offset Gaussian bunch, tilted in x-y, is written as openPMD and imported by both
    # source models, and the coherent run must track its own deposit twin. The import
    # runs where the resampler is validated, a time-dependent window of many slices
    # with beam.resample.n_slice = 0 so the count is derived. A single slice samples the
    # beam degenerately in x and y. beamlet_size = 4 keeps the guard's estimate of
    # independent samples honest, so the double horn trips it.

    # A short undulator, 0.9 m, and sample = 20 keep the seed in the window. At
    # sample = 1 the slippage, 3 wavelengths a step here, flushes the seed out within a
    # few steps and the comparison becomes the dark-start case: the deposit's inflated
    # spontaneous emission against none from the coherent model, an apparent |ln P|
    # disagreement of 5.9.

    (wd / "cohshort.bmad").write_text(LAT.replace("l = 3.96,", "l = 0.90,"))
    IMP = ('  beam.position_file = "beam0.h5"\n  beam.n_particle = 2048\n  beamlet_size = 4\n'
           '  shot_noise = T\n  shot_noise_method = "first_order"\n  beam.beamlet_min_electrons = 0\n  beam.resample.n_slice = 0\n  beam.resample.slice_width = 0.05\n')
    WIN = '  window.n_wavelength = 20\n'
    run(exe, wd, "seedbeam", 200000, False, pextra='  run.load_only = T\n  window.n_wavelength = 205\n', sig_z='4e-9',
        bextra='  beam.resample.use_beam_init = T\n  beam.resample.slice_width = 0.01\n  write_openpmd_file = "beam0.h5"\n'
               '  beam.resample.n_particle_per_slice = 2048\n  beam.resample.beamlet_size = 4\n'
               '  shot_noise = F\n')
    with h5py.File(wd / "beam0.h5", "r+") as f:
        # openPMD-beamphysics as Bmad writes it: /data/%T/particles/electron/...
        for it in f["data"]:
            pp = f[f"data/{it}/particles/electron"]
            x = pp["position/x"][()]
            y = pp["position/y"][()]
            pp["position/x"][...] = x + 2e-5 + 0.3 * y      # offset + tilt
            break
    for root, coh in (("mdep", False), ("mcoh", True)):
        run(exe, wd, root, 2048, coh, sig_z='4e-9', bextra=IMP, pextra=WIN, lat="cohshort.bmad")
    _, md = curve(wd, "mdep")
    _, mc = curve(wd, "mcoh")
    # The twins differ by 8.9e-2: the steady-state model bias of 1.9e-2 plus the
    # emission over the 3 slices this window still slips. The deposit refills a
    # slipped-in slice with its inflated spontaneous emission and the coherent source
    # does not. Without the centering of the moments extension the Gaussian would sit
    # 0.87 sigma off the beam and the error would be of order 1, which this check pins.
    check("offset+tilted beam: coherent tracks its deposit twin",
          float(np.max(np.abs(np.log(mc / md)))), 2e-1,
          why="A Gaussian bunch that is displaced by 20 µm in $x$ and sheared by $x \\to x + 0.3\\,y$ "
              "is read from a file under both models, on a window of slices of 20 wavelengths over "
              "0.9 m. The value is the largest magnitude along the undulator of the logarithm of the "
              "ratio of the two powers. A Gaussian that was not centered on the bunch would give a "
              "value of order one, and the bound is about twice the difference first measured.")

    with h5py.File(wd / "beam0.h5", "r+") as f:
        for it in f["data"]:
            pp = f[f"data/{it}/particles/electron"]
            x = pp["position/x"][()]
            pp["position/x"][...] = x + 6e-5 * np.sign(x - np.median(x))  # double horn
            break
    ok = run(exe, wd, "mhorn", 2048, True, sig_z='4e-9', bextra=IMP, pextra=WIN, lat="cohshort.bmad",
             expect_fail="GAUSSIAN ENOUGH")
    print(f"--- double-horn beam refused (GAUSSIAN ENOUGH): {'ok' if ok else '** FAIL **'}")
    record("double-horn beam refused (GAUSSIAN ENOUGH)", None, None, "bool", ok,
           why="The bunch of the preceding row, with its halves in $x$ displaced by 60 µm to either "
               "side, has a profile of two horns. The run must end with an error whose message "
               "contains `GAUSSIAN ENOUGH`, which is the refusal of the test of the excess kurtosis "
               "([](#sec-coherent-source)).")
    FAILED = FAILED or not ok

    # ------------------------------------------------------------------
    print("== dark start refused (the measured startup deficit) ==")

    # On this configuration a coherent dark start comes out about 175 times low, 7.5 W
    # against 1311 W from the deposit at the same seeds. The coherent model drops the
    # spontaneous, spatially incoherent emission that dominates SASE startup, so a dark
    # start is refused rather than reported as a startup the model cannot represent.

    ok = run(exe, wd, "sdark", 2048, True, sase=True, expect_fail="DARK START")
    print(f"--- coherent + dark start refused: {'ok' if ok else '** FAIL **'}")
    record("coherent + dark start refused", None, None, "bool", ok,
           why="A coherent run without a seed must end with an error whose message contains "
               "`DARK START`. The model omits the spatially incoherent emission from which such a run "
               "starts ([](#sec-coherent-source)).")
    FAILED = FAILED or not ok

    # ------------------------------------------------------------------
    print("== thread identity ==")
    run(exe, wd, "ct1", 2048, True, threads="1")
    run(exe, wd, "ct8", 2048, True, threads="8")
    same = True
    with read_stats(wd / "ct1.stats.h5") as a, read_stats(wd / "ct8.stats.h5") as b:
        same = bool(np.array_equal(a["field/total/power"], b["field/total/power"]) and
                    np.array_equal(a["beam/slice/bunching"], b["beam/slice/bunching"]))
    check("coherent run 1 vs 8 threads dataset-identical (0 = yes)",
          0.0 if same else 1.0, 0.5,
          why="The value is zero where the arrays `field/total/power` and `beam/slice/bunching` of the "
              "statistics file are equal between coherent runs at one thread and at 8 threads, and one "
              "otherwise. The identity is exact, and the bound of one half admits the value zero "
              "alone.")

    print("checks: " + ("FAIL" if FAILED else "PASS"))
    sys.exit(1 if FAILED else 0)


if __name__ == "__main__":
    main()
