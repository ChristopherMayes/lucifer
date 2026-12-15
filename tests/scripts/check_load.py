#!/usr/bin/env python3
"""
Check the load path (manual sec-loading).

Five things, each on the check built for it:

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

import h5py
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import lucifer.beam as beamio
import bunchfile  # noqa: E402
from checkrec import record  # noqa: E402

LAMBDA0 = 1e-10
SAMPLE = 3
SPACING = SAMPLE * LAMBDA0
E_CHARGE = 1.602176634e-19
PHASE_MARGIN = 1e-9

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
    s = bunchfile.arrival(b)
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


def compare(a, b, tol, what):
    """Rows of the two records against each other, relative to each column's scale."""
    if a.shape != b.shape:
        print(f"FAIL: {what}: {a.shape[0]} slices against {b.shape[0]}")
        record(f"{what}, slice count", a.shape[0], b.shape[0], "equal", False)
        return False
    scale = np.maximum(np.abs(b).max(axis=0), 1e-300)
    worst = float(np.max(np.abs(a - b) / scale))
    good = worst <= tol
    print(f"  {what}: worst relative difference {worst:.3e} over {a.shape[0]} slices "
          f"(check <= {tol:.0e})  {'ok' if good else 'FAIL'}")
    record(what, worst, tol, "max", good)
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
    ok = compare(rec, bunch_record(b, 8), 1e-10, "keep mode against the bunch, currents, counts and moments") and ok

    # The dump the load wrote: the bunch's charge, in eight copies per particle.
    q_dump = sum(sl["weight"].sum() for sl in beamio.read_slices(wd / "ldkeep-initial.beam.h5", LAMBDA0, SPACING))
    n_dump = sum(sl["n"] for sl in beamio.read_slices(wd / "ldkeep-initial.beam.h5", LAMBDA0, SPACING))
    dq = abs(q_dump - b["w"].sum()) / b["w"].sum()
    good = dq <= 1e-12 and n_dump == 8 * len(b["x"])
    print(f"  the dump carries the bunch's charge: relative difference {dq:.3e}, "
          f"{n_dump} macroparticles for {len(b['x'])} particles  {'ok' if good else 'FAIL'}")
    record("the dump carries the bunch's charge", dq, 1e-12, "max", good)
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
        record(name, n_out, 0, "equal", good)
        ok = ok and good

    # Split weights: a third and two thirds, coincident, must record the same load.
    rc, out = run(exe, wd, "ldsplit", bextra.replace('  write_openpmd_file = "load_bunch.h5"\n', '')
                  + "  resample_split_weights = T\n", pextra="  run.load_only = T\n")
    if rc != 0:
        print(f"FAIL: the split keep load exited {rc}:\n{out[-1500:]}")
        return False
    rec_s = load_record(wd, "ldsplit")
    rec_s[:, 1] = rec[:, 1]                       # Twice the particles by construction.
    ok = compare(rec_s, rec, 1e-11, "split weights against the unsplit load") and ok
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
        record(name, rel, 0.35, "max", good)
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
    record("refused, noise on the unquiet generator", None, None, "bool", good)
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
           good)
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
    record("refused, copies shifted singly", None, None, "bool", good)
    ok = ok and good

    # A slice dump is not a bunch.
    rc, out = run(exe, wd, "lddump", '  beam.position_file = "ldkeep-initial.beam.h5"\n'
                  '  load_mode = "keep"\n  beamlet_size = 8\n', pextra="  run.load_only = T\n")
    good = rc != 0 and "BEAM DUMP IN SLICES" in out
    print(f"  refused, a slice dump through beam.position_file: {'ok' if good else 'MISSED'}")
    record("refused, a slice dump through beam.position_file", None, None, "bool", good)
    ok = ok and good

    # A negative spacing is refused by the input reader, from the schema's bound on
    # window.n_wavelength, with the value in the message. A setup that derived it as
    # though it were 0 would never be reached.
    rc, out = run(exe, wd, "ldnegsample", BUNCH, pextra="  run.load_only = T\n", sample=-3)
    good = rc != 0 and "n_wavelength = -3 IS OUTSIDE ITS RANGE" in out
    print(f"  refused, a negative window.n_wavelength: {'ok' if good else 'MISSED'}")
    record("refused, a negative window.n_wavelength", None, None, "bool", good)
    ok = ok and good
    return ok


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
            record(f"{what}: one slice", None, None, "bool", good)
            ok = ok and good
            if not good:
                continue
            w_each = charge / sl[0]["weight"].size
            d_stated = abs(sl[0]["current"] - STEADY_CURRENT) / STEADY_CURRENT
            d_w = float(np.max(np.abs(sl[0]["weight"] - w_each)) / w_each)
            for name, value, tol in (("the current of the slice against the stated current, rel", d_stated, 1e-13),
                                     ("the weights of the particles against I spacing / (c n), rel", d_w, 1e-13)):
                good = value <= tol
                print(f"  {what}: {name} {value:.3e} (check <= {tol:.0e})  {'ok' if good else 'FAIL'}")
                record(f"{what}: {name}", value, tol, "max", good)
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
        record(f"refused, a charge with no length {what}", None, None, "bool", good)
        ok = ok and good

    # The current and a charge both state the charge of the slice.
    rc, out = run(exe, wd, "ldss_both", STEADY_BEAM + by_current + "  beam.bunch_charge = 1e-15\n",
                  pextra="  run.load_only = T\n", sample=1, template=STEADY)
    good = rc != 0 and "BEAM.CURRENT AND BEAM.BUNCH_CHARGE BOTH SET THE CHARGE" in out
    print(f"  refused, beam.current with beam.bunch_charge: {'ok' if good else 'MISSED'}")
    record("refused, beam.current with beam.bunch_charge", None, None, "bool", good)
    ok = ok and good

    # A kept bunch with a length has the current of its particles.
    rc, out = run(exe, wd, "ldss_keeplen", STEADY_BEAM + by_current + '  load_mode = "keep"\n  beam.sig_z = 3e-10\n',
                  pextra="  run.load_only = T\n", sample=1, template=STEADY)
    good = rc != 0 and 'BEAM.CURRENT IS SET WITH beam.load_mode = "keep"' in out
    print(f"  refused, beam.current for a kept bunch with a length: {'ok' if good else 'MISSED'}")
    record("refused, beam.current for a kept bunch with a length", None, None, "bool", good)
    ok = ok and good

    # One periodic slice of electrons is a bunch train, so the electrons load has no steady state.
    rc, out = run(exe, wd, "ldss_electrons", STEADY_BEAM.replace("  beam.n_particle = 1024\n", "").replace(
                  "  beamlet_size = 8\n", "") + by_current + '  load_mode = "electrons"\n',
                  pextra="  run.load_only = T\n", sample=1, template=STEADY)
    good = rc != 0 and "NEEDS A TIME-DEPENDENT WINDOW" in out
    print(f"  refused, a steady state under the electrons load: {'ok' if good else 'MISSED'}")
    record("refused, a steady state under the electrons load", None, None, "bool", good)
    ok = ok and good
    return ok


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--exe", required=True)
    p.add_argument("--workdir", required=True)
    a = p.parse_args()
    wd = pathlib.Path(a.workdir).resolve()
    exe = str(pathlib.Path(a.exe).resolve())

    ok = keep_exactness(exe, wd)
    ok = refusals(exe, wd) and ok
    ok = incone(exe, wd) and ok
    ok = steady_state(exe, wd) and ok
    print("  load-path checks: PASS" if ok else "  load-path checks: FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
