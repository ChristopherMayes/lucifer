#!/usr/bin/env python3
"""
Two-polarization checks (manual sec-field, the vector convention). The
radiation carries (Ex, Ey) when any FEL element is tilted, and an x-planar set followed
by a y-planar set must behave correctly. Symmetries and physics hold the checks, and no
reference file is involved:

  1. Rotation identity. An all-y line has every element at tilt = pi/2, and the probe is
     symmetric, with a round beam and no quads. The all-y line is fed the x/y-swapped
     beam from the driver's swap_beam_xy check instrument. The RNG draws its planes in
     sequence, so the generated beam itself is never swap-symmetric. The all-y line must
     reproduce the all-x line fed the original beam: total power identical, sizes
     swapped. Both FEL modes run. In the averaged mode the only asymmetry left is
     cos(pi/2) = 6e-17, so the level is near machine precision. The unaveraged mode is
     held at 1e-5, since its vector path carries a betatron-current radiation that the
     scalar path omits.
  2. Crossed undulator, an x set then a y set. The x field only diffracts through the y
     set, so its polarization-resolved dump power must match the same line with the y
     set replaced by an equal drift, a pure-diffraction reference. The y field grows
     from the microbunching of the x set, far above its dark floor. Bunching is
     longitudinal and blind to polarization: this is the crossed-polarized afterburner.
     Both FEL modes run, and the two modes must agree within 0.5 in |ln| of the y power.
  3. Ledger. The unaveraged time-dependent closure holds on the crossed line, since
     kick and deposit are exact duals per component. The same run keeps its escaped
     file (run.write_escaped): both polarizations sit in each file, the pulse's rows are
     the escaped file's, and the bank bytes that the stats file states are the two
     files' own (bank_bytes.py).
  4. Thread identity. 1 and 8 threads are byte-identical on the crossed unaveraged run.
  5. Helical re-anchor. A helical run is forced onto the two-polarization path by a
     y-polarized seed of negligible power, which makes Ey live. The run must reproduce
     the scalar-path run's diag to TOL_HEL. The vector path evaluates the same physics
     through arithmetic in a different order.
     Handedness. A cold beam is driven by the scalar seed and by each circular pair of
     the same intensity. In both modes the pair (1, +i) must reproduce the scalar seed's
     energy modulation, and the pair (1, -i) must leave the beam unmodulated.
  6. Refusals. Tilt on a helical element. Tilt with the transcribed-Genesis maps.
  7. An imported field carrying Ey decides the run's planes, with or without the seed's
     polarization in the input file.

Run by the validation suite. Exits nonzero on failure.
"""

from __future__ import annotations

import argparse
import h5py
import shutil
import pathlib
import re
import subprocess
import sys

import numpy as np

import bank_bytes
import fieldio
from checkrec import group, purpose, record

from lucifer.flat import to_toml as to_groups

FAILED = False
TOL_HEL = 1e-12  # The scalar envelope is the co-rotating pair. The two paths differ by 7.2e-15.

NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 2048
  beam.bunch_charge = 8.0e-15
  beam.z_distribution = "GRID"
  beam.z_min = -4e-10
  beam.z_max = 4e-10
  beam.sig_pz = 8.804506566858e-05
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
  ran_seed = 777
  write_diag = T
{extra}&end
"""

UV = "wiggler::*[FEL_METHOD] = unaveraged\n"

# The paragraphs and the statements that the page of levels takes from this script. A
# statement says what a value is, what it is compared with and the reason for the bound
# where one is known.

PURPOSE = (
    "The section checks the radiation field of two polarization components, $(\\hat E_x, \\hat E_y)$ "
    "([](#sec-vector)), by symmetries and by identities of the program, with no reference file and no "
    "run of Genesis4. The lines of `tests/bmad/crossed_probe.bmad` consist of two planar undulators of "
    "40 periods with a drift between them, a round beam and no quadrupole. Both undulators are "
    "untilted in the first line and at a `tilt` of $\\pi/2$ in the second, and the third line, the "
    "crossed undulator, has the first untilted and the second tilted. The helical undulator of "
    "`tests/bmad/spont_probe.bmad` is used for the handedness of the helical polarization vector and "
    "for a field of two components that is read from a file. A check whose name states a model is "
    "made in the averaged and in the unaveraged model. The script is "
    "`tests/scripts/check_two_polarization.py`.")

ROTATION_PURPOSE = (
    "A line whose two undulators are tilted by $\\pi/2$ is the image of the untilted line under the "
    "exchange of $x$ and $y$. The untilted line is run with the beam as it is generated and a seed "
    "polarized in $x$. The tilted line is run with the same beam after the exchange of its two "
    "transverse planes, which `beam.swap_beam_xy` performs, and with a seed polarized in $y$ "
    "(`field.seed_polarization`). The exchange is applied to the generated beam because the generator "
    "draws the two planes in sequence, so that a beam generated for the tilted line is not the image "
    "of the other. Both runs are of a steady state at 3000 A.")
ROTATION_POWER_VALUE = (
    "The value is the largest difference of the power between the two runs, over the records of the "
    "diagnostic file, divided by the largest power of the untilted run. ")
ROTATION_POWER = {
    "averaged": ROTATION_POWER_VALUE + (
        "In the averaged model the two runs differ only through the value of $\\cos(\\pi/2)$ in "
        "floating point, which is $6\\times10^{-17}$ and not zero, so that the two powers agree to "
        "rounding. The bound of $10^{-8}$ lies above that level."),
    "unaveraged": ROTATION_POWER_VALUE + (
        "In the unaveraged model the untilted run has one component of the field, into which the "
        "transverse momentum along the direction of the oscillation alone is deposited. The tilted run "
        "has two components, and the transverse momentum in the other plane, which is that of the "
        "betatron motion, is deposited into the second. The bound of $10^{-5}$ admits this radiation."),
}
ROTATION_SWAP = (
    "The value is the largest relative difference, at the last record, between the rms size of the "
    "beam in $x$ in one of the two runs and the rms size in $y$ in the other, for both assignments of "
    "the runs. The bound is $10^{-8}$.")

CROSSED_PURPOSE = (
    "The crossed line consists of an untilted undulator, a drift and an undulator at a `tilt` of "
    "$\\pi/2$. A seed of 10 kW that is polarized in $x$ bunches the beam in the first undulator. The "
    "second undulator radiates from that bunching into the component $\\hat E_y$, since the bunching "
    "is longitudinal and does not depend on the polarization. The runs are of a steady state at "
    "3000 A, in each model. The reference of the component $\\hat E_x$ is the line in which a drift of "
    "the same length replaces the second undulator.")
ISOLATION = (
    "The value is $|\\ln(P_x/P_{\\mathrm{drift}})|$, where $P_x$ is the power of the component "
    "$\\hat E_x$ in the final dump of the field of the crossed line, and $P_{\\mathrm{drift}}$ is the "
    "power in the final dump of the line in which a drift of 0.60 m replaces the tilted undulator. The "
    "tilted undulator must not couple to $\\hat E_x$, so that this component is diffracted over its "
    "length and is not amplified. The bound is 0.05.")
AFTERBURNER = (
    "The value is the ratio $P_x/P_y$ of the powers of the two components in the final dump of the "
    "field of the crossed line. The component $\\hat E_y$ is radiated by the bunching that the seed "
    "produced in the first undulator. A component $\\hat E_y$ without power gives a value far above "
    "the bound, since the script then divides by $10^{-300}$ W. The bound is $1.28\\times10^{4}$.")
SPLIT = (
    "The value is the fraction of the power of the component $\\hat E_y$ that lies outside the split "
    "angle of the statistics file, `field/total/split_angle`, at the exit of the line. The power "
    "outside the angle, the total power less `field/total/power_inside_angle`, is taken at the exit "
    "and reduced by its value at the entrance of the tilted undulator, where the field is the "
    "component $\\hat E_x$ alone, and the difference is divided by the power of $\\hat E_y$ at the "
    "exit. A division of the power that was evaluated on $\\hat E_x$ alone would place the whole of "
    "$\\hat E_y$ outside the angle and give 1, and the bound is 0.5.")
MODE_RATIO = (
    "The value is $|\\ln(P_y^{\\mathrm{av}}/P_y^{\\mathrm{un}})|$, where the two powers are those of "
    "the component $\\hat E_y$ in the final dumps of the field of the crossed line in the averaged and "
    "in the unaveraged model. The bound is 0.5.")

WINDOW_PURPOSE = (
    "The crossed line is run in the unaveraged model in a window of 8 slices of one wavelength, with "
    "shot noise and with `run.keep_escaped_field` and `run.write_escaped`, so that the field leaves "
    "the window by slippage and the run writes the file of the pulse and the file of the escaped "
    "field. The checks are of the energy ledger with two components, of the two components in those "
    "files, of the size of the files as the statistics file states it, and of the independence of the "
    "result of the number of threads.")
LEDGER = (
    "The value is the largest deviation of the sum $E_{\\mathrm{beam}} + U + U_{\\mathrm{esc}} - "
    "U_{\\mathrm{sp}} + E_{\\mathrm{rad}}$ of the ledger ([](#sec-ledger)) from its value at the first "
    "record, divided by the turnover. The turnover is the sum of the absolute changes of $U$ from one "
    "record to the next and of the final absolute values of $U_{\\mathrm{esc}}$, $U_{\\mathrm{sp}}$ "
    "and $E_{\\mathrm{rad}}$. The kick and the deposit of the unaveraged model are duals in each "
    "component of the field separately, so that the sum is conserved with two components as it is "
    "with one. The bound is $10^{-3}$.")
BOTH_COMPONENTS = (
    "The value is 0 where the file that the name of the check states, `<out_root>-escaped.wf.h5` or "
    "`<out_root>-pulse.wf.h5` of the run with slippage, has the components `x` and `y` of its field "
    "record, and 1 otherwise. The bound of 0.5 separates the two values.")
PARAMS = (
    "The value is 0 where the group `lucifer/escaped` of the file of the escaped field contains the "
    "datasets `wavefrontParams` and `wavefrontParamsY`, each with one row of 25 values for each entry "
    "of `zTransmit`, and 1 otherwise. The second dataset contains the parameters of the component "
    "$\\hat E_y$ of each plane.")
PULSE_ROWS = (
    "The value is 0 where the datasets `zTransmit`, `wavefrontParams` and `wavefrontParamsY` of the "
    "group `lucifer/pulse` of the pulse file are equal, element by element, to those of the group "
    "`lucifer/escaped` of the file of the escaped field, and 1 otherwise. A plane without power has "
    "no moments, its row is NaN in both files, and two such rows are counted as equal.")
BANK_BYTES = (
    "The value is the relative difference between the number of bytes that the statistics file states "
    "for the pulse and the escaped field of the fundamental, `setup/bank_bytes_h1`, which the run "
    "writes before it tracks, and the sum of the sizes of the two files on disk. The stated number "
    "counts 16 bytes for each grid point of each component of each plane and the rows of the group of "
    "the program. It does not count the headers and the chunk index of HDF5, which amount to tens of "
    "kilobytes, and the bound of $10^{-2}$ admits them.")
BANK_MISSING = (
    "The check is recorded only where the statistics file states no bytes for the fundamental. Its "
    "value is then 1, which fails the bound of 0.5.")
THREADS = (
    "The value is 0 where the diagnostic file and the ledger of the run with slippage at 8 threads "
    "are identical, byte for byte, with those of a run at 1 thread that differs only in that it does "
    "not write the file of the escaped field, and 1 otherwise.")

HELICAL_PURPOSE = (
    "A helical element radiates the circular polarization that rotates with the electron. The scalar "
    "envelope represents it as one complex amplitude, and the field of two components as the pair "
    "$(1, +i)/\\sqrt2$ ([](#sec-vector)). The first check compares the two representations in a run "
    "from shot noise through the helical undulator of `spont_probe.bmad`. The others drive a beam of "
    "3 A and of a relative momentum spread of $10^{-12}$ with a seed of 1 GW, whose waist of 1 cm "
    "makes it uniform over the grid, in three forms of the same intensity: the scalar envelope and "
    "the pairs $(1, +i)/\\sqrt2$ and $(1, -i)/\\sqrt2$. They compare the rms energy spread at the "
    "exit, which is the modulation by the seed, in each model. A total power does not distinguish "
    "the two circular polarizations, and the modulation of the energy does.")
REANCHOR = (
    "The value is the largest difference of the power between two runs from shot noise in a window of "
    "8 slices, over the records and the slices of the diagnostic file, divided by the largest power of "
    "the run with the scalar envelope. Both runs have a seed of $10^{-30}$ W. In the second run the "
    "seed is polarized in $y$, which allocates the second component and has no other effect. The two "
    "runs evaluate the same radiation with arithmetic in a different order, and the bound of "
    "$10^{-12}$ is the constant `TOL_HEL` of the script.")
HAND_PLUS = (
    "The value is the relative difference between the rms energy spread at the exit of the run that "
    "is driven by the pair $(1, +i)/\\sqrt2$ and that of the run that is driven by the scalar "
    "envelope, both read from the last record of the diagnostic file. The pair that rotates with the "
    "electron must drive the beam as the scalar envelope does. The bound is $10^{-6}$.")
HAND_MINUS = (
    "The value is the ratio of the rms energy spread at the exit of the run that is driven by the pair "
    "$(1, -i)/\\sqrt2$ to that of the run that is driven by the scalar envelope. The pair that rotates "
    "against the electron acts on it at the beat of the two rotations, which averages to zero over "
    "whole periods. The unaveraged model retains a remainder from the ramps at the ends of the "
    "undulator, and the averaged model contains no beat. The bound is $10^{-2}$ in both models.")

REFUSALS_PURPOSE = (
    "A `tilt` is refused on a helical element and together with the transverse maps that were "
    "transcribed from Genesis4 ([](#sec-element)).")
REFUSE_HELICAL = (
    "The value is 0 where the run of the helical undulator of `spont_probe.bmad` with a `tilt` of "
    "0.3 rad ends with a nonzero status and its output contains `TILT ON A HELICAL FEL ELEMENT`, and "
    "1 otherwise.")
REFUSE_MAPS = (
    "The value is 0 where the run of the crossed line with `run.transport_model = \"genesis\"` ends "
    "with a nonzero status and its output contains `KNOW NO TILT`, and 1 otherwise.")

IMPORT_PURPOSE = (
    "A field that is read from `field.file` and has the component $\\hat E_y$ determines the "
    "components of the run, whether or not the input file states the polarization of the seed. A run "
    "of the helical undulator in a window of 8 slices, with a seed polarized in $y$, writes its "
    "initial beam and field under `run.load_only`. Two runs restart from those files with "
    "`beam.load_mode = \"keep\"`, the first without `field.seed_polarization` and the second with it.")
IMPORT_SAME = (
    "The value is 0 where the diagnostic file of the restart that states no polarization of the seed "
    "is identical, byte for byte, with that of the restart that states `field.seed_polarization = "
    "\"y\"`, and 1 otherwise.")
IMPORT_Y = (
    "The value is the ratio $P_x/P_y$ of the powers of the two components in the final dump of the "
    "field of the restart that states no polarization of the seed. A final dump without the component "
    "$\\hat E_y$ has no power in $y$, and the value is then far above the bound of $10^{3}$.")


def ss(nml):
    """Steady-state variant: a single slice, no slippage and no escape. This is the clean
    frame for the rotation and crossed-undulator physics. An 8-slice time-dependent window
    loses the whole field to slippage over this line, so these checks run in steady state
    while the ledger and thread checks stay time dependent. The slice has 3000 A. The
    charge of the window over its length is 2998 A, and that charge is not kept, since in
    one slice it is eight times that current."""
    out = nml.replace('  beam.z_distribution = "GRID"\n', "")
    out = out.replace("  beam.z_min = -4e-10\n", "")
    out = out.replace("  beam.z_max = 4e-10\n", "")
    out = out.replace("  beam.bunch_charge = 8.0e-15\n", "  beam.current = 3000\n")
    out = out.replace("  window_length = 8e-10\n", "")
    out = out.replace("  n_wavelength = 1\n", "")
    out = out.replace("  shot_noise = T\n", "")
    return out


def check(name, value, tol, note="", why=None):
    global FAILED
    ok = value <= tol
    print(f"--- {name}: {value:.3e} (check {tol:.0e}) {note} {'ok' if ok else '** FAIL **'}")
    record(name, value, tol, "max", ok, why)
    if not ok:
        FAILED = True


def run(exe, wd, name, text, threads="8"):
    (wd / (name + ".toml")).write_text(to_groups(text))
    r = subprocess.run([str(exe), name + ".toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})
    if r.returncode != 0:
        print(f"FAIL: {name} exited {r.returncode}:\n{r.stdout[-2500:]}\n{r.stderr[-800:]}")
        sys.exit(1)
    return r


def refuse(exe, wd, name, text, fragment):
    (wd / (name + ".toml")).write_text(to_groups(text))
    r = subprocess.run([str(exe), name + ".toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
    return r.returncode != 0 and fragment in (r.stdout + r.stderr)


def diag(wd, root):
    fn = wd / f"{root}.diag.txt"
    ns = int(re.search(r"nslice = (\d+)", fn.open().read(400)).group(1))
    return np.loadtxt(fn).reshape(-1, ns, 12)


def split_outside(wd, root):
    """The window power outside the split angle at the last record that took the field
    angle moments, the same at the record before it, and the y plane's power at the
    last. On the crossed line the records that take the moments are the element ends,
    so the one before the last is the y set's entrance, where the field is the x plane
    alone and its outside power is the x plane's own."""
    with h5py.File(wd / f"{root}.stats.h5") as h:
        p_in = np.asarray(h["field/total/power_inside_angle"])
        p_tot = np.asarray(h["field/total/power"])
        p_y = np.asarray(h["field/y/power"])
    live = np.where(np.isfinite(p_in).all(axis=1))[0]
    out = p_tot.sum(axis=1) - p_in.sum(axis=1)
    return float(out[live[-1]]), float(out[live[-2]]), float(p_y[live[-1]].sum())


def dump_power(wd, fname, component="x"):
    """Total power [W] in one polarization of a field dump, summed over every slice.

    One openPMD file carries both transverse polarizations as components of the
    electricField record, so the two are read out of one file rather than out of a file
    each. A component the file does not carry is no power: the tracker allocates the
    second component only for a field that can have one."""
    if component not in fieldio.components(wd / fname):
        return 0.0
    f = fieldio.read_field(wd / fname, component)
    return float(fieldio.field_power(f["u"], f["dx"], f["dy"]).sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--latdir", required=True)
    ap.add_argument("--workdir", required=True)
    args = ap.parse_args()

    exe = pathlib.Path(args.exe).resolve()
    latdir = pathlib.Path(args.latdir).resolve()
    wd = pathlib.Path(args.workdir).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    for lat in ("crossed_probe.bmad", "spont_probe.bmad"):
        (wd / lat).write_bytes((latdir / lat).read_bytes())

    (wd / "p2_y.bmad").write_text("call, file = crossed_probe.bmad\nuse, YLINE\n")
    (wd / "p2_c.bmad").write_text("call, file = crossed_probe.bmad\nuse, CROSSED\n")
    (wd / "p2_x_uv.bmad").write_text("call, file = crossed_probe.bmad\n" + UV)
    (wd / "p2_y_uv.bmad").write_text("call, file = crossed_probe.bmad\n" + UV + "use, YLINE\n")
    (wd / "p2_c_uv.bmad").write_text("call, file = crossed_probe.bmad\n" + UV + "use, CROSSED\n")
    (wd / "p2_xd.bmad").write_text(
        "call, file = crossed_probe.bmad\nDEQ: pipe, l = 0.60\n"
        "XDRIFT: line = (UNDX, D1, DEQ)\nuse, XDRIFT\n")
    (wd / "p2_xd_uv.bmad").write_text(
        "call, file = crossed_probe.bmad\n" + UV +
        "DEQ: pipe, l = 0.60\nXDRIFT: line = (UNDX, D1, DEQ)\nuse, XDRIFT\n")

    purpose(PURPOSE)
    with group("rotation", "The rotation of the line by a quarter turn", ROTATION_PURPOSE):
        # 1. Rotation identity.
        print("--- rotation identity (all-x vs all-y line with the swapped beam, SS):")
        for mode, xlat, ylat, tag in (("averaged", "crossed_probe.bmad", "p2_y.bmad", "av"),
                                      ("unaveraged", "p2_x_uv.bmad", "p2_y_uv.bmad", "uv")):
            run(exe, wd, f"p2x_{tag}", ss(NML.format(lat=xlat, root=f"p2x_{tag}", extra="")))
            run(exe, wd, f"p2y_{tag}", ss(NML.format(lat=ylat, root=f"p2y_{tag}",
                                          extra="  swap_beam_xy = T\n  seed_polarization = 'y'\n")))
            dx_, dy_ = diag(wd, f"p2x_{tag}"), diag(wd, f"p2y_{tag}")
            n = min(len(dx_), len(dy_))
            pwr = np.abs(dx_[:n, :, 2] - dy_[:n, :, 2]).max() / dx_[:n, :, 2].max()
            sw = max(np.abs(dx_[-1, :, 8] / dy_[-1, :, 9] - 1).max(),
                     np.abs(dx_[-1, :, 9] / dy_[-1, :, 8] - 1).max())
            # Averaged: machine precision, since both runs use the polarization-projected
            # coupling. Unaveraged: the x-run takes the scalar path, which by convention
            # deposits only the current in the wiggle direction. The y-run takes the vector
            # path, which also carries the tiny betatron-current radiation. That is a model
            # refinement of the vector path, and the tolerance of 1e-5 admits it.
            tol_p = 1e-8 if mode == "averaged" else 1e-5
            check(f"rotation, {mode}: power |x-run - y-run| / max, all records", pwr, tol_p,
                  why=ROTATION_POWER[mode])
            check(f"rotation, {mode}: beam-size swap identity at exit", sw, 1e-8, why=ROTATION_SWAP)

    with group("crossed", "The crossed undulator in a steady state", CROSSED_PURPOSE):
        # 2. Crossed undulator.
        print("--- crossed undulator (x-set then y-set; x-seeded; SS):")
        lnr_modes = {}
        for mode, clat, dlat, tag in (("averaged", "p2_c.bmad", "p2_xd.bmad", "av"),
                                      ("unaveraged", "p2_c_uv.bmad", "p2_xd_uv.bmad", "uv")):
            run(exe, wd, f"p2c_{tag}", ss(NML.format(lat=clat, root=f"p2c_{tag}", extra="")))
            run(exe, wd, f"p2r_{tag}", ss(NML.format(lat=dlat, root=f"p2r_{tag}", extra="")))
            px = dump_power(wd, f"p2c_{tag}-final.wf.h5", "x")
            py = dump_power(wd, f"p2c_{tag}-final.wf.h5", "y")
            p_ref = dump_power(wd, f"p2r_{tag}-final.wf.h5", "x")
            iso = abs(np.log(px / p_ref))
            check(f"crossed, {mode}: x-field gain ISOLATION through the y set, |ln(Px/P_drift)|",
                  iso, 5e-2, note="(the y set must only diffract Ex)", why=ISOLATION)
            # The y set radiates from the bunching that the seed gave the beam in the x set,
            # so that Py goes as the square of the current, and Px/Py is 7.3e3 at 3000 A. A y
            # plane that stayed dark has no power at all.
            check(f"crossed, {mode}: afterburner floor, Px/Py (y must light up)",
                  px / max(py, 1e-300), 1.28e4, note=f"(Py/Px = {py/max(px,1e-300):.3e})", why=AFTERBURNER)
            # The split counts both planes. The y plane's share outside the split is the
            # exit's outside power less the x plane's own, read at the y set's entrance, over
            # the y power. A split taken on the x plane alone puts the whole y plane outside
            # and reads 1 here, whatever the y plane's shape.
            out_exit, out_x, p_y = split_outside(wd, f"p2c_{tag}")
            check(f"crossed, {mode}: the y plane's share outside the split, "
                  "(outside at exit - the x plane's own) / Py", (out_exit - out_x) / p_y, 0.5,
                  note="(a split on the x plane alone reads 1)", why=SPLIT)
            lnr_modes[mode] = (px, py)
        lnr = abs(np.log(lnr_modes["averaged"][1] / lnr_modes["unaveraged"][1]))
        check("crossed: averaged vs unaveraged y-power, |ln ratio| (priced)", lnr, 0.5, why=MODE_RATIO)

    with group("crossed-window", "The crossed undulator in a window with slippage", WINDOW_PURPOSE):
        # 3. Ledger on a time-dependent crossed unaveraged run, with slippage and escape live.
        r_uv = run(exe, wd, "p2t_uv", NML.format(lat="p2_c_uv.bmad", root="p2t_uv",
                                                 extra="  keep_escaped_field = T\n  write_escaped = T\n"))
        led = np.loadtxt(wd / "p2t_uv.ledger.txt")
        etot = led[:, 1] + led[:, 2] + led[:, 4] - led[:, 5] + led[:, 6]
        turn = np.abs(np.diff(led[:, 2])).sum() + abs(led[-1, 4]) + abs(led[-1, 5]) + abs(led[-1, 6])
        check("crossed: unaveraged TD ledger closure, both components",
              np.abs(etot - etot[0]).max() / max(turn, 1e-300), 1e-3, why=LEDGER)

        # 3b. Both polarizations of the escaped light and of the pulse sit in one file each,
        #     as components x and y of its field record, with the y component's params beside
        #     the x component's.
        for what in ("escaped", "pulse"):
            comps = fieldio.components(wd / f"p2t_uv-{what}.wf.h5")
            check(f"crossed: the {what} file carries both polarizations (0 = yes)",
                  0.0 if comps == ("x", "y") else 1.0, 0.5, note=f"[components {comps}]", why=BOTH_COMPONENTS)
        with h5py.File(wd / "p2t_uv-escaped.wf.h5") as h5:
            g = h5["lucifer/escaped"]
            both = "wavefrontParams" in g and "wavefrontParamsY" in g \
                and g["wavefrontParams"].shape == g["wavefrontParamsY"].shape == (len(g["zTransmit"]), 25)
        check("crossed: the escaped file's params come per polarization, one row per plane (0 = yes)",
              0.0 if both else 1.0, 0.5, why=PARAMS)
        with h5py.File(wd / "p2t_uv-escaped.wf.h5") as he, h5py.File(wd / "p2t_uv-pulse.wf.h5") as hp:
            # An empty plane has no moments, and its row is NaN in both files.
            same = all(np.array_equal(he["lucifer/escaped/" + k][...], hp["lucifer/pulse/" + k][...], equal_nan=True)
                       for k in ("zTransmit", "wavefrontParams", "wavefrontParamsY"))
        check("crossed: the pulse's lucifer/pulse rows equal the escaped file's, both polarizations (0 = yes)",
              0.0 if same else 1.0, 0.5, why=PULSE_ROWS)

        # 3c. The stats file states the bank's bytes before the run tracks, both components in
        #     each file. The run keeps the escaped file, so the statement is the two files.
        n_rot, members = bank_bytes.stated(wd / "p2t_uv.stats.h5")
        on_disk = sum(bank_bytes.kept(wd, "p2t_uv", 1))
        if 1 in members:
            check("crossed: the stated pulse and escaped files vs on disk, both polarizations, rel",
                  abs(members[1][0] / on_disk - 1), bank_bytes.TOLERANCE,
                  note=f"[{n_rot} slices, {members[1][0]:.4e} stated, {on_disk} on disk]", why=BANK_BYTES)
        else:
            check("crossed: the header states the bank (0 = yes)", 1.0, 0.5, why=BANK_MISSING)

        # 4. Thread identity on the time-dependent crossed unaveraged run.
        run(exe, wd, "p2t_uv1", NML.format(lat="p2_c_uv.bmad", root="p2t_uv1",
                                           extra="  keep_escaped_field = T\n"), threads="1")
        same = all((wd / f"p2t_uv{s}").read_bytes() == (wd / f"p2t_uv1{s}").read_bytes()
                   for s in (".diag.txt", ".ledger.txt"))
        check("crossed: 1-thread vs 8-thread byte-identical (0 = yes)", 0.0 if same else 1.0, 0.5,
              why=THREADS)

    with group("helical", "The two representations and the handedness of a helical undulator",
               HELICAL_PURPOSE):
        # 5. Helical re-anchor: the scalar path against the vector path, on real physics.
        #    This is a dark time-dependent run with physical shot noise. A quiet start's
        #    dark power is the numerical floor and means nothing to compare. The helical
        #    quiver's spontaneous radiation is purely co-rotating. The scalar envelope holds
        #    it whole and the vector path splits it into (Ex, Ey). The total power must
        #    agree. A negligible y seed, 1e-30 W, forces Ey live.
        (wd / "p2_hel.bmad").write_text("call, file = spont_probe.bmad\n")
        run(exe, wd, "p2h_v0", NML.format(lat="p2_hel.bmad", root="p2h_v0",
                                          extra="  seed_polarization = 'y'\n").replace(
                                          "seed_power = 1e4", "seed_power = 1e-30"))
        run(exe, wd, "p2h_s0", NML.format(lat="p2_hel.bmad", root="p2h_s0", extra="").replace(
                                          "seed_power = 1e4", "seed_power = 1e-30"))
        ds_, dv_ = diag(wd, "p2h_s0"), diag(wd, "p2h_v0")
        n = min(len(ds_), len(dv_))
        hel = np.abs(dv_[:n, :, 2] - ds_[:n, :, 2]).max() / ds_[:n, :, 2].max()
        check("helical re-anchor: vector vs scalar path, shot-noise power", hel, TOL_HEL,
              note="(co-rotating radiation, two representations)", why=REANCHOR)

        # 5b. Handedness. A total power cannot tell the two circular polarizations apart.
        #     The averaged vector once carried the counter-rotating pair while the unaveraged
        #     Lorentz force selected the co-rotating one, so a seed drove one mode and not
        #     the other. A cold, nearly chargeless beam is driven by a uniform seed as the
        #     scalar envelope and as each circular pair of the same total intensity. The rms
        #     energy modulation at the exit says which pair the mode couples to. Both modes
        #     must prefer (1, +i), and each must reproduce its scalar seed with it.
        print("--- helical handedness (seeded, cold, both modes):")
        (wd / "p2_hel_uv.bmad").write_text("call, file = spont_probe.bmad\n" + UV)
        #     The seed is strong and the beam cold enough that the modulation is the seed's:
        #     a uniform 1e9 W seed modulates by about 1 keV where the beam's own spread at
        #     sig_pz = 1e-12 is a few meV, so the counter-rotating pair's residue is read
        #     against the modulation and not against the spread it started with.
        cold = ss(NML).replace("seed_waist_size = 30e-6", "seed_waist_size = 1e-2").replace(
            "seed_power = 1e4", "seed_power = 1e9").replace(
            "beam.sig_pz = 8.804506566858e-05", "beam.sig_pz = 1e-12").replace(
            "beam.current = 3000", "beam.current = 3")
        run(exe, wd, "p2s_src", cold.format(lat="p2_hel.bmad", root="p2s_src",
                                            extra="  write_initial = T\n  load_only = T\n"))

        def circular(src, dst, sign):
            """The scalar seed as the pair (1, sign i)/sqrt2 of the same total intensity."""
            shutil.copy(src, dst)
            with h5py.File(dst, "r+") as h5:
                m = h5["data"][sorted(h5["data"])[0]]["meshes/electricField"]
                x = m["x"][...] / np.sqrt(2.0)
                m["x"][...] = x
                y = m.create_dataset("y", data=sign * 1j * x)
                for k, v in m["x"].attrs.items():
                    y.attrs[k] = v

        circular(wd / "p2s_src-initial.wf.h5", wd / "p2s_plus.wf.h5", +1)
        circular(wd / "p2s_src-initial.wf.h5", wd / "p2s_minus.wf.h5", -1)
        for mode, lat in (("averaged", "p2_hel.bmad"), ("unaveraged", "p2_hel_uv.bmad")):
            sig = {}
            for tag, ff in (("scalar", "p2s_src-initial.wf.h5"), ("plus", "p2s_plus.wf.h5"),
                            ("minus", "p2s_minus.wf.h5")):
                root = f"p2s_{mode[:2]}_{tag}"
                run(exe, wd, root, cold.format(lat=lat, root=root,
                    extra=f'  beam.file = "p2s_src-initial.beam.h5"\n  field.file = "{ff}"\n'
                          '  load_mode = "keep"\n'))
                sig[tag] = float(diag(wd, root)[-1, 0, 7])
            check(f"handedness, {mode}: the pair (1, +i) reproduces the scalar seed's energy modulation",
                  abs(sig["plus"] - sig["scalar"]) / sig["scalar"], 1e-6,
                  note=f"({sig['plus']:.4f} vs {sig['scalar']:.4f} eV)", why=HAND_PLUS)
            # The counter-rotating pair still drives the electron at the beat of the two
            # rotations. The beat averages to nothing over whole periods and leaves a residue
            # from the ramps: 1e-3 of the modulation in the unaveraged mode here, and 4e-6 in
            # the averaged mode, which carries no beat at all. Both are under the 1e-2 level.
            check(f"handedness, {mode}: the pair (1, -i) leaves the beam unmodulated",
                  sig["minus"] / sig["scalar"], 1e-2, note=f"({sig['minus']:.3e} eV)", why=HAND_MINUS)

    with group("refusals", "The refusals of a tilt", REFUSALS_PURPOSE):
        # 6. Refusals.
        (wd / "p2_hel_tilt.bmad").write_text("call, file = spont_probe.bmad\nUNDS[tilt] = 0.3\n")
        ok1 = refuse(exe, wd, "p2f1", NML.format(lat="p2_hel_tilt.bmad", root="p2f1", extra=""),
                     "TILT ON A HELICAL FEL ELEMENT")
        # The transcribed maps are a run switch, transport_model, so the input file asks for them.
        (wd / "p2_tr_tilt.bmad").write_text(
            "call, file = crossed_probe.bmad\nuse, CROSSED\n")
        ok2 = refuse(exe, wd, "p2f2", NML.format(lat="p2_tr_tilt.bmad", root="p2f2",
                     extra='  transport_model = "genesis"\n'), "KNOW NO TILT")
        check("refusal: tilt on helical (0 = yes)", 0.0 if ok1 else 1.0, 0.5, why=REFUSE_HELICAL)
        check("refusal: tilt with transcribed maps (0 = yes)", 0.0 if ok2 else 1.0, 0.5, why=REFUSE_MAPS)

    with group("import", "A field of two components read from a file", IMPORT_PURPOSE):
        # 7. An imported vector field decides the run's planes. When the state was set at
        #    lattice setup from the seed's polarization and the tilts alone, a file carrying
        #    Ey under an input file that stated no polarization left the run at one plane. The stats
        #    and the device allocated one plane and the first record wrote past it: an array
        #    bound in the debug build and a bus error in the production one. The source here
        #    writes a y-seeded eight-slice field on the untilted helical line. The restart
        #    from it omits the seed's polarization, against the control that states it.
        print("--- an imported vector field sets the polarization state (TD, helical):")
        run(exe, wd, "p2i_src", NML.format(lat="p2_hel.bmad", root="p2i_src",
                                           extra="  seed_polarization = 'y'\n  write_initial = T\n"
                                                 "  load_only = T\n"))
        load = ('  beam.file = "p2i_src-initial.beam.h5"\n  field.file = "p2i_src-initial.wf.h5"\n'
                '  load_mode = "keep"\n')
        run(exe, wd, "p2i_def", NML.format(lat="p2_hel.bmad", root="p2i_def", extra=load))
        run(exe, wd, "p2i_y", NML.format(lat="p2_hel.bmad", root="p2i_y",
                                         extra=load + "  seed_polarization = 'y'\n"))
        same = (wd / "p2i_def.diag.txt").read_bytes() == (wd / "p2i_y.diag.txt").read_bytes()
        check("import: the restart without the seed's polarization runs as the one with it (0 = yes)",
              0.0 if same else 1.0, 0.5, why=IMPORT_SAME)
        py = dump_power(wd, "p2i_def-final.wf.h5", "y")
        px = dump_power(wd, "p2i_def-final.wf.h5", "x")
        check("import: the y plane is carried to the end (Py/Px floor)", 1.0 / max(py / max(px, 1e-300), 1e-300),
              1e3, note=f"(Py/Px = {py/max(px,1e-300):.3e})", why=IMPORT_Y)

    if FAILED:
        print("two-polarization checks: FAIL")
        sys.exit(1)
    print("two-polarization checks: PASS")


if __name__ == "__main__":
    sys.exit(main())
