#!/usr/bin/env python3
"""
An FEL element's x_offset, y_offset, kx, hkick and vkick, against Bmad's own tracking
(manual sec-element, validation.md val-element-offsets). Bmad only.

One short planar wiggler (offset_probe.bmad, 40 periods, Benchmark1-SASE energy and
aw) carries, in turn, nothing, an offset, a kx, a kick, and all three. A beam of 256
particles is tracked through each with the radiation off, a dark run with a quiet
start and no shot noise, so the orbits are the magnetic optics alone, four ways:

  bs   Bmad's own bmad_standard, track_a_wiggler. The averaged FEL mode's transverse
       maps are this routine's, flattened per step, so the two must agree on what
       each attribute does to the step discretization of the octupole term.
  rk   Bmad's own runge_kutta through the planar field, the physics reference. The
       exit orbit carries the undulation, which the averaged mode leaves out and the
       ramped unaveraged run ends without, so the comparison is made on
       differences: what the attribute changes at the exit, particle by particle.
  avg  The averaged FEL mode, whose maps take the offset, the kx strengths and the
       half kicks at the faces as track_a_wiggler does.
  uv   The unaveraged FEL mode with its default ramps of two periods at each end. Its
       field is the vector potential of Bmad's planar model with kx, about the offset
       axis, under the envelope of the ramps, with the kicks as a uniform field over
       the element.

For each attribute and each tracker, d = exit(attribute) - exit(none) per particle,
in x, y, px and py. The checks hold max |d_avg - d_bs| / max |d_bs| at the level of
the octupole term, and max |d_avg - d_rk| / max |d_rk| and max |d_uv - f d_rk| /
max |d_rk| at the model level, where f = 1 - 5 l_ramp / (4 L) is the share of the
focusing integral that the ramps leave. The kicks of the two FEL modes are checked
against the attribute: px moves by hkick and x by L hkick / 2. What Bmad's own two
trackers give for a kick is printed and not held. All the attributes together are held
to the sum of the three cases. Two refusals are matched on their messages, kx on a
helical element and a pitched element.

Run by the validation suite. Exits nonzero on failure.
"""

from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

import numpy as np

from checkrec import group, purpose, record
from lucifer.beam import read_slices
from lucifer.flat import to_toml as to_groups

import pool

LAMBDA0 = 1e-10
L_UND = 0.60
L_RAMP = 2 * 0.015                   # the default unaveraged ramp, 2 periods at each end
P0_MC = np.sqrt(11357.82**2 - 1)     # the dumps' px are gamma beta; Bmad's px/p0 divides by this
X_OFF, Y_OFF = 3e-5, -2e-5
KX = 2 * 2 * np.pi / 0.015           # 2 k_u: a strong roll-off, cos(kx x) = 1 - 3e-4 at 30 um
HKICK, VKICK = 2e-6, -3e-6

FAILED = False

NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 256
  beam.current = 2.99792458
  beam.sig_pz = 1e-12
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beamlet_size = 4
  seed_power = 0
  seed_waist_size = 30e-6
  grid_n_pts = 33
  grid_half_width = 2e-4
  shot_noise = F
  ran_seed = 4242
{extra}&end
"""

CASES = {
    "none": "",
    "offset": f"UNDS[x_offset] = {X_OFF}\nUNDS[y_offset] = {Y_OFF}\n",
    "kx": f"UNDS[kx] = {KX}\n",
    "kick": f"UNDS[hkick] = {HKICK}\nUNDS[vkick] = {VKICK}\n",
    "all": (f"UNDS[x_offset] = {X_OFF}\nUNDS[y_offset] = {Y_OFF}\nUNDS[kx] = {KX}\n"
            f"UNDS[hkick] = {HKICK}\nUNDS[vkick] = {VKICK}\n"),
}

# The four trackers: the lattice lines that select each, and the input keys each needs.
TRACKERS = {
    "bs": ("UNDS[fel_method] = off\nUNDS[tracking_method] = bmad_standard\n",
           "  reference_run = T\n"),
    "rk": ("UNDS[fel_method] = off\nUNDS[tracking_method] = runge_kutta\nUNDS[num_steps] = 400\n",
           "  reference_run = T\n"),
    "avg": ("", ""),
    "uv": ("UNDS[fel_method] = unaveraged\n", ""),
}

# The paragraphs and the statements that the page of levels takes from this script. A
# statement says what a value is, what it is compared with and the reason for the bound
# where one is known.

PURPOSE = (
    "The section checks the attributes `x_offset`, `y_offset`, `kx`, `hkick` and `vkick` of an FEL "
    "element ([](#sec-element)) against the tracking of Bmad, with no run of Genesis4. The planar "
    "undulator of `tests/bmad/offset_probe.bmad`, of 40 periods and a length $L$ of 0.60 m, has in "
    "turn no attribute, the two offsets, a `kx` of $2k_u$, the two kicks, and all of them together. A "
    "beam of 256 particles without shot noise and without a seed is tracked through each case in four "
    "ways: by `bmad_standard` and by `runge_kutta` of Bmad, under `run.reference_run`, by the averaged "
    "model and by the unaveraged model with its default ramps. Every comparison is of the change $d$ "
    "that an attribute produces in the coordinates $x$, $y$, $p_x/p_0$ and $p_y/p_0$ of each particle "
    "at the exit, relative to the case without an attribute, because the orbit at the exit of "
    "`runge_kutta` contains the oscillation in the undulator, which the averaged model omits. The "
    "bounds were set after a first measurement without bounds. The script is "
    "`tests/scripts/check_element_offsets.py`.")

FOCUSING_PURPOSE = (
    "An offset of the element displaces the axis about which both models focus, and a `kx` divides "
    "the focusing between the two transverse planes. For two trackers the changes $d$ are compared "
    "separately in the pair of positions and in the pair of momenta, as the largest difference over "
    "the particles divided by the largest $|d|$ of the reference, and the value of a check is the "
    "larger of the two ratios.")
AVERAGED_BS = (
    "The value is $\\max|d_{\\mathrm{av}} - d_{\\mathrm{bs}}|/\\max|d_{\\mathrm{bs}}|$ between the "
    "averaged model and `bmad_standard`, for the attribute that the name of the check states. The "
    "transverse map of the averaged model is that of `track_a_wiggler`, applied at each step "
    "([](#sec-undbmad)), so that the two differ only through the discretization of the octupole term "
    "over the steps. The bound is $10^{-4}$ for the offsets and $2\\times10^{-5}$ for the `kx`.")
AVERAGED_RK = (
    "The value is $\\max|d_{\\mathrm{av}} - d_{\\mathrm{rk}}|/\\max|d_{\\mathrm{rk}}|$ between the "
    "averaged model and `runge_kutta` of Bmad, which integrates the field of the planar model in 400 "
    "steps. The difference is that between the map of a periodic undulator and the integration of its "
    "field. The bound is $3\\times10^{-3}$ for the offsets and $2\\times10^{-2}$ for the `kx`.")
UNAVERAGED_RK = (
    "The value is $\\max|d_{\\mathrm{un}} - f\\,d_{\\mathrm{rk}}|/\\max|d_{\\mathrm{rk}}|$ between the "
    "unaveraged model and `runge_kutta` of Bmad, with $f = 1 - \\tfrac54\\,l_{\\mathrm{ramp}}/L$. The "
    "$\\sin^2$ ramps of two periods at each end of the unaveraged element reduce the integral of its "
    "focusing to the fraction $f$ of that of the field without ramps, which `runge_kutta` integrates. "
    "The script prints the value without the factor beside it. The bound is $3\\times10^{-3}$ for the "
    "offsets and $2\\times10^{-2}$ for the `kx`.")

KICKS_PURPOSE = (
    "The kicks `hkick` and `vkick` are the changes of $p_x/p_0$ and $p_y/p_0$ over the element. The "
    "averaged model applies half of a kick at each face of the element, and the unaveraged model "
    "integrates it as a uniform field over the length. Each model, `avg` for the averaged and `uv` "
    "for the unaveraged one, is compared with the attribute itself through the mean change, over the "
    "particles, of a momentum and of a position at the exit. The script prints the same ratios for "
    "`bmad_standard` and for `runge_kutta` of Bmad and does not check them.")
KICK_PX = (
    "The value is $|\\langle d_{p_x}\\rangle/h_{\\mathrm{kick}} - 1|$, where $\\langle d_{p_x}\\rangle$ "
    "is the mean change of $p_x/p_0$ at the exit. The horizontal plane of the planar element has no "
    "focusing, so that the change is equal to the kick. The bound is $10^{-12}$ for the averaged model "
    "and $10^{-9}$ for the unaveraged model.")
KICK_X = (
    "The value is $|\\langle d_x\\rangle/(L\\,h_{\\mathrm{kick}}/2) - 1|$, where $\\langle d_x\\rangle$ "
    "is the mean change of $x$ at the exit. In a plane without focusing the displacement at the exit "
    "is $L\\,h_{\\mathrm{kick}}/2$, both for half of the kick at each face and for a uniform "
    "deflection over the length. The bound is $10^{-10}$ for the averaged model and $10^{-7}$ for the "
    "unaveraged model.")
KICK_PY = (
    "The value is $|\\langle d_{p_y}\\rangle/v_{\\mathrm{kick}} - 1|$, where $\\langle d_{p_y}\\rangle$ "
    "is the mean change of $p_y/p_0$ at the exit. The vertical plane has the natural focusing of the "
    "planar element, which changes the momentum at the exit slightly, and the bound of "
    "$2\\times10^{-4}$ admits that change in both models.")
KICK_Y = (
    "The value is $|\\langle d_y\\rangle/(L\\,v_{\\mathrm{kick}}/2) - 1|$, where $\\langle d_y\\rangle$ "
    "is the mean change of $y$ at the exit. The vertical plane has the natural focusing of the planar "
    "element, which changes the displacement at the exit slightly, and the bound of $2\\times10^{-4}$ "
    "admits that change in both models.")

COMPOSITION_PURPOSE = (
    "With the offsets, the `kx` and the kicks on the element together, the change of the orbit at the "
    "exit is compared with the sum of the changes of the three separate cases, in each model.")
COMPOSITION = (
    "The value is formed from the change $d_{\\mathrm{all}}$ with all attributes and the sum $s$ of "
    "the changes of the three separate cases, in the model that the name of the check states. It is "
    "the larger, over the pair of positions and the pair of momenta, of $\\max|d_{\\mathrm{all}} - "
    "s|/\\max|s|$, multiplied by the ratio of the largest element of $|s|$ to the largest element of "
    "$|d_{\\mathrm{all}}|$ over all four coordinates. The bound is 0.05.")

REFUSALS_PURPOSE = (
    "A `kx` on a helical element and a pitch of an FEL element are refused at setup "
    "([](#sec-element)).")
REFUSE_KX = (
    "The check passes where the output of a run of the helical undulator of `spont_probe.bmad` with "
    "`kx = 100` contains the message `KX ON A HELICAL FEL ELEMENT HAS NO MEANING`. The exit status of "
    "the run is not examined.")
REFUSE_PITCH = (
    "The check passes where the output of a run of the probe with an `x_pitch` of $10^{-6}$ contains "
    "the message `A PITCHED FEL ELEMENT IS NOT CARRIED`. The exit status of the run is not examined.")


def check(name, value, bound, note="", why=None):
    """One-sided: value <= bound."""
    global FAILED
    ok = value <= bound
    print(f"--- {name}: {value:.4e} (check <= {bound:.2e}) {note} {'ok' if ok else '** FAIL **'}")
    record(name, value, bound, "max", ok, why)
    if not ok:
        FAILED = True


def check_message(name, text, needle, why=None):
    global FAILED
    ok = needle in text
    print(f"--- {name}: {'matched' if ok else '** FAIL **'}")
    record(name, None, None, "bool", ok, why)
    if not ok:
        FAILED = True
        print(text[-1500:])


def run(exe, wd, name, text, threads="2", expect_fail=False):
    (wd / (name + ".toml")).write_text(to_groups(text))
    r = subprocess.run([str(exe), name + ".toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})
    if expect_fail:
        return r
    if r.returncode != 0:
        print(f"FAIL: {name} exited {r.returncode}:\n{r.stdout[-2500:]}\n{r.stderr[-800:]}")
        sys.exit(1)
    return r


def exit_orbit(wd, root):
    """(x, y, px, py) of every particle at the exit, from the final dump, in load order."""
    s = read_slices(wd / f"{root}-final.beam.h5", wavelength=LAMBDA0)
    assert len(s) == 1, f"{root}: {len(s)} slices, one expected"
    return np.stack([s[0]["x"], s[0]["y"], s[0]["px"], s[0]["py"]])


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
    for lat in ("offset_probe.bmad", "spont_probe.bmad"):
        (wd / lat).write_bytes((latdir / lat).read_bytes())

    # One lattice file per tracker and case, each a call of the probe plus its lines.
    jobs = []
    for tr, (lines, extra) in TRACKERS.items():
        for case, attrs in CASES.items():
            lat = f"op_{tr}_{case}.bmad"
            (wd / lat).write_text("call, file = offset_probe.bmad\n" + lines + attrs)
            root = f"op_{tr}_{case}"
            jobs.append(lambda lat=lat, root=root, extra=extra:
                        run(exe, wd, root, NML.format(lat=lat, root=root, extra=extra)))
    pool.run_all(jobs, threads_per_job=2)

    orb = {(tr, case): exit_orbit(wd, f"op_{tr}_{case}") for tr in TRACKERS for case in CASES}
    d = {(tr, case): orb[(tr, case)] - orb[(tr, "none")] for tr in TRACKERS for case in CASES
         if case != "none"}
    for key in d:
        d[key][2:4] /= P0_MC                     # px, py as px/p0 and py/p0, Bmad's vec(2), vec(4)

    def rel(a, b, scale=1.0):
        """max |a - scale b| over max |b|, per coordinate pair (x, y) and (px, py), the larger."""
        out = 0.0
        for rows in ((0, 1), (2, 3)):
            num = np.abs(a[rows, :] - scale * b[rows, :]).max()
            den = np.abs(b[rows, :]).max()
            out = max(out, num / den)
        return out

    purpose(PURPOSE)
    with group("focusing", "The offsets and the transverse wavenumber", FOCUSING_PURPOSE):
        # The focusing attributes, offset and kx: the averaged mode against the map it was
        # flattened from, then both modes against Bmad's integrator. The unaveraged field's
        # sin^2 ramps hold the focusing integral at (1 - 5 l_ramp / 4 L) of the hard-edged
        # one (manual sec-unaveraged), and the comparison takes that factor; the raw
        # ratio is printed beside it.
        f_ramp = 1 - 1.25 * L_RAMP / L_UND
        for case in ("offset", "kx"):
            print(f"--- {case}: max |d_rk| x,y {np.abs(d[('rk', case)][0:2]).max():.3e} m, "
                  f"px,py {np.abs(d[('rk', case)][2:4]).max():.3e} rad")
            check(f"{case}: averaged against bmad_standard, max |d_avg - d_bs| / max |d_bs|",
                  rel(d[("avg", case)], d[("bs", case)]), BOUNDS["avg_bs"][case], why=AVERAGED_BS)
            check(f"{case}: averaged against runge_kutta, max |d_avg - d_rk| / max |d_rk|",
                  rel(d[("avg", case)], d[("rk", case)]), BOUNDS["avg_rk"][case], why=AVERAGED_RK)
            check(f"{case}: unaveraged against runge_kutta with the ramp factor, "
                  f"max |d_uv - f d_rk| / max |d_rk|",
                  rel(d[("uv", case)], d[("rk", case)], f_ramp), BOUNDS["uv_rk"][case],
                  note=f"(f = {f_ramp:.4f}; without it {rel(d[('uv', case)], d[('rk', case)]):.3e})",
                  why=UNAVERAGED_RK)

    with group("kicks", "The kicks", KICKS_PURPOSE):
        # The kicks, against the attribute itself: px by hkick and x by L hkick / 2, and the
        # same in y, in both FEL modes. The y plane carries the natural focusing, so its two
        # move by a part in 1e4 from the drift values. Bmad's own two trackers are printed
        # for the record and not held. At release 20261122-0 both give the kick, 1.0000 in
        # each ratio. At 20261023-0 bmad_standard applied a wiggler's kick twice, once
        # through offset_particle and once through the kick folded into its multipoles, and
        # runge_kutta's planar field carried no kick.
        for tr in ("avg", "uv"):
            dk = d[(tr, "kick")]
            check(f"kick: {tr} |d_px / hkick - 1|", abs(dk[2].mean() / HKICK - 1), BOUNDS["kick"][tr][0],
                  why=KICK_PX)
            check(f"kick: {tr} |d_x / (L hkick / 2) - 1|", abs(dk[0].mean() / (L_UND * HKICK / 2) - 1),
                  BOUNDS["kick"][tr][1], why=KICK_X)
            check(f"kick: {tr} |d_py / vkick - 1|", abs(dk[3].mean() / VKICK - 1), BOUNDS["kick"][tr][2],
                  why=KICK_PY)
            check(f"kick: {tr} |d_y / (L vkick / 2) - 1|", abs(dk[1].mean() / (L_UND * VKICK / 2) - 1),
                  BOUNDS["kick"][tr][3], why=KICK_Y)
        for tr in ("bs", "rk"):
            dk = d[(tr, "kick")]
            print(f"--- kick: Bmad's {tr}, for the record: d_px / hkick {dk[2].mean() / HKICK:.4f}, "
                  f"d_x / (L hkick / 2) {dk[0].mean() / (L_UND * HKICK / 2):.4f}")

    with group("composition", "All the attributes together", COMPOSITION_PURPOSE):
        # All three at once compose: d_all against the sum of the three, in both modes.
        for tr in ("avg", "uv"):
            s3 = d[(tr, "offset")] + d[(tr, "kx")] + d[(tr, "kick")]
            check(f"all: {tr} max |d_all - (d_offset + d_kx + d_kick)| / max |d_all|",
                  rel(d[(tr, "all")], s3) * np.abs(s3).max() / np.abs(d[(tr, "all")]).max(),
                  BOUNDS["all"][tr], why=COMPOSITION)

    with group("refusals", "The refusals", REFUSALS_PURPOSE):
        # Refusals: kx on a helical element, and a pitched element.
        (wd / "op_helical_kx.bmad").write_text("call, file = spont_probe.bmad\nUNDS[kx] = 100\n")
        r = run(exe, wd, "op_helical_kx", NML.format(lat="op_helical_kx.bmad", root="op_helical_kx", extra=""),
                expect_fail=True)
        check_message("refusal: kx on a helical element", r.stdout + r.stderr,
                      "KX ON A HELICAL FEL ELEMENT HAS NO MEANING", why=REFUSE_KX)
        (wd / "op_pitch.bmad").write_text("call, file = offset_probe.bmad\nUNDS[x_pitch] = 1e-6\n")
        r = run(exe, wd, "op_pitch", NML.format(lat="op_pitch.bmad", root="op_pitch", extra=""),
                expect_fail=True)
        check_message("refusal: a pitched element", r.stdout + r.stderr,
                      "A PITCHED FEL ELEMENT IS NOT CARRIED", why=REFUSE_PITCH)

    if FAILED:
        print("FAIL: element-offsets checks")
        sys.exit(1)
    print("--- element-offsets checks: all ok")


# Measured first with every bound at infinity, then set (validation.md,
# val-element-offsets). The averaged mode against bmad_standard carries the octupole
# term's step discretization alone. The two modes against runge_kutta are the model:
# the flattened periodic map and the ramped integration against Bmad's integrator.
BOUNDS = {
    "avg_bs": {"offset": 1e-4, "kx": 2e-5},
    "avg_rk": {"offset": 3e-3, "kx": 2e-2},
    "uv_rk": {"offset": 3e-3, "kx": 2e-2},
    "kick": {"avg": [1e-12, 1e-10, 2e-4, 2e-4], "uv": [1e-9, 1e-7, 2e-4, 2e-4]},
    "all": {"avg": 5e-2, "uv": 5e-2},
}

if __name__ == "__main__":
    main()
