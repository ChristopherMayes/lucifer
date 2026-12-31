#!/usr/bin/env python3
"""
Seam-wake checks: Bmad element sr wakes applied across the whole time window
(validation.md, val-bmad-element-wakes-across). No Genesis run is involved. The checks
are self-referenced or against the transcribed wake model, wake_on. Every wake figure is
an A-B difference between a run with the wake and a bit-identical run without it, on a
single one-step wiggler. The FEL evolution cancels exactly, so what remains is the kick.

Checks:

  ramp      Closed form. A constant pseudomode (k = 0, phi = 0.25, damp = 0) on a
            uniform cold beam. Bmad's wake is W(dz) = amp*exp(damp*dz)*sin(2pi*phi + k*dz)
            with self = W(0)/2, so Delta_pz(particle) = -(l*amp/p0c) * (Q_ahead +
            Q_self_particle/2). Each slice mean must match to 1e-9 relative. This also
            pins the head/tail direction: the charge ahead must be at the higher slice
            indices (z_global = z_local + beta*(islice-1)*spacing), or the ramp is mirrored.
  lord      Lord resolution. The same constant wake on a pipe split into super_slaves by
            a superimposed marker must apply exactly once: every particle's kick is the
            kick of the same pipe unsplit, to 1e-9 of the largest. The pipe stands after
            the wiggler, where the particles of neighboring slices have slipped past one
            another, so a slice's mean there is not the closed form of ramp.
  causality A short bunch at the window tail (low indices). The zero-charge probe slices
            ahead of it must receive exactly zero kick, from the second such slice on:
            a slice is filled over its length, and a noise kick stands a particle of
            the last charged slice among the first probes. The transcribed wake model
            (wake_on) on the same beam must mark the same affected mask in its eloss
            profile, so two independent implementations agree on the direction.
  zlong     Cross-validation on the same element. The transcribed resistive-wall kernel,
            exported by wake.write_kernels, is fed to Bmad's z_long machinery as
            a causal table. Bmad's energy change per slice must match a numpy
            convolution of the same table with the particle distribution, at 5e-2, or
            lie between it and the convolution with the table read across zero, which
            is where Bmad's interpolation puts a slice within a table step of charge
            behind it. The
            eloss of wake_on, a convolution of the same kernel with the slice density,
            differs by method. On the short bunch that difference is reported only. On a
            uniform beam it is checked against a derived bound per slice.
  split     Split-weight invariance. Coincident copies of weight w/3 and 2w/3 leave the
            charge-weighted A-B kick of the whole bunch unchanged to 2e-9, since the wake
            is linear in charge.
  threads   1 against 8 threads with a wake element: the diag must be byte-identical.

Usage: check_seam_wake.py --exe <lucifer> --workdir <dir>
The workdir must hold aramis_1seg.bmad. Exit 0 on pass.
"""

from __future__ import annotations

import argparse
import math
import os
import pathlib
import re
import subprocess
import sys

import numpy as np

import lucifer.beam as beamio
from checkrec import purpose, record
from lucifer.flat import to_toml as to_groups

LAMBDA0 = 1e-10
SAMPLE = 3
SPACING = SAMPLE * LAMBDA0
GAMMA0 = 11357.82
P0_MC = math.sqrt(GAMMA0**2 - 1)
P0C = P0_MC * 510998.95069           # eV
E_CHARGE = 1.602176634e-19
M_ELECTRON = 510998.95069
L_ELE = 0.045                        # one-step wiggler
AMP = 1e17                           # Constant-wake amplitude [V/C/m]. The kick,
                                     # dgamma ~ 0.3, is far above the double-precision
                                     # cancellation noise in gamma_A - gamma_B, ~2e-12.

# A one-step wiggler, l = one ds_step. The A and B runs take the same single FEL step,
# bit for bit, so the wake kick at mid-element is the only difference between them.
LAT_BASE = """call, file = aramis_1seg.bmad
UNDW: UND, l = {l}, ds_step = {l}{wake}
SEGW: line = (UNDW)
use, SEGW
"""

WAKE_MODE = """, sr_wake = {{amp_scale = 1, scale_with_length = T,
  longitudinal = {{{amp}, 0, 0, 0.25, none}}}}"""

WAKE_ZLONG = """, sr_wake = {{amp_scale = 1, scale_with_length = T,
  z_long = {{position_dependence = none, w = {{ call::{table} }}}}}}"""

NML_GEN = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  n_wavelength = {sample}
  beam.n_particle = 512
  beam.bunch_charge = {q}
  beam.z_distribution = "GRID"
  beam.z_min = -{half}
  beam.z_max = {half}
  beam.sig_pz = 0
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beamlet_size = 8
  shot_noise = F
  ran_seed = 777
  seed_power = 0
  grid_n_pts = 64
  grid_half_width = 2e-4
  window_length = {slen}
  write_diag = T
{extra}&end
"""

PURPOSE = (
    "The section checks the short-range wakes of Bmad elements, `sr_wake`, which act across the "
    "whole window ([](#sec-seamwake)). No run of Genesis4 is involved. Each kick is the difference "
    "between a run with the wake and the same run without it, through one undulator of a single "
    "step, so that the FEL interaction is common to the two runs and the kick alone remains. The "
    "beams are a uniform cold beam of 12 slices of 3 wavelengths, and a short bunch in the slices "
    "at the tail of the window that is loaded with `beam.beamlet_min_electrons = 0`, so that the "
    "slices ahead of it contain particles of zero weight. A slice of the short bunch is counted as "
    "charged where its charge exceeds one percent of the largest. The script is "
    "`tests/scripts/check_seam_wake.py`.")

WHY_RAMP = (
    "The value is the largest relative difference, over the slices of the uniform beam, between "
    "the mean change of the relative momentum $p_z$ of a slice and the closed form for a constant "
    "wake $W$ on an element of length $l$, $-(lW/p_0c)(Q_a + Q_i/2)$, where $Q_a$ is the charge of "
    "the slices of higher index and $Q_i$ the charge of the slice. The wake is a pseudomode of "
    "Bmad with no wavenumber and no damping, for which the wake of a particle on itself is $W/2$. "
    "The closed form determines the direction of the window, because the charge ahead of a slice "
    "must be in the slices of higher index. The kick is read from $p_z$ of the dump, so that the "
    "difference is one of rounding.")
WHY_LORD = (
    "The value is the largest difference, over all particles, between the kick of the constant "
    "wake on a pipe that a superimposed marker divides into super_slaves and the kick of the same "
    "wake on the pipe undivided, relative to the largest kick. The wake of a divided element "
    "belongs to its lord, and it must be applied once. The pipe follows the undulator, where the "
    "particles of neighboring slices have passed one another, so that the comparison is made "
    "particle by particle with the undivided pipe and not with the closed form of the slices.")
WHY_CAUSAL = (
    "The value is the largest change of $\\gamma$ between the run of the short bunch with the "
    "constant wake and the run without it, over the particles of zero weight from the second slice "
    "ahead of the last charged slice to the head of the window. A wake acts on the charge behind "
    "its source, so that the value must vanish exactly. The first slice ahead of the charge is "
    "left out, because a slice is filled over its whole length, and a particle of the last charged "
    "slice that the noise of the load or its own slippage has displaced can stand ahead of some "
    "particles of that slice.")
WHY_D8 = (
    "The value is the largest magnitude of the rate of energy loss that the chamber wake of "
    "`wake.on`, the model transcribed from Genesis4, gives to the slices ahead of the last charged "
    "slice of the short bunch. The bound is $10^{-12}$ of the largest magnitude at and behind that "
    "slice, which must be positive. The two implementations of a wake must agree on the direction "
    "of the window.")
WHY_ZLONG = (
    "The value is the largest difference, over the charged slices of the short bunch, between the "
    "mean kick of a slice from a `z_long` table of Bmad and the mean kick of a convolution of the "
    "same table, particle by particle, with the positions and the charges of the particles. The "
    "difference is relative to the kick of the convolution, or to $10^{-3}$ of the largest kick "
    "where that is greater. The table is the resistive-wall kernel of `wake.on`, which "
    "`wake.write_kernels` writes. A slice whose kick lies between the causal convolution and the "
    "convolution with the table read on both sides of zero contributes no difference, because Bmad "
    "interpolates the table linearly and the table falls to zero over one step ahead of its "
    "source. The bound of 0.05 admits the binning of Bmad at its own step and its treatment of the "
    "charge of the bin of a particle, which differ from the convolution by about 0.01 of the kick.")
WHY_RESOLVED = (
    "The value is the largest ratio, over the interior slices of the uniform beam, of a relative "
    "difference to its bound. The difference is between the mean change of $\\gamma$ of a slice "
    "from the `z_long` table and the change that the rate of energy loss of `wake.on` gives over "
    "the same element. The bound of slice $i$ of $n$ is $1.5\\,b_i + 0.02$ with "
    "$b_i = 0.5/(n - i + 0.5)$. The model of `wake.on` interpolates the current linearly and takes "
    "it as zero beyond the head slice, so that half a slice of charge is absent at the head, "
    "whereas the table acts on the whole charge of the particles. The kernel is nearly constant "
    "over the window, and $b_i$ is the fraction of the charge that acts on slice $i$ which that "
    "half slice represents. The factor 1.5 and the term 0.02 allow for the shape of the "
    "interpolation.")
WHY_SPLIT = (
    "The value is the relative difference of the charge-weighted mean change of $\\gamma$ of the "
    "whole short bunch, under the constant wake, between a load with "
    "`beam.resample_split_weights` and the load without it. The key divides each particle of the "
    "bunch, before it is sliced, into coincident copies of one third and two thirds of its weight. "
    "A wake is linear in the charge, and for a constant wake the charge-weighted kick of a bunch "
    "depends on its charge alone and not on the order of its particles. The mean kick of a single "
    "slice is not such an invariant, and its difference is printed without a bound.")
WHY_THREADS = (
    "The diagnostic file of the short bunch under the constant wake at 8 threads must be "
    "identical, byte for byte, with the file at 1 thread, once the name of the run is removed "
    "from both.")


def imp_nml(**kw):
    return to_groups(NML_IMP.format(**kw))


def gen_nml(**kw):
    """NML_GEN with the flat-bunch charge derived from the window: I = Q*c/extent."""
    slen = float(kw["slen"])
    kw.setdefault("q", f"{3000 * slen / 2.99792458e8:.12e}")
    kw.setdefault("half", f"{slen / 2:.9e}")
    return to_groups(NML_GEN.format(**kw))

# The resampled bunch stands among slices with no charge, which the default loads with no
# particles. beam.beamlet_min_electrons = 0 gives every slice the same beamlets at zero
# weight, which the causality check needs as its probes of the kick ahead of the charge.

NML_IMP = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  n_wavelength = {sample}
  beam.resample.n_particle_per_slice = 512
  beam.resample.beamlet_size = 8
  ran_seed = 777
  seed_power = 0
  grid_n_pts = 64
  grid_half_width = 2e-4
  beam.resample.use_beam_init = T
  shot_noise = T
  shot_noise_method = "first_order"
  beam.beamlet_min_electrons = 0
  beam.n_particle = 20000
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beam.sig_z = 1.5e-10
  beam.sig_pz = 1e-6
  beam.bunch_charge = 3.0e-14
  beam.resample.n_slice = 12
  beam.resample.slice_width = 0.01
  write_diag = T
{extra}&end
"""


def run(exe, nml, log, w, threads="1"):
    env = dict(os.environ, OMP_NUM_THREADS=threads, FI_PROVIDER="tcp")
    with open(w/log, "w") as fh:
        r = subprocess.run([exe, nml], cwd=w, stdout=fh, stderr=subprocess.STDOUT, env=env)
    if r.returncode != 0:
        print(f"FAIL: {nml} exited {r.returncode}")
        print((w/log).read_text()[-1500:])
        sys.exit(1)


def load_par(w, root):
    """Per-slice per-particle gamma and slice charge from a final openPMD dump. The
    wavelength and the spacing are the input file's, since a beam file states the slice
    partition and not the radiation it was sliced on."""
    out = []
    for sl in beamio.read_slices(w / f"{root}-final.beam.h5", LAMBDA0, SPACING):
        out.append(dict(gamma=sl["gamma"], pz=sl["pz"], theta=sl["theta"], weight=sl["weight"],
                        q=sl["current"] * SPACING / 2.99792458e8, npart=sl["n"]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--workdir", required=True)
    args = ap.parse_args()
    w = pathlib.Path(args.workdir)
    exe = str(pathlib.Path(args.exe).resolve())
    ok = True
    purpose(PURPOSE)

    # ---------------- lattices
    (w/"wl_none.bmad").write_text(LAT_BASE.format(l=L_ELE, wake=""))
    (w/"wl_mode.bmad").write_text(LAT_BASE.format(l=L_ELE, wake=WAKE_MODE.format(amp=AMP)))

    # ---------------- ramp: uniform cold quiet beam, 12 slices, constant wake
    slen = 12 * SPACING
    (w/"wr_a.toml").write_text(gen_nml(lat="wl_mode.bmad", root="wra", sample=SAMPLE, slen=slen, extra=""))
    (w/"wr_b.toml").write_text(gen_nml(lat="wl_none.bmad", root="wrb", sample=SAMPLE, slen=slen, extra=""))
    run(exe, "wr_a.toml", "wra.log", w)
    run(exe, "wr_b.toml", "wrb.log", w)
    A, B = load_par(w, "wra"), load_par(w, "wrb")
    nsl = len(A)
    q = np.array([b["q"] for b in B])
    # Closed form: Delta_pz = -(l*amp/p0c) * (sum of charge strictly ahead + half of
    # charge at identical z). Ahead means a higher slice index, and within a slice a
    # larger z. In a quiet start all beamlet phases differ, so the particles of a slice
    # are ordered in z. A constant wake W does not depend on z, so only the sum of the
    # charge ahead matters, and the order within a slice enters through each particle's
    # own weight.
    f = L_ELE * AMP / P0C
    worst = 0.0
    for i in range(nsl):
        # The kick is taken in pz, which the dump states directly. Recovering it from
        # gamma would subtract two numbers near 11358 to get a kick of 3e-8, and that
        # loses eight digits of the kick. The gamma route gives an error of 1.2e-8,
        # where pz leaves only rounding.
        dpz = A[i]["pz"] - B[i]["pz"]
        q_ahead = q[i+1:].sum()
        # Within the slice every particle has a distinct z (quiet-start phases). For a
        # constant wake each particle sees the particles of its slice ahead of it plus
        # half itself. Mean over the slice: q_ahead + (q_i - w_part)/2 + w_part/2
        # = q_ahead + q_i/2.
        expect_mean = -f * (q_ahead + q[i]/2)
        got_mean = dpz.mean()
        if abs(expect_mean) > 0:
            worst = max(worst, abs(got_mean - expect_mean) / abs(expect_mean))
    print(f"ramp closed-form (constant pseudomode, {nsl} slices): worst slice-mean rel err = {worst:.3e}")
    record("ramp closed-form", worst, 1e-9, "max", not (worst > 1e-9), why=WHY_RAMP)
    if worst > 1e-9:
        print("FAIL: constant-wake closed form violated (head/tail direction or charge wiring)")
        ok = False

    # ---------------- lord resolution: the same constant wake on a pipe that a
    # superimposed marker has split into super_slaves. The wake then lives on the lord.
    # ele%wake is null on every tracked slave, and pointer_to_wake_ele resolves the
    # wake, which applies once at the slave containing the lord's midpoint. A walk that
    # read ele%wake directly would send the lord's wake to the per-slice path, and this
    # check fails. The closed form is the one in ramp, with the pipe's length in f.
    L_PIPE = 0.1
    (w/"wl_lordw.bmad").write_text(
        LAT_BASE.format(l=L_ELE, wake="").replace("SEGW: line = (UNDW)",
        "PW: pipe, l = {lp}{wk}\nMK: marker, superimpose, ref = PW\nSEGW: line = (UNDW, PW)".format(
            lp=L_PIPE, wk=WAKE_MODE.format(amp=AMP).replace(chr(10), " "))))
    (w/"wl_lordn.bmad").write_text(
        LAT_BASE.format(l=L_ELE, wake="").replace("SEGW: line = (UNDW)",
        f"PW: pipe, l = {L_PIPE}\nMK: marker, superimpose, ref = PW\nSEGW: line = (UNDW, PW)"))
    (w/"wl_lordu.bmad").write_text(
        LAT_BASE.format(l=L_ELE, wake="").replace("SEGW: line = (UNDW)",
        "PW: pipe, l = {lp}{wk}\nSEGW: line = (UNDW, PW)".format(
            lp=L_PIPE, wk=WAKE_MODE.format(amp=AMP).replace(chr(10), " "))))
    (w/"wo_a.toml").write_text(gen_nml(lat="wl_lordw.bmad", root="woa", sample=SAMPLE, slen=slen, extra=""))
    (w/"wo_b.toml").write_text(gen_nml(lat="wl_lordn.bmad", root="wob", sample=SAMPLE, slen=slen, extra=""))
    (w/"wo_u.toml").write_text(gen_nml(lat="wl_lordu.bmad", root="wou", sample=SAMPLE, slen=slen, extra=""))
    run(exe, "wo_a.toml", "woa.log", w)
    run(exe, "wo_b.toml", "wob.log", w)
    run(exe, "wo_u.toml", "wou.log", w)
    A, B, U = load_par(w, "woa"), load_par(w, "wob"), load_par(w, "wou")
    # The pipe stands after the wiggler, where the particles of neighboring slices have
    # slipped past one another, so a slice's mean kick is no longer the charge ahead of
    # the slice. The kick on every particle is held to the kick of the same pipe unsplit,
    # which has the wake on the element itself, over the largest kick.
    kick = max(np.abs(U[i]["pz"] - B[i]["pz"]).max() for i in range(len(B)))
    worst_l = max(np.abs(A[i]["pz"] - U[i]["pz"]).max() for i in range(len(A))) / kick
    print(f"lord resolution (wake on a superimposition-split pipe): worst rel err = {worst_l:.3e}")
    record("lord resolution", worst_l, 1e-9, "max", not (worst_l > 1e-9), why=WHY_LORD)
    if worst_l > 1e-9:
        print("FAIL: a lord's wake was not applied exactly once across its slaves")
        ok = False

    # ---------------- causality: spike at the tail, probes ahead get exactly zero
    (w/"wc_a.toml").write_text(imp_nml(lat="wl_mode.bmad", root="wca", sample=SAMPLE,
                                      extra=""))
    (w/"wc_b.toml").write_text(imp_nml(lat="wl_none.bmad", root="wcb", sample=SAMPLE,
                                      extra=""))
    run(exe, "wc_a.toml", "wca.log", w)
    run(exe, "wc_b.toml", "wcb.log", w)
    A, B = load_par(w, "wca"), load_par(w, "wcb")
    q = np.array([b["q"] for b in B])
    charged = q > 0.01 * q.max()
    top_charged = max(np.nonzero(charged)[0])
    bad = 0.0
    # A slice is filled over its whole length, so a particle of the last charged slice
    # that a noise kick or its own slip has moved stands among the probes of the next
    # slice, some of which are then behind it. A kick moves a phase by less than one
    # period, so the probes two slices ahead and beyond are ahead of all charge.
    for i in range(top_charged + 2, len(A)):
        bad = max(bad, np.abs(A[i]["gamma"] - B[i]["gamma"]).max())
    print(f"causality: charged slices <= {top_charged+1}; max |dgamma| from two slices ahead of them on = {bad:.3e} (must be exactly 0)")
    record("causality", bad, 0.0, "equal", bad == 0.0, why=WHY_CAUSAL)
    if bad != 0.0:
        print("FAIL: wake kicked slices AHEAD of all charge (acausal or direction flipped)")
        ok = False
    # Direction cross-check: wake_on on the same beam must mark the same mask.
    (w/"wc_d8.toml").write_text(imp_nml(lat="wl_none.bmad", root="wcd8", sample=SAMPLE,
        extra="  wake_on = T\n  wake_radius = 2.5e-3\n  wake_conductivity = 5.813e7\n  wake_relaxation = 8.1e-6\n"))
    run(exe, "wc_d8.toml", "wcd8.log", w)
    eloss = []
    for line in (w/"wcd8.wake.txt").read_text().splitlines():
        parts = line.split()
        if len(parts) == 2 and not line.startswith("#"):
            eloss.append(float(parts[1]))
    eloss = np.array(eloss[:len(A)])
    ahead_active = np.abs(eloss[top_charged+1:]).max() if top_charged+1 < len(eloss) else 0.0
    behind_active = np.abs(eloss[:top_charged+1]).max()
    print(f"d8 direction cross-check: wake_on eloss ahead of charge {ahead_active:.3e}, at/behind {behind_active:.3e}")
    record("d8 direction cross-check", ahead_active, 1e-12 * behind_active, "max",
           behind_active > 0 and ahead_active < 1e-12 * behind_active, why=WHY_D8)
    if not (behind_active > 0 and ahead_active < 1e-12 * behind_active):
        print("FAIL: the transcribed wake model does not mark the same affected mask")
        ok = False

    # ---------------- z_long cross-validation with the resistive-wall kernel of wake_on
    # Export the kernel from a wake_on run. Any beam serves, since the kernels do not
    # depend on the beam.
    (w/"wz_k.toml").write_text(imp_nml(lat="wl_none.bmad", root="wzk", sample=SAMPLE,
        extra='  load_only = T\n  wake_on = T\n  wake_radius = 2.5e-3\n  wake_conductivity = 5.813e7\n'
              '  wake_relaxation = 8.1e-6\n  wake.write_kernels = "kern.txt"\n'))
    run(exe, "wz_k.toml", "wzk.log", w)
    kern = np.loadtxt(w/"kern.txt")
    s_k, w_res = kern[:, 0], kern[:, 1].copy()
    w_res[0] *= 2                                    # unhalve the Bane self-slice factor
    # Causal table for Bmad: W(z) acts on particles behind the source. Bmad's z_long
    # table is W(z_test - z_source). Trailing means z_test < z_source, so the causal
    # side is z < 0: w(-s) = kernel(s) in V/C/m (kernel is eV/(m e-)).
    dz_t = s_k[1] - s_k[0]
    npad = len(s_k) // 2 + 2                        # extend past the window with zeros
    s_ext = np.concatenate([s_k, s_k[-1] + dz_t * np.arange(1, npad + 1)])
    # Sign: the wake_on kernels are stored signed as energy loss (wakeres < 0, applied as
    # dgamma = eloss*dz/m). Bmad's z_long table is positive-decelerating (vec6 -= conv).
    w_ext = np.concatenate([-w_res / E_CHARGE, np.zeros(npad)])
    z_tab = np.concatenate([-s_ext[::-1], s_ext[1:]])
    w_tab = np.concatenate([w_ext[::-1], np.zeros(len(s_ext) - 1)])
    with open(w/"ztable.wake", "w") as fh:
        for z, wv in zip(z_tab, w_tab):
            fh.write(f"{z:.9e} {wv:.9e},\n")
    (w/"wl_zlong.bmad").write_text(LAT_BASE.format(l=L_ELE, wake=WAKE_ZLONG.format(table="ztable.wake")))
    (w/"wz_a.toml").write_text(imp_nml(lat="wl_zlong.bmad", root="wza", sample=SAMPLE, extra=""))
    run(exe, "wz_a.toml", "wza.log", w)
    A = load_par(w, "wza")
    B = load_par(w, "wcb")                            # the no-wake twin from causality
    # First principles: a convolution of the same table with the particle distribution,
    # particle by particle. Positions come from theta, z_global = theta/ks +
    # (islice-1)*spacing. Since theta = ks*z/beta, the table compares z differences to
    # an accuracy of 1 - beta, about 1e-8.
    ks = 2 * math.pi / LAMBDA0
    zs, qs, gid = [], [], []
    for i, b in enumerate(B):
        wp = b["q"] / b["npart"]
        for th in b["theta"]:
            zs.append(th / ks + i * SPACING)
            qs.append(wp)
            gid.append(i)
    zs, qs, gid = np.array(zs), np.array(qs), np.array(gid)
    interp_w = lambda dz: np.interp(dz, z_tab, w_tab, left=0.0, right=0.0)
    dpz_ref = np.zeros(len(zs))
    dpz_all = np.zeros(len(zs))
    order = np.argsort(-zs)                          # head first
    for j in order:                                  # O(N^2) fine at N ~ 6k
        dzv = zs[j] - zs
        mask = dzv <= 0
        contrib = (qs[mask] * interp_w(dzv[mask])).sum() - 0.5 * qs[j] * interp_w(0.0)
        dpz_ref[j] = -(L_ELE / P0C) * contrib
        # The same table read across zero as well: it falls to zero over one step ahead
        # of the source, and Bmad's linear interpolation gives a particle within that
        # step of charge behind it a part of that charge's kick.
        dpz_all[j] = -(L_ELE / P0C) * (qs * interp_w(dzv)).sum()
    # Bmad's kick as a slice mean against the reference slice mean.
    worst_m = 0.0
    for i, (a, b) in enumerate(zip(A, B)):
        if b["q"] < 0.01 * max(bb["q"] for bb in B):
            continue
        pz_a = (np.sqrt(a["gamma"]**2 - 1) - P0_MC) / P0_MC
        pz_b = (np.sqrt(b["gamma"]**2 - 1) - P0_MC) / P0_MC
        got = (pz_a - pz_b).mean()
        ref = dpz_ref[gid == i].mean()
        ref_all = dpz_all[gid == i].mean()
        scale = max(abs(ref), 1e-3 * np.abs(dpz_ref).max())
        lo, hi = min(ref, ref_all), max(ref, ref_all)
        # Held to the causal convolution, or to lie between it and the whole table's where
        # a slice stands within a table step of the charge behind it.
        worst_m = max(worst_m, 0.0 if lo <= got <= hi else min(abs(got - lo), abs(got - hi)) / scale)
    # Tolerance: Bmad bins at its own dz with linear deposition/interpolation and a
    # half-self-bin treatment that differs from the exact half-self above at the level
    # of (particle spread inside a bin)/(kernel scale). With the table at dz ~ lambda0
    # and the kernel varying over ~um, that is ~1e-2 of the kick. Check at 5e-2 of the
    # causal convolution, outside the span between it and the whole table's.
    print(f"z_long vs first-principles particle convolution: worst charged-slice rel = {worst_m:.3e} (check 5e-2)")
    record("z_long vs first-principles particle convolution", worst_m, 5e-2, "max",
           not (worst_m > 5e-2), why=WHY_ZLONG)
    if worst_m > 5e-2:
        print("FAIL: Bmad z_long kick does not match the kernel convolution")
        ok = False
    # Report the difference in method against the slice-density model of wake_on.
    # It is not checked.
    dg_d8 = eloss * L_ELE / M_ELECTRON               # eloss from the causality wake_on run
    for i, (a, b) in enumerate(zip(A, B)):
        if b["q"] < 0.05 * max(bb["q"] for bb in B):
            continue
        dg_bmad = (a["gamma"] - b["gamma"]).mean()
        print(f"  slice {i+1}: dgamma z_long {dg_bmad:+.4e}, wake_on {dg_d8[i]:+.4e} "
              f"(methodological difference, reported not checked)")

    # On a resolved beam (uniform current, structure much wider than a slice) the two
    # methods must agree, and their dgamma per slice is checked on the interior slices.
    # The smaller differences are the self-slice treatment (halved W(0) on slice sums
    # against pairs of particles, ~1/(2*nslice) of the kick), binning at the slice center
    # against binning at the particle (~(spacing/kernel scale)^2), and once per element
    # against once per step (identical here, with one step). The bound below carries them.
    (w/"wu_a.toml").write_text(gen_nml(lat="wl_zlong.bmad", root="wua", sample=SAMPLE, slen=slen, extra=""))
    run(exe, "wu_a.toml", "wua.log", w)
    (w/"wu_d8.toml").write_text(gen_nml(lat="wl_none.bmad", root="wud8", sample=SAMPLE, slen=slen,
        extra="  wake_on = T\n  wake_radius = 2.5e-3\n  wake_conductivity = 5.813e7\n  wake_relaxation = 8.1e-6\n"))
    run(exe, "wu_d8.toml", "wud8.log", w)
    AU = load_par(w, "wua")
    BU = load_par(w, "wrb")                          # the uniform no-wake twin
    eloss_u = []
    for line in (w/"wud8.wake.txt").read_text().splitlines():
        parts = line.split()
        if len(parts) == 2 and not line.startswith("#"):
            eloss_u.append(float(parts[1]))
    eloss_u = np.array(eloss_u[:len(AU)])
    # The dominant difference is derived. Genesis's wake model (Collective.cpp,
    # transcribed as wake_on) represents the beam as a linearly interpolated current with
    # a zero pad past the head slice. That is a trapezoidal density missing half a slice
    # of charge at the head, while z_long sees the full charge of the particles. On this
    # window the kernel is effectively constant, since its scale of ~8 um is far above
    # the nm window. Slice i's kick collects (n - i + 1/2) slices of charge, ahead and
    # self, and the head deficit predicts a fractional difference b_i = 0.5/(n - i + 0.5).
    # Each interior slice is checked at 1.5*b_i + 2e-2, the margin for the shape of the
    # interpolation.
    worst_excess = 0.0
    nA = len(AU)
    for i in range(1, nA - 1):
        dg_bmad = (AU[i]["gamma"] - BU[i]["gamma"]).mean()
        dg_d8 = eloss_u[i] * L_ELE / M_ELECTRON
        rel = abs(dg_bmad - dg_d8) / max(abs(dg_d8), 1e-30)
        bound = 1.5 * 0.5/(nA - (i+1) + 0.5) + 2e-2
        worst_excess = max(worst_excess, rel / bound)
        if i in (1, nA//2, nA-2):
            print(f"  uniform slice {i+1}: rel diff {rel:.3e}, derived bound {bound:.3e}")
    print(f"resolved-beam cross-validation (z_long vs wake_on): worst rel/bound = {worst_excess:.3f} (check 1)")
    record("resolved-beam cross-validation (z_long vs wake_on)", worst_excess, 1, "max",
           not (worst_excess > 1), why=WHY_RESOLVED)
    if worst_excess > 1:
        print("FAIL: the two wake implementations disagree beyond the derived boundary term")
        ok = False

    # ---------------- split-weight invariance through the wake
    (w/"ws_a.toml").write_text(imp_nml(lat="wl_mode.bmad", root="wsa", sample=SAMPLE,
                                             extra="  resample_split_weights = T\n"))
    (w/"ws_b.toml").write_text(imp_nml(lat="wl_none.bmad", root="wsb", sample=SAMPLE,
                                             extra="  resample_split_weights = T\n"))
    run(exe, "ws_a.toml", "wsa.log", w)
    run(exe, "ws_b.toml", "wsb.log", w)
    A2, B2 = load_par(w, "wsa"), load_par(w, "wsb")
    A1, B1 = load_par(w, "wca"), load_par(w, "wcb")
    # The exact invariant is the charge-weighted kick of the whole bunch, which for this
    # constant wake is the bunch's charge squared whatever the particles' order. A
    # slice's own mean also depends on which particles of its neighbors have slipped
    # past its ends, and splitting changes the resampler's candidate pools, so the
    # slice means are reported and the bunch's kick is held.
    def bunch_kick(A, B):
        num = sum(float(np.sum(a["weight"] * (a["gamma"] - b["gamma"]))) for a, b in zip(A, B))
        return num / sum(float(np.sum(b["weight"])) for b in B)
    k1, k2 = bunch_kick(A1, B1), bunch_kick(A2, B2)
    worst_s = abs(k1 - k2) / abs(k1)
    denom = max(np.abs(A1[i]["gamma"] - B1[i]["gamma"]).max() for i in range(len(A1)))
    profile = max(abs((A1[i]["gamma"] - B1[i]["gamma"]).mean() - (A2[i]["gamma"] - B2[i]["gamma"]).mean())
                  for i in range(len(A1))) / denom
    print(f"  slice means of the kick, split against unsplit: {profile:.3e} of the largest kick (reported, not checked)")
    # Tolerance: the exact invariant is the charge-weighted kick, from the weights of the
    # dump. The unweighted slice mean moves, because splitting changes the resampler's
    # candidate pools (same currents, different draws). That effect is the size of the
    # self term within a slice, ~q_slice/(2*Q_tot*npart) of the kick. Check at 2e-9.
    print(f"split-weight invariance of the bunch's charge-weighted kick: {worst_s:.3e} (check 2e-9)")
    record("split-weight invariance of the bunch's charge-weighted kick", worst_s, 2e-9, "max",
           not (worst_s > 2e-9), why=WHY_SPLIT)
    if worst_s > 2e-9:
        print("FAIL: wake kick not invariant under coincident weight splitting")
        ok = False

    # ---------------- thread determinism with a wake element
    (w/"wt8.toml").write_text(imp_nml(lat="wl_mode.bmad", root="wt8", sample=SAMPLE, extra=""))
    run(exe, "wt8.toml", "wt8.log", w, threads="8")
    d1 = re.sub(rb"wca", b"", (w/"wca.diag.txt").read_bytes())
    d8 = re.sub(rb"wt8", b"", (w/"wt8.diag.txt").read_bytes())
    print(f"thread determinism with wake: diag {'byte-identical' if d1 == d8 else 'DIFFERS'}")
    record("thread determinism with wake", None, None, "bool", d1 == d8, why=WHY_THREADS)
    if d1 != d8:
        print("FAIL: wake path not thread-count independent")
        ok = False

    print("seam-wake checks: " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
