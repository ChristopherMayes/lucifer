#!/usr/bin/env python3
"""
Spontaneous emission: the FEL modes against Bmad's own radiation physics and against
the analytic undulator-radiation rate. Bmad only. Genesis is not involved, since the
Genesis4 tiers already hold the averaged mode's agreement with Genesis.

One short helical wiggler (spont_probe.bmad, 40 periods, Benchmark1-SASE parameters) is
tracked four ways from the same beam:

  1. Bmad's own runge_kutta with radiation damping. spont_probe_rk.bmad is the same
     wiggler with tracking_method = runge_kutta, so the FEL walk hands it to
     track1_bunch, with no FEL model, no grid and no SVEA band. This is the independent
     implementation, and it must reproduce the analytic rate.
  2. The same, radiation off. The integrator must lose nothing.
  3. The averaged FEL mode loses almost nothing, by design. The KMR/SVEA step adds 2S
     to the field while kicking particles with E, so the |S|^2 part of the field energy
     is created rather than taken from the beam. This is a documented model property.
     Genesis carries an optional &sponrad module, off by default, to add the missing
     loss by hand. The check holds it as a known zero.
  4. The unaveraged FEL mode conserves energy by construction, since the /u_s deposit
     makes kick and source exact duals. Its beam pays only for the radiation the grid
     can hold. An SVEA grid represents angles up to the FFT Nyquist,
     theta_max = lambda/(2 dx), so only a few percent of the emission is captured, and
     that is what the beam is charged.

The analytic rate is the classical result dgamma/ds = (2/3) r_e gamma^2 ku^2 aw^2
(aw rms, both polarizations). That is the coefficient in Genesis's own Incoherent.cpp,
1.88e-15 * (ku gamma aw)^2.

The physics check on (4) is the scaling. Only the grid's angular acceptance varies
(ngrid at fixed box), and the captured loss must track the acceptance the way undulator
radiation does. A dipole-limit estimate of the angular distribution is good only to a
factor of a few at aw ~ 1 in its absolute normalization. The scaling is therefore held
to the estimate's within a factor of two, and the magnitude to a fixed range of 1 to 8
percent of the analytic rate, with the estimate printed beside it.

Then, with Bmad's switches on: damping in both FEL modes (5), fluctuations against the
analytic variance and against runge_kutta (6), 1 against 8 threads with fluctuations on,
at half the reference grid (7), and the energy ledger closing with the radiated energy, at
the reference grid (8).

Run by the validation suite. Exits nonzero on failure.
"""

from __future__ import annotations

import argparse
import pathlib
import re
import subprocess
import sys

import numpy as np

from checkrec import group, purpose, record
from lucifer.flat import to_toml as to_groups

import pool

M_ELECTRON = 0.51099895069e6
R_E = 2.8179403262e-15
GAMMA0 = 11357.82
LAMBDA_U = 0.015
AW = 0.84853
L_UND = 0.60          # spont_probe.bmad
DGRID = 2e-4          # grid half width used below
NGRID_REF = 256
# The acceptance scan's ladder, coarsest first. Each step halves the cell at a fixed box,
# so the captured solid angle spans 16x across it. Named once because the scan is written
# in two places and its coarse end is divided by in a third.
NGRID_SCAN = (64, 128, NGRID_REF)
# The thread-identity pair runs at half the reference grid. The identity is of the draws'
# order and the deposit's sums under threads, and no grid enters it, where the single-thread
# run at the reference grid was the longest run of the section, 43 s of its 125 on the
# release build alone against 12 s here. The ledger's closure, a grid quantity, is read
# from a run at the reference grid with the same switches.
NGRID_PAIR = 128

FAILED = False

NML = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  lambda0 = 1e-10
  beam.n_particle = 2048
  beam.bunch_charge = 2.4017e-14
  beam.z_distribution = "GRID"
  beam.z_min = -1.2e-9
  beam.z_max = 1.2e-9
  beam.sig_pz = 8.804506566858e-05
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
  beamlet_size = 8
  seed_power = 0
  seed_waist_size = 30e-6
  grid_n_pts = {ngrid}
  grid_half_width = 2e-4
  window_length = 2.4e-9
  n_wavelength = 1
  shot_noise = T
  shot_noise_method = "first_order"
  ran_seed = 4242
  write_diag = T
{extra}&end
"""

# sig_pz override for the fluctuation rows. With a real energy spread the sigma^2
# differencing is dominated by the cross-covariance sampling term, beamlet-common kicks
# against 2048-particle sample variances, at about 50% noise. Starting from near-zero
# spread measures the kicks directly. A dark segment with real shot noise isolates the
# spontaneous term.
def cold(nml):
    return nml.replace("sig_pz = 8.804506566858e-05", "sig_pz = 1e-12")

WRAP = """call, file = spont_probe.bmad
wiggler::*[FEL_METHOD] = unaveraged
"""

# The paragraphs and the statements that the page of levels takes from this script. A
# statement says what a value is, what it is compared with and the reason for the bound
# where one is known.

PURPOSE = (
    "The section checks the loss of energy of the beam to spontaneous emission in the two FEL models "
    "against the classical rate $d\\gamma/ds = \\tfrac23 r_e\\gamma^2 k_u^2 a_w^2$ "
    "([](#sec-spontaneous)), and the radiation damping and the quantum fluctuations of Bmad in both "
    "models, with no run of Genesis4. The helical undulator of `tests/bmad/spont_probe.bmad`, of 40 "
    "periods and a length of 0.60 m, is tracked from one beam in a window of 24 slices, with shot "
    "noise and without a seed, by the `runge_kutta` tracking of Bmad (`spont_probe_rk.bmad`, under "
    "`run.reference_run`), by the averaged model and by the unaveraged model. The loss $\\Delta\\gamma$ "
    "of a run is the decrease of the mean energy from the first record of the diagnostic file to the "
    "last, averaged over the slices, in units of $m_ec^2$. The classical loss is "
    "$\\Delta\\gamma_{\\mathrm{cl}} = \\tfrac23 r_e\\gamma_0^2 k_u^2 a_w^2 L$ over the length $L$. The "
    "script is `tests/scripts/check_spontaneous.py`.")

LOSS_PURPOSE = (
    "The `runge_kutta` tracking of Bmad with `bmad.radiation_damping_on` contains no FEL model and no "
    "grid, and it is the independent evaluation of the classical rate. With the radiation switches "
    "off, the averaged model takes no energy from the beam for its spontaneous emission. The "
    "unaveraged model takes the energy of that part of the emission which the grid represents, namely "
    "the angles up to $\\theta_{\\max} = \\lambda/(2\\,\\Delta x)$, which is a small fraction of the "
    "classical rate.")
RK_RATE = (
    "The value is $|\\Delta\\gamma/\\Delta\\gamma_{\\mathrm{cl}} - 1|$ for the loss under the "
    "`runge_kutta` tracking of Bmad with `bmad.radiation_damping_on`. The bound is $5\\times10^{-3}$.")
RK_OFF = (
    "The value is the absolute loss, in units of $m_ec^2$, under the `runge_kutta` tracking of Bmad "
    "with the radiation off. The integrator must not change the mean energy of the beam, and the "
    "bound is $10^{-9}$.")
AVERAGED_ZERO = (
    "The value is the ratio of the absolute loss in the averaged model, with the radiation switches "
    "off, to the classical loss. A step of the averaged model adds its source to the field and kicks "
    "the particles with the field alone, so that the energy of the spontaneous emission is not taken "
    "from the beam ([](#sec-spontaneous)). The loss is therefore held near zero, with a bound of 0.02.")
CAPTURED = (
    "The value is the ratio of the loss in the unaveraged model at the reference grid of 256 points, "
    "with the radiation switches off, to the classical loss. The beam loses the energy of the "
    "emission within the angle $\\theta_{\\max}$ that the grid represents. The value is held to the "
    "range from 0.01 to 0.08, and the script prints beside it the fraction of the angular "
    "distribution of a dipole inside $\\theta_{\\max}$, which is not compared.")
SCALING = (
    "The value is the ratio of the measured to the predicted increase of the loss in the unaveraged "
    "model from a grid of 64 points to a grid of 256 points at a fixed half width, between which the "
    "solid angle that the grid represents increases by a factor of about 16. The predicted increase "
    "is the ratio of the fractions of the angular distribution of a dipole, $(1+u^2)/(1+u)^4$ with "
    "$u = \\gamma^2\\theta^2/(1+a_w^2)$, inside the angles $\\theta_{\\max}$ of the two grids. That "
    "distribution is exact for $a_w \\ll 1$ and approximate at the $a_w$ of this undulator. The value "
    "is held to the range from 0.5 to 2.")

SWITCHES_PURPOSE = (
    "Both models apply `bmad.radiation_damping_on` and `bmad.radiation_fluctuations_on` in their own "
    "step ([](#sec-spontaneous)). The loss with the damping on is compared with the classical loss. "
    "The growth of the energy spread with the fluctuations on is compared with the variance of quantum "
    "diffusion and with the `runge_kutta` tracking of Bmad. The runs with fluctuations start from a "
    "beam with a relative momentum spread of $10^{-12}$, so that the rms spread $\\sigma_\\gamma$ at "
    "the exit, averaged over the slices and in units of $m_ec^2$, is the growth itself.")
DAMPING_AVERAGED = (
    "The value is $|\\Delta\\gamma/\\Delta\\gamma_{\\mathrm{cl}} - 1|$ for the loss in the averaged "
    "model with `bmad.radiation_damping_on`. The model takes almost no energy from the beam without "
    "the switch, so that its loss with the switch is the classical loss. The bound is "
    "$5\\times10^{-3}$.")
DAMPING_UNAVERAGED = (
    "The value is $|\\Delta\\gamma/\\Delta\\gamma_{\\mathrm{c}} - 1|$ for the loss in the unaveraged "
    "model with `bmad.radiation_damping_on`, where $\\Delta\\gamma_{\\mathrm{c}}$ is the sum of two "
    "terms. The first is the classical loss multiplied by $1 - \\tfrac54\\,l_{\\mathrm{ramp}}/L$, "
    "which is the integral of the square of the envelope for the $\\sin^2$ ramps of two periods at "
    "each end. The second is the loss that the same model has at the reference grid without the "
    "switch, as it is measured for the check of the fraction that the grid represents. The bound is "
    "0.02.")
FLUCTUATIONS = (
    "The value is $|\\sigma_\\gamma/\\sigma_{\\mathrm{qd}} - 1|$ for the model that the name of the "
    "check states, with `bmad.radiation_fluctuations_on`. The reference is the variance of quantum "
    "diffusion, $\\sigma_{\\mathrm{qd}}^2 = 1.015\\times10^{-27}\\,k_u^3 a_w^2 F(a_w)\\gamma_0^4 L$ "
    "with $k_u$ in $\\mathrm{m}^{-1}$ and $L$ in meters, and with the fit "
    "$F(a_w) = 1.42\\,a_w + 1/(1 + 1.5\\,a_w + 0.95\\,a_w^2)$ for a helical undulator. The bound "
    "is 0.05.")
FLUCTUATIONS_RK = (
    "The value is $|\\ln(\\sigma_\\gamma^{\\mathrm{av}}/\\sigma_\\gamma^{\\mathrm{rk}})|$, where the "
    "two spreads are those of the averaged model and of the `runge_kutta` tracking of Bmad, each with "
    "`bmad.radiation_fluctuations_on`. The fluctuations of Bmad are an independent implementation, "
    "and its variance differs from the fit of Genesis4 by the conventions of the two references. The "
    "bound of 0.25 admits that difference.")
THREADS = (
    "The value is 0 where the diagnostic file and the ledger of the unaveraged model with both "
    "switches on, at a grid of 128 points, are identical, byte for byte, at 1 thread and at 8 "
    "threads, and 1 otherwise. One random number is drawn for each beamlet, serially and in a fixed "
    "order of the slices, so that the result does not depend on the number of threads.")
LEDGER = (
    "The value is the largest deviation of the sum $E_{\\mathrm{beam}} + U + U_{\\mathrm{esc}} - "
    "U_{\\mathrm{sp}} + E_{\\mathrm{rad}}$ of the ledger ([](#sec-ledger)) from its value at the first "
    "record, divided by the turnover, in the unaveraged model with both switches on at the reference "
    "grid. The turnover is the sum of the absolute changes of $U$ from one record to the next and of "
    "the final absolute values of $U_{\\mathrm{esc}}$, $U_{\\mathrm{sp}}$ and $E_{\\mathrm{rad}}$. The "
    "term $E_{\\mathrm{rad}}$ is the sum of the losses that were applied to the particles, so that "
    "the sum is conserved with the radiation on. The bound is $10^{-3}$.")


def check(name, value, lo, hi, note="", why=None):
    """Two-sided: lo <= value <= hi."""
    global FAILED
    ok = lo <= value <= hi
    print(f"--- {name}: {value:.4e} (check {lo:.2e} .. {hi:.2e}) {note} "
          f"{'ok' if ok else '** FAIL **'}")
    record(name, value, [lo, hi], "range", ok, why)
    if not ok:
        FAILED = True


def run(exe, wd, name, text, threads="4"):
    (wd / (name + ".toml")).write_text(to_groups(text))
    r = subprocess.run([str(exe), name + ".toml"], cwd=wd, capture_output=True, text=True,
                       env={"OMP_NUM_THREADS": threads, "PATH": "/usr/bin:/bin"})
    if r.returncode != 0:
        print(f"FAIL: {name} exited {r.returncode}:\n{r.stdout[-2500:]}\n{r.stderr[-800:]}")
        sys.exit(1)


def loss(wd, root):
    """-Delta<gamma> over the wiggler, slice-averaged, from the diag file."""
    fn = wd / f"{root}.diag.txt"
    ns = int(re.search(r"nslice = (\d+)", fn.open().read(400)).group(1))
    d = np.loadtxt(fn).reshape(-1, ns, 12)
    return -(d[-1, :, 6] - d[0, :, 6]).mean() / M_ELECTRON


def sigma_gamma(wd, root):
    """Slice-mean sigma_gamma at the exit (cold beam: the growth itself)."""
    fn = wd / f"{root}.diag.txt"
    ns = int(re.search(r"nslice = (\d+)", fn.open().read(400)).group(1))
    d = np.loadtxt(fn).reshape(-1, ns, 12)
    return d[-1, :, 7].mean() / M_ELECTRON


def dipole_fraction(u):
    """Fraction of a dipole-limit angular distribution (1+u^2)/(1+u)^4 inside u,
    u = gamma^2 theta^2 / (1 + aw^2). The form is closed, exact for aw << 1 and
    indicative at aw ~ 1, which is why only the shape is checked tightly."""
    x = 1.0 + u
    return 1.5 * (2 / 3 - 1 / x + 1 / x**2 - (2 / 3) / x**3)


def acceptance(ngrid):
    dx = 2 * DGRID / (ngrid - 1)
    theta = 1e-10 / (2 * dx)                     # FFT Nyquist angle
    return theta, (GAMMA0 * theta) ** 2 / (1 + AW**2)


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
    for lat in ("spont_probe.bmad", "spont_probe_rk.bmad"):
        (wd / lat).write_bytes((latdir / lat).read_bytes())
    (wd / "sp_uv.bmad").write_text(WRAP)

    ku = 2 * np.pi / LAMBDA_U
    analytic = (2 / 3) * R_E * GAMMA0**2 * ku**2 * AW**2 * L_UND
    print(f"--- analytic spontaneous loss over {L_UND} m: {analytic:.6f} in gamma "
          f"({analytic/L_UND:.5f}/m; = Genesis Incoherent.cpp doLoss)")

    # Every run here is independent of the others, with distinct roots and all analysis
    # afterwards, so the pool runs them all. The checks read in order.
    #
    # Four threads a job rather than eight. At eight, sixteen CPUs give two workers and
    # the fourteen jobs run two at a time. Neither number is physics, since thread-count
    # independence is itself one of the checks below. The pair is chosen to fill the
    # machine.
    jobs = [
        lambda: run(exe, wd, "sp_rk", NML.format(lat="spont_probe_rk.bmad", root="sp_rk",
                    ngrid=NGRID_REF, extra="  radiation_damping = T\n  reference_run = T\n")),
        lambda: run(exe, wd, "sp_rk0", NML.format(lat="spont_probe_rk.bmad", root="sp_rk0",
                    ngrid=NGRID_REF, extra="  reference_run = T\n")),
        lambda: run(exe, wd, "sp_avg", NML.format(lat="spont_probe.bmad", root="sp_avg",
                    ngrid=NGRID_REF, extra="")),
        lambda: run(exe, wd, "sp_avg_d", NML.format(lat="spont_probe.bmad", root="sp_avg_d",
                    ngrid=NGRID_REF, extra="  radiation_damping = T\n")),
        lambda: run(exe, wd, "sp_uv_d", NML.format(lat="sp_uv.bmad", root="sp_uv_d",
                    ngrid=NGRID_REF, extra="  radiation_damping = T\n")),
        # The thread-identity pair, one and eight threads at NGRID_PAIR, and the run the
        # energy ledger is read from, at the reference grid with the same switches and
        # eight threads.
        lambda: run(exe, wd, "sp_uv_f1", cold(NML.format(lat="sp_uv.bmad", root="sp_uv_f1",
                    ngrid=NGRID_PAIR,
                    extra="  radiation_fluctuations = T\n  radiation_damping = T\n")), threads="1"),
        lambda: run(exe, wd, "sp_uv_f8", cold(NML.format(lat="sp_uv.bmad", root="sp_uv_f8",
                    ngrid=NGRID_PAIR,
                    extra="  radiation_fluctuations = T\n  radiation_damping = T\n")), threads="8"),
        lambda: run(exe, wd, "sp_uv_fd", cold(NML.format(lat="sp_uv.bmad", root="sp_uv_fd",
                    ngrid=NGRID_REF,
                    extra="  radiation_fluctuations = T\n  radiation_damping = T\n")), threads="8"),
    ]
    for ngrid in NGRID_SCAN:
        jobs.append(lambda ngrid=ngrid: run(exe, wd, f"sp_uv{ngrid}",
                    NML.format(lat="sp_uv.bmad", root=f"sp_uv{ngrid}", ngrid=ngrid, extra="")))
    for root, lat, extra in (("sp_avg_f", "spont_probe.bmad", "  radiation_fluctuations = T\n"),
                             ("sp_uv_f", "sp_uv.bmad", "  radiation_fluctuations = T\n"),
                             ("sp_rk_f", "spont_probe_rk.bmad",
                              "  radiation_fluctuations = T\n  reference_run = T\n")):
        jobs.append(lambda root=root, lat=lat, extra=extra: run(exe, wd, root,
                    cold(NML.format(lat=lat, root=root, ngrid=NGRID_REF, extra=extra))))
    pool.run_all(jobs, threads_per_job=4)

    purpose(PURPOSE)
    with group("loss", "The loss of energy to spontaneous emission", LOSS_PURPOSE):
        l_rk, l_rk0 = loss(wd, "sp_rk"), loss(wd, "sp_rk0")
        check("Bmad runge_kutta + radiation vs analytic, |ratio - 1|",
              abs(l_rk / analytic - 1), 0.0, 5e-3,
              note="(independent implementation of the same physics)", why=RK_RATE)
        check("Bmad runge_kutta, radiation OFF: |d gamma| (integrator conserves)",
              abs(l_rk0), 0.0, 1e-9, why=RK_OFF)

        # 3. The averaged mode: a known, documented zero.
        f_avg = abs(loss(wd, "sp_avg")) / analytic
        check("averaged mode: beam debit / analytic (KMR does NOT charge the beam)",
              f_avg, 0.0, 2e-2, note="(model property; Genesis has &sponrad for it)", why=AVERAGED_ZERO)

        # 4. The unaveraged mode: grid-acceptance-limited, and it must scale that way.
        print("--- unaveraged mode, grid angular-acceptance scan (box fixed):")
        meas, pred = {}, {}
        for ngrid in NGRID_SCAN:
            root = f"sp_uv{ngrid}"
            theta, u = acceptance(ngrid)
            meas[ngrid] = loss(wd, root)
            pred[ngrid] = dipole_fraction(u) * analytic
            print(f"      ngrid {ngrid:4d}: theta_max {theta:.3e} rad (gamma*theta "
                  f"{GAMMA0*theta:.3f}), captured {meas[ngrid]:.3e} = "
                  f"{100*meas[ngrid]/analytic:5.2f}% of analytic "
                  f"(dipole estimate {100*pred[ngrid]/analytic:5.2f}%)")

        check("unaveraged: captured fraction of the analytic rate at the reference grid",
              meas[NGRID_REF] / analytic, 1e-2, 8e-2,
              note="(only what the SVEA grid can hold)", why=CAPTURED)
        # The shape test: a 16x range in captured solid angle.
        r_meas = meas[NGRID_REF] / meas[NGRID_SCAN[0]]
        r_pred = pred[NGRID_REF] / pred[NGRID_SCAN[0]]
        check("unaveraged: acceptance SCALING, measured/predicted ratio over 16x solid angle",
              r_meas / r_pred, 0.5, 2.0,
              note=f"(measured {r_meas:.2f}x vs predicted {r_pred:.2f}x)", why=SCALING)

    with group("switches", "The radiation switches of Bmad in the two models", SWITCHES_PURPOSE):
        # 5. Damping on: both FEL modes honor bmad.radiation_damping_on.
        #    Averaged: the full analytic rate, since its native debit is about 0.
        #    Unaveraged: the composite prediction. The explicit term integrates the ramp
        #    envelope, int g^2 ds = L - 2*(5/8)*l_ramp for the sin^2 ramps, and the
        #    grid-captured self-field work of step (4) adds on top
        #    (validation.md, val-spontaneous-emission-the-two).
        print("--- bmad.radiation_damping_on, both FEL modes:")
        check("damping: averaged mode vs analytic, |ratio - 1|",
              abs(loss(wd, "sp_avg_d") / analytic - 1), 0.0, 5e-3, why=DAMPING_AVERAGED)
        l_ramp = 2 * LAMBDA_U                       # unaveraged_ramp_periods default 2
        composite = (1 - 2 * (5 / 8) * l_ramp / L_UND) + meas[NGRID_REF] / analytic
        check("damping: unaveraged mode vs the ramp+capture composite, |ratio - 1|",
              abs(loss(wd, "sp_uv_d") / (composite * analytic) - 1), 0.0, 2e-2,
              note=f"(composite = {composite:.4f} of analytic)", why=DAMPING_UNAVERAGED)

        # 6. Fluctuations on: the Genesis/Saldin variance 1.015e-27 ku^3 aw^2 F(aw) g0^4
        #    per meter. Genesis reaches it with uniform*sqrt(3) draws, and Lucifer's are
        #    Gaussian. The beam is cold (see cold()). The FEL modes must sit on the analytic
        #    form. Bmad's own runge_kutta with fluctuations is the independent
        #    cross-reference. It sits 11% below the fit form, the spread between the two
        #    references' conventions, and the check holds that as a |ln| level.
        print("--- bmad.radiation_fluctuations_on (cold beam):")
        f_aw = 1.42 * AW + 1 / (1 + 1.5 * AW + 0.95 * AW**2)      # helical fit
        sig_an = np.sqrt(1.015e-27 * ku**3 * AW**2 * f_aw * GAMMA0**4 * L_UND)
        sig = {r: sigma_gamma(wd, r) for r in ("sp_avg_f", "sp_uv_f", "sp_rk_f")}
        check("fluctuations: averaged sigma growth vs analytic, |ratio - 1|",
              abs(sig["sp_avg_f"] / sig_an - 1), 0.0, 5e-2, why=FLUCTUATIONS)
        check("fluctuations: unaveraged sigma growth vs analytic, |ratio - 1|",
              abs(sig["sp_uv_f"] / sig_an - 1), 0.0, 5e-2, why=FLUCTUATIONS)
        check("fluctuations: FEL form vs Bmad runge_kutta+fluctuations, |ln ratio|",
              abs(np.log(sig["sp_avg_f"] / sig["sp_rk_f"])), 0.0, 0.25,
              note="(measured 0.13: the two references' F-convention spread)", why=FLUCTUATIONS_RK)

        # 7. Determinism with fluctuations on: draws are serial in fixed slice order from
        #    the one seeded stream, so 1 vs 8 threads must be byte-identical, at NGRID_PAIR.
        same = all((wd / f"sp_uv_f1{s}").read_bytes() == (wd / f"sp_uv_f8{s}").read_bytes()
                   for s in (".diag.txt", ".ledger.txt"))
        check("fluctuations: 1-thread vs 8-thread byte-identical (0 = yes)",
              0.0 if same else 1.0, 0.0, 0.5, why=THREADS)

        # 8. The ledger closes with the E_radiated column (radiation on, time-dependent,
        #    unaveraged):
        #    E_beam + U_window + U_escaped - U_spont + E_radiated = const, actual drawn sums,
        #    at the reference grid.
        led = np.loadtxt(wd / "sp_uv_fd.ledger.txt")
        etot = led[:, 1] + led[:, 2] + led[:, 4] - led[:, 5] + led[:, 6]
        turn = np.abs(np.diff(led[:, 2])).sum() + abs(led[-1, 4]) + abs(led[-1, 5]) + abs(led[-1, 6])
        check("ledger: max|d(E+U+U_esc-U_spont+E_rad)| / turnover, radiation on",
              np.abs(etot - etot[0]).max() / max(turn, 1e-300), 0.0, 1e-3, why=LEDGER)

    if FAILED:
        print("spontaneous checks: FAIL")
        sys.exit(1)
    print("spontaneous checks: PASS")


if __name__ == "__main__":
    sys.exit(main())
