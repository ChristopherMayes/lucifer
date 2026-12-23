#!/usr/bin/env python3
"""
Check the source-term filter against Genesis4's own (manual sec-source-filter).

The filter is a transcription, so the check is the one every transcribed path gets. Both
codes run the same configuration from the same particles and the same field, and what is
left over is transcription fidelity. Genesis4 4.6.15 carries the filter as source_filter,
so the reference exists rather than having to be argued for. The chain is
Aramis-td-sase-filter.in, the pure-SASE input file with the filter on at Genesis4's own defaults
(xcut = ycut = sigmoid = 1). That puts the sigmoid's half-height at twice the grid's
Nyquist frequency, off the grid (FieldSolverFFT.cpp, FieldSolverFFT::init). The same input file
with the filter off is the tdsase tier, recorded at 2.3e-6.

Four runs, each compared against that one reference:

  filtered    the filter on at the reference's own settings, over the whole line. This
              is the level.
  unfiltered  the filter off. It must differ, or the filtered run says nothing about
              the filter.
  mutate      the sigmoid on the propagated field instead of on the source. Both
              suppress wide angles and both leave a plausible power curve, so only the
              comparison against Genesis4 separates them.
  xcut2       the sigmoid's edge at twice the cut. The shape is right and the position
              is wrong.

The last three stop at the second undulator.

The two mutations must land far outside the tolerance the first run holds. Otherwise the
check reports that it cannot fail, and the run fails.

Then come the edge's refusals, where the tolerance puts the edge relative to the angle
it protects, the containment of the seed inside the derived edge, and where the filter
reaches. The reach is checked on the exit power rather than read off the line the run
prints. The filter is on by default, so an unaveraged element and a coherent source are
no-ops instead of refusals, and a no-op that works and a no-op that quietly filters print
the same line. Each pair runs with the switch on and off. The unaveraged line and the
coherent source must not move, and the mixed line must. The coherent case is the one that
detects a fall-through in the arming of the per-element state.

Usage:

  check_source_filter.py --exe <lucifer> --workdir <dir> [--tol <rel>]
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
from checkrec import group, purpose, record  # noqa: E402
from compare_fel import load_fortran_diag, load_genesis_out, load_nslice  # noqa: E402

ROOT = "AramisTDSASEF"

PURPOSE = (
    "The section checks the angular filter of the source ([](#sec-source-filter)). The filter is "
    "transcribed from Genesis4, and the first part compares a run with a run of Genesis4 from the "
    "same particles and the same field. The other parts check the rules of Lucifer that have no "
    "original in Genesis4: the settings that are refused, the position of the edge that "
    "`run.source_filter_tolerance` determines, the containment of a seed within the default edge, "
    "and the segments on which the filter acts. The checks of the filter on the device are in "
    "[](#val-levels-device). The script is `tests/scripts/check_source_filter.py`.")

GENESIS_PURPOSE = (
    "The reference is the run of Genesis4 of `Aramis-td-sase-filter.in`, an unseeded "
    "time-dependent run of the whole line with the filter of Genesis4 on at its defaults, `xcut = "
    "ycut = sigmoid = 1`. Lucifer starts from the particles and the field that Genesis4 wrote at "
    "the entrance, with both cuts and `run.source_filter_width` at 1 and with the transport of "
    "Genesis4. Each value is the largest relative difference of the power from that of Genesis4 "
    "over every record and every slice, where a power below $10^{-12}$ of the largest is compared "
    "at that level. The first run is of the whole line. The other three must differ from the "
    "reference, are stopped at the end of the second undulator, and are compared over the records "
    "that both programs wrote. The bound of every row is the tolerance of the script, $10^{-4}$.")
WHY_FILTERED = (
    "The value is the largest relative difference of the power from that of Genesis4, in the run "
    "of the whole line with the filter on at the settings of the reference. It may not exceed the "
    "tolerance.")
WHY_OFF = (
    "The value is the same difference for a run with `run.source_filter` off. It must exceed the "
    "tolerance, since a comparison that the unfiltered run also satisfied would not depend on the "
    "filter.")
WHY_MUTATE = (
    "The value is the same difference for a run with `run.source_filter_mutate` on, in which the "
    "sigmoid multiplies the propagated field in place of the source. Either filter suppresses "
    "wide angles and gives a plausible curve of the power, and the value must exceed the "
    "tolerance for the comparison to distinguish the two.")
WHY_XCUT2 = (
    "The value is the same difference for a run with both cuts at 2, in which the sigmoid has its "
    "form and its edge is at twice the wavenumber of the reference. It must exceed the tolerance.")

REFUSED_PURPOSE = (
    "Three settings of the filter must stop a run. Each run is of one undulator with the filter "
    "on, and a check passes where the run ends with a nonzero status and its output contains the "
    "stated message.")
WHY_REFUSED_WIDTH = (
    "The setting is `run.source_filter_width = 1` with a derived edge, for which the sigmoid on "
    "the axis is 0.73, and the message contains `ON AXIS`. A width for which the sigmoid on the "
    "axis is below 0.99 attenuates the radiation of the mode together with the wide angles.")
WHY_REFUSED_BOTH = (
    "The settings are `run.source_filter_angle` together with `run.source_filter_xcut`, and the "
    "message contains `ARE BOTH SET`. An angle is a property of the radiation and a cut is a "
    "property of the grid, and each of them places the edge alone.")
WHY_REFUSED_NEGATIVE = (
    "The setting is a negative `run.source_filter_angle`, and the message contains `OUTSIDE ITS "
    "RANGE`. The input reader refuses it from the bound of the key.")

TOLERANCE_PURPOSE = (
    "Where the input file states no angle and no cut, the edge is placed outside the protected "
    "angle $\\theta_p$ by the factor that `run.source_filter_tolerance` determines (Eq. "
    "[](#eq-filter-tolerance)). Each run is of one undulator with the filter on at the default "
    "width of 0.05, unless a row states another, and the protected angle and the edge are read "
    "from the group `setup` of the statistics file. The default tolerance of 0.75 places the edge "
    "at the protected angle, so that only the rows at a smaller tolerance distinguish a run that "
    "applies the tolerance from a run that reads it and places the edge at the protected angle.")
WHY_TOLERANCE = (
    "The value is the difference, in radians, between the edge that the run recorded and the edge "
    "of Eq. [](#eq-filter-tolerance), $\\theta_p/[1 - w\\ln(t/(1-t))]$ with $t = "
    "\\sqrt{1-\\epsilon}$, for a tolerance $\\epsilon$ that is left unset or is stated as 0.75, "
    "0.2 or 0.01. The bound is $2\\times10^{-4}$ of that edge. The check also requires that the "
    "protected angle differ from that of the first run by at most $10^{-9}$ of itself, and that "
    "the loss of intensity of the sigmoid at the protected angle, for the recorded edge, differ "
    "from the tolerance by at most $2\\times10^{-3}$.")
WHY_SPLIT = (
    "The value is the difference between the largest and the smallest `split_angle` of the "
    "statistics file over runs at the tolerances 0.75, 0.2 and 0.01, and the bound is $10^{-9}$ of "
    "the first. `power_inside_angle` is taken within that angle, which is the protected angle and "
    "must not follow the edge, so that the runs of a scan of the tolerance are measured with one "
    "acceptance.")
WHY_TOLERANCE_REFUSED = (
    "The run must end with a nonzero status and the stated message. A tolerance of 0, of 1, above "
    "1 or below 0 is outside the open interval in which Eq. [](#eq-filter-tolerance) has an edge, "
    "and the message contains `OUTSIDE ITS RANGE`. A width of 0.217 at a tolerance of 0.01 makes "
    "the denominator of that equation negative, and the message contains `IS TOO LARGE FOR`.")
WHY_TOLERANCE_TINY = (
    "The value is the difference, in radians, between the recorded edge and the edge of Eq. "
    "[](#eq-filter-tolerance) for a tolerance of $10^{-17}$ at a width of 0.01, and the bound is "
    "$2\\times10^{-4}$ of that edge. For such a tolerance $1 - \\epsilon$ is rounded to one. An "
    "evaluation that formed $1 - t$ would divide by zero, although the denominator of the "
    "equation is 0.60 and the edge exists.")
WHY_BYPASS = (
    "A run that states a tolerance of 0.01 together with an angle, or together with both cuts and "
    "a width of 1, must complete, and the origin of its edge in the group `setup` of the "
    "statistics file must be `angle` or `cuts`. A stated edge is not moved by the tolerance. "
    "Either origin is accepted in both rows.")

CONTAINMENT_PURPOSE = (
    "A sigmoid that is one on the axis can still remove part of a mode whose divergence exceeds "
    "the protected angle. The containment is therefore measured directly, in a seeded steady-state "
    "run of the whole line with 2048 particles and the filter at its defaults.")
WHY_CONTAINMENT = (
    "The value is the fraction of the power of the field within `split_angle` of the axis, "
    "`power_inside_angle` over `power` of the statistics file, at the first record that holds "
    "them. The field of that record is the seed, a Gaussian mode with `field.seed_waist_size` of "
    "30 µm, and `split_angle` is the protected angle, at which the default tolerance places the "
    "edge. The first record is taken because the field at the exit also contains the emission of "
    "the beamlets at wide angles. The fraction must exceed 0.99.")

SCOPE_PURPOSE = (
    "The filter acts on the source that the averaged model deposits. An unaveraged segment forms "
    "no such source, and the coherent source replaces it by a Gaussian mode. The filter must "
    "change neither, and neither is refused, because the filter is on by default. Each of three "
    "seeded runs is made with `run.source_filter` on and off, and the value is the relative "
    "difference of the power of the field at the last record between the two.")
WHY_UNTOUCHED = (
    "The value is that difference for a line of one unaveraged undulator, or for one averaged "
    "undulator with `run.source_model = \"coherent\"`. The filter has no source on which to act, "
    "and the difference may not exceed $10^{-9}$.")
WHY_MOVES = (
    "The value is that difference for the line of `unavg_sandwich.bmad`, in which an unaveraged "
    "undulator stands between two averaged ones. The filter acts on the averaged segments, so "
    "that the difference must exceed $10^{-9}$. A filter that reached no segment of a line of both "
    "models would leave the power unchanged.")

# The level is taken over the whole line. The three runs that must fail are stopped at
# the end of the second undulator, since each is wrong from its first step. The
# comparison then runs over the records both sides have, which is what load_fortran_diag
# and load_genesis_out already agree on.
SHORT = "UND##2"

NML = """[run]
  lattice = "aramis.bmad"
  run.out_root = "{root}"
  run.interlude_model = "genesis"
  run.transport_model = "genesis"
  run.write_diag = T
  run.source_filter = {on}
  run.source_filter_xcut = {xcut}
  run.source_filter_ycut = {xcut}
  run.source_filter_width = 1
  run.source_filter_mutate = {mutate}
  window.n_wavelength = {sample}
{end}/
[beam]
  beam.file = "{dumps}-initial.beam.h5"
  beamlet_size = 8
/
[field]
  field.file = "{dumps}-initial.wf.h5"
  field.lambda0 = {lam:.12e}
/
"""


def window(par):
    """The wavelength and sample the reference chain sliced on, from its own dump."""
    with h5py.File(par) as f:
        lam = float(f["slicelength"][0])
        spacing = float(f["slicespacing"][0])
    sample = round(spacing / lam)
    assert abs(sample * lam - spacing) < 1e-9 * spacing, f"{par}: spacing is not a whole sample"
    return lam, sample


def run(exe, wd, root, lam, sample, on="T", xcut=1.0, mutate="F", track_end=""):
    """One lucifer run in the work directory. Returns its diag file."""
    nml = wd / f"{root}.toml"
    end = f'  run.track_end = "{track_end}"\n' if track_end else ""
    nml.write_text(to_toml(NML.format(root=root, dumps=ROOT, lam=lam, sample=sample,
                              on=on, xcut=xcut, mutate=mutate, end=end)))
    log = wd / f"fel-{root}.log"

    # Four threads, the same cap check_device.py takes. The two validation passes run this
    # section at the same time as three other jobs. Four unbounded runs a pass
    # oversubscribe the machine badly enough to kill an unrelated run in the next section.

    with log.open("w") as fh:
        r = subprocess.run([exe, nml.name], cwd=wd, stdout=fh, stderr=subprocess.STDOUT,
                           env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
    if r.returncode != 0:
        print(f"FAIL: lucifer {root} exited {r.returncode}; log tail:", file=sys.stderr)
        print(log.read_text()[-2000:], file=sys.stderr)
        return None
    return wd / f"{root}.diag.txt"


def level(diag, out, nslice):
    """Worst relative difference in power over every record and slice, and at the exit."""
    f = load_fortran_diag(str(diag), nslice)
    g = load_genesis_out(str(out), nslice)
    n = min(len(f["z"]), len(g["z"]))
    fp, gp = np.asarray(f["power"])[:n], np.asarray(g["power"])[:n]
    scale = np.maximum(np.abs(gp), np.abs(gp).max() * 1e-12)
    worst = float(np.max(np.abs(fp - gp) / scale))
    exit_rel = float(abs(fp[-1].sum() - gp[-1].sum()) / abs(gp[-1].sum()))
    return worst, exit_rel, float(gp[-1].sum()), float(fp[-1].sum())


REFUSE = """[run]
  lattice = "aramis_1seg.bmad"
  run.out_root = "sfref"
  run.source_filter = T
{extra}/
[beam]
  beam.n_particle = 512
  beam.beamlet_size = 8
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
/
[field]
  field.lambda0 = 1e-10
  field.seed_power = 5e3
  field.seed_waist_size = 30e-6
  field.grid_n_pts = 64
  field.grid_half_width = 2e-4
/
"""


def refusals(exe, wd):
    """
    The three settings that must stop a run rather than quietly do something else.

    A soft width that attenuates the axis removes half the physical seed with nothing in
    the output saying so. The angle together with the grid-relative cuts has no meaning,
    since one is a property of the physics and the other of the mesh. A negative angle is
    not an angle, and the input reader refuses it from the schema's bound, as it refuses
    a tolerance outside (0, 1), before setup is reached.
    """
    ok = True
    for extra, want, what, why in (
        ("  run.source_filter_width = 1\n", "ON AXIS", "a width that attenuates the axis",
         WHY_REFUSED_WIDTH),
        ('  run.source_filter_angle = 3e-6\n  run.source_filter_xcut = 1\n',
         "ARE BOTH SET", "the angle and the cut together", WHY_REFUSED_BOTH),
        ("  run.source_filter_angle = -1e-6\n", "OUTSIDE ITS RANGE", "a negative angle",
         WHY_REFUSED_NEGATIVE),
    ):
        (wd / "sfref.toml").write_text(to_toml(REFUSE.format(extra=extra)))
        r = subprocess.run([exe, "sfref.toml"], cwd=wd, capture_output=True, text=True)
        good = r.returncode != 0 and want in r.stdout
        print(f"  refused, {what}: {'ok' if good else 'MISSED'}")
        record(f"refused, {what}", None, None, "bool", good, why=why)
        ok = ok and good
    return ok


def containment(exe, wd):
    """
    The default edge has to contain the mode, and the on-axis transmission cannot say so:
    a sigmoid that is 1 on axis can still clip a gain-guided mode whose divergence exceeds
    the beam's diffraction angle. This check takes the containment directly, on a seeded
    steady-state run with the filter at its defaults, read at the first record rather than
    at the exit. At the exit the field is the mode plus the wide-angle emission of the
    beamlets, which is 10 percent of the power even at 2048 beamlets. A containment taken
    there reports the artifact and not the edge. At the first record the field is the injected
    Gaussian and nothing else. Containing it is the stronger statement in any case, since
    the gain-guided mode that grows out of it is narrower than the seed.
    """
    input_text = REFUSE.replace('lattice = "aramis_1seg.bmad"', 'lattice = "aramis.bmad"')
    input_text = input_text.replace("beam.n_particle = 512", "beam.n_particle = 2048")
    input_text = input_text.replace('run.out_root = "sfref"', 'run.out_root = "sfcont"')
    input_text = input_text.replace("  run.source_filter = T\n", "")
    (wd / "sfcont.toml").write_text(to_toml(input_text.format(extra="")))
    r = subprocess.run([exe, "sfcont.toml"], cwd=wd, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"FAIL: containment run exited {r.returncode}:\n{r.stdout[-1500:]}", file=sys.stderr)
        return False
    with h5py.File(wd / "sfcont.stats.h5") as h:
        g = h["field/total"]
        angle = float(np.ravel(g["split_angle"][()])[0])
        p_in = np.asarray(g["power_inside_angle"])
        p_tot = np.asarray(g["power"])
    live = np.isfinite(p_in).all(axis=1) & (p_tot.sum(axis=1) > 0)
    ir = np.where(live)[0]
    frac = float(p_in[ir[0]].sum() / p_tot[ir[0]].sum())
    good = frac > 0.99
    print(f"  seed containment at the default edge {angle:.3e} rad: {frac:.5f} of the "
          f"power inside (check > 0.99)  {'ok' if good else 'FAIL'}")
    record("seed containment at the default edge", frac, 0.99, "min", good, why=WHY_CONTAINMENT)
    return good


def derived_edge(wd, root="sftol"):
    """The protected angle and the edge the tolerance placed, from the stats file's
    setup/ group, or None where a stated angle or stated cuts placed the edge."""
    s = scalars(wd / f"{root}.stats.h5", "setup")
    if s.get("filter_edge_from") != "tolerance":
        return None
    return s["filter_protected_angle"], s["filter_edge"]


def edge_margin(tol, width):
    """The factor the code places the edge outside the protected angle by."""
    t = np.sqrt(1 - tol)
    return 1 - width * (np.log(t) + np.log1p(t) - np.log(tol))


def tolerance_run(exe, wd, extra, root="sftol"):
    """One short run with extra namelist lines. Returns its result and stdout."""
    input_text = REFUSE.replace('run.out_root = "sfref"', f'run.out_root = "{root}"')
    (wd / f"{root}.toml").write_text(to_toml(input_text.format(extra=extra)))
    return subprocess.run([exe, f"{root}.toml"], cwd=wd, capture_output=True, text=True,
                          env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})


def tolerance(exe, wd):
    """
    Where the edge goes relative to the angle it protects.

    An edge at the protected angle itself puts the sigmoid's half-amplitude point on it
    and passes a quarter of the source intensity there. The tolerance names the largest
    intensity loss allowed inside that angle, and the edge moves out to hold it.

    Every check here has to fail against a run that reads source_filter_tolerance and
    then puts the edge at the protected angle anyway. Each one therefore compares the edge
    the run recorded against the edge the tolerance asks for. The tiers cannot catch that,
    since the default of 0.75 puts the edge at the protected angle to the bit.
    """
    ok = True
    width = 0.05

    # The default and an explicit 0.75 put the edge at the protected angle. The two
    # smaller tolerances have to move it by the margin and by nothing else.

    protected = None
    for extra, tol, what in (
        ("", 0.75, "left unset"),
        ("  run.source_filter_tolerance = 0.75\n", 0.75, "stated as 0.75"),
        ("  run.source_filter_tolerance = 0.2\n", 0.2, "stated as 0.2"),
        ("  run.source_filter_tolerance = 0.01\n", 0.01, "stated as 0.01"),
    ):
        r = tolerance_run(exe, wd, extra)
        m = derived_edge(wd) if r.returncode == 0 else None
        if m is None:
            print(f"FAIL: the tolerance {what} did not derive an edge "
                  f"(exit {r.returncode}):\n{r.stdout[-1500:]}", file=sys.stderr)
            return False
        th_p, edge = m
        if protected is None:
            protected = th_p
        want = th_p / edge_margin(tol, width)

        # The transmission the edge actually delivers at the protected angle, which is
        # what the tolerance was asked for.
        got_loss = 1 - (1 / (1 + np.exp((th_p / edge - 1) / width)))**2
        good = (abs(edge - want) <= 2e-4 * want and abs(th_p - protected) <= 1e-9 * protected
                and abs(got_loss - tol) <= 2e-3)
        print(f"  tolerance {what}: protected {th_p:.5e} rad, edge {edge:.5e} rad against "
              f"{want:.5e}, loss there {got_loss:.4f} against {tol}  "
              f"{'ok' if good else 'FAIL'}")
        record(f"tolerance {what}", abs(edge - want), 2e-4 * want, "max", good,
               why=WHY_TOLERANCE)
        ok = ok and good

    # The reported split is the acceptance, so it must not follow the edge out. A scan of
    # the tolerance that moved it would compare each run against a different question.

    angles = []
    for tol in (0.75, 0.2, 0.01):
        tolerance_run(exe, wd, f"  run.source_filter_tolerance = {tol}\n")
        with h5py.File(wd / "sftol.stats.h5") as h:
            angles.append(float(np.ravel(h["field/total/split_angle"][()])[0]))
    spread = max(angles) - min(angles)
    good = spread <= 1e-9 * angles[0]
    print(f"  the reported split across that scan: {angles[0]:.5e} rad, spread "
          f"{spread:.1e}  {'ok' if good else 'FAIL'}")
    record("the reported split across that scan", spread, 1e-9 * angles[0], "max", good,
           why=WHY_SPLIT)
    ok = ok and good

    # Both ends of the range are singular. At one the margin runs to positive infinity and
    # the edge collapses onto the axis, which a test on the margin's sign would accept.
    # The range is therefore checked before anything takes a logarithm.

    for extra, want, what in (
        ("  run.source_filter_tolerance = 0\n", "OUTSIDE ITS RANGE", "a tolerance of zero"),
        ("  run.source_filter_tolerance = 1\n", "OUTSIDE ITS RANGE", "a tolerance of one"),
        ("  run.source_filter_tolerance = 1.5\n", "OUTSIDE ITS RANGE", "a tolerance above one"),
        ("  run.source_filter_tolerance = -0.1\n", "OUTSIDE ITS RANGE", "a negative tolerance"),
        ("  run.source_filter_tolerance = 0.01\n  run.source_filter_width = 0.217\n",
         "IS TOO LARGE FOR", "a width too large for the tolerance"),
    ):
        r = tolerance_run(exe, wd, extra)
        good = r.returncode != 0 and want in r.stdout
        print(f"  refused, {what}: {'ok' if good else 'MISSED'}")
        record(f"refused, {what}", None, None, "bool", good, why=WHY_TOLERANCE_REFUSED)
        ok = ok and good

    # A tolerance below about 2.2e-16 rounds 1 - tolerance to one, so the amplitude rounds
    # to one and 1 - amplitude to zero. At a width of 0.01 that tolerance still has a
    # margin of 0.60 and is an edge the run can build, so forming 1 - amplitude directly
    # would divide by zero on an input the run has to accept.

    r = tolerance_run(exe, wd, "  run.source_filter_tolerance = 1e-17\n"
                               "  run.source_filter_width = 0.01\n")
    m = derived_edge(wd) if r.returncode == 0 else None
    if m is None:
        print(f"FAIL: a tolerance of 1e-17 at a width of 0.01 is feasible and did not "
              f"derive an edge (exit {r.returncode}):\n{r.stdout[-1500:]}", file=sys.stderr)
        ok = False
    else:
        th_p, edge = m
        want = th_p / edge_margin(1e-17, 0.01)
        good = abs(edge - want) <= 2e-4 * want
        print(f"  a tolerance of 1e-17 at a width of 0.01: edge {edge:.5e} rad against "
              f"{want:.5e}  {'ok' if good else 'FAIL'}")
        record("a tolerance of 1e-17 at a width of 0.01", abs(edge - want), 2e-4 * want,
               "max", good, why=WHY_TOLERANCE_TINY)
        ok = ok and good

    # A stated edge is a stated edge. Neither the angle nor the grid-relative cuts go
    # through the derivation, and a run that applied the tolerance to them would move an
    # edge the input file placed itself.

    for extra, what in (
        ("  run.source_filter_tolerance = 0.01\n  run.source_filter_angle = 5e-6\n",
         "a stated angle"),
        ("  run.source_filter_tolerance = 0.01\n  run.source_filter_xcut = 1\n"
         "  run.source_filter_ycut = 1\n  run.source_filter_width = 1\n",
         "stated cuts"),
    ):
        r = tolerance_run(exe, wd, extra)
        good = (r.returncode == 0
                and scalars(wd / "sftol.stats.h5", "setup").get("filter_edge_from") in ("angle", "cuts"))
        print(f"  the tolerance is bypassed by {what}: {'ok' if good else 'FAIL'}")
        record(f"the tolerance is bypassed by {what}", None, None, "bool", good, why=WHY_BYPASS)
        ok = ok and good

    return ok


SCOPE = """[run]
  lattice = "{lat}"
  run.out_root = "{root}"
  run.source_filter = {on}
{extra}/
[beam]
  beam.n_particle = 512
  beam.beamlet_size = 8
  beam.current = 3000
  beam.sig_pz = 8.804506566858e-5
  beam.a_norm_emit = 4e-7
  beam.b_norm_emit = 4e-7
/
[field]
  field.lambda0 = 1e-10
  field.seed_power = 5e3
  field.seed_waist_size = 30e-6
  field.grid_n_pts = 64
  field.grid_half_width = 2e-4
/
"""


def exit_power(wd, root):
    """Total field power at the last record of a run."""
    with h5py.File(wd / f"{root}.stats.h5") as h:
        return float(np.asarray(h["field/total/power"])[-1].sum())


def scope(exe, wd):
    """
    Where the filter reaches, checked on the exit power rather than read off a printed line.

    The filter is applied to the source term the averaged deposit builds, so an
    unaveraged element has nothing for it to act on and a coherent source is an analytic
    Gaussian that carries no wide-angle content. Both are no-ops rather than refusals,
    since the filter is on by default and an input file that never asked for it must still run.
    A no-op that is announced and a no-op that is silent print the same line, so each
    pair here is run with the filter on and off and the exit powers compared. The mixed
    line is the one that has to move: it holds two averaged segments around one
    unaveraged segment, so a filter that reached neither would leave it unchanged.
    """
    ok = True
    for lat, extra, want_move, what in (
        ("aramis_1seg_unavg.bmad", "", False, "an unaveraged line"),
        ('  run.source_model = "coherent"\n', "", False, "a coherent source"),
        ("unavg_sandwich.bmad", "", True, "a mixed line, two averaged segments of three"),
    ):
        # The coherent case is the one row whose first field is a setting, not a lattice.
        if lat.startswith("  run."):
            lat, extra = "aramis_1seg.bmad", lat
        p = {}
        for on in ("T", "F"):
            root = f"sfscope{on}"
            (wd / f"{root}.toml").write_text(to_toml(SCOPE.format(lat=lat, root=root, on=on, extra=extra)))

            # Four threads, the cap run() takes above and for the same reason. These six
            # runs land in the middle of a pass that shares the machine with four other
            # jobs, and an unbounded run here can take an unrelated section down with it.

            r = subprocess.run([exe, f"{root}.toml"], cwd=wd, capture_output=True, text=True,
                               env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
            if r.returncode != 0:
                print(f"FAIL: {what} with run.source_filter = {on} exited "
                      f"{r.returncode}:\n{r.stdout[-1500:]}", file=sys.stderr)
                return False
            p[on] = exit_power(wd, root)
        rel = abs(p["T"] - p["F"]) / abs(p["F"])
        moved = rel > 1e-9
        good = moved == want_move
        verb = "moves" if want_move else "is untouched"
        print(f"  the filter {verb} on {what}: exit power {p['T']:.6e} W on against "
              f"{p['F']:.6e} W off, relative {rel:.3e}  {'ok' if good else 'FAIL'}")
        record(f"the filter {verb} on {what}", rel, 1e-9, "min" if want_move else "max", good,
               why=WHY_MOVES if want_move else WHY_UNTOUCHED)
        ok = ok and good
    return ok


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--exe", required=True)
    p.add_argument("--workdir", required=True)
    p.add_argument("--tol", type=float, default=1.0e-4)
    a = p.parse_args()

    wd = pathlib.Path(a.workdir).resolve()
    exe = str(pathlib.Path(a.exe).resolve())
    out = wd / f"{ROOT}.out.h5"
    par = wd / f"{ROOT}-initial.par.h5"
    for f in (out, par, wd / f"{ROOT}-initial.beam.h5", wd / f"{ROOT}-initial.wf.h5"):
        if not f.exists():
            print(f"FAIL: the filtered reference chain is missing {f.name}", file=sys.stderr)
            return 1

    lam, sample = window(par)
    nslice = load_nslice(str(par))
    ok = True
    purpose(PURPOSE)

    with group("genesis4", "The filter of Genesis4", GENESIS_PURPOSE):
        diag = run(exe, wd, "sfilter", lam, sample)
        if diag is None:
            return 1
        worst, exit_rel, gexit, fexit = level(diag, out, nslice)
        print(f"  filter on, xcut = 1: exit power {fexit:.6e} W against Genesis4 {gexit:.6e} W, "
              f"relative {exit_rel:.3e}, worst over records {worst:.3e}")
        record("filter on, xcut = 1", worst, a.tol, "max", not (worst > a.tol),
               why=WHY_FILTERED)
        if worst > a.tol:
            print(f"FAIL: the filtered run differs from Genesis4 by {worst:.3e}, "
                  f"above the tolerance {a.tol:.1e}", file=sys.stderr)
            ok = False

        # The filter has to be what moved the answer, or the run above proves nothing about
        # it.

        diag_off = run(exe, wd, "sfilteroff", lam, sample, on="F", track_end=SHORT)
        if diag_off is None:
            return 1
        w_off, rel_off, _, fexit_off = level(diag_off, out, nslice)
        print(f"  filter off against the filtered reference: exit power {fexit_off:.6e} W, "
              f"relative {rel_off:.3e}, worst {w_off:.3e}")
        record("filter off against the filtered reference", w_off, a.tol, "min",
               not (w_off <= a.tol), why=WHY_OFF)
        if w_off <= a.tol:
            print(f"FAIL: the unfiltered run also agrees with the filtered reference "
                  f"({w_off:.3e}), so this check cannot see the filter", file=sys.stderr)
            ok = False

        for root, kw, what, why in (
            ("sfiltermut", dict(mutate="T"), "the sigmoid on the field instead of the source",
             WHY_MUTATE),
            ("sfilterx2", dict(xcut=2.0), "the sigmoid's edge at twice the cut", WHY_XCUT2),
        ):
            d = run(exe, wd, root, lam, sample, track_end=SHORT, **kw)
            if d is None:
                return 1
            w, rel, _, fe = level(d, out, nslice)
            verdict = "caught" if w > a.tol else "MISSED"
            print(f"  mutation, {what}: exit power {fe:.6e} W, relative {rel:.3e}, "
                  f"worst {w:.3e}, {verdict}")
            record(f"mutation, {what}", w, a.tol, "min", not (w <= a.tol), why=why)
            if w <= a.tol:
                print(f"FAIL: mutation ({what}) is inside the tolerance {a.tol:.1e}, "
                      f"so the check cannot fail", file=sys.stderr)
                ok = False

    with group("refusals", "The settings that are refused", REFUSED_PURPOSE):
        ok = refusals(exe, wd) and ok
    with group("tolerance", "The edge that the tolerance places", TOLERANCE_PURPOSE):
        ok = tolerance(exe, wd) and ok
    with group("containment", "The seed within the default edge", CONTAINMENT_PURPOSE):
        ok = containment(exe, wd) and ok
    with group("scope", "The segments on which the filter acts", SCOPE_PURPOSE):
        ok = scope(exe, wd) and ok

    print("  source-filter checks: PASS" if ok else "  source-filter checks: FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
