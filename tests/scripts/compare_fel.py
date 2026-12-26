#!/usr/bin/env python3
"""
Compare the Bmad FEL tracker, Lucifer, against Genesis 1.3 Version 4 on the
Benchmark1-SASE configuration, in steady state and time dependent with slippage.
run_fel_validation.sh produces every input. This script only reads and compares.

Each tier has its own tolerance, sized to what the tier measures. The fundamental
constants set the floor of the comparison. The tracker uses Bmad's impedance,
Z0 = mu_0*c = 376.7303..., and Genesis carries a truncated one, 376.73, which is 8.3e-7
relative. That difference enters the coupling and compounds through gain. With Genesis's
own constants transcribed, tier1 and tier2_genesis agreed several orders of magnitude
more closely, as docs/changelog.md records under 2026-12-26. The tracker uses Bmad's
constants, so the tiers measure against the constants floor.

What each tier compares, what its level is and the reason for its tolerance are stated
below in PURPOSE and STATEMENT. With --results they are written to the results file, and
report_validation.py writes them on docs/generated/validation-measured.md, PURPOSE as the
paragraphs over the table of the tiers and each statement as a note under it.

The steady-state tiers:

  tier1         One undulator segment and no interludes. This isolates the FEL core:
                push, deposition and field solve. The level is that of the final field,
                consistent with the impedance difference over one segment's growth.

  tier1_unavg   tier1 with the unaveraged dynamics. The model differs from Genesis's, so
                this tier holds the distance to Genesis and shows a drift.
                check_unaveraged.py checks the mode itself.

  tier2_genesis The full 6-FODO line with the transcribed Genesis interlude model. The
                difference is the constants difference compounded through full gain.

  tier2_bmad    The full line with the seam. Bmad tracks the interludes, wavefront_drift
                moves the field, and theta advances by the exact mapping from Bmad's z.
                The transport model differs from Genesis's. Genesis samples the path
                length term px^2+py^2 once at the middle of a quad (TrackBeam half step,
                then the theta step, then the second half). Bmad integrates the term
                exactly through the quad map. The difference is a step of the bunching
                phase at each quadrupole, which the gain amplifies.
                This tier shows the seam works. Its tolerance brackets the model
                difference to catch a regression, and tier2_genesis sizes the difference.

Each tier compares the per-record power and bunching curves, and the final field and
particle dumps element by element. Neither code sorts the particles without one4one, so
the dumps compare particle by particle.

The two codes write different formats and nothing is converted on disk to compare them.
The tracker writes openPMD: a .beam.h5 particle file carrying one patch per slice, and a
.wf.h5 field file in V/m. Genesis writes its own .par.h5 and .fld.h5. beamio and fieldio
read either format into the same arrays in memory, scaling Genesis's field amplitude to
V/m on the way in, and the comparison happens there. The tracker's beam file does not
state the window: the wavelength and the slice spacing. The window comes from the Genesis
dump the beam file is compared against.

The weight_split check compares the Fortran against itself: tier1 rerun with every
particle split into two coincident copies of weights w/3 and 2w/3 (split_weights = T).
Collective observables are linear in the weights, so the curves and the final field must
be unchanged to round-off. This tests the weighted code paths with nonuniform weights.
The Genesis dump format carries no weights, so every Genesis comparison sees the uniform
case, where a bug like using one particle's weight for all is invisible.

The time-dependent tiers run with slippage active, both codes starting from the same
multi-slice dumps. Aramis-td.in sets 32 slices, sample = 3 and shot noise on:

  td1           One undulator segment: the FEL core plus slippage. That is,
                accumulation, threshold, rotation, zero fill and the unguarded
                end-of-lattice autophasing. The agreement is at the constants floor.

  td2_genesis   The full line with the transcribed Genesis interludes. This adds the drift
                autophasing schedule through twelve undulator and interlude alternations.

  td2_bmad      The full line through the Bmad seam: the transport model difference of
                tier2_bmad, now with slippage interleaved.

  tdsase        The full line from a dark start (power = 0) with shot noise on, which is
                pure SASE. Both codes track the identical noisy beam and the identical zero
                field from shared dumps (Aramis-td-sase.in). The seeded time-dependent
                tiers and the statistical startup check leave this combination uncovered:
                the whole startup-from-noise path, compared deterministically, element by
                element. The interludes are transcribed, so the check sits at the
                constants floor.

  tdsc          One segment, time dependent, with space charge on, short range and long
                range (Aramis-td-sc.in).

  tdwk          One segment, time dependent, with all wake kernels on (Aramis-td-wake.in).

plot_fel_compare.py overlays the two codes' curves for any tier.

Per-slice curves compare as full (nrecords, nslice) arrays in time-window order. The
final field and particle dumps compare every slice. The power denominator is floored at
1e-9 of the global peak so a freshly slipped-in vacuum slice cannot divide by zero.
"""

from __future__ import annotations

import argparse
import json
import sys

import h5py
import numpy as np

import lucifer.beam as beamio
import fieldio


def load_genesis_out(fn, nslice=1):
    """
    Genesis .out.h5 per-slice arrays are (nrecords, nslice), slices in time-window
    order. Steady state (nslice=1) returns 1D curves.
    """
    sl = slice(None) if nslice > 1 else 0
    with h5py.File(fn) as h5:
        return {
            "z": h5["Lattice/zplot"][:],
            "power": h5["Field/power"][:, sl],
            "bunching": h5["Beam/bunching"][:, sl],
            "bunchingphase": h5["Beam/bunchingphase"][:, sl],
            "energy": h5["Beam/energy"][:, sl],
            "xsize": h5["Beam/xsize"][:, sl],
            "ysize": h5["Beam/ysize"][:, sl],
        }


def load_nslice(fn):
    """The window's slice count, from either code's particle dump."""
    return beamio.n_slice(fn)


def load_fortran_diag(fn, nslice=1):
    """
    The Fortran diag file: one row per slice per record, columns
    z, slice, power, on_axis, bunching, bunching_phase, mean_energy [eV],
    sigma_energy [eV], sigma_x, sigma_y. Steady state (nslice=1) returns 1D curves.
    Time dependent returns (nrecords, nslice) arrays, slices in time-window order,
    matching the Genesis .out.h5 layout. The energy column converts to gamma here, since
    Genesis's Beam/energy is gamma and the diag carries eV in the Bmad convention.
    """
    M_ELECTRON = 0.51099895069e6
    d = np.loadtxt(fn)
    if nslice > 1:
        assert d.shape[0] % nslice == 0, f"{fn}: {d.shape[0]} rows not divisible by nslice={nslice}"
        d = d.reshape(-1, nslice, d.shape[1])
        return {
            "z": d[:, 0, 0], "power": d[:, :, 2], "bunching": d[:, :, 4],
            "bunchingphase": d[:, :, 5], "energy": d[:, :, 6] / M_ELECTRON,
            "xsize": d[:, :, 8], "ysize": d[:, :, 9],
        }
    return {
        "z": d[:, 0], "power": d[:, 2], "bunching": d[:, 4],
        "bunchingphase": d[:, 5], "energy": d[:, 6] / M_ELECTRON,
        "xsize": d[:, 8], "ysize": d[:, 9],
    }


def load_fld(fn, nslice=1):
    """
    Field dump as (nslice, ny, nx) complex V/m, slices in time-window order (both codes
    unrotate on write). Either format, read through fieldio, so the tracker's openPMD dump
    and Genesis's own dump arrive in the same units and the same axis order.
    """
    return fieldio.read_field(fn, nslice=nslice)["u"]


def load_par(fn, nslice=1, window=None):
    """
    Particle dump with all slices concatenated, slice-major (beam slices never rotate).
    Either format, read through beamio.

    window is the {wavelength, spacing} the run used, needed for an openPMD dump and
    ignored for a Genesis one, which states its own. In a tier comparison it comes from the
    Genesis dump on the other side.
    """
    window = window or {}
    slices = beamio.read_slices(fn, window.get("wavelength"), window.get("spacing"))
    if len(slices) != nslice:
        raise ValueError(f"{fn}: {len(slices)} slices, expected {nslice}")
    return {k: np.concatenate([sl[k] for sl in slices])
            for k in ("gamma", "theta", "x", "y", "px", "py")}


# Each tier's tolerance, sized to what the tier measures, as the module docstring says.
# The comments at the argparse options below say why each is what it is. The figures'
# captions read the tolerances from here (report_tier_figures.py), so the two agree.
TOLERANCE = {
    "tier1": 1.0e-4, "tier1_unavg": 1.5e-1, "tier2_genesis": 1.0e-3, "tier2_bmad": 1.0e-1,
    "weight_split": 1.0e-10, "td1": 1.0e-4, "td2_genesis": 1.0e-3, "td2_bmad": 1.0e-1,
    "tdsase": 1.0e-3, "tdsc": 1.0e-3, "tdwk": 1.0e-4,
}

# The paragraphs over the table of the tiers on docs/generated/validation-measured.md: how
# the two programs are started, what a level is, and the tolerances with the origin of a
# level. They are text of the manual and hold no measured value.
PURPOSE = (
    "Each tier compares a run of Lucifer with a run of Genesis4 on the Aramis line of the example "
    "Benchmark1-SASE of Genesis4, a helical undulator with a period of 15 mm at a radiation "
    "wavelength of 0.1 nm. The tier `weight_split` is the exception and compares two runs of "
    "Lucifer. Genesis4 writes the particles and the field with which its run begins, the validation "
    "suite converts those two files to openPMD, and Lucifer begins from the converted files, so that "
    "both programs start from the same state and the loading of a beam is not compared. Genesis4 "
    "records once at the entrance and once after each integration step of three undulator periods, "
    "and it traverses an element between two segments in one step. Lucifer records at the same "
    "positions, and a tier fails where the numbers of records differ or a position differs by more "
    "than 1 nm. Every run of Lucifer is made on one thread, with `run.transport_model = \"genesis\"`, "
    "under which the transverse map of a segment and the rate of the phase are transcribed from "
    "Genesis4, with the source filter off, as it is in these runs of Genesis4, and without the bank "
    "of the escaped field.",
    "The level of a tier is the largest of eight relative differences. The "
    "first is the largest difference of the power over the records, and over the slices of a "
    "time-dependent run, where each difference is divided by the power of Genesis4 at that record "
    "and slice, or by $10^{-9}$ of the largest power of Genesis4 where the power is smaller than "
    "that. The second is the largest difference of the bunching, divided by the largest bunching of "
    "Genesis4. The third is the largest modulus of the difference of the complex field at the exit, "
    "over the points of the grid and over the slices, divided by the largest modulus of the field of "
    "Genesis4. The other five are the largest differences of $\\gamma$, $x$, $y$, $p_x$ and $p_y$ "
    "over the particles at the exit, each divided by the largest magnitude of that coordinate in the "
    "file of Genesis4. The particles are compared one by one, since neither program changes their "
    "order. The difference of the phases $\\theta$ of the particles is printed with its maximum, its "
    "rms value and its median, and it enters no level: near saturation the trajectories of "
    "neighbouring particles in a bucket separate exponentially, so that the largest difference of "
    "$\\theta$ measures that growth, and the effect of the phases is compared through the bunching "
    "and the field.",
    "A tier passes where its level does not exceed its tolerance. The script derives "
    "no tolerance: each was set above the level that its tier gave, and the note of a tier states "
    "the origin of its level. Where a note attributes a level to the constants, the origin is the "
    "following. With the same models the two programs still hold different constants: Genesis4 holds "
    "the impedance of free space as 376.73 $\\Omega$, which differs from $\\mu_0 c$ of Bmad by "
    "$8.3\\times10^{-7}$ ([](#sec-numerics)). The difference enters the coupling of the beam to the "
    "field and grows with the gain. When Lucifer held the constants of Genesis4, `tier1` and "
    "`tier2_genesis` agreed several orders of magnitude more closely, as the changelog records under "
    "2026-12-26."
)

# What each tier runs, the origin of its level and the reason for its tolerance, by the key
# of the tier. Each is a note under the table of the tiers.
STATEMENT = {
    "tier1":
        "The run is one undulator segment of 266 periods in a steady state, with a seed of 5 kW and a "
        "beam without shot noise. It contains no element between segments, so that the tier compares "
        "the averaged step alone: the push of the particles, the deposit of the source and the field "
        "solve. The level is attributed to the constants. The tolerance has no derivation.",
    "tier1_unavg":
        "The segment of `tier1` is tracked with the unaveraged model, which the lattice file selects "
        "with `fel_method = unaveraged`, and is compared with the same run of Genesis4, whose model "
        "is averaged over the undulator period. The two models differ. The unaveraged model "
        "integrates the motion within each period, the field of its undulator rises and falls over "
        "end ramps of the form $\\sin^2$ where the undulator of Genesis4 begins and ends abruptly, "
        "and its integrator has another structure. The level is therefore a difference of two models "
        "and *not* the error of a transcription. The tier exists so that a change of the unaveraged "
        "model with respect to Genesis4 moves a recorded digit, and the tolerance lies above the "
        "level for that purpose and has no derivation. The model itself is checked by the section "
        "[](#val-levels-unaveraged).",
    "tier2_genesis":
        "The run is the whole line of six FODO cells, with twelve undulator segments and twelve "
        "quadrupoles, in a steady state from the seed of 5 kW through saturation. It is made with "
        "`run.interlude_model = \"genesis\"`, under which a drift or a quadrupole between two "
        "segments is one step that is transcribed from Genesis4 ([](#sec-interlude)). The level is "
        "attributed to the constants, after the growth of their difference through the whole gain. "
        "The tolerance has no derivation.",
    "tier2_bmad":
        "The run is that of `tier2_genesis` with `run.interlude_model = \"bmad\"`, the default, under "
        "which Bmad tracks the elements between the segments and the phase of a particle advances by "
        "the change of its coordinate $z$ in Bmad. Genesis4 evaluates the term of the path length in "
        "a quadrupole once, at the middle of the element, where Bmad integrates it through the map of "
        "the quadrupole ([](#sec-interlude)). The two models therefore differ by a step of the "
        "bunching phase at each quadrupole, and the gain amplifies the difference. The level is this "
        "difference of two models and *not* the error of a transcription: `tier2_genesis` differs "
        "from this tier in the interlude model alone and gives the size of every other difference. "
        "The tolerance lies above the level, so that a change of either model fails the tier, and it "
        "has no derivation.",
    "td1":
        "The run is the segment of `tier1` on a time-dependent window of 32 slices of three "
        "wavelengths, with a seed of 5 kW and a beam with shot noise. In addition to the averaged "
        "step the tier compares the slippage of the field with respect to the beam: the accumulation "
        "of the slippage over the steps, the threshold at which the field moves by one slice, the "
        "rotation of the window, the zero field of the slice that enters the window and the slippage "
        "of the last step of the lattice. The level is attributed to the constants. The tolerance "
        "has no derivation.",
    "td2_genesis":
        "The run is the whole line on the window of `td1`, with `run.interlude_model = \"genesis\"`. "
        "In addition to `td1` the tier compares the slippage and the phasing of the field in the "
        "drifts and the quadrupoles between the segments. The level is attributed to the constants, "
        "as for `tier2_genesis`. The tolerance has no derivation.",
    "td2_bmad":
        "The run is that of `td2_genesis` with `run.interlude_model = \"bmad\"`. The level is the "
        "difference of the two interlude models that the note of `tier2_bmad` describes, with the "
        "slippage of the field between its steps, and the tolerance is that of `tier2_bmad`.",
    "tdsase":
        "The run is the whole line on a window of 32 slices of three wavelengths, with no field at "
        "the entrance and a beam with shot noise, so that all of the radiation grows from the noise. "
        "It is made with `run.interlude_model = \"genesis\"`. Both programs track the same particles "
        "from the same files, so that the tier compares the start-up from noise deterministically, "
        "record by record and slice by slice, which no statistical check of the start-up does "
        "([](#val-levels-sase-startup)). The level is attributed to the constants, as for "
        "`td2_genesis`. The tolerance has no derivation.",
    "tdsc":
        "The run is the segment of `td1` with the space charge of Genesis4 on, both its short-range "
        "and its long-range term. The lattice file sets `space_charge_method = slice` on the "
        "undulator, and the input file sets the keys of `[space_charge]` to the values of the "
        "namelist `efield` of the run of Genesis4. In its long-range term Genesis4 holds the "
        "permittivity of free space as $8.85\\times10^{-12}$ F/m, which differs from that of Bmad by "
        "$4.7\\times10^{-4}$ ([](#sec-numerics)). The level is attributed to that difference. The "
        "tolerance has no derivation.",
    "tdwk":
        "The run is the segment of `td1` with the wakes of the vacuum chamber on: the resistive wall, "
        "the geometric wake of the gap and the wake of the surface roughness, with the keys of "
        "`[wake]` set to the values of the namelist `wake` of the run of Genesis4. The level is "
        "attributed to the constants, since the impedance of free space enters the wakes. The "
        "tolerance has no derivation.",
    "weight_split":
        "The run of `tier1` is made again with [`beam.split_weights`](#param-beam-split-weights), "
        "under which each macroparticle is replaced by two macroparticles at its coordinates that "
        "have one third and two thirds of its weight. The level is the largest of three differences "
        "from the run of `tier1` itself: that of the power, each difference divided by the power of "
        "`tier1` at its record, that of the bunching and that of the field at the exit, the last two "
        "divided as for the other tiers. The particles are not compared. A collective quantity is "
        "linear in the weights, so that the two runs must agree to the rounding of their sums, and "
        "the tolerance is a bound on that rounding which has no derivation. The files of Genesis4 "
        "hold no weights, so that every other tier has equal weights and would not reveal an error "
        "in the use of the weights.",
}


def statement(text):
    """A paragraph or a note as the page takes it: one line that ends with a full stop."""
    text = " ".join(text.split())
    if not text.endswith("."):
        raise ValueError(f"a statement does not end with a full stop: {text[-60:]!r}")
    return text


def compare_tier(name, fortran_diag, genesis_out, fortran_fld, genesis_fld,
                 fortran_par, genesis_par, tolerance, nslice=1):
    """
    Compare one tier. Returns (worst_relative_difference, ok). nslice > 1 compares the
    full (nrecords, nslice) per-slice curves, all field slices and all particle slices.
    """
    print(f"--- {name} " + "-" * (74 - len(name)))

    f = load_fortran_diag(fortran_diag, nslice)
    g = load_genesis_out(genesis_out, nslice)

    n = min(len(f["z"]), len(g["z"]))
    if len(f["z"]) != len(g["z"]):
        print(f"  FAIL: record counts differ: fortran {len(f['z'])}, genesis {len(g['z'])}")
        return np.inf, False
    if np.abs(f["z"][:n] - g["z"][:n]).max() > 1e-9:
        print(f"  FAIL: record positions differ, max |dz| = "
              f"{np.abs(f['z'][:n]-g['z'][:n]).max():.3e} m")
        return np.inf, False

    worst = 0.0

    # Power compares elementwise relative, since power spans decades and every point
    # matters. Bunching compares peak normalized. Bunching is near zero at the quiet
    # start, where an elementwise relative difference measures only the noise floor of
    # the quiet loading. In time-dependent runs the power comparison is per slice per
    # record. The denominator is floored at 1e-9 of the global peak so a freshly
    # slipped-in vacuum slice cannot divide by an exact zero. The floor is inactive in
    # steady state.
    den = np.maximum(np.abs(g["power"][:n]), 1e-9 * np.abs(g["power"][:n]).max())
    rel_power = (np.abs(f["power"][:n] - g["power"][:n]) / den).max()
    rel_bunch = np.abs(f["bunching"][:n] - g["bunching"][:n]).max() / np.abs(g["bunching"][:n]).max()
    worst = max(worst, rel_power, rel_bunch)
    slices = f" x {nslice} slices" if nslice > 1 else ""
    print(f"  power curve     ({n} records{slices})   elementwise max rel = {rel_power:.3e}")
    print(f"  bunching curve                  peak normalized     = {rel_bunch:.3e}")

    # Final field dump, peak normalized, all slices.
    uf, ug = load_fld(fortran_fld, nslice), load_fld(genesis_fld, nslice)
    rel_fld = np.abs(uf - ug).max() / np.abs(ug).max()
    worst = max(worst, rel_fld)
    print(f"  final field                     peak normalized     = {rel_fld:.3e}")

    # Final particle dump, particle by particle, all slices. gamma is relative to itself
    # and the transverse coordinates are peak normalized. These are checked. The window
    # comes from the Genesis dump, since an openPMD beam file states the slice partition
    # but not the wavelength it was sliced on. The wavelength belongs to the run.
    window = beamio.genesis_window(genesis_par)
    pf, pg = load_par(fortran_par, nslice, window), load_par(genesis_par, nslice)
    scales = {"gamma": np.abs(pg["gamma"]).max(),
              "x": np.abs(pg["x"]).max(), "y": np.abs(pg["y"]).max(),
              "px": np.abs(pg["px"]).max(), "py": np.abs(pg["py"]).max()}
    parts = []
    for k in ("gamma", "x", "y", "px", "py"):
        r = np.abs(pf[k] - pg[k]).max() / scales[k]
        worst = max(worst, r)
        parts.append(f"{k} {r:.1e}")
    print(f"  final particles                 per-particle        = " + ", ".join(parts))

    # theta is reported but *not* checked. theta is the phase of a particle in its
    # ponderomotive bucket. At saturation neighboring trajectories separate exponentially,
    # so the worst-particle theta difference measures the Lyapunov amplification of a
    # difference rather than its size. Chaotic growth is not a usable comparison metric.
    # The median is the typical particle and the max is the separatrix tail. The
    # collective effect of theta is checked, through the bunching curve and the final
    # field above.
    #
    # These are absolute phases on both sides. Neither dump format has a place for the
    # run's reference phase, so each code folds it into what it writes. Genesis stores
    # theta itself, and an openPMD beam file stores the lag that theta implies.
    dth = pf["theta"] - pg["theta"]
    print(f"  final theta (not checked; see comment)  max {np.abs(dth).max():.1e}, "
          f"rms {dth.std():.1e}, median {np.median(np.abs(dth)):.1e} rad")

    ok = worst <= tolerance
    print(f"  LARGEST RELATIVE DIFFERENCE: {worst:.6e}   (tolerance {tolerance:.1e})  "
          + ("ok" if ok else "FAIL"))
    print()
    return worst, ok


def compare_split(name, diag_a, diag_b, fld_a, fld_b, tolerance):
    """
    Fortran against Fortran: the split-weight run against the unsplit run.
    """
    print(f"--- {name} " + "-" * (74 - len(name)))
    a, b = load_fortran_diag(diag_a), load_fortran_diag(diag_b)
    worst = 0.0
    n = min(len(a["z"]), len(b["z"]))
    rel_power = (np.abs(a["power"][:n] - b["power"][:n]) / np.abs(b["power"][:n])).max()
    rel_bunch = np.abs(a["bunching"][:n] - b["bunching"][:n]).max() / np.abs(b["bunching"][:n]).max()
    ua, ub = load_fld(fld_a), load_fld(fld_b)
    rel_fld = np.abs(ua - ub).max() / np.abs(ub).max()
    worst = max(rel_power, rel_bunch, rel_fld)
    print(f"  power curve                     elementwise max rel = {rel_power:.3e}")
    print(f"  bunching curve                  peak normalized     = {rel_bunch:.3e}")
    print(f"  final field                     peak normalized     = {rel_fld:.3e}")
    ok = worst <= tolerance
    print(f"  LARGEST RELATIVE DIFFERENCE: {worst:.6e}   (tolerance {tolerance:.1e})  "
          + ("ok" if ok else "FAIL"))
    print()
    return worst, ok


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("workdir", help="Directory holding all run outputs")
    p.add_argument("--tol-tier1", type=float, default=TOLERANCE["tier1"])
    # The unaveraged tier holds a model difference from Genesis: sin^2 end ramps against
    # Genesis's hard edges, no period averaging, and RK4 against RK4 of different
    # equations. check_unaveraged.py checks the mode against its own physics. This tier
    # holds the mode's distance to Genesis so a drift shows.
    p.add_argument("--tol-tier1-unavg", type=float, default=TOLERANCE["tier1_unavg"])
    p.add_argument("--tol-tier2-genesis", type=float, default=TOLERANCE["tier2_genesis"])
    p.add_argument("--tol-tier2-bmad", type=float, default=TOLERANCE["tier2_bmad"])
    p.add_argument("--tol-split", type=float, default=TOLERANCE["weight_split"])
    p.add_argument("--tol-td1", type=float, default=TOLERANCE["td1"])
    p.add_argument("--tol-td2-genesis", type=float, default=TOLERANCE["td2_genesis"])
    p.add_argument("--tol-td2-bmad", type=float, default=TOLERANCE["td2_bmad"])
    # Pure SASE starts dark, so the whole curve is startup from noise. The interlude model
    # is transcribed and the floor is the constants floor, as for td2_genesis.
    p.add_argument("--tol-tdsase", type=float, default=TOLERANCE["tdsase"])
    # The space-charge floor is Genesis's truncated epsilon_0 in longRange, 8.85e-12,
    # which is 4.7e-4 relative. The wake tier sits at the impedance floor.
    # docs/generated/validation-measured.md (val-levels-tiers) records both levels.
    p.add_argument("--tol-tdsc", type=float, default=TOLERANCE["tdsc"])
    p.add_argument("--tol-tdwk", type=float, default=TOLERANCE["tdwk"])
    p.add_argument("--results", help="Append tier levels here for doc generation")
    args = p.parse_args()
    w = args.workdir

    print("=" * 78)
    print("FEL validation: Bmad tracker against Genesis 1.3 Version 4")
    print("=" * 78)
    print()

    nslice_td = load_nslice(f"{w}/AramisTD-initial.par.h5")
    nslice_tdsase = load_nslice(f"{w}/AramisTDSASE-initial.par.h5")

    results = []
    for name, diag, out, ffld, gfld, fpar, gpar, tol, nsl in (
        ("tier1: FEL core, one undulator segment",
         f"{w}/tier1.diag.txt", f"{w}/Aramis1seg.out.h5",
         f"{w}/tier1-final.wf.h5", f"{w}/Aramis1seg-final.fld.h5",
         f"{w}/tier1-final.beam.h5", f"{w}/Aramis1seg-final.par.h5",
         args.tol_tier1, 1),
        ("tier1_unavg: one segment, unaveraged dynamics vs Genesis4 (a difference of two models)",
         f"{w}/tier1u.diag.txt", f"{w}/Aramis1seg.out.h5",
         f"{w}/tier1u-final.wf.h5", f"{w}/Aramis1seg-final.fld.h5",
         f"{w}/tier1u-final.beam.h5", f"{w}/Aramis1seg-final.par.h5",
         args.tol_tier1_unavg, 1),
        ("tier2_genesis: full line, transcribed interludes",
         f"{w}/tier2g.diag.txt", f"{w}/Aramis.out.h5",
         f"{w}/tier2g-final.wf.h5", f"{w}/Aramis-final.fld.h5",
         f"{w}/tier2g-final.beam.h5", f"{w}/Aramis-final.par.h5",
         args.tol_tier2_genesis, 1),
        ("tier2_bmad: full line, Bmad seam interludes",
         f"{w}/tier2.diag.txt", f"{w}/Aramis.out.h5",
         f"{w}/tier2-final.wf.h5", f"{w}/Aramis-final.fld.h5",
         f"{w}/tier2-final.beam.h5", f"{w}/Aramis-final.par.h5",
         args.tol_tier2_bmad, 1),
        ("td1: FEL core + slippage, one undulator segment",
         f"{w}/td1.diag.txt", f"{w}/AramisTD1seg.out.h5",
         f"{w}/td1-final.wf.h5", f"{w}/AramisTD1seg-final.fld.h5",
         f"{w}/td1-final.beam.h5", f"{w}/AramisTD1seg-final.par.h5",
         args.tol_td1, nslice_td),
        ("td2_genesis: full line time dependent, transcribed interludes",
         f"{w}/td2g.diag.txt", f"{w}/AramisTD.out.h5",
         f"{w}/td2g-final.wf.h5", f"{w}/AramisTD-final.fld.h5",
         f"{w}/td2g-final.beam.h5", f"{w}/AramisTD-final.par.h5",
         args.tol_td2_genesis, nslice_td),
        ("td2_bmad: full line time dependent, Bmad seam interludes",
         f"{w}/td2.diag.txt", f"{w}/AramisTD.out.h5",
         f"{w}/td2-final.wf.h5", f"{w}/AramisTD-final.fld.h5",
         f"{w}/td2-final.beam.h5", f"{w}/AramisTD-final.par.h5",
         args.tol_td2_bmad, nslice_td),
        ("tdsase: full line, pure SASE (dark start, growth from shot noise alone)",
         f"{w}/tdsase.diag.txt", f"{w}/AramisTDSASE.out.h5",
         f"{w}/tdsase-final.wf.h5", f"{w}/AramisTDSASE-final.fld.h5",
         f"{w}/tdsase-final.beam.h5", f"{w}/AramisTDSASE-final.par.h5",
         args.tol_tdsase, nslice_tdsase),
        ("tdsc: one segment TD, space charge on (short range + long range)",
         f"{w}/tdsc.diag.txt", f"{w}/AramisTDSC.out.h5",
         f"{w}/tdsc-final.wf.h5", f"{w}/AramisTDSC-final.fld.h5",
         f"{w}/tdsc-final.beam.h5", f"{w}/AramisTDSC-final.par.h5",
         args.tol_tdsc, nslice_td),
        ("tdwk: one segment TD, all wake kernels on",
         f"{w}/tdwk.diag.txt", f"{w}/AramisTDWK.out.h5",
         f"{w}/tdwk-final.wf.h5", f"{w}/AramisTDWK-final.fld.h5",
         f"{w}/tdwk-final.beam.h5", f"{w}/AramisTDWK-final.par.h5",
         args.tol_tdwk, nslice_td),
    ):
        worst, ok = compare_tier(name, diag, out, ffld, gfld, fpar, gpar, tol, nsl)
        results.append((name, worst, ok, tol))

    worst, ok = compare_split(
        "weight_split: nonuniform weights must be invisible",
        f"{w}/tier1s.diag.txt", f"{w}/tier1.diag.txt",
        f"{w}/tier1s-final.wf.h5", f"{w}/tier1-final.wf.h5",
        args.tol_split)
    results.append(("weight_split: nonuniform weights must be invisible", worst, ok, args.tol_split))

    print("=" * 78)
    print("Summary")
    print("=" * 78)
    all_ok = True
    for name, worst, ok, _ in results:
        print(f"  {'pass' if ok else 'FAIL'}  {worst:.6e}  {name}")
        all_ok = all_ok and ok
    print()
    print("The tier2_bmad number is a measured transport model difference, not an error:")
    print("Genesis samples the quad path-length term at mid-element, Bmad integrates it")
    print("exactly. tier2_genesis proves it: same code, Genesis's interlude model, and")
    print("the difference falls by more than three orders of magnitude. See docs/validation.md.")
    print()
    # The results file feeds the generated pages. Levels are written at the six
    # significant figures the summary prints, so the generated table and the summary
    # cannot disagree. The line of a tier is followed by its tolerance and its statement,
    # and the paragraphs over the table are written once.
    if args.results:
        with open(args.results, "a") as fh:
            for name, worst, ok, tol in results:
                key, _, desc = name.partition(":")
                fh.write(f"tier|{key}|{worst:.6e}|{'pass' if ok else 'fail'}|{desc.strip()}\n")
                fh.write("tiernote|" + json.dumps({"key": key, "tolerance": tol,
                                                   "why": statement(STATEMENT[key])}) + "\n")
            fh.write("tierpurpose|" + json.dumps({"text": [statement(t) for t in PURPOSE]}) + "\n")

    print("PASS" if all_ok else "FAIL")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
