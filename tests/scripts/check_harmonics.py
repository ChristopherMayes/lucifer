#!/usr/bin/env python3
"""
Checks of the harmonic field set and the openPMD wavefront (manual
sec-field-set):

  1. openPMD round trip. A run's field dump must carry every required attribute of
     the standard. The names and values are checked here against the text of the
     standard, independently of the Fortran writer. The complex values must agree
     with the converter's Genesis view of the same field. The Fortran reader must
     reproduce the dump exactly: re-importing the .wf.h5 and re-dumping it must be
     dataset-identical to the file that was read. The Python Wavefront class reads
     the converted Genesis file through its own path and must agree on the field
     energy. The class reads the harmonic .wf.h5 to the same complex values and
     round-trips its own writer exactly. What its writer produces must come back
     through the Fortran reader unchanged.
  2. Harmonic tier against Genesis4. A planar steady-state segment has the
     Benchmark1-SASE gamma, wavelength and rms aw. The segment is planar so that fc(3)
     is nonzero. Both codes track the same Genesis-written starting state with a
     dark third-harmonic field, and the fundamental and third-harmonic power curves
     compare per record.
  3. Deposit closed form. The bunched exit beam of a hard-seeded buncher restarts dark
     for one step and radiates P_h proportional to (fc(h) |b_h|)^2. The ratio P3/P1 is
     checked against the Bessel closed form with b_h taken directly from the dumped
     particles. There is no gain and no diffraction to speak of, so this pins the
     normalization of the harmonic deposit independently of Genesis.
  4. Thread identity. 1 and 8 threads are byte-identical on a time-dependent
     harmonic run: the diag byte-equal and the harmonic dumps dataset-equal. The same
     run's header states each member's bank bytes, held to the pulse files it kept
     (bank_bytes.py).
  5. Refusals. Harmonics not anchored on the fundamental. Harmonic fields with an
     unaveraged element. Harmonic fields with two live polarizations. An openPMD
     import declaring the frequency domain. A harmonic import whose photonEnergy
     matches no field of the run. A Genesis-format harmonic import, which carries no
     photon energy to match on.

Run by the validation suite. Exits nonzero on failure. Needs the genesis4 binary
(--genesis) for section 2, and openPMD-beamphysics installed in this interpreter's
environment for the openPMD checks of section 1.
"""

from __future__ import annotations

import os
import argparse
import pathlib
import shutil
import subprocess
import sys

import h5py
import numpy as np

import lucifer.beam as beamio
import bank_bytes
import convert_genesis
import fieldio
from checkrec import group, purpose, record
from lucifer.stats import read_stats
from lucifer.flat import to_toml as to_groups
from scipy.special import jv

FAILED = False

MU0_C = 1.25663706127e-6 * 2.99792458e8      # Bmad's mu_0_vac (2018 CODATA), not 4pi e-7.
H_PLANCK_EVS = 4.135667696e-15
E_CHARGE = 1.602176634e-19
C_LIGHT = 2.99792458e8

# Each comment gives the level the check reads. docs/validation.md
# (val-harmonic-fields-and-the) records the levels.
TOL_RT_FORMATS = 1e-13       # Double rounding of the dfl, with Bmad's own mu_0, is 4e-16.
TOL_PY_ENERGY = 1e-9         # Python class energy through its Genesis path is 1.2e-12.
TOL_TIER_P1 = 1e-6           # Fundamental power against Genesis, planar, steady state: 1.2e-7.
TOL_TIER_P3 = 1e-3           # Third-harmonic power against Genesis, dark growth: 2.2e-4.
TOL_DEPOSIT = 1e-12          # One-step P3/P1 against the exact deposit sum is 3.3e-16.

# The paragraphs and the statements that the page of levels prints for this section.

PURPOSE = (
    "The section checks the harmonic members of the field set ([](#sec-field-set)) and the openPMD "
    "file of a radiation field ([](#sec-openpmd)). The runs are of a planar undulator with the "
    "energy, the wavelength of 0.1 nm and the rms undulator parameter of the Benchmark1-SASE line, "
    "in which the coupling of the third harmonic does not vanish, and their field set is "
    "`field.harmonics = [1, 3]`. Genesis4 is run once, in a steady state with a seed of 5 kW and a "
    "third harmonic that begins at zero. Its initial dumps of the beam and of the field, which "
    "`tests/scripts/convert_genesis.py` converts to openPMD, are the start of the runs of Lucifer "
    "that are compared with it. The other rows are identities of the files and of the deposit, and "
    "refusals. The script is `tests/scripts/check_harmonics.py`.")

G_TIER = (
    "Genesis4 tracks a steady state through a planar undulator of 264 periods of 15 mm, in steps of "
    "three periods and on a grid of 256 points, with a seed of 5 kW at the fundamental and a third "
    "harmonic that begins at zero. Lucifer reads the initial dumps of that run and tracks the same "
    "particles and the same fields, with `run.transport_model = \"genesis\"` and without the source "
    "filter. The powers of the two members of the field set are compared at each record.")
Z_GRIDS = (
    "The positions of the records of the two codes, `Lattice/zplot` of Genesis4 and the positions "
    "of the stats file of Lucifer, must agree over the records that both runs have, within the "
    "tolerances of `numpy.allclose`, which are 1 nm and a relative $10^{-5}$. The script stops "
    "where they do not, since the two rows that follow compare the powers record by record.")
TIER_P1 = (
    "The value is the largest difference, over the records, between the power of the fundamental "
    "in Lucifer and in Genesis4, relative to the largest power of the fundamental in the run of "
    "Genesis4. Both codes begin from the same particles and the same field, and Lucifer keeps the "
    "expression of Genesis4 for the rate of the phase ([](#val-phase-rate)), so that the row "
    "compares the transcription with its source.")
TIER_P3 = (
    "The value is the largest difference between the power of the third harmonic in Lucifer and in "
    "Genesis4, over the records after the first eighth of the run, relative to the largest power "
    "of the third harmonic in the run of Genesis4. The first records are omitted because a field "
    "that begins at zero is there at the level of rounding. The bunching of the quiet beamlets of "
    "8 particles cancels at the third harmonic, and [](#val-phase-rate) records that the harmonic "
    "of this run is radiated by the rounding of the phase under the expression of Genesis4 for "
    "its rate, which Lucifer keeps here.")

G_FILE = (
    "A second run of the same input writes its final fields, the fundamental in "
    "`h3both-final.wf.h5` and the third harmonic in `h3both-final-h3.wf.h5`. The script reads each "
    "file with h5py and compares its attributes with the text of the `Wavefront` extension of "
    "openPMD ([](#sec-openpmd)), independently of the routine that writes them. It then compares "
    "the complex values of the file with those of a copy that openPMD-beamphysics converts to the "
    "layout of Genesis4. Each row is recorded once for each of the two files.")
A_ROOT = (
    "The named attribute of the root of the file must have the value that openPMD and its "
    "extension prescribe: `openPMD` is `2.0.0`, `openPMDextension` is `Wavefront`, `basePath` and "
    "`iterationFormat` are `/data/%T/`, `meshesPath` is `meshes/` and `iterationEncoding` is "
    "`groupBased`.")
A_MESH = (
    "The named attribute of the mesh record `electricField` must have the value with which a field "
    "is written: `geometry` is `cartesian`, `temporalDomain` is `time` and `spatialDomain` is `r`.")
A_PRESENT = (
    "The mesh record `electricField` must have the named attribute, which the extension requires. "
    "The row tests the presence of the attribute and not its value.")
A_AXES = (
    "The attribute `axisLabels` of the mesh record must be `z`, `y`, `x`, which is the order in "
    "which the axes are stored.")
A_UNIT_DIMENSION = (
    "The attribute `unitDimension` of the mesh record must be $(1, 1, -3, -1, 0, 0, 0)$, the "
    "exponents of the seven base dimensions of openPMD for a field in V/m.")
A_PHOTON = (
    "The value is the difference, in metres, between the wavelength $hc/E$ that follows from the "
    "attribute `photonEnergy` and the wavelength of the member, which is 0.1 nm for the "
    "fundamental and a third of it for the third harmonic. The bound is $10^{-6}$ of that "
    "wavelength, which is also the relative tolerance with which `fel_import_harmonic_field` "
    "assigns a file to a member by its photon energy.")
A_UNIT_SI = (
    "The component `x` of the mesh record must have the attribute `unitSI` with the value 1, "
    "since the field is stored in V/m.")
CONVERTER = (
    "The value is the largest modulus of the difference between two readings of the first slice "
    "of the file, relative to the largest modulus of the field. The first reading is the complex "
    "component `x` as h5py returns it. The second is the copy of the file that "
    "`tests/scripts/convert_genesis.py` writes in the layout of Genesis4 through "
    "openPMD-beamphysics, converted from the units of Genesis4 to V/m with the vacuum "
    "permeability of Bmad. The two readings differ by the rounding of the two conversions of "
    "units in double precision, which the bound of $10^{-13}$ admits.")

G_READERS = (
    "The files of the second run are read and written again by the two implementations of the "
    "format, the routines of Lucifer and the class `Wavefront` of openPMD-beamphysics. A run of "
    "Lucifer with `run.load_only` and `run.write_initial` reads a field and writes it again "
    "without tracking. Each row requires that the field return unchanged, or to rounding where a "
    "conversion of units intervenes.")
READ_BACK = (
    "The value is 0 where every component of the field that Lucifer writes after it has read "
    "`h3both-final.wf.h5`, the fundamental of the second run, is equal value for value to the "
    "component of that file, and 1 otherwise. The bound of 0.5 admits the equality alone.")
PY_ENERGY = (
    "The value is the relative difference between two evaluations of the energy of the "
    "fundamental at the exit. The first is the attribute `energy` of the class `Wavefront`, which "
    "reads the copy of the file in the layout of Genesis4 by its method `from_genesis4`. The "
    "second is $\\sum|E|^2\\,\\Delta x^2/2Z_0$ of the same copy, which the script converts to V/m "
    "with the vacuum permeability of Bmad, multiplied by $\\lambda/c$, the duration of the one "
    "slice of a steady state.")
PY_READER = (
    "The value is the largest modulus of the difference between the component `Ex` that the class "
    "`Wavefront` reads from the openPMD file of the third harmonic and the field of the copy of "
    "that file in the layout of Genesis4, relative to the largest modulus of the field. The class "
    "has the transverse axes in the order $(x, y)$ and the file stores them in the order "
    "$(y, x)$, so that the row tests the order of the axes in the reader of the class. The copy "
    "was written by the same class, and the bound is that of the comparison of the copy with the "
    "file.")
PY_ROUND_TRIP = (
    "The value is 0 where the third harmonic, written by the method `write_openpmd` of the class "
    "and read again by `from_openpmd`, has the same component `Ex` value for value, no component "
    "`Ey` and the same wavelength, and 1 otherwise. The bound of 0.5 admits the equality alone.")
PY_TO_FORTRAN = (
    "The value is 0 where the field that Lucifer writes, after it has read the fundamental as the "
    "class `Wavefront` wrote it again, is equal value for value to the field of the original "
    "file, and 1 otherwise. The class writes the third harmonic again as well, and that file is "
    "not read by this run. The bound of 0.5 admits the equality alone.")

G_DEPOSIT = (
    "A steady-state run with a seed of 1 GW bunches a beam of 3000 A over 1.98 m of the undulator, "
    "so that its bunching at the third harmonic is far above rounding. The final field of that "
    "run is set to zero, and a further run tracks the bunched beam for one integration step of "
    "three periods from that field. The ratio of the powers of the two members at the end of the "
    "step is compared with the sum of the deposit, which the script evaluates from the particles. "
    "The factors common to the two members cancel in the ratio.")
DEPOSIT = (
    "The value is the relative difference between the ratio $P_3/P_1$ of the powers of the two "
    "members after one integration step from a field of zero and the same ratio computed from "
    "the particles of the final dump of that run. The script scatters "
    "$(\\sin h\\theta + i\\cos h\\theta)\\sqrt{1 + k_u^2 y^2}/\\gamma$ of each particle onto the "
    "grid with bilinear weights and multiplies the sum of the squared moduli by $|f_c(h)|^2$ of "
    "the closed form of a planar undulator. A field of zero remains zero under diffraction, so "
    "that the field after the step is the deposit alone and the difference is rounding, which the "
    "bound of $10^{-12}$ admits.")

G_TD = (
    "A time-dependent run of 8 slices of one wavelength, with the first-order shot noise, a seed "
    "of 10 kW and the members 1 and 3, is made with one thread and with 8 threads. A step of "
    "three periods slips the field by three slices, which `run.step_slip_max` refuses for a beam "
    "with noise, and the key is set to 0 because the rows are identities and not levels. The "
    "seed fills the window, so that light leaves it and each member keeps a pulse file.")
THREADS = (
    "The value is 0 where the diagnostic files of the runs with one thread and with 8 threads are "
    "identical byte for byte and their final dumps of the third harmonic are equal value for "
    "value, and 1 otherwise. The final dumps of the fundamental are not compared. The bound of "
    "0.5 admits the identity alone.")
BANK = (
    "The value is the relative difference between the bytes of the pulse file of the member that "
    "the run with 8 threads states in its stats file before it tracks, `setup/bank_bytes_h<h>`, "
    "and the size of that file on disk. The stated number counts the planes of the field, at 16 "
    "bytes for each point of the grid, and the rows of the group `lucifer/pulse`. The headers and "
    "the chunk index of HDF5, which amount to tens of kilobytes, are not counted, and the bound of "
    "$10^{-2}$ admits them.")
BANK_ABSENT = (
    "The row is recorded in place of the comparison of the bytes where the stats file states no "
    "bank for the member, the member has no pulse file, or the run has kept an escaped file. Its "
    "value of 1 exceeds the bound, so that the row fails.")

G_REFUSE = (
    "Each row is a run that must end with a nonzero exit status and with the named words in its "
    "output. The runs are the time-dependent run of the part before with one change, or an "
    "import of a beam and of a field as in the comparison with Genesis4, with changed field "
    "files.")
R_ANCHOR = (
    "A run with `field.harmonics = [3]` must be refused with the words `HARMONICS(1) MUST BE 1`, "
    "since the fundamental defines the ponderomotive phase and is always the first member "
    "([](#sec-field-set)).")
R_UNAVERAGED = (
    "A run with the members 1 and 3 on a lattice whose undulator has `fel_method = unaveraged` "
    "must be refused with the word `UNAVERAGED` in its output, since the unaveraged model has the "
    "envelope of the fundamental alone. The row matches that one word, which other messages of "
    "the program contain as well.")
R_POLARIZATION = (
    "A run with the members 1 and 3 and `field.seed_polarization = \"y\"`, which gives the run two "
    "polarizations, must be refused with the words `TWO LIVE POLARIZATIONS`.")
R_FREQUENCY = (
    "A copy of the fundamental of the second run whose attribute `temporalDomain` is changed to "
    "`frequency` must be refused as `field.file` with the words `ONLY THE time DOMAIN`.")
R_NO_MATCH = (
    "A run with `field.harmonics = [1, 5]` that is given the file of the third harmonic as the "
    "second entry of `field.file` must be refused with the words `MATCHES NO FIELD`, since the "
    "photon energy of the file is that of no member.")
R_GENESIS = (
    "A run with the members 1 and 3 that is given the third harmonic in the layout of Genesis4 as "
    "the second entry of `field.file` must be refused with the words `MUST BE openPMD`, since "
    "that layout has no photon energy by which the file could be assigned to a member.")

GENESIS_INPUT = """&setup
rootname=H3
lattice=planar.lat
beamline=SEGP
lambda0=1e-10
gamma0=11357.82
delz=0.045000
shotnoise=0
nbins = 8
beam_global_stat = true
field_global_stat = true
&end

&field
power=5e3
dgrid=2.000000e-04
ngrid=256
waist_size=30e-6
&end

&field
harm=3
power=0
dgrid=2.000000e-04
ngrid=256
&end

&beam
current=3000
delgam=1.000000
ex=4.000000e-07
ey=4.000000e-07
betax=15
betay=15
&end

&write
field = H3-initial
beam = H3-initial
&end

&track
fft_fieldsolver = true
&end

&write
field = H3-final
beam = H3-final
&end
"""

GENESIS_LAT = "UNDP: UNDULATOR = { lambdau=0.015000, nwig=264, aw=0.84853};\nSEGP: LINE={UNDP};\n"

BMAD_LAT = """no_digested
parameter[geometry] = open
parameter[particle] = electron
parameter[e_tot] = 11357.82 * m_electron

beginning[beta_a] = 15
beginning[beta_b] = 15

UNDP: wiggler, l = {length}, l_period = 0.015, field_calc = planar_model, &
      b_max = sqrt(2) * 0.84853 * (twopi / 0.015) * m_electron / c_light, &
      fel_method = averaged, ds_step = 0.045

SEGP: line = (UNDP)

use, SEGP
"""

# lambda0 and beamlet_size come from this namelist. An openPMD beam file carries the slice
# partition, and not the radiation it was sliced on nor the beamlet size. Both match the
# Genesis input file above, where the imported state comes from.
NML_IMPORT = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  transport_model = "genesis"
  beam.file = "{beam}"
  field.file = "{field}"
  lambda0 = 1e-10
  beamlet_size = 8
  harmonics = 1, 3
  write_diag = T
{extra}&end
"""

# The grids here are powers of two, as everywhere in the validation suite. Until release
# 4.6.16 Genesis propagated the transverse field half a wavenumber out when ngrid was
# even, and this check ran odd grids for it: against 4.6.15 at 64 and 256 the tier's P1
# read 1.4e-3 against its 1e-6 level, where 255 read 5.3e-8. Against 4.6.16 at 256 it
# reads 1.2e-7 and P3 2.2e-4. docs/validation.md (val-the-transverse-grid) has the account.

# The windows below are slices of one wavelength on a segment whose step is three periods,
# so a step slips the field by three slices. run.step_slip_max refuses that for a beam that
# carries noise, since the start-up power is then three times too large. The rows here hold
# identities and not a level, so the key is at 0 and each run is the run that was recorded.

NML_TD = """! flat keys; routed into the input file's tables by lucifer.flat.to_toml
  lattice = "{lat}"
  out_root = "{root}"
  source_filter = F
  transport_model = "genesis"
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
  harmonics = 1, 3
  write_diag = T
  step_slip_max = 0
{extra}&end
"""


def check(name, value, tol, note="", why=None):
    global FAILED
    ok = value <= tol
    print(f"--- {name}: {value:.3e} (check {tol:.0e}) {note} {'ok' if ok else '** FAIL **'}")
    record(name, value, tol, "max", ok, why=why)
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


def fc_planar(aw, h):
    """fel_und_coupling's planar closed form: aw * JJ, JJ = J_{(h-1)/2} - J_{(h+1)/2}
    at xi = (h/2) aw^2/(1+aw^2), sign (-1)^((h-1)/2)."""
    xi = 0.5 * aw * aw / (1 + aw * aw) * h
    h0 = (h - 1) // 2
    return aw * (jv(h0, xi) - jv(h0 + 1, xi)) * (-1) ** h0


def fields_identical(fa, fb):
    """Every field component of two openPMD wavefront files, value for value."""
    ua = fieldio.read_field(fa)
    ub = fieldio.read_field(fb)
    if ua["components"] != ub["components"]:
        return False
    return all(np.array_equal(fieldio.read_field(fa, c)["u"], fieldio.read_field(fb, c)["u"])
               for c in ua["components"])


def bessel_p3_over_p1(beamfile, darkfile, aw=0.84853, lambda_u=0.015, lambda0=1e-10):
    """The one-step dark deposit's P3/P1 predicted from the dumped particles alone: the
    bilinear scatter of (sin h*theta + i cos h*theta) sqrt(faw2)/gamma over the dark
    field's grid, weighted by |fc(h)|^2 from the Bessel closed form. Common factors
    (weights, delz, spacing, mu0 c) cancel in the ratio. Shared with check_device.py,
    which holds the device's deposit to the same identity."""
    sl = beamio.read_slices(beamfile, lambda0, lambda0)[0]
    theta, gam, xp, yp = sl["theta"], sl["gamma"], sl["x"], sl["y"]
    dark = fieldio.read_field(darkfile)
    ng, dgrid = dark["u"].shape[1], dark["dx"]
    ku = 2 * np.pi / lambda_u
    ky = ku * ku                      # Planar natural-focusing split: kx = 0, ky = ku^2.
    gmax = (ng - 1) * dgrid / 2

    def predicted_power(h):
        crs = np.zeros((ng, ng), dtype=complex)
        part = np.sqrt(1 + ky * yp * yp) / gam
        cpart = (np.sin(h * theta) + 1j * np.cos(h * theta)) * part
        wx = (xp + gmax) / dgrid
        wy = (yp + gmax) / dgrid
        ix = np.floor(wx).astype(int); iy = np.floor(wy).astype(int)
        fx = 1 + ix - wx; fy = 1 + iy - wy
        on = (np.abs(xp) < gmax) & (np.abs(yp) < gmax)
        for dx_i, dy_i, wgt in ((0, 0, fx * fy), (1, 0, (1 - fx) * fy),
                                (0, 1, fx * (1 - fy)), (1, 1, (1 - fx) * (1 - fy))):
            np.add.at(crs, (ix[on] + dx_i, iy[on] + dy_i), (wgt * cpart)[on])
        return abs(fc_planar(aw, h)) ** 2 * float((abs(crs) ** 2).sum())

    return predicted_power(3) / predicted_power(1)


def dfl_to_vperm(fname, dx_expected=None):
    """A Genesis field dump's slice 1 as complex V/m, plus its grid spacing."""
    with h5py.File(fname) as h5:
        ng = int(h5["gridpoints"][0])
        ds = float(h5["gridsize"][0])
        fr = h5["slice000001/field-real"][:].reshape(ng, ng)
        fi = h5["slice000001/field-imag"][:].reshape(ng, ng)
    return (fr + 1j * fi) / (ds / np.sqrt(2 * MU0_C)), ds


def power_of(E, dx):
    return float((abs(E) ** 2).sum()) * dx * dx / (2 * MU0_C)


def main():
    global FAILED
    ap = argparse.ArgumentParser()
    ap.add_argument("workdir")
    ap.add_argument("--exe", required=True)
    ap.add_argument("--genesis", required=True)
    args = ap.parse_args()
    wd = pathlib.Path(args.workdir)
    wd.mkdir(parents=True, exist_ok=True)
    exe = pathlib.Path(args.exe).resolve()

    purpose(PURPOSE)

    (wd / "planar.lat").write_text(GENESIS_LAT)
    (wd / "planar.bmad").write_text(BMAD_LAT.format(length="3.96"))
    (wd / "short.bmad").write_text(BMAD_LAT.format(length="0.045"))
    (wd / "mid.bmad").write_text(BMAD_LAT.format(length="1.98"))

    # ------------------------------------------------------------------
    # Section 2 runs first, since its dumps feed sections 1 and 3: the harmonic tier
    # against Genesis.

    with group("tier", "The fundamental and the third harmonic compared with Genesis4", G_TIER):
        print("== harmonic tier vs Genesis4 (planar SS, harm 1 + dark harm 3) ==")
        (wd / "H3.in").write_text(GENESIS_INPUT)
        r = subprocess.run([args.genesis, "H3.in"], cwd=wd, capture_output=True, text=True,
                           env=dict(os.environ, FI_PROVIDER="tcp"))
        if r.returncode != 0:
            print(f"FAIL: genesis exited {r.returncode}:\n{r.stdout[-2000:]}\n{r.stderr[-500:]}")
            sys.exit(1)

        # The tracker reads openPMD only, so Genesis's starting state converts once here and
        # both codes still track the same beam and the same field.
        for src, dst in (("H3-initial.par.h5", "H3-initial.beam.h5"),
                         ("H3-initial.fld.h5", "H3-initial.wf.h5")):
            convert_genesis.to_openpmd(wd / src, wd / dst)

        run(exe, wd, "h3bmad", NML_IMPORT.format(lat="planar.bmad", root="h3bmad",
            beam="H3-initial.beam.h5", field="H3-initial.wf.h5", extra=""))

        with h5py.File(wd / "H3.out.h5") as h5:
            zg = h5["Lattice/zplot"][:]
            p1g = h5["Field/power"][:].ravel()
            p3g = h5["Field3/power"][:].ravel()
        with read_stats(wd / "h3bmad.stats.h5") as st:
            zb = st.s
            p1b = st["field/total/power"][:, 0]
            p3b = st["field/harm3/total/power"][:, 0]

        n = min(len(zg), len(zb))
        z_same = bool(np.allclose(zg[:n], zb[:n], atol=1e-9))
        record("z grids agree between the codes", None, None, "bool", z_same, why=Z_GRIDS)
        if not z_same:
            print("FAIL: z grids disagree between the codes"); sys.exit(1)
        # Relative to the curve maxima. P3 skips the seed-dominated first steps, since the
        # first records of a dark field sit at the numerical floor.
        m1 = float(np.max(np.abs(p1b[:n] - p1g[:n])) / np.max(p1g[:n]))
        lo = n // 8
        m3 = float(np.max(np.abs(p3b[lo:n] - p3g[lo:n])) / np.max(p3g[:n]))
        check("tier P1 vs Genesis (planar SS)", m1, TOL_TIER_P1, why=TIER_P1)
        check("tier P3 vs Genesis (dark start, growth)", m3, TOL_TIER_P3,
              note=f"[P3 exit {p3b[n-1]:.3e} W]", why=TIER_P3)

    # ------------------------------------------------------------------
    # 1. openPMD round trip, on a second run of the tier's input. Its dumps are openPMD, and
    # the converter writes the copies in Genesis's layout.

    with group("wavefront-file", "The attributes and the values of a written file", G_FILE):
        print("== openPMD EXT_Wavefront round trip ==")
        run(exe, wd, "h3both", NML_IMPORT.format(lat="planar.bmad", root="h3both",
            beam="H3-initial.beam.h5", field="H3-initial.wf.h5", extra=""))

        # The Genesis view of each dump, through the converter. The complex comparison below
        # needs this second reading of the same field.
        for fn in ("h3both-final.wf.h5", "h3both-final-h3.wf.h5"):
            convert_genesis.to_openpmd(wd / fn, wd / fn.replace(".wf.h5", ".fld.h5"))

        for fn, lam in (("h3both-final.wf.h5", 1e-10), ("h3both-final-h3.wf.h5", 1e-10 / 3)):
            with h5py.File(wd / fn) as f:
                for a, want in (("openPMD", b"2.0.0"), ("openPMDextension", b"Wavefront"),
                                ("basePath", b"/data/%T/"), ("meshesPath", b"meshes/"),
                                ("iterationEncoding", b"groupBased"),
                                ("iterationFormat", b"/data/%T/")):
                    bad = f.attrs[a] != want
                    record(f"{fn} root attribute {a}", None, None, "bool", not bad, why=A_ROOT)
                    if bad:
                        print(f"FAIL: {fn} root attribute {a} = {f.attrs[a]!r}, want {want!r}")
                        FAILED = True
                m = f["data/1/meshes/electricField"]
                need = {"geometry": b"cartesian", "temporalDomain": b"time", "spatialDomain": b"r"}
                for a, want in need.items():
                    bad = m.attrs[a] != want
                    record(f"{fn} mesh attribute {a}", None, None, "bool", not bad, why=A_MESH)
                    if bad:
                        print(f"FAIL: {fn} mesh attribute {a} = {m.attrs[a]!r}, want {want!r}")
                        FAILED = True
                for a in ("axisLabels", "gridSpacing", "gridGlobalOffset", "gridUnitSI",
                          "gridUnitDimension", "unitDimension", "timeOffset", "photonEnergy",
                          "zCoordinate"):
                    bad = a not in m.attrs
                    record(f"{fn} required mesh attribute {a} present", None, None, "bool", not bad,
                           why=A_PRESENT)
                    if bad:
                        print(f"FAIL: {fn} required mesh attribute {a} MISSING")
                        FAILED = True
                bad = list(m.attrs["axisLabels"]) != [b"z", b"y", b"x"]
                record(f"{fn} axisLabels", None, None, "bool", not bad, why=A_AXES)
                if bad:
                    print(f"FAIL: {fn} axisLabels {m.attrs['axisLabels']}"); FAILED = True
                bad = list(m.attrs["unitDimension"]) != [1., 1., -3., -1., 0., 0., 0.]
                record(f"{fn} unitDimension", None, None, "bool", not bad, why=A_UNIT_DIMENSION)
                if bad:
                    print(f"FAIL: {fn} unitDimension is not the V/m exponents"); FAILED = True
                lam_file = H_PLANCK_EVS * C_LIGHT * E_CHARGE / float(m.attrs["photonEnergy"][0])
                d_lam = abs(lam_file - lam)
                bad = d_lam > 1e-6 * lam
                record(f"{fn} photonEnergy wavelength", d_lam, 1e-6 * lam, "max", not bad,
                       why=A_PHOTON)
                if bad:
                    print(f"FAIL: {fn} photonEnergy wavelength {lam_file} vs {lam}"); FAILED = True
                bad = "unitSI" not in m["x"].attrs or abs(float(m["x"].attrs["unitSI"][0]) - 1) > 0
                record(f"{fn} component unitSI", None, None, "bool", not bad, why=A_UNIT_SI)
                if bad:
                    print(f"FAIL: {fn} component unitSI missing or not 1"); FAILED = True
                E_pmd = m["x"][0]                      # native complex128, slice 1 (y, x)

            E_gen, dsp = dfl_to_vperm(wd / fn.replace(".wf.h5", ".fld.h5"))
            d = float(np.max(np.abs(E_gen - E_pmd)) / np.max(np.abs(E_gen)))
            check(f"the converter's Genesis view agrees complex-wise ({fn})", d, TOL_RT_FORMATS,
                  why=CONVERTER)

    with group("readers", "The readers and the writers of the file", G_READERS):
        # Fortran read-back: import the .wf.h5, and write_initial with load_only re-dumps it.
        # The field datasets must be identical to the file that was read.

        run(exe, wd, "h3rt", NML_IMPORT.format(lat="planar.bmad", root="h3rt",
            beam="h3both-final.beam.h5", field="h3both-final.wf.h5",
            extra="  write_initial = T\n  load_only = T\n"))
        check("Fortran openPMD read-back, re-dump dataset-identical",
              0.0 if fields_identical(wd / "h3rt-initial.wf.h5", wd / "h3both-final.wf.h5") else 1.0,
              0.5, why=READ_BACK)

        # The Python Wavefront class, through its own Genesis path, must agree on the energy.

        convert_genesis._beamphysics()
        from beamphysics.wavefront import Wavefront
        wf_py = Wavefront.from_genesis4(str(wd / "h3both-final.fld.h5"))
        E_gen, dsp = dfl_to_vperm(wd / "h3both-final.fld.h5")
        u_here = power_of(E_gen, dsp) * 1e-10 / C_LIGHT   # SS: dz = wavelength
        d = abs(wf_py.energy - u_here) / u_here
        check("Python Wavefront class energy (its Genesis path)", d, TOL_PY_ENERGY, why=PY_ENERGY)

        # The Python class's own openPMD path, from openPMD-beamphysics. Its reader must
        # recover the Genesis dump's complex values from the harmonic .wf.h5 through its own
        # axis handling. Its writer must round-trip through its reader exactly. The Fortran
        # reader must accept what it writes.

        wf_h = Wavefront.from_openpmd(wd / "h3both-final-h3.wf.h5")
        E_gen, dsp = dfl_to_vperm(wd / "h3both-final-h3.fld.h5")
        d = float(np.max(np.abs(wf_h.Ex[:, :, 0].T - E_gen)) / np.max(np.abs(E_gen)))
        check("Python openPMD reader (vs Genesis dump)", d, TOL_RT_FORMATS, why=PY_READER)
        wf_h.write_openpmd(wd / "pyrt.wf.h5")
        wf_rt = Wavefront.from_openpmd(wd / "pyrt.wf.h5")
        ok = (np.array_equal(wf_h.Ex, wf_rt.Ex) and wf_rt.Ey is None
              and wf_h.wavelength == wf_rt.wavelength)
        check("Python openPMD write/read round trip exact", 0.0 if ok else 1.0, 0.5,
              why=PY_ROUND_TRIP)

        # Python writer to Fortran reader. Both fields of the run are rewritten through the
        # Python class. The rewritten fundamental is imported with the run's beam and
        # re-dumped as openPMD. It must come back dataset-identical to the run's own dump.

        for src, dst in (("h3both-final.wf.h5", "pyw-final.wf.h5"),
                         ("h3both-final-h3.wf.h5", "pyw-final-h3.wf.h5")):
            Wavefront.from_openpmd(wd / src).write_openpmd(wd / dst)
        run(exe, wd, "pywrt", NML_IMPORT.format(lat="planar.bmad", root="pywrt",
            beam="h3both-final.beam.h5", field="pyw-final.wf.h5",
            extra="  write_initial = T\n  load_only = T\n"))
        u_py = fieldio.read_field(wd / "pywrt-initial.wf.h5")["u"]
        u_f = fieldio.read_field(wd / "h3both-final.wf.h5")["u"]
        check("Fortran reads the Python writer's file, re-dump identical",
              0.0 if np.array_equal(u_py, u_f) else 1.0, 0.5, why=PY_TO_FORTRAN)

    # ------------------------------------------------------------------
    # 3. Deposit closed form: dark two-step restart from the bunched exit beam.

    with group("deposit", "The deposit of one step compared with its sum", G_DEPOSIT):
        print("== harmonic deposit vs the Bessel closed form ==")

        # A hard-seeded buncher, run by Lucifer alone. 1 GW over about 2 m drives the
        # pendulum nonlinear, so b3 is well above the noise. The tier's 4 m from 5 kW leaves
        # b1 near 1e-3 and b3 in the noise.

        buncher = NML_TD.format(lat="mid.bmad", root="h3bunch", extra="")
        buncher = buncher.replace('  beam.z_distribution = "GRID"\n', "")
        buncher = buncher.replace("  beam.z_min = -4e-10\n", "")
        buncher = buncher.replace("  beam.z_max = 4e-10\n", "")
        buncher = buncher.replace("  window_length = 8e-10\n", "")
        buncher = buncher.replace("  n_wavelength = 1\n", "")
        buncher = buncher.replace("  shot_noise = T\n", "")
        buncher = buncher.replace("beam.n_particle = 2048", "beam.n_particle = 8192")
        buncher = buncher.replace("beam.bunch_charge = 8.0e-15", "beam.current = 3000")
        buncher = buncher.replace("seed_power = 1e4", "seed_power = 1e9")
        buncher = buncher.replace("grid_n_pts = 64", "grid_n_pts = 128")
        run(exe, wd, "h3bunch", buncher)

        shutil.copy(wd / "h3bunch-final.wf.h5", wd / "dark.wf.h5")
        with h5py.File(wd / "dark.wf.h5", "r+") as h5:
            h5[fieldio.MESH_PATH + "/x"][...] = 0.0

        # One step from a dark start. The field at exit is exactly twice the source deposit
        # of the post-advance particles, since a zero field diffracts to zero before the add.
        # A one-step run's final particle dump is exactly the state the deposit read. So the
        # exit powers follow from the dump by the deposit sum itself, with the Bessel fc(h)
        # and the harmonic phase h*theta and no approximation of the evolution.

        run(exe, wd, "h3dep", NML_IMPORT.format(lat="short.bmad", root="h3dep",
            beam="h3bunch-final.beam.h5", field="dark.wf.h5", extra=""))

        expect = bessel_p3_over_p1(wd / "h3dep-final.beam.h5", wd / "dark.wf.h5")
        with read_stats(wd / "h3dep.stats.h5") as st:
            p1 = float(st["field/total/power"][-1, 0])
            p3 = float(st["field/harm3/total/power"][-1, 0])
        d = abs(p3 / p1 / expect - 1)
        check("one-step deposit P3/P1 vs the Bessel fc + h*theta sum", d, TOL_DEPOSIT,
              note=f"[P3/P1 {p3/p1:.4e}]", why=DEPOSIT)

    # ------------------------------------------------------------------
    # 4. Thread identity on a TD harmonic run.

    with group("time-dependent", "A time-dependent run with a harmonic", G_TD):
        print("== thread identity (TD, harmonics 1+3) ==")
        run(exe, wd, "h3t1", NML_TD.format(lat="planar.bmad", root="h3t1", extra=""), threads="1")
        r_t8 = run(exe, wd, "h3t8", NML_TD.format(lat="planar.bmad", root="h3t8", extra=""), threads="8")
        same = (wd / "h3t1.diag.txt").read_bytes() == (wd / "h3t8.diag.txt").read_bytes()
        same = same and fields_identical(wd / "h3t1-final-h3.wf.h5", wd / "h3t8-final-h3.wf.h5")
        check("1 vs 8 threads byte/dataset-identical", 0.0 if same else 1.0, 0.5, why=THREADS)

        # The header states each member's bank before the run tracks. The seed fills the
        # window, so light leaves it, and the run keeps one pulse file a member and no
        # escaped file.
        n_rot, members = bank_bytes.stated(wd / "h3t8.stats.h5")
        for h in (1, 3):
            pulse_b, esc_b = bank_bytes.kept(wd, "h3t8", h)
            if h in members and pulse_b > 0 and esc_b == 0:
                check(f"bank bytes: h{h}'s stated pulse file vs on disk, rel",
                      abs(members[h][0] / pulse_b - 1), bank_bytes.TOLERANCE,
                      note=f"[{n_rot} slices, {members[h][0]:.4e} stated, {pulse_b} on disk]", why=BANK)
            else:
                check(f"bank bytes: h{h} states its bank and keeps its pulse alone (0 = yes)", 1.0, 0.5,
                      note=f"[stated {sorted(members)}, pulse {pulse_b}, escaped {esc_b} bytes]",
                      why=BANK_ABSENT)

    # ------------------------------------------------------------------
    # 5. Refusals.

    with group("refusals", "The combinations that are refused", G_REFUSE):
        print("== refusals ==")
        base = NML_TD.format(lat="planar.bmad", root="rf", extra="{extra}")

        ok = refuse(exe, wd, "rf_anchor",
                    base.replace("harmonics = 1, 3", "harmonics = 3").format(extra=""),
                    "HARMONICS(1) MUST BE 1")
        print(f"--- refusal harmonics without the fundamental: {'ok' if ok else '** FAIL **'}")
        record("refusal harmonics without the fundamental", None, None, "bool", ok, why=R_ANCHOR)
        FAILED = FAILED or not ok

        (wd / "planar_uv.bmad").write_text("call, file = planar.bmad\n"
                                           "wiggler::*[FEL_METHOD] = unaveraged\n")
        ok = refuse(exe, wd, "rf_unavg",
                    NML_TD.format(lat="planar_uv.bmad", root="rf_unavg", extra=""),
                    "UNAVERAGED")
        print(f"--- refusal harmonics + unaveraged element: {'ok' if ok else '** FAIL **'}")
        record("refusal harmonics + unaveraged element", None, None, "bool", ok, why=R_UNAVERAGED)
        FAILED = FAILED or not ok

        ok = refuse(exe, wd, "rf_pol",
                    NML_TD.format(lat="planar.bmad", root="rf_pol",
                                  extra="  seed_polarization = 'y'\n"),
                    "TWO LIVE POLARIZATIONS")
        print(f"--- refusal harmonics + two polarizations: {'ok' if ok else '** FAIL **'}")
        record("refusal harmonics + two polarizations", None, None, "bool", ok, why=R_POLARIZATION)
        FAILED = FAILED or not ok

        shutil.copy(wd / "h3both-final.wf.h5", wd / "freq.wf.h5")
        with h5py.File(wd / "freq.wf.h5", "r+") as h5:
            m = h5["data/1/meshes/electricField"]
            del m.attrs["temporalDomain"]
            m.attrs["temporalDomain"] = np.bytes_("frequency")
        ok = refuse(exe, wd, "rf_freq", NML_IMPORT.format(lat="planar.bmad", root="rf_freq",
                    beam="h3both-final.beam.h5", field="freq.wf.h5", extra=""),
                    "ONLY THE time DOMAIN")
        print(f"--- refusal frequency-domain openPMD import: {'ok' if ok else '** FAIL **'}")
        record("refusal frequency-domain openPMD import", None, None, "bool", ok, why=R_FREQUENCY)
        FAILED = FAILED or not ok

        nomatch = NML_IMPORT.format(lat="planar.bmad", root="rf_match",
                                    beam="h3both-final.beam.h5", field="H3-initial.wf.h5", extra="")
        nomatch = nomatch.replace("harmonics = 1, 3", "harmonics = 1, 5")
        nomatch = nomatch.replace('field.file = "H3-initial.wf.h5"',
                                  'field.file = "H3-initial.wf.h5", "h3both-final-h3.wf.h5"')
        ok = refuse(exe, wd, "rf_match", nomatch, "MATCHES NO FIELD")
        print(f"--- refusal harmonic import matching no field: {'ok' if ok else '** FAIL **'}")
        record("refusal harmonic import matching no field", None, None, "bool", ok, why=R_NO_MATCH)
        FAILED = FAILED or not ok

        genharm = NML_IMPORT.format(lat="planar.bmad", root="rf_genh",
                                    beam="h3both-final.beam.h5", field="H3-initial.wf.h5", extra="")
        genharm = genharm.replace('field.file = "H3-initial.wf.h5"',
                                  'field.file = "H3-initial.wf.h5", "h3both-final-h3.fld.h5"')
        ok = refuse(exe, wd, "rf_genh", genharm, "MUST BE openPMD")
        print(f"--- refusal Genesis-format harmonic import: {'ok' if ok else '** FAIL **'}")
        record("refusal Genesis-format harmonic import", None, None, "bool", ok, why=R_GENESIS)
        FAILED = FAILED or not ok

    print("checks: " + ("FAIL" if FAILED else "PASS"))
    sys.exit(1 if FAILED else 0)


if __name__ == "__main__":
    main()
