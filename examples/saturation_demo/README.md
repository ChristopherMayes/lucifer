# The saturation demo: one SASE case, three runs, timed on one computer

This example runs the Benchmark1-SASE configuration of Genesis 1.3 Version 4 (Genesis4) to saturation three times: with Genesis4, with the averaged mode of Lucifer and with the unaveraged mode. A reader uses it to compare the exit powers and the run times of the three runs on one computer, each run with the same number of cores.

    ./run.sh

The script requires `genesis4` with its MPI launcher, a build of `lucifer`, and a Python with numpy, h5py and matplotlib. It writes every file to `./output`, and the summary of the run is `output/sat-demo-report.pdf`. The script takes about twenty-five minutes on twelve cores.

The line is [the Aramis line](../README.md#the-aramis-line) in full, 57 m in 6 FODO cells with 12 undulator segments, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, a uniform current of 3.0 kA, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5. The run has no seed, so that the radiation grows from shot noise alone, and its window has 96 slices of 2048 particles.

## What the script does

1. Genesis4 runs `sat-prep.in`. This preparation run does not track and is not timed, and it writes the beam and the field of the start as the dumps `AramisSat-initial.par.h5` and `AramisSat-initial.fld.h5`.
2. `tests/scripts/convert_genesis.py` converts the two dumps to the openPMD files `AramisSat-initial.beam.h5` and `AramisSat-initial.wf.h5`, since Lucifer reads openPMD alone ([the conversion](../../docs/genesis4.md)). The conversion is not timed.
3. Three runs are timed with `/usr/bin/time -p`, so that one external clock measures all of them: Genesis4 with `sat-genesis.in` on one MPI rank for each worker, then `lucifer lucifer-avg.toml` and `lucifer lucifer-unavg.toml`, each on one thread for each worker.
4. `check_agreement.py` sums the power over the slices at the last record of each run. The exit power of the averaged run may differ from that of Genesis4 by at most 0.15 of it, and the logarithm of the ratio of the unaveraged exit power to that of Genesis4 may be at most 1.0 in magnitude. The script ends here where a bound is exceeded.
5. `tests/scripts/report_fel_saturation.py` writes the report.

The number of workers is that of the option `--workers`, and without it the number of performance cores. `./run.sh --show-locations` prints every program and directory that the script would use and ends before any run, and `./run.sh --help` lists the options that name them.

## The files

| file | what it holds |
|---|---|
| `Aramis.lat` | the lattice of Genesis4 |
| `aramis.bmad` | the same line for Bmad, with `undulator` elements ([the FEL segment](../../docs/fel-segment.md#ug-segment)), a copy of `../aramis.bmad` |
| `sat_unavg.bmad` | a lattice that calls `aramis.bmad` and sets `fel_method = unaveraged` on every undulator |
| `sat-prep.in` | the input file of the preparation run of Genesis4 |
| `sat-genesis.in` | the input file of the timed run of Genesis4 |
| `lucifer-avg.toml` | the input file of the averaged run |
| `lucifer-unavg.toml` | the input file of the unaveraged run |
| `check_agreement.py` | the comparison of the three exit powers with their bounds |
| `run.sh` | the script |

## The choices of the input files

The two input files of Lucifer differ in `lattice` and in `run.out_root` alone. The choices of `lucifer-avg.toml` are these.

- `lattice = "aramis.bmad"`. Every undulator of the line has `fel_method = averaged` ([the methods](../../docs/fel-segment.md#ug-methods)) and a step of three periods, `ds_step = 0.045`, which is the `delz` of the Genesis4 files.
- `beam.file` and `field.file` name the converted dumps, so that both runs of Lucifer begin with the particles and the field that the preparation run wrote.
- `field.lambda0 = 1e-10` and `window.n_wavelength = 3` repeat `lambda0` and `sample` of `sat-prep.in`. A converted dump holds the division of the beam into slices and does not hold the wavelength for which the division was made.
- `run.interlude_model = "bmad"` states the default. Bmad tracks the beam through the drifts and the quadrupoles between the segments ([the seam](../../docs/between-segments.md#sec-seam)).
- `run.source_filter = false`. The filter is on by default ([the source filter](../../docs/source-filter.md#sec-source-filter)), and `sat-genesis.in` leaves the `source_filter` of Genesis4 at its default, which is off.
- `run.write_diag = true` writes the file `<out_root>.diag.txt` ([the files of a run](../../docs/command-line.md#ug-files)), which `check_agreement.py` and the report read.

`lucifer-unavg.toml` has `lattice = "sat_unavg.bmad"` and `run.out_root = "sat-unavg"`. The lattice sets `undulator::*[fel_method] = unaveraged`, so that every segment is integrated in the field of the undulator ([the unaveraged mode](../../docs/unaveraged-mode.md#sec-unaveraged)), at the defaults of 20 steps in a period and of ramps of 2 periods. The run also writes the energy ledger, `sat-unavg.ledger.txt` ([the ledger](../../docs/unaveraged-mode.md#sec-ledger)).

The two Genesis4 files differ in their root name and in their last namelist, which is `&write` in `sat-prep.in` and `&track` in `sat-genesis.in`.

- `ngrid = 256` is a power of two, as in the other examples. The grid had 255 points until Genesis4 4.6.16, because the releases before it propagated the transverse field on half-integer wavenumbers where `ngrid` was even ([the transverse grid and its parity](../../docs/validation.md#val-the-transverse-grid)).
- Neither file sets `seed`, and `sat-genesis.in` has neither `&importbeam` nor `&importfield`. The timed run of Genesis4 therefore does not read the dumps. It generates its beam again from the same namelists, the same default seed and the same number of ranks as the preparation run.
- Neither file has a `&sponrad` namelist, and the Lucifer files leave `bmad.radiation_damping_on` and `bmad.radiation_fluctuations_on` at their default, so that spontaneous radiation is off in all three runs ([spontaneous emission](../../docs/unaveraged-mode.md#sec-spontaneous)).

## What the report holds

The report is a PDF of five pages that `tests/scripts/report_fel_saturation.py` writes from the files of the work directory. The cover has the table of the run times and the table of the agreement, which the script computes again. The other pages show the gain curves, the structure of the pulse at the exit, the mean energy and the energy spread of the beam along the line, and the energy accounting. Each figure has a paragraph that states how it is read. The text of those paragraphs is fixed in the script, and the tables of the cover and the last line of the energy page are computed from the run.

The energy page shows, for each run, the energy that the beam gave and where that energy is at the exit, in the window or ahead of it. Its lower panel shows the sum of the ledger of the unaveraged run along z.

## Measurements

*Measured 2026-11-08, except the statements that name 2026-08-19. Lucifer at commit `31e5d64`, which recorded the numbers and changed no file under `src`, production build, gfortran 15.3 and clang 21.1 from conda-forge ([the compilers of a day](../../docs/validation.md#val-record)). The file `BMAD_RELEASE` of that commit names Bmad 20261023-0. Genesis4 4.6.16 from conda-forge. Apple M3 Max, 12 performance cores, 12 MPI ranks for Genesis4 and 12 threads for each run of Lucifer. No input file sets a seed. The statements of 2026-08-19 were written by the commits `70e1040`, `d3c626f` and `1d942f2`, on the same computer, when the compilers were gfortran 13.3 and the clang of 2025-06, the reference was a build of Genesis4 from its source before the release 4.6.15, and the grid of the demo had 255 points. The program, the build, the threads and the seeds of the runs behind them are not recorded. Kept as measured.*

### The exit powers and the run times

Genesis4 took 22 s, the averaged run 34 s and the unaveraged run 18 minutes. The rows of the table that are named Bmad are the two runs of Lucifer.

| | exit total power | vs Genesis4 |
|---|---|---|
| Genesis4, 12 MPI ranks | 3.484 GW (4.69 GW peak at 56.8 m) | the reference |
| Bmad averaged (`fel_method = averaged`), 12 threads | 3.485 GW | rel 3.3e-4 |
| Bmad unaveraged (`fel_method = unaveraged`), 12 threads | 6.35 GW | ln ratio +0.60 |

The averaged run follows Genesis4 through eight decades of z and three of power to 3.3e-4 at saturation. The tiers of the validation suite measure a difference of about 4e-2 between the transport of Bmad and that of Genesis4 between the segments ([the tier `td2_bmad`](../../docs/generated/validation-measured.md#val-levels-tiers)). That difference does not appear at the exit of this line, where the power is saturated.

Each program computes its own diagnostics during the run. Those of Lucifer are the 6x6 and 4x4 matrices of second moments of the statistics file ([the statistics](../../docs/diagnostics.md#sec-stats)), and those of Genesis4 are scalar columns.

With the switches `bmad.radiation_damping_on` and `bmad.radiation_fluctuations_on` on, the beam loses about 1.3e-4 of its energy over the line, which is about 0.5 rho of accumulated detuning and a size that changes the saturation of a hard X-ray FEL. This statement was written on 2026-08-19.

### The unaveraged run

The unaveraged mode integrates the motion of the particles in the field of the undulator, and the coupling factor is not among its inputs. In the start-up the coherent radiation of the shot noise agreed with that of both other runs to about 10%. The exit power differed from that of Genesis4 by 0.600 in the logarithm, where `check_agreement.py` permits 1.0, and the beam lost about 12x more energy than in the other two runs.

Four statements were written on 2026-08-19. The run time of the unaveraged run was about 32x that of the averaged run. The gain curve had the shape of the other two, and the power saturated at 56.2 m, compared with 56.8 m. In the exponential regime the logarithm of the power grew about 2%/m faster than in Genesis4 and in the averaged run. That difference did not depend on the number of particles in a slice (1024/2048/4096) or on the number of steps in a period (20/40), so that it is neither a sampling error nor an error of the integration step ([the statements kept](../../docs/validation.md#val-unaveraged-kept)).

### The energy of the beam

Both modes emit the spontaneous radiation of the shot noise. The averaged mode takes no energy from the beam for it, and the unaveraged mode conserves energy ([spontaneous emission](../../docs/unaveraged-mode.md#sec-spontaneous)). The numbers of this paragraph were written on 2026-08-19, from runs of one dark segment with shot noise. With the same noise power in the window in both modes, the unaveraged beam lost 20x the energy of the averaged beam. In a later run the field of the averaged mode gained 134 times the energy that its beam lost. The loss of the unaveraged beam was within 8% of the classical rate (2/3)r_e gamma^2 ku^2 aw^2 restricted to the angular acceptance of the grid, and by the same estimate roughly 90% of the spontaneous power is radiated outside that acceptance.

The agreement to 8% was withdrawn on the day it was written, because the emission of a segment of 266 periods is amplified. The check of the validation suite uses a short undulator and compares the magnitude of the loss with no prediction ([the checks of spontaneous emission](../../docs/validation.md#val-spontaneous-emission-the-two)). With the radiation switches off, neither mode includes the power that is radiated outside the acceptance of the grid.

In the budget panel of the report the windows of Genesis4 and of the averaged run each hold at the exit about 62% of the energy that the beam gave, and the window of the unaveraged run holds 9%. The unaveraged beam gave 6.9e-8 J, compared with 5.6e-9 J in the other two runs, and the difference was radiated and left the window at its head. The lower panel of the page on the beam shows the faster growth of its energy spread.

The ledger of the unaveraged run records the energy that left the window, U_escaped, and the energy of the deposits, U_spont ([the ledger](../../docs/unaveraged-mode.md#sec-ledger)). The sum E_beam + U_window + U_escaped - U_spont was conserved to 1.8e-12 of the loss of the beam over the whole line, and on the configuration of the validation suite it is conserved at the level in [the unaveraged checks](../../docs/generated/validation-measured.md#val-levels-unaveraged). The 6.9e-8 J of the beam were 8.1e-9 J held in the window and 6.2e-8 J escaped, less 1.1e-9 J of the spontaneous term. The dashed curve of the lower panel of the energy page is that sum along z.

### The ends of a segment

The ramps of the unaveraged mode have two effects on a segment ([the step of the unaveraged mode](../../docs/unaveraged-mode.md#sec-unavg-step)), and the numbers of this paragraph were written on 2026-08-19. An electron slips less in a ramp, by 3.3 rad of optical phase at each end, and the jump of the phase at the ends of a segment compensates that deficit. With the jump the median of the phase difference of the tier `tier1_unavg` fell from several radians to under a tenth of one. The ramps also shorten the length over which the field of the undulator is coupled to the beam, which lowers the power by about 2% in ln for each segment at the default ramps of 2 periods ([the unaveraged checks](../../docs/validation.md#val-the-unaveraged-mode-fc)).
