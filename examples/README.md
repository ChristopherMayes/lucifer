# FEL examples

Each directory of `examples/` is one example, which runs in that directory with the program and Bmad alone. The one exception is `saturation_demo/`, which compares the program with Genesis 1.3 Version 4 (Genesis4) and needs the genesis4 binary.

The README of an example states its task, its commands, the choices of its input files and what the run shows. For an example that `run_examples.sh` runs, the page of the example in the manual adds the quantities measured on the run. `run_examples.sh` leaves out `saturation_demo/` and `lcls_electrons/`, and their READMEs state what their runs measured.

The validation suite, which compares the program with Genesis4, is in `tests/`. The physics, with its equations, conventions and sources, is in the manual, which begins at [`docs/fel-physics.md`](../docs/fel-physics.md).

## Running an example

    lucifer lucifer.toml
    python -m lucifer.plot <out_root>.stats.h5            # needs pip install -e "python[plot]"

The commands that a README gives have the form of the two above. `lucifer` is the program, which a build writes as `build-release/bin/lucifer` ([the installation guide](../docs/install.md)), and every README names it as these lines do. In a clone of the repository the directory of an example is `examples/<example>`.

The first input file of an example is named `lucifer.toml`, and a further one has a suffix that describes it, as in `lucifer_detuned.toml` and `lucifer_transcribed.toml`. The two input files of `saturation_demo/`, which its `run.sh` runs, are named for their methods. The names are a convention, and the program has no default name for an input file: the name is an argument, and any name is accepted.

An input file has few comments or none. Each of its lines is a key that [the input reference](../docs/input-reference.md) describes, and the README of the example states what each choice is for.

`python -m lucifer.plot` draws the summary figure of a statistics file: ten panels as functions of $s$ with the lattice layout under them, and one more for a second polarization or for harmonic fields. Each panel is one call of `lucifer.plot.plot`, which [the Python page](../docs/python.md#python-plot) describes, and [reading an output file](../docs/reading-output.md) describes the file from which the panels are drawn.

The files that a run writes are listed in [the files of a run](../docs/command-line.md#ug-files). They are not committed: `.gitignore` in this directory covers them by extension.

## The Aramis line

`aramis.bmad` is the Bmad translation of `Aramis.lat`, the lattice of the Benchmark1-SASE case that is distributed with Genesis4. The manual calls it the Aramis line, after that file. Its parameters are those of the Benchmark1-SASE case and are not taken from a publication of a facility.

Most examples call `aramis.bmad`, and an example that needs a different line has its own lattice.

| the line | |
|---|---|
| undulator | helical, period 15 mm, rms undulator parameter 0.84853 |
| undulator segment | 3.99 m, 266 periods |
| segments | 12, two in each of 6 FODO cells of 9.5 m |
| after each segment | a drift of 0.44 m, a quadrupole of 0.08 m with k1 = 2 or -2 m^-2, a drift of 0.24 m |
| length | 57 m |
| reference energy | 11357.82 electron rest energies, 5.80 GeV |
| matched Twiss functions at the entrance | beta 8.54 m and alpha -0.703 in x, beta 17.4 m and alpha 1.40 in y |
| resonant wavelength | 0.1 nm |

One beam is common to the examples of this line, and the README of an example states where its beam differs.

| the beam | |
|---|---|
| energy | 5.80 GeV |
| current | 3.0 kA |
| normalized emittance | 0.4 µm in both planes |
| rms relative energy spread | 8.8e-5, which is one unit of the Lorentz factor |
| rms size at the entrance | 17 µm in x and 25 µm in y, matched to the cell |
| FEL parameter of the one-dimensional theory | 5.1e-4 |
| gain length of the one-dimensional theory | 1.34 m |

A time-dependent example states its window and its current profile, and a steady-state example tracks one slice of this current. The page of each example that `run_examples.sh` runs has a section on its lattice and its beam. The section holds the beta functions of the beam along the line, drawn over the lattice layout by `python -m lucifer.plot lattice`, and the lattice, the window, the beam and the field in the groups of the header that the program prints. Both are written from the statistics file of the run.

## The examples

The run time that a README states was measured with a production build on twelve cores. A debug build takes longer.

| Example | What it is | Line and beam |
|---|---|---|
| [`steady_state/`](steady_state/) | The seeded gain curve of one slice, with openPMD dumps at the third undulator segment | Aramis at 0.1 nm, 5.80 GeV, 3.0 kA, steady state |
| [`frames/`](frames/) | A series of frames along z over a range of slices, with the reductions of the field | two segments of Aramis, 3.0 kA uniform, 8 slices |
| [`taper/`](taper/) | The line of `steady_state` with a lower field in its last four undulator segments, past saturation | Aramis with its last four segments tapered, 3.0 kA, steady state |
| [`sase/`](sase/) | SASE: a time-dependent run from shot noise with no seed, with slippage | Aramis, 3.0 kA uniform, 96 slices |
| [`flash1/`](flash1/) | FLASH1 at DESY at 13.7 nm from its published parameters, compared with the measured gain length and pulse energy | FLASH1 at 13.7 nm, 668 MeV, 2.5 kA at the peak of a Gaussian bunch |
| [`lcls/`](lcls/) | LCLS at SLAC at 1.5 Angstrom from its published parameters, compared with the measured gain length and saturated power | LCLS at 0.151 nm, 13.6 GeV, 3.0 kA uniform |
| [`sase_wake/`](sase_wake/) | The run of `sase` with the wakes of a narrow chamber: resistive wall, undulator gap and surface roughness | Aramis, the beam and the window of `sase` |
| [`bmad_wake/`](bmad_wake/) | The resistive-wall wake of `sase_wake` as a short-range wake of Bmad elements, compared with the transcribed wake | Aramis, the beam and the window of `sase` |
| [`space_charge/`](space_charge/) | The long-range field of space charge on an attosecond bunch, and the short-range field on a bunched beam | Aramis, a Gaussian bunch of 4 nm rms with 3.0 kA at its peak, and one steady-state run |
| [`migration/`](migration/) | Slice migration on and off: the particles moved, the charge dropped, and the radiation that migration adds to a load of beamlets | Aramis, the beam and the window of `sase` |
| [`spontaneous/`](spontaneous/) | Spontaneous emission under the two radiation switches of Bmad, damping and fluctuations | Aramis, 3.0 kA, steady state |
| [`unaveraged/`](unaveraged/) | One segment by the unaveraged method, with no average over an undulator period, and by the averaged method | one segment of Aramis, 3.0 kA, steady state |
| [`mixed_line/`](mixed_line/) | One unaveraged segment among eleven averaged ones, in one line | Aramis, 3.0 kA, steady state |
| [`import/`](import/) | A `beam_init` bunch loaded in the keep mode and written to an openPMD file, then read from it in the sample mode, each tracked without a seed | Aramis, a Gaussian bunch of 1.2 nm rms with 3.0 kA at its peak |
| [`crossed_undulator/`](crossed_undulator/) | Two polarizations: a seed bunches the beam in a planar undulator, and a second one, rotated by a quarter turn, radiates in the orthogonal polarization | two planar undulators of 0.6 m with the period and the rms parameter of Aramis, 5.80 GeV, 3.0 kA, steady state |
| [`harmonics/`](harmonics/) | A field set with the third harmonic, which grows from zero through the bunching that the seeded fundamental produces | one planar segment of 3.96 m with the period and the rms parameter of Aramis, 5.80 GeV, 3.0 kA, steady state |
| [`chicane/`](chicane/) | A chicane of four bends between two segments in absolute time tracking: half a wavelength more delay turns amplification into absorption | two helical segments of 0.99 m with the undulator of Aramis and a chicane between them, 5.80 GeV, 3.0 kA, steady state |
| [`coherent_source/`](coherent_source/) | The coherent source of Tanaka with few macroparticles, compared with the deposit of the source by the particles | Aramis, 3.0 kA, steady state |
| [`saturation_demo/`](saturation_demo/) | The Benchmark1-SASE case over the whole 57 m to saturation, by Genesis4 and by both FEL methods, each with its run time. Needs genesis4 | Aramis, 3.0 kA uniform, 96 slices |
| [`lcls_electrons/`](lcls_electrons/) | The window of `lcls` with one particle for every electron, $1.9\times10^{8}$ of them. Needs 17 GB of memory and is run by hand | LCLS, the beam and the window of `lcls` |

## What each feature is exemplified by

The table names an example for each feature that [the introduction](../docs/index.md) declares.

| Feature | Shown by |
|---|---|
| The FEL element: its parameters are lattice attributes | [`steady_state/`](steady_state/), and [`taper/`](taper/) for a line of differing elements |
| Two FEL methods, set for each element by the attribute `fel_method` of Bmad | [`mixed_line/`](mixed_line/), [`unaveraged/`](unaveraged/) |
| Per-particle weights throughout | [`sase/`](sase/) for shot noise imposed through the weights, [`migration/`](migration/) for the migration of weighted particles |
| Time dependence with an exact integer slippage shift | [`sase/`](sase/) |
| Slice migration | [`migration/`](migration/) |
| Collective effects: chamber wakes | [`sase_wake/`](sase_wake/) |
| Collective effects: Bmad element wakes across the window | [`bmad_wake/`](bmad_wake/) |
| Collective effects: space charge, short and long range | [`space_charge/`](space_charge/) |
| Two polarizations, tilt honored | [`crossed_undulator/`](crossed_undulator/) |
| Harmonic field sets | [`harmonics/`](harmonics/) |
| Spontaneous emission under the radiation switches of Bmad | [`spontaneous/`](spontaneous/) |
| Undulator tapering | [`taper/`](taper/) |
| Phasing between segments | [`chicane/`](chicane/) |
| Shared-memory parallelism, bit-identical at any thread count | Demonstrated inline, below |
| A GPU backend on Apple Silicon, for the averaged and the unaveraged method | [`steady_state/`](steady_state/), [`sase/`](sase/), [`harmonics/`](harmonics/), [`crossed_undulator/`](crossed_undulator/), [`migration/`](migration/) and [`unaveraged/`](unaveraged/) run on it with `run.device=metal` set on the command line, in a build that has the backend. The device takes a grid of a power of two. The levels are in [the record of the device](../docs/validation.md#val-device), and the run times in [the performance record](../docs/performance.md#perf-device) |
| openPMD dumps in both directions | [`steady_state/`](steady_state/) writes the beam and the field at an element, [`import/`](import/) writes a bunch and reads it again, [`frames/`](frames/) writes a series along z, [`saturation_demo/`](saturation_demo/) reads the converted dumps of Genesis4 |
| A self-describing statistics file | Every example writes one |
| One load path | [`import/`](import/) for the keep mode and the sample mode, and [`lcls_electrons/`](lcls_electrons/) for the electrons mode |
| A coherent source model | [`coherent_source/`](coherent_source/) |

The independence of the result from the number of threads has no directory of its own. The threads divide the slices, so the comparison requires a time-dependent example. In the directory `migration` the following commands run that example with one thread and with twelve and compare the text files that `run.write_diag=true` writes ([a key set on the command line](../docs/command-line.md#ug-override)).

    for n in 1 12; do
      OMP_NUM_THREADS=$n lucifer lucifer.toml run.write_diag=true run.out_root=t$n > t$n.log
    done
    cmp t1.diag.txt t12.diag.txt

The two files are identical. The statistics files are not compared whole, since the object headers of an HDF5 file hold the time of writing. The validation suite makes the same comparison on its tier `td1` with one thread and with eight ([parallelism over the slices](../docs/validation.md#val-parallelism-openmp-over-slices)).

## Planned examples

Each row is a feature that has no example, with what the example waits for.

| Planned | Waiting on |
|---|---|
| A pitched undulator | The feature. A pitch of an FEL element is refused |
| Simultaneous harmonics in the unaveraged method | The feature. The run is refused |
| Elliptical polarization | The feature. An FEL element is planar or helical |
| Undulator field errors | The feature |
| A second model of the chamber wake | The model. `wake.model` accepts `"genesis"` alone |
| A second model of space charge | The model. `space_charge.model` accepts `"genesis"` alone |
