# A seeded steady-state FEL: the first example to run

This example is a seeded run in the steady state: one slice of a beam of constant current amplifies a Gaussian seed along the Aramis line. Its input file is a model for a steady-state run. The example runs in one command, with Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot steady_state.stats.h5

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis 1.3 Version 4 (Genesis4): twelve helical undulator segments of 3.99 m with a period of 15 mm in 6 FODO cells, 57 m in all, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, a current of 3.0 kA, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and the seed is a Gaussian beam of 5 kW at its waist. The program generates the beam and the seed from the input file, and the run reads no other file than the lattice.

## The choices of the input file

- `beam.current = 3000` states the current in amperes. The input file states no window, no bunch charge and no bunch length, so the run is the steady state: one slice, periodic in time, at that current ([`beam.current`](../../docs/input-reference.md#param-beam-current)).
- `beam.n_particle = 8192` is the number of macroparticles of the slice. The load is the default of a steady state, a [quiet start](../../docs/particle-load.md#sec-quiet) without shot noise, so the radiation grows from the seed and not from noise of the load.
- `beam.sig_pz`, `beam.a_norm_emit` and `beam.b_norm_emit` state the energy spread and the emittances. The load is matched to the Twiss parameters of the `beginning` statement of the lattice, which are the matched values of the FODO cell ([a bunch from its description](../../docs/particle-load.md#pl-described)).
- `field.seed_power = 5e3` and `field.seed_waist_size = 30e-6` state the seed, 5 kW with a $1/e^2$ intensity radius of 30 µm.
- `field.grid_n_pts = 256` and `field.grid_half_width = 2e-4` state the transverse grid.
- `run.dump_beam_at` and `run.dump_field_at` name the third undulator, `UND##3`, in the element locator of Bmad ([`run.dump_beam_at`](../../docs/input-reference.md#param-global-dump-beam-at)). The run writes the beam and the field at the end of that element as `steady_state-at9-UND.beam.h5` and `steady_state-at9-UND.wf.h5`, both openPMD files, where 9 is the index of the element in the lattice. A later run can start from such a pair ([dump](../../docs/glossary.md#gl-dump)).

## What the run shows

The plot command writes the summary figure `steady_state.png` ([the summary figure](../../docs/python.md#python-plot)). The power grows exponentially from the seed, saturates past the middle of the line and is lower at the exit than at its maximum ([a run in outline](../../docs/fel-physics.md#sec-outline)). On the page of the example, the card `power` gives the largest power with its position and the power at the exit, and the card `mode and wide angle` gives the gain length. The row `at the start` of the card `bunching` is the bunching of the quiet load, which is at the level of rounding.

Each of the two dumps of the one slice is smaller than 1.5 MB. With the same two keys the window of 96 slices of the example `sase` writes more than a hundred megabytes. [Reading the output](../../docs/reading-output.md) describes the files.

The result that the run prints separates the power of the mode from the emission at wide angles of beamlets that each occupy one point of the grid, which no physical beam produces ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). Its rows `outside / inside` give the ratio of the power outside the split angle to the power inside it, at the peak of the mode and at the exit. Both ratios are well under a percent, so the exit power is that of the mode.

## Run without the source filter

    lucifer lucifer.toml run.source_filter=false run.out_root=steady_state-unfiltered

The keys are set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)), and `run.out_root` gives the files of this run a name of their own. Without the filter the same input file reports a larger peak power and a smaller exit power. At the exit the power outside the split angle is more than a third of the power inside it, and the run ends with a warning that the ratio is above 0.1.

The run takes about four seconds.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/steady_state.md).
