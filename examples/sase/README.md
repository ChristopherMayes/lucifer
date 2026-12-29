# Pure SASE: the time-dependent run with nothing external

This example is an unseeded, time-dependent run: the field starts at zero (`field.seed_power = 0`), and the shot noise of the beam starts the radiation, which is self-amplified spontaneous emission (SASE). Its input file is a model for a SASE run of a beam of uniform current. The example runs in one command, with Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot sase.stats.h5

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis 1.3 Version 4 (Genesis4): twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, with a uniform current of 3.0 kA over a window of 96 slices of 3 wavelengths.

## The choices of the input file

- `window.window_length` and `window.n_wavelength = 3` state the window. It is much shorter than the slippage of the line, so the run is the calculation of a short bunch ([short and long bunches](../../docs/startup-noise.md#sn-bunch-length)).
- `beam.z_distribution = "GRID"` with `beam.z_min` and `beam.z_max` gives a uniform current over the window, and `beam.bunch_charge` is the charge for which that current is 3 kA, since $I = Qc/(z_\mathrm{max} - z_\mathrm{min})$.
- `beam.shot_noise = true` imposes the shot noise on the quiet load, by the default method `beam.shot_noise_method = "weight"` ([shot noise imposed through the weights](../../docs/shot-noise.md#shot-weight)). The loader first measures the [quiet floor](../../docs/glossary.md#gl-quiet-floor), and the statistics file records the floor, the electrons of the slice of the most charge and the level of the noise as `setup/quiet_floor`, `setup/electrons_per_slice` and `setup/shot_noise_ratio`.
- `field.grid_n_pts` and `field.grid_half_width` state the transverse grid. Without them the program derives a grid of half as many points on a side ([the criterion of convergence](../../docs/startup-noise.md#sn-recommendations)). With the source filter on, two grids that differ by a factor of two in cell size give exit powers that differ by less than ten percent.
- The source filter and the random seed are the defaults, `run.source_filter = true` and `run.ran_seed = 12345`. The guide [Set up a run that starts from noise](../../docs/unseeded-run.md#ug-convergence) gives the choices of the grid, the window and the load for a run of this kind.

## What the run shows

The plot command writes the summary figure `sase.png`, which draws a thin gray line for each slice and the total of the window in bold. The power settles after the first segment and grows through the line, and at the exit it fluctuates from slice to slice, which is the fluctuation of SASE. The energy spread of a slice grows by a few percent over the line.

The power of the window is a sawtooth along the line. The power grows in each undulator segment and falls in each break between segments, where radiation leaves the window at its head and a field of zero enters at its tail ([time dependence and slippage](../../docs/radiation-field.md#sec-slippage)). Genesis4 shows the same sawtooth, as does any finite window. Saturation of every slice requires a window longer than the total slippage.

Most of the light of this run leaves the window, so the energy of the window and the energy of the whole pulse differ ([reading an output file](../../docs/reading-output.md)), and the summary figure draws both. `run.keep_escaped_field` is true by default, and the run writes the whole pulse at the exit as `sase-pulse.wf.h5`, an openPMD wavefront file of 1.34 GB that openpmd-beamphysics reads. The part `storage` of the header states that size before the tracking begins.

The result that the run prints separates the power of the mode from the emission at wide angles of beamlets that each occupy one point of the grid, which no physical beam produces ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). Its rows `outside / inside` give the ratio of the two, and the statistics file holds the power inside the split angle as `field/total/power_inside_angle`. With the filter on, the power outside the angle at the exit is a few percent of the power inside it, so the exit power is that of the mode.

## Run without the source filter

    lucifer lucifer.toml run.source_filter=false run.out_root=sase-unfiltered

The keys are set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)), and `run.out_root` gives the files of this run a name of their own. Without the filter the same input file reports more than an order of magnitude more power at the exit, almost all of it outside the split angle, and four times the macroparticles does not remove that power on this window ([short and long bunches](../../docs/startup-noise.md#sn-bunch-length)).

## Write the escaped field as it left the window

    lucifer lucifer.toml run.write_escaped=true run.out_root=sase-bank

The run then also writes the bank, `sase-bank-escaped.wf.h5`, which holds each slice of the field as it left the window and is 1.24 GB beside the 1.34 GB of the pulse file ([`run.write_escaped`](../../docs/input-reference.md#param-global-write-escaped)). With `run.keep_escaped_field = false` the run writes neither file, and the statistics file still records the escaped energy and the energy of the pulse.

The run takes about half a minute.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/sase.md).
