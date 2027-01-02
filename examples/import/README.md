# Loading a bunch: the keep mode and the sample mode

This example loads one bunch by two values of `beam.load_mode` and tracks each load through the whole line without a seed field. The first input file generates the bunch, keeps every particle of it and writes it to a file. The second reads that file and resamples it. The two are models for a run that starts from a bunch of an accelerator simulation. The example runs in two commands, with Bmad only, and the second reads the file that the first writes:

    lucifer lucifer.toml
    lucifer lucifer_from_file.toml
    python -m lucifer.plot import.stats.h5

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis 1.3 Version 4 (Genesis4): twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5. The bunch is Gaussian with an rms length of 1.2 nm and a charge of 30.1 fC, which is 3.0 kA at its peak, in a window of 34 slices of 3 wavelengths.

## The choices of the input files

The keys of the table `[beam]` are those of the `beam_init` structure of Bmad ([loading](../../docs/particle-load.md#sec-loading)). The lattice states the optics: the reference energy is its `e_tot`, and Bmad generates the bunch matched to the Twiss parameters of its `beginning` statement. The input file therefore has no key for the reference energy and none for a matching transformation. The choices of `lucifer.toml` are the following.

- `beam.sig_z` and `beam.bunch_charge` describe a Gaussian test bunch with the peak current of 3 kA of the Benchmark1-SASE case in a window of about a hundred wavelengths. A bunch from an accelerator is micrometers long, and its window has thousands of slices.
- `beam.load_mode = "keep"` with `beam.n_particle = 50000` has Bmad generate a bunch of 50000 particles and retains every one of them ([the keep mode](../../docs/particle-load.md#sec-keep)). The input file states no window, so the window is the extent of the bunch.
- `beam.beamlet_size = 8` under `beam.quiet_start`, which is true by default, makes each particle a beamlet of eight copies, each of one eighth of its weight. The load has 400000 macroparticles, and the number in a slice is proportional to the charge of the slice.
- `beam.shot_noise = true` imposes the shot noise on the beamlets by the default method ([shot noise imposed through the weights](../../docs/shot-noise.md#shot-weight)).
- `beam.write_openpmd_file = "import_bunch.h5"` writes the generated bunch as an openPMD file of 2.8 MB. The key `beam.write_genesis_dist`, which this example does not set, writes it as a distribution file for `&importdistribution` of Genesis4.

`lucifer_from_file.toml` differs from it in the following keys.

- `beam.position_file = "import_bunch.h5"` names the file of the first run as the bunch, in place of `bunch_charge`, `sig_z`, `sig_pz`, `a_norm_emit` and `b_norm_emit`.
- `beam.load_mode = "sample"` with `beam.n_particle = 2048` loads each slice with 2048 macroparticles, which the [resampler](../../docs/particle-load.md#sec-import) generates from the particles of the file within a sampling window centered on the slice. The method is that of `importdistribution` of Genesis4.
- `beam.resample.slice_width = 0.01` is the length of the sampling window as a fraction of the length of the bunch, with the value that Genesis4 has by default. Where the key is not stated, the program derives the window from the density of the bunch ([the sampling window](../../docs/particle-load.md#pl-window)).
- `run.out_root = "from_file"` names the files of the run, and no bunch file is written.

## What the runs show

The plot command writes the summary figure `import.png` of the first run. The part `derived` of each header states the load in its rows `macroparticles`, `beamlets / slice` and `electrons / beamlet`. In the keep mode a slice contains from a few beamlets in the tails to tens of thousands of macroparticles at the peak, and every charge-weighted moment of the bunch is a moment of the load, slice by slice. In the sample mode twelve slices in the tails have fewer than the 256 beamlets of `beam.n_particle = 2048`, the fewest of them 10, and three slices have no electron ([fewer beamlets in a slice of little charge](../../docs/particle-load.md#pl-fewer)). The statistics file records the number of such slices as `setup/n_slice_fewer_beamlets`. Each run also writes the current of every slice at full precision to `<out_root>.import.txt`.

The bunch is much shorter than the slippage of the line, and the header warns of the ratio `slippage / window`. The radiation leaves the bunch before it is amplified to saturation, so the power of the window remains at the level of its start-up ([short and long bunches](../../docs/startup-noise.md#sn-bunch-length)). On the page of the example the cards `power` and `pulse energy` of each input file give the power and the energy at the exit, and the row `macroparticles / slice` of the card `beam` gives the load of the slice of the most charge. The two exit powers differ, since the two loads are two realizations of the shot noise of one bunch: the resampler draws random numbers for every macroparticle that it generates, and the keep mode draws none before the noise is imposed.

The result that each run prints separates the power of the mode from the emission at wide angles of beamlets that each occupy one point of the grid, which no physical beam produces ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). In both modes the power outside the split angle at the exit is a few percent of the power inside it, as the rows `outside / inside` show, so the exit powers are those of the mode.

## Run without the source filter

    lucifer lucifer.toml run.source_filter=false run.out_root=import-unfiltered
    lucifer lucifer_from_file.toml run.source_filter=false run.out_root=from_file-unfiltered

The keys are set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)). Without the filter both input files report about two orders of magnitude more power at the exit, nearly all of it outside the split angle. Both modes load the same bunch on the same grid, so the comparison of the two modes does not depend on the filter.

The run in the keep mode takes about 40 seconds and the run in the sample mode about 20 seconds, since the keep mode tracks 400000 macroparticles where the sample mode tracks 51000. A run of a bunch from an accelerator simulation keeps fewer copies or samples.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/import.md).
