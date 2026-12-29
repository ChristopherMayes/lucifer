# The coherent source: a seeded run with few macroparticles

This example compares three runs of one seeded steady-state case: the coherent source with 512 macroparticles in the slice, and the default deposit of the source by the particles with 512 and with 8192. Its input file `lucifer.toml` is a model for a seeded run with the coherent source. The example runs in three commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_low_m.toml
    lucifer lucifer_reference.toml
    python -m lucifer.plot coherent.stats.h5

The coherent source is the coherent retrieval of T. Tanaka, Phys. Rev. Accel. Beams 27, 030703 (2024), which replaces the deposit of the source by the particles in a run whose beam is transversely Gaussian: an idealized FEL, a scan of a parameter or a study of a seeded amplifier ([the coherent source](../../docs/source-filter.md#sec-coherent-source)). The model omits the sampling noise by which a deposit of few macroparticles overestimates the gain, and the validation suite measures it with one to two orders of magnitude fewer macroparticles than its reference ([the levels of the coherent source](../../docs/generated/validation-measured.md#val-levels-coherent-source)).

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis 1.3 Version 4 (Genesis4): twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and each run is steady state: one slice with a current of 3.0 kA.

## The choices of the input files

The three files state the beam, the seed and the grid of the example `steady_state`, and the line amplifies the seed by five orders of magnitude. The choices of `lucifer.toml` are these.

- `run.source_model = "coherent"` selects the coherent source ([`run.source_model`](../../docs/input-reference.md#param-global-source-model)). The source filter is then off for the run: the header prints `source_filter false`, and under `--verbose` the setup prints a message that says so.
- `beam.n_particle = 512` with `beam.beamlet_size = 8` gives 64 [beamlets](../../docs/glossary.md#gl-beamlet) in the slice, and the header warns that the slice has fewer than 128. The three files state the beamlet size, where the setup would derive 4, so that the three loads consist of beamlets of one size.
- `field.seed_power = 5e3` and `field.seed_waist_size = 30e-6` state the seed. The coherent source is refused for a start from noise.

Beside `run.out_root`, the other two files differ from `lucifer.toml` in these keys.

- `lucifer_low_m.toml` leaves `run.source_model` at its default, `"deposit"`. It is the deposit of the same 512 macroparticles, with the source filter on by default.
- `lucifer_reference.toml` leaves `run.source_model` at its default and sets `beam.n_particle = 8192`. It is the reference of the comparison.

The model is also refused with harmonics, with two polarizations, with an unaveraged element, and for a slice whose transverse profile is measurably not Gaussian. A Gaussian beam that is displaced, mismatched or tilted is admitted.

## What the runs show

The plot command writes the summary figure `coherent.png`, and `python -m lucifer.plot <root>.stats.h5` draws the figure of either of the other runs. The power has its maximum about two thirds of the way along the line, so the exit is past saturation in all three runs.

The page of the example gives the measurements of the three runs side by side. In the row `at the exit` of the card `power`, the deposit of 512 macroparticles has about one and a half times the exit power of the reference, and the coherent source with 512 is several percent below the reference. In the row `mode peak` of the card `mode and wide angle`, which is the largest power inside the split angle, the coherent source is lower than the reference by about a sixth, and the deposit of 512 macroparticles differs from the reference by a few percent.

The result that each run prints separates the power of the mode from the power at wide angles in its rows `outside / inside` ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). The card `mode and wide angle` holds the two powers at the exit as `exit power inside` and `exit power outside`, and their ratio as `outside / inside, exit`. With the filter on, almost all of the power that the deposit of 512 macroparticles has in excess of the reference at the exit is inside the split angle. The ratio of the run with the coherent source is the largest of the three.

In a time-dependent run the time of the particle push is proportional to the number of macroparticles in a slice, and the time of the field solve is nearly independent of it ([the push and the field solve](../../docs/performance.md#perf-particles-and-grid)).

## Run the deposit without the source filter

    lucifer lucifer_low_m.toml run.source_filter=false run.out_root=low_m-unfiltered
    lucifer lucifer_reference.toml run.source_filter=false run.out_root=reference-unfiltered

The keys are set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)). Without the filter the deposit of 512 macroparticles reports several times the exit power of the deposit of 8192, and almost all of its power is outside the split angle, which is the emission of its 64 beamlets at wide angles. The filter removes most of that excess. The coherent source places no macroparticle on a point of the grid and has no such emission.

Each run takes a few seconds.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/coherent_source.md).
