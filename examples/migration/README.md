# Slice migration: particles that outgrow their slice

This example runs one unseeded, time-dependent input file with slice migration on and again with it off, and draws the first run over the second. `run.migrate = true` moves a particle to the neighboring slice when its phase has left the interval of its own slice ([the transfer of a particle](../../docs/migration.md#sec-migration)). The input files show what a run with migration writes and how its effect on a load is measured. The example runs in two commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_no_migrate.toml
    python -m lucifer.plot compare migration.stats.h5 no_migrate.stats.h5

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis 1.3 Version 4 (Genesis4): twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, with a uniform current of 3.0 kA over a window of 96 slices of 3 wavelengths.

## The choices of the input files

- `run.migrate = true` selects migration. It is off by default, since it adds to a load of beamlets a radiation that is not that of the beam, and since the comparisons with Genesis4 are made with runs in which no particle migrates ([the transfer of a particle](../../docs/migration.md#sec-migration)).
- `run.migrate_check = true` verifies every pass. The threaded pass is compared with a serial pass bit for bit, and the sum of the weighted phasors of the beam before the pass is compared with the sum after it together with that of the dropped particles. The largest residual is the line `worst_bunching_deviation` at the end of `migration.migration.txt` ([slice migration under weights](../../docs/validation.md#val-slice-migration-under-weights)).
- The window, the beam and the shot noise are those of the example `sase`, with `beam.n_particle = 1024` and `field.grid_n_pts = 128` where that example has 2048 and 256. The load is the default one, the sample mode with beamlets of 4 macroparticles.
- `lucifer_no_migrate.toml` differs from `lucifer.toml` in `run.out_root = "no_migrate"` and in the absence of the two keys of migration.
- `figure.args` holds the arguments of the plot command, from which `run_examples.sh` draws the figure of the page.

## What the runs show

The plot command writes `migration-compare.png`, the run with migration on drawn over the run with it off, with the difference beneath each curve: the pulse energy, the bunching, the mean energy change and the power across the window at the exit. `python -m lucifer.plot migration.stats.h5` writes the summary figure of one run, with a thin gray line for each slice.

The phase of a particle drifts at a rate that depends on its energy and on its betatron angles, which vary over the beam, so particles migrate in this line without a wake and without a seed field. The run makes a pass at each of the 48 element ends and drops about one percent of the charge of the window beyond its ends. The rows `particles migrated` and `charge dropped` of the result give the totals, and `migration.migration.txt` has one row for each pass ([the files of a run](../../docs/command-line.md#ug-files)).

With migration off the current of every slice at the exit is the current with which the slice was loaded. With migration on the profile changes along the line, and the two slices at the end of the window of high index lose the most charge. The statistics file holds the current and the number of macroparticles of each slice as `beam/slice/current` and `beam/slice/n_particle_live`. In the summary figure the last slice is the gray line whose bunching rises to three times that of any other slice. That bunching is the estimate of a slice that has kept a small fraction of its macroparticles, and the printout names the slice as thin.

On the page of the example the cards `power`, `pulse energy` and `bunching` of each input file give the quantities at the exit with migration on and off. At each of the four random seeds 12345 to 12348 of `run.ran_seed` the exit bunching and the exit power are larger with migration on, the power by a factor between 1.03 and 2.0, and the pulse energy at the exit is larger at three of the four. The difference is not that of the beam alone. A pass separates the members of a beamlet, which then radiate, and at 1024 macroparticles in a slice that radiation is a tenth to a fifth of the SASE power between 5 m and 40 m of this line ([migration of a load of beamlets](../../docs/migration.md#mig-beamlets), [the record](../../docs/migration.md#pl-migration-radiation)).

In both runs the power outside the split angle at the exit is a few percent of the power inside it, as the rows `outside / inside` of the result show, so the exit powers are those of the mode at this grid and this number of macroparticles ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)).

## Measure the radiation that migration adds

    lucifer lucifer.toml beam.shot_noise=false run.out_root=migration-quiet

The keys are set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)). The load then has neither shot noise nor a seed field, and the power of the run is the radiation that migration adds to the beamlets ([run with slice migration](../../docs/beam-load.md#ug-migration)). At the ends of the second to the eighth undulator it is at most about a fifth of the power of the run without migration. At the exit it is as large as the exit power of `lucifer.toml`, and its exit bunching is nine tenths of that of `lucifer.toml`. The larger exit power and exit bunching of this example with migration on are therefore those of this radiation. The guide gives the remedies: more macroparticles in a slice, or the electrons mode, whose particles are independent.

## Run without the source filter

    lucifer lucifer.toml run.source_filter=false run.out_root=migration-unfiltered
    lucifer lucifer_no_migrate.toml run.source_filter=false run.out_root=no_migrate-unfiltered

Without the filter both input files report more than an order of magnitude more power at the exit, most of it outside the split angle.

## Add the chamber wake

    lucifer lucifer.toml wake.on=true wake.radius=0.5e-3 wake.material=CU wake.gap=0.5e-3 wake.lgap=0.015 wake.hrough=100e-9 wake.lrough=100e-6 run.out_root=migration-wake

The keys are those of the table `[wake]` of the example `sase_wake`. With the wake the run moves two thirds more particles and drops twice the charge. The wake takes 121 keV/m from the slices at the tail of the window and 1.9 keV/m from the slices at the head, as `migration-wake.wake.txt` records, which adds a systematic drift of the phase to that of the spread of the beam.

Each run takes about a quarter of a minute.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/migration.md).
