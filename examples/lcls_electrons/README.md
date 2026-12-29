# LCLS with one particle for every electron

The example tracks every electron of the window of `../lcls` as a particle of its own. It shows the memory and the run time that the electrons mode requires at the full charge of that window, and its result is compared below with that of the weight load of `../lcls`. The run needs Bmad alone and a computer with 17 GB of free memory:

    lucifer lucifer.toml
    python -m lucifer.plot lcls_electrons.stats.h5

The line and the beam are those of `../lcls`: the 33 planar undulator segments of LCLS over 132 m, and a slab of uniform current of 3 kA of the 13.6 GeV beam, resonant at 1.5 Angstrom. The window of 300 slices of 68 wavelengths contains 30.8 pC, which is 192,386,391 electrons, 641,000 in a slice on average. The example is run by hand, and `run_examples.sh` leaves it out, since the run takes over an hour on twelve cores.

## The choices of the input file

The input file is that of `../lcls` with three differences. It names the lattice of that example as `../lcls/lcls.bmad`, its `run.out_root` is `lcls_electrons`, and `beam.load_mode = "electrons"` stands where that file has `beam.shot_noise = true`.

- `beam.load_mode = "electrons"` selects the load of one particle for every electron. Every particle has transverse coordinates, an energy and a phase of its own, and the load has no beamlets and no imposed noise ([the load of the electrons mode](../../docs/electrons-mode.md#el-load)).
- The file states no `beam.n_particle`, `quiet_start`, `beamlet_size`, `beamlet_min_electrons` or `shot_noise_method`. A value other than the default in any of them is refused in this mode ([the keys of the mode](../../docs/electrons-mode.md#el-keys)).
- The file states no transverse grid, and the setup derives it as in `../lcls`. The integration step is the `ds_step` of the lattice of that example.
- The file does not set `run.write_final_beam`, which is then false in this mode, since the beam file at the exit would contain every electron.

## What the run shows

The run writes the statistics file `lcls_electrons.stats.h5`, the field at the exit `lcls_electrons-final.wf.h5` and the pulse `lcls_electrons-pulse.wf.h5`, as any run does, and no beam file ([the files of a run](../../docs/command-line.md#ug-files)). The second command draws the summary of the run from the statistics file. The header of the printout states the number of particles as `macroparticles` and, in its `work` part, an estimate of the time of the walk. The closing block states the pulse energy at the exit as `exit pulse energy` and the ratio of the power outside the split angle to the power inside it as `outside / inside`, and its `timing` part gives the time of each phase ([the printout](../../docs/printout.md#ug-output)).

## Run with slice migration

    lucifer lucifer.toml run.migrate=true run.out_root=lcls_electrons_migrate

With `run.migrate = true` an electron is moved to the neighboring slice when its phase leaves its own slice. A particle of this load is one electron, so that the radiation that migration adds to a load of beamlets does not arise ([migration in the electrons mode](../../docs/electrons-mode.md#el-migration)).

## Measurements

*Measured 2026-11-21 with Lucifer at commit `7af6d9f`, release build, on an Apple M3 Max: twelve threads, GNU Fortran 15.3.0, with another program on the same cores for the first hour of the run. The input file is that of the example with no key changed, and `run.ran_seed` is at its default of 12345, so that the run is one realization. The release of Bmad is not recorded. The column `../lcls` is the run of that example at the same commit, one realization at the same seed, as `examples/measured.tsv` recorded it. Kept as measured.*

The mean bunching of a slice at the entrance is 1.14e-3, where independent phases give $\sqrt{\pi/4N}$ = 1.11e-3 for the 641,000 electrons of a slice.

### Comparison with the weight load of `../lcls`

The example `../lcls` represents the same window with 2048 macroparticles per slice under the weight load, 614,400 in all.

| quantity | this run | `../lcls` |
|---|---|---|
| particles | 192,386,391 | 614,400 |
| gain length | 3.537 m | 3.549 m |
| saturation point, where the mean bunching peaks | 65.02 m | 65.20 m |
| mean bunching there | 0.402 | 0.396 |
| largest slice power there | 36.9 GW | 37.0 GW |
| pulse energy at the exit | 278.3 µJ | 285.4 µJ |
| mean energy change per electron at the exit | -9.48 MeV | -9.71 MeV |
| power outside the split angle over the power inside | 2.3e-5 | 6.1e-4 |

The gain length, the saturation point and the power at saturation agree to better than one percent, and the pulse energy at the exit to 2.5 percent. The published values with which these numbers are compared are in the README of `../lcls`. The two runs differ in the last row: the power radiated at wide angles by the macroparticles of the weight load is 27 times that of the electrons, which are 313 times as numerous in a slice.

### Memory and run time

| | |
|---|---|
| memory at its peak | 16.9 GB |
| the particles alone, at 68 bytes per electron | 13.1 GB |
| wall time | 1 h 52 min, with another program on the same cores for the first hour |
| particle push | 4330 s, 65 percent of the walk |
| statistics | 1253 s, 19 percent |
| field solve | 746 s, 11 percent |
| interludes | 375 s, 6 percent |

The memory beyond that of the particles is the memory of the field, of the record of the run and of the Bmad bunches of the interludes, of which each thread retains one, so that it increases with the number of threads ([the memory of the mode](../../docs/electrons-mode.md#el-size)). The estimate of the program for this run alone on these cores is 99 minutes. On a node of 128 cores the same run is about four times as fast and requires nearly twice the memory, and it gives the same result to every printed digit ([the phases of both runs](../../docs/performance.md#perf-electrons)).
