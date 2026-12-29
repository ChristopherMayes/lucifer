# Spontaneous emission on Bmad's own switches

This example applies the loss of energy to spontaneous emission, and the quantum fluctuations of that emission, in a seeded steady-state run through the two radiation switches of Bmad. Its input files are a model for a run with radiation, and the rate of the loss is measured on the beam. The example runs in two commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_damping_only.toml
    python -m lucifer.plot spontaneous.stats.h5

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis 1.3 Version 4 (Genesis4): twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and each run is steady state: one slice with a current of 3.0 kA.

## The choices of the input files

Both files state the beam, the seed and the grid of the example `steady_state`, which has neither switch and is the control of the comparison. Their choices are in the table `[bmad]` ([Bmad's own switches](../../docs/input-reference.md#input-bmad)).

- `bmad.radiation_damping_on = true` applies the classical loss of energy to every particle in the FEL elements. Without the switch the averaged model emits the radiation and takes no energy from the beam for it ([spontaneous emission](../../docs/unaveraged-mode.md#sec-spontaneous)).
- `bmad.radiation_fluctuations_on = true` adds the quantum fluctuations of the emission. One random number is drawn for each beamlet, since independent kicks of the particles of a beamlet would destroy the cancellation of the quiet start. For the same reason the switch is refused together with `run.migrate = true`.
- `lucifer_damping_only.toml` differs from `lucifer.toml` in one choice: it leaves `bmad.radiation_fluctuations_on` at its default, false.

The two switches are those of Bmad, which Tao sets as well, and both are off by default. Lucifer has no switch and no default of its own for the radiation. The optional module `&sponrad` of Genesis4, which is off by default as well, corresponds to them.

## What the runs show

The plot command writes the summary figure `spontaneous.png`. Its panel of the beam energy draws the change of the mean energy, which falls linearly from the start of the line. Over the first 20 m the seed is amplified to a few megawatts only, and the energy that the beam gives to the field is negligible, so the slope there is that of the radiation.

The page of the example gives the measurements of both runs side by side, and its card `beam energy` holds the mean energy and the slice spread at the start and at the exit. The fluctuations change the slice spread at the exit by about one percent. At 0.1 nm the spread that they add over the line is small compared with the spread that the beam has at the start and with the several times larger spread that the FEL produces by saturation. The exit is past saturation, and the exit powers of the two runs differ by several percent. The largest power of both runs, in the row `largest` of the card `power`, is lower than that of `steady_state` by about a quarter.

The result that each run prints separates the power of the mode from the emission of the point beamlets at wide angles ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). In its rows `outside / inside`, the power outside the split angle is below one percent of the power inside it at the mode peak and at the exit, so the exit power is that of the mode. The rate of the loss is measured on the energy of the beam, which the split does not concern.

## Measure the rate of the loss

The rate is the slope of a linear fit of the mean energy of the slice, `beam/slice/energy` of the statistics file, as a function of `coords/s` over the first 20 m, divided by the fraction of the line that is undulator, which is 47.88 m of 57 m.

| run | $d\langle E\rangle/ds$ per meter of undulator | relative to the classical rate |
|---|---|---|
| `lucifer_damping_only.toml` | -0.03073 $m_e c^2$ | 100.4% |
| `lucifer.toml`, both switches | -0.03053 $m_e c^2$ | 99.7% |
| `steady_state`, neither switch | -0.00006 $m_e c^2$ | 0.19% |

The classical rate $\tfrac{2}{3} r_e \gamma^2 k_u^2 a_w^2$ is 0.030616 $m_e c^2$ per meter of undulator at these parameters, and the run with the damping alone reproduces it to 0.4%. The last row is the control. With both switches off the same fit gives a fifth of a percent of that rate, which is the energy that the beam gives to the field at the start of the gain and is not radiation. Over the whole line the classical loss is 1.47 $m_e c^2$ in 47.88 m of undulator. The row `mean, exit minus start` of the card `beam energy` holds a larger loss, since by the exit the beam has also given energy to the field, and the two are separated only before the gain.

The validation suite makes the same comparison with no FEL model, under the `runge_kutta` tracking of Bmad, which reproduces the classical rate to about one part in ten thousand ([the loss of energy to spontaneous emission](../../docs/generated/validation-measured.md#val-levels-spontaneous-loss)).

## Run without the source filter

    lucifer lucifer.toml run.source_filter=false run.out_root=spontaneous-unfiltered

The keys are set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)). Without the filter the same input file reports about a third of its exit power outside the split angle.

Each run takes about five seconds.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/spontaneous.md).
