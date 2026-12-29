# Chamber wakes on the SASE run

This example is the run of the example `sase` with the wakes of the vacuum chamber: the resistive wall of a copper chamber of 0.5 mm radius, the gap of the undulator and a rough surface of 100 nm amplitude. The three wakes are transcribed from Genesis 1.3 Version 4 (Genesis4) and act as a rate of energy loss of each slice ([the wakes of the vacuum chamber](../../docs/collective-effects.md#sec-wakes)). The example runs in one command, with Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot sase_wake.stats.h5

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis4: twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, with a uniform current of 3.0 kA over a window of 96 slices of 3 wavelengths.

## The choices of the input file

The input file is that of the example `sase` with the table `[wake]` added ([the table `wake`](../../docs/input-reference.md#input-wake)).

- `wake.on = true` turns the chamber wake on.
- `wake.radius = 0.5e-3` and `wake.material = "CU"` state the resistive wall, and the material sets the conductivity and the relaxation distance of copper. The radius is chosen small. At 5.8 GeV and 0.1 nm the wake of a chamber of ordinary radius is small, and this radius makes its effect visible in one run.
- `wake.gap = 0.5e-3` and `wake.lgap = 0.015` add the geometric wake of the undulator gap, by the gap and the period of the gaps.
- `wake.hrough = 100e-9` and `wake.lrough = 100e-6` add the wake of the surface roughness, by its amplitude and its period.

## What the run shows

The run writes the rate of energy loss of each slice to `sase_wake.wake.txt` ([the files of a run](../../docs/command-line.md#ug-files)), from 1.95 keV/m to 121.5 keV/m across the window. The slices at the head lose the least, since the wake is causal and the head has little charge ahead of it.

The plot command writes the summary figure `sase_wake.png`. In its panel of the beam energy the mean energy falls along the 57 m by several times the initial energy spread. The card `beam energy` of the page gives the fall in the row `mean, exit minus start` and its variation across the window in the row `span over slices, exit`. The radiation is still amplified, to an exit power below that of the example `sase`, which the card `power` gives in the row `at the exit`. The power of an unseeded run depends on the grid and on the number of macroparticles of its input file ([Set up a run that starts from noise](../../docs/unseeded-run.md#ug-convergence)).

The result that the run prints separates the power of the mode from the emission at wide angles of beamlets that each occupy one point of the grid, which no physical beam produces ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). Its rows `outside / inside` give the ratio, which at the exit is a few percent, so the exit power is that of the mode. The effect of the wake is read from the energy of the beam, which the split does not change.

The example `bmad_wake` applies the same resistive-wall wake as a short-range wake of Bmad elements and compares the two implementations.

## Run without the source filter

    lucifer lucifer.toml run.source_filter=false run.out_root=sase_wake-unfiltered

The keys are set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)). Without the filter the same input file reports nearly a hundred times the exit power, almost all of it outside the split angle.

The run takes less than a minute.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/sase_wake.md).
