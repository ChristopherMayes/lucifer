# A post-saturation taper: heterogeneity as different elements

This example is the run of the example `steady_state` on a line whose last four undulator segments have a lower field. It shows how a taper is written: as elements of the lattice that differ. The example runs in one command, with Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot taper.stats.h5

The line is `taper.bmad`. Its first four FODO cells are those of the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), and its last two cells have a second undulator element, `UND2`. The beam is one slice in the steady state, with an energy of 5.80 GeV and a current of 3.0 kA, and the radiation has the wavelength 0.1 nm.

## The choices of the input file

- `lattice = "taper.bmad"` names the tapered line. Apart from `run.out_root`, the other keys are those of `steady_state` without its two dump keys, so the two runs have the same seed and the same load.
- In the lattice, `UND2: UND1, b_max = 0.99600 * ...` defines the second element with a `b_max`, and so an rms undulator parameter, that is lower by 0.4%. The line is `TAPERED: line = (4*FODO1, 2*FODO2)`, so the step is at $s = 38.0$ m, where the fourth cell ends.
- The input file has no key for an undulator and none for a taper. Every parameter of a segment is an attribute of its element, and the program derives the undulator parameter of each segment from the `b_max` and the `l_period` of that element ([write an undulator as an FEL segment](../../docs/fel-segment.md#ug-segment)).

## What the run shows

The plot command writes the summary figure `taper.png`. On the line without the taper the power saturates and then falls. The lower field of `UND2` restores the resonance for a beam that has lost energy to the radiation, so on the tapered line the power still grows at the exit. The largest power of the run is that of the end of the last undulator.

On the page of the example, the card `power` gives the power at the exit and the largest power with its position, and the page of `steady_state` gives the same rows for the line without the taper. The exit power of the tapered line is an order of magnitude above the exit power of the other line and several times its largest power.

The power of the two runs is identical in every bit at each record up to $s = 38.0$ m, and the first record that differs is the first one inside the first `UND2`, at $s = 38.045$ m. The two runs therefore differ in the taper alone.

The result that the run prints separates the power of the mode from the emission at wide angles of beamlets that each occupy one point of the grid, which no physical beam produces ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). Its rows `outside / inside` give the ratio of the power outside the split angle to the power inside it. At the exit the ratio is well under a percent, so the exit power is that of the mode.

## Run without the source filter

    lucifer lucifer.toml run.source_filter=false run.out_root=taper-unfiltered

The keys are set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)). Without the filter the same input file reports several percent more power at the exit, and the excess is the power outside the split angle.

The run takes about four seconds.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/taper.md).
