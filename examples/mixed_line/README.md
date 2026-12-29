# Two FEL methods in one line

The example runs in two commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_averaged.toml
    python -m lucifer.plot mixed_line.stats.h5

The FEL method is an element attribute, so a line whose segments are tracked differently is a line of elements that differ. `mixed.bmad` calls `../aramis.bmad` for its parameters, defines `UNDU` as the same undulator carrying `fel_method = unaveraged`, and puts one `UNDU` in the third FODO cell. Eleven segments run the averaged default and the fifth runs unaveraged, integrating the real helical field with no period averaging (the manual's [unaveraged-mode section](../../docs/unaveraged-mode.md#sec-unaveraged)).

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis4: twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and each run is steady state: one slice with a current of 3.0 kA.

`lucifer_averaged.toml` is the all-averaged twin, which overrides that one element back to the default. The two runs differ in one segment's method and in nothing else.

On this input, a seeded steady state, the two runs are bit-identical up to the first record inside `UNDU`, at z = 19.045 m, and differ from there. The measured quantities are in the table below, the exit power of each run and the step count that the one unaveraged segment adds among them.

In the plot the log-power panel runs straight through the boundary at 19 to 23 m, with no step and no kink where the method changes, and saturation arrives at the same place on both lines. A difference of a few percent is not visible on a six-decade axis, which is why the table is the check and the plot is the sanity check.

The two curves are bit-identical up to the method boundary, which is the check that the mixing itself is what differs. Through the unaveraged segment they separate by a few percent in ln P, and they stay within that at the exit. Two formulations of the same physics, sharing no approximation, hand the same beam and field back and forth across an element boundary.

The cost is where the difference is spent. The one unaveraged segment takes most of the run's wall time at 20 substeps per period, and the eleven averaged segments share the rest. Per-element selection puts the expensive method in the segment where it is wanted and the cheap one everywhere else.

Collective effects are refused in a line with any unaveraged segment, so this example carries none, and the validation suite checks the refusal.

The validation suite runs the same configuration as its sandwich check. There the mixed line must agree with the all-averaged line at the exit, the energy ledger rows must appear only inside the unaveraged segment, and a wake on that segment must be refused ([validation](../../docs/validation.md)). This directory is the runnable version of that check.

The run reports the split between the mode and the wide-angle emission of the point beamlets. That emission comes from macroparticles that occupy one grid point each, and no real beam radiates it ([SASE convergence](../../docs/startup-noise.md)). At the exit the power outside the split angle is several times the power inside it in both runs, so most of each exit power is that emission. The table carries the exit power inside and outside the split for both runs, so the difference between them can be read in the mode as well as in the total. Both input files state `run.source_filter = false`, so the two FEL methods compare like for like. The filter reaches the averaged elements only and would filter eleven segments of one line and twelve of the other.

The run takes a few seconds, and the averaged twin about a second.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/mixed_line.md).
