# A seeded steady-state FEL: the first example to run

The example runs in one command, with Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot steady_state.stats.h5

This is a seeded, single-slice FEL on the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis4: twelve helical undulator segments of 3.99 m with a period of 15 mm in 6 FODO cells, 57 m in all, resonant at 0.1 nm. A slice of a 5.80 GeV beam with a current of 3.0 kA, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5 is tracked through it with a 5 kW Gaussian seed at its waist. Nothing external is read. The program generates the quiet-start beam and the seed field from the namelist, and the lattice supplies everything else.

`current = 3000` in the `[beam]` table states the current in amperes. With no window stated, the run is the steady state: one slice, periodic in time, at that current. The input file gives no bunch charge and no bunch length ([the input reference](../../docs/input-reference.md)).

On this input the quiet start is exact to the initial bunching in the table, so the FEL grows from the seed and not from sampling noise. The power grows exponentially from the seed, saturates past the middle of the line, and falls back at the exit as particles rotate in the bucket. The gain length, the peak power with its position, and the exit power are in the table below on the example's page. The beam sizes start on the lattice's matched values, since `init_beam_distribution` generates the bunch from the Twiss in the lattice's `beginning` statement.

The two `dump_*_at` lines write the beam and the field at the third undulator, `steady_state-at9-UND.beam.h5` and `-at9-UND.wf.h5`, both openPMD. `at9` is the element index the locator resolved. Mid-run dumps are how a run is handed to another program or restarted from the middle, and a single slice keeps them under 1.5 MB here. The same two lines on the `../sase` window write about a hundred megabytes.

Read [reading an output file](../../docs/reading-output.md) for the stats file and the ten plot panels. The run reports the split between the mode and the wide-angle emission of the point beamlets. That emission comes from macroparticles that occupy one grid point each, and no real beam radiates it ([SASE convergence](../../docs/startup-noise.md)). The table gives the power outside the split angle over the power inside it, at the mode peak and at the exit. Both ratios are well under a percent, so the exit power is the mode. With the filter off the same input file reports more power at the exit and at the peak, and nearly half of that exit power is this emission.

The run takes about five seconds.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/steady_state.md).
