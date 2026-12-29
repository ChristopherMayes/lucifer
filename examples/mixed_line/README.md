# Two FEL methods in one line

This example runs the Aramis line with one undulator segment tracked by the unaveraged method and the other eleven by the averaged method, and then the same line with all twelve segments averaged. Its lattice is a model for a line whose segments are tracked by different methods. The example runs in two commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_averaged.toml
    python -m lucifer.plot mixed_line.stats.h5

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), the lattice of the Benchmark1-SASE case of Genesis 1.3 Version 4 (Genesis4): twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and each run is steady state: one slice with a current of 3.0 kA.

## The choices of the input files

- `lattice = "mixed.bmad"` names the mixed line. The FEL method is an attribute of an element, so a line whose segments are tracked differently is a line of elements that differ ([the method of a segment](../../docs/fel-segment.md#ug-methods)). `mixed.bmad` calls `../aramis.bmad`, defines `UNDU` as the undulator `UND` with `fel_method = unaveraged`, and places one `UNDU` at the head of the third FODO cell. The fifth of the twelve segments is therefore unaveraged, at the default of 20 substeps in a period ([the unaveraged mode](../../docs/unaveraged-mode.md#sec-unaveraged)).
- `run.source_filter = false` stands in both input files. The source filter acts on the averaged segments alone ([the source filter](../../docs/source-filter.md#sec-source-filter)). With the filter on it would act on eleven segments of one line and on twelve of the other, and the two runs would differ in more than the method of one segment.
- `beam.current = 3000` with no `[window]` table states the steady state of one slice, and `field.seed_power = 5e3` with `field.seed_waist_size = 30e-6` states a seed of 5 kW with a waist of 30 µm.
- The input files state no wake and no space charge. A run that combines an unaveraged segment with either is refused ([collective effects](../../docs/collective-effects.md#sec-collective)).
- `lucifer_averaged.toml` differs from `lucifer.toml` in two keys. `lattice = "mixed_averaged.bmad"` names a file that calls `mixed.bmad` and sets `UNDU[FEL_METHOD] = averaged`, and `run.out_root = "mixed_averaged"` names the files of the second run. The two runs therefore differ in the method of one segment and in nothing else.

## What the runs show

The plot command writes the summary figure `mixed_line.png` of the mixed run. On its logarithmic axis the power passes through the unaveraged segment, from 19 m to 23 m, with no step where the method changes.

The power, the bunching and the mean energy of the two statistics files are identical in every bit up to the last record before `UNDU`, and they differ from the first record inside it, at s = 19.045 m. Through the unaveraged segment the two powers separate by a few percent in $\ln P$, and they remain within a few percent of each other to the exit. The power is largest at the end of the same segment in both runs. The two methods share no approximation ([the unaveraged mode](../../docs/unaveraged-mode.md#sec-unaveraged)), and here the beam and the field pass from one to the other and back at the ends of an element.

On the page of the example the row `at the exit` of the card `power` gives the exit power of each run, and the row `FEL steps` of the card `run` shows that the one unaveraged segment has most of the steps of the mixed run. The part `timing` of the printout shows that it also has most of the run time. The mixed run also writes `mixed_line.ledger.txt`, the energy ledger of the unaveraged segment ([the energy ledger](../../docs/unaveraged-mode.md#sec-ledger)).

Without the filter the power outside the split angle at the exit is about equal to the power inside it in both runs, and each printout ends with a note that the ratio is above 0.1. The power outside the angle is the emission at wide angles of beamlets that each occupy one point of the grid, which no physical beam produces ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). The rows `exit power inside` and `exit power outside` of the card `mode and wide angle` give both parts for both runs, so that the difference between the two methods is read in the mode as well as in the total.

The validation suite runs a shorter line of the same kind, an unaveraged segment between two averaged ones, and requires that its exit power agree with that of the line with every segment averaged, that the rows of the ledger lie inside the unaveraged segment, and that a wake on that segment be refused ([a segment and a mixed line compared with the averaged model](../../docs/generated/validation-measured.md#val-levels-unaveraged-mixed)).

## Draw one run over the other

    python -m lucifer.plot compare mixed_line.stats.h5 mixed_averaged.stats.h5

The command writes `mixed_line-compare.png`, which draws the two runs on the same axes with their relative difference beneath each curve ([the comparison figure](../../docs/python.md#python-compare)). The difference of the power vanishes up to 19 m and remains within a few percent from there to the exit.

The mixed run takes a few seconds, and the all-averaged run about a second.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/mixed_line.md).
