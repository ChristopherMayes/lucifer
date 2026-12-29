# The FEL with no period averaging

This example runs one seeded undulator segment in a steady state with the unaveraged method, which integrates the particles through the field of the undulator with no average over a period and no resonance approximation, and then the same segment with the averaged method. The example runs in two commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_averaged.toml
    python -m lucifer.plot unaveraged.stats.h5

The line is one undulator segment of the Aramis line ([`../aramis.bmad`](../README.md#the-aramis-line)): a helical undulator of 3.99 m with a period of 15 mm and an rms undulator parameter of 0.849, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and each run is steady state: one slice with a current of 3.0 kA.

## The choices of the input files

- `lattice = "seg1.bmad"` names the segment. The method is the attribute `fel_method = unaveraged` of the undulator `UND` in that file ([the method of a segment](../../docs/fel-segment.md#ug-methods)). The coupling factor of the averaged model is not among the inputs of this method ([the unaveraged mode](../../docs/unaveraged-mode.md#sec-unaveraged)).
- `run.unaveraged_steps_per_period` and `run.unaveraged_ramp_periods` act on every unaveraged element. Neither is set, so the run takes the defaults: 20 substeps in a period, and a $\sin^2$ ramp of the field over 2 periods at each end of the element ([the substep](../../docs/unaveraged-mode.md#sec-unavg-step)).
- `beam.current = 3000` with no `[window]` table states the steady state of one slice, and `field.seed_power = 5e3` with `field.seed_waist_size = 30e-6` states a seed of 5 kW with a waist of 30 µm.
- `run.write_diag = true` writes the text file `<out_root>.diag.txt`, one row for each slice at each record ([the files of a run](../../docs/command-line.md#ug-files)).
- `lucifer_averaged.toml` differs from `lucifer.toml` in three keys. `lattice = "seg1_averaged.bmad"` names a file that calls `seg1.bmad` and sets `UND[FEL_METHOD] = averaged`, and `run.out_root = "averaged"` names the files of the second run. `run.source_filter = false` turns the source filter off, since the filter acts on averaged segments alone and the unaveraged method forms no source to filter ([the source filter](../../docs/source-filter.md#sec-source-filter)). Neither run is then filtered.

## What the runs show

The plot command writes the summary figure `unaveraged.png` of the unaveraged run. One segment is about three gain lengths of the one-dimensional theory, so the run does not leave the lethargy regime: the power falls below the power of the seed while the seed diffracts, and exponential growth is only beginning at the exit.

The powers of the two runs at the exit of the segment agree in $\ln P$ to less than one part in a thousand. On the page of the example the row `at the exit` of the card `power` gives the exit power of each input file. The two methods share no approximation, so the agreement is a test of the coupling factor that the averaged method takes as an input ([the unaveraged mode](../../docs/unaveraged-mode.md#sec-unaveraged)). The validation suite measures that factor itself with a pair of probes, and it agrees with the closed form to better than one part in a thousand ([the coupling factor compared with the closed forms](../../docs/generated/validation-measured.md#val-levels-unaveraged-coupling)).

The unaveraged run also writes `unaveraged.ledger.txt`, the energy ledger: one row at each record, with the energy of the beam relative to the reference, the energy of the field in the window and the further terms of a sum that is conserved ([the energy ledger](../../docs/unaveraged-mode.md#sec-ledger)). The validation suite checks the conservation of that sum in a steady state with a strong seed ([the energy ledger in a steady state](../../docs/generated/validation-measured.md#val-levels-unaveraged-ledger)).

The example `mixed_line` makes the same comparison over the whole Aramis line, with one segment unaveraged among eleven averaged ones.

## Draw one run over the other

    python -m lucifer.plot compare unaveraged.stats.h5 averaged.stats.h5

The command writes `unaveraged-compare.png`, which draws the two runs on the same axes with their relative difference beneath each curve ([the comparison figure](../../docs/python.md#python-compare)). The two powers differ by less than one percent along the whole segment.

The unaveraged run takes about two seconds, and the averaged run less than a second.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/unaveraged.md).
