# The same wake through Bmad's own machinery

This example applies the resistive-wall wake of the example `sase_wake` as a short-range wake of Bmad elements, in place of the chamber wake transcribed from Genesis 1.3 Version 4 (Genesis4), and runs the transcribed wake beside it for comparison. The example runs in two commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_transcribed.toml
    python -m lucifer.plot bmad_wake.stats.h5

The line is the Aramis line of [`../aramis.bmad`](../README.md#the-aramis-line), which `wake_lattice.bmad` calls, the lattice of the Benchmark1-SASE case of Genesis4: twelve helical undulator segments of 3.99 m with a period of 15 mm in a FODO channel of 57 m, resonant at 0.1 nm. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, with a uniform current of 3.0 kA over a window of 96 slices of 3 wavelengths.

## The choices of the input files

- `lucifer.toml` has no table `[wake]`. Its wake is in its lattice, `wake_lattice.bmad`, which gives every element an `sr_wake` with the `z_long` table `ztable.wake`, and `bmad.sr_wakes_on` is true by default ([element wakes](../../docs/input-reference.md#element-wakes)).
- `wake_lattice.bmad` replaces the drifts of the Aramis line by pipes of the same lengths, since a drift of Bmad accepts no wake. An undulator applies the wake to the whole window as one kick at the middle of the element, and a quadrupole or a pipe applies it through `track1_bunch` of Bmad ([the wakes of Bmad elements across the window](../../docs/collective-effects.md#sec-seamwake)).
- `ztable.wake` is the resistive-wall wake function of Bane and Stupakov for a copper chamber of 0.5 mm radius. It was written by a run with `wake.write_kernels` and then converted to the conventions of Bmad: the sign is that of a table, which is positive for a deceleration, the value at zero distance is not halved, the causal side is at z < 0, and the table extends beyond the window with zeros. The header of `wake_lattice.bmad` describes the conversion.
- `lucifer_transcribed.toml` differs from `lucifer.toml` in two things. Its lattice is `../aramis.bmad`, without a wake on any element, and it has the table `[wake]` with `on = true`, `radius = 0.5e-3` and `material = "CU"`, which is the same chamber in the transcribed model ([the wakes of the vacuum chamber](../../docs/collective-effects.md#sec-wakes)). The beam, the window, the grid and the random seed are the same, so the two runs differ in the implementation of the wake alone. The example `sase_wake` is not the run for comparison, since it adds the wakes of the gap and of the roughness, which this table does not contain.

## What the runs show

The plot command writes the summary figure `bmad_wake.png`, in which the mean energy of the beam falls along the line. The card `beam energy` of the page gives the change of the mean energy at the exit for the two input files in the row `mean, exit minus start`, and the two values differ by less than one percent.

The transcribed model applies the wake at each integration step, and the `z_long` table of Bmad applies it once in each element. The transcribed model also interpolates the currents of the slices with zeros beyond the head of the window, which leaves a deficit of half a slice of charge at the head ([the wakes of the vacuum chamber](../../docs/collective-effects.md#sec-wakes)). Slice by slice, without the 16 slices at the head of the window, the energy changes of the two runs agree to 0.7% on average and 2.0% at worst.

The result that each run prints separates the power of the mode from the emission at wide angles of beamlets that each occupy one point of the grid, which no physical beam produces ([convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). The rows `outside / inside` of the card `mode and wide angle` give the ratio, which at the exit is a few percent in both runs, so the exit powers are those of the mode. The comparison of the two implementations is made on the energy loss of the beam, which the split does not change.

## Write the transcribed kernels to a file

    lucifer lucifer_transcribed.toml wake.write_kernels=kernels.txt run.out_root=transcribed-kernels

The key is set on the command line after the input file ([a key set on the command line](../../docs/command-line.md#ug-override)). Setup then writes the three transcribed kernels to `kernels.txt` as functions of the distance behind the source ([`wake.write_kernels`](../../docs/input-reference.md#param-write-wake-kernels)). The first of them is the function from which `ztable.wake` was converted.

## Run without the source filter

    lucifer lucifer.toml run.source_filter=false run.out_root=bmad_wake_nofilter

Without the filter the run reports more than twenty times the exit power, of which more than nine tenths is outside the split angle, and `lucifer_transcribed.toml` does the same with this key.

Each run takes less than a minute.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/bmad_wake.md).
