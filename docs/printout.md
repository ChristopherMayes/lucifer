---
tags: [reference]
---

(ug-output)=
# The printout

This page describes what a run prints, part by part, for a reader who has a printout or a log before them. A run prints a header, which states the settings and the quantities that follow from them, then the progress of the tracking, and then a closing block, which states the result, the time and the files written. The printout is written for a reader. Its units, its columns and its wording may change from one version to the next, and no program should read it. Each number that a program requires is in a file, at full precision ([](#ug-files)). The division is that of Tao, in which `show ele` is written for a reader and `show value` and pytao for a program, and the [validation suite](glossary.md#gl-validation-suite) accordingly reads the files of a run and never its printout.

The boxes below are those of the steady-state example, written from its log by `examples/run_examples.sh`. The version, the date and the host beside the logo, the estimate of the time, the progress, and the parts `timing` and `output` of the closing block are omitted, since they belong to the computer and the day:

```{include} generated/sample-output.md
```

The boxes are drawn in Unicode where the locale is UTF-8 and in ASCII elsewhere, and `--ascii` and `--unicode` select one. The columns are the same in both.

## The settings

The parts of the header stand in a fixed order: `files`, `lattice` beside `window`, `segments`, `beam` beside `field`, `run` beside `bmad`, `wake` beside `space_charge`, `derived`, `storage` and `work`. A line that explains the marks follows the box, and the warnings follow that line.

The `files` part names the input file, the lattice and the resolved input file. The `lattice` part states what the lattice file gave: its length, its elements, the elements that are [FEL segments](glossary.md#gl-fel-segment), and the reference energy `e_tot`. The `segments` part is printed where an FEL segment has an offset, a wavenumber `kx` or a kick ([](#ug-segment)), and it states those attributes for each such segment.

The parts `window`, `beam`, `field`, `run`, `bmad`, `wake` and `space_charge` are the tables of the input file. Each row is a key of that table under its own name, with its value and unit as the run uses it. A part shows the keys that the input file or the command line set, the keys that the program derived, and a short list of others that are always shown. The keys of `[beam.resample]` are in the `beam` part as `resample.<key>`. The parts `wake` and `space_charge` are printed where a key of either is shown or the chamber wake is on. In a run of more than one [slice](glossary.md#gl-slice) in which a slice holds more than one plane of the field, the `window` part has a row `field planes`, which is a count and not a key.

A mark at the right of a row states the origin of the value: `*` for a value that the program derived, `~` for one set on the command line, and no mark for one from the input file or a default.

The `noise` part under `field` holds the four keys of `[beam]` that set the start-up noise, `quiet_start`, `shot_noise`, `shot_noise_method` and `beamlet_min_electrons`, of which the first three are always shown. The part is not printed in the electrons mode, which reads none of them ([](electrons-mode.md#el-keys)).

The complete list of the settings is the file `<out_root>.resolved.toml`, which the run writes before it prints the header. It is an input file with every key filled, the defaults and the derived values included, and a comment after a value states that the value was derived or was set on the command line. The program run on that file repeats the run.

(ug-derived)=
## The derived quantities

The `derived` part holds what follows from the settings. On the left are lengths and counts: the energy of a photon of the wavelength `lambda0`, the Pierce parameter of the one-dimensional theory, the peak current, the rms size of the beam, the [window](glossary.md#gl-window), the [slice spacing](glossary.md#gl-slice-spacing), the cell of the grid, the edge of the [source filter](glossary.md#gl-source-filter), and the electrons, the [macroparticles](glossary.md#gl-macroparticle) and the [beamlets](glossary.md#gl-beamlet) of a slice. On the right are the Lorentz factor `gamma0` of the reference energy, the gain length and the cooperation length of the one-dimensional theory, and the ratios that state whether a setting is in proportion: $4\pi$ times the emittance over the wavelength, the slippage over the window, the cooperation length over the slice, the slippage of a step over a plane of the field, the beam size over the grid cell, the half width of the grid over the beam size, the electrons in a beamlet, and the gain length over the integration step. The row `beamlets / slice` gives the number of beamlets in the slice of the most charge, and the row `electrons / beamlet` gives the electrons of that slice divided by that number. Both rows are printed for a [quiet load](glossary.md#gl-quiet-start) that the program generates, and not in the electrons mode. A load of electrons from a bunch file adds two rows, the particles of the file in the window and the width of the kernel over the rms length ([](electrons-mode.md#el-file)). A bunch that the [resampler](glossary.md#gl-resampler) divides into slices adds the row `sampling window`, the length from which the particles of a slice are taken ([](#pl-window)). A row that has no meaning for the run, such as the window of a steady state, is not printed.

## The storage and the work

The `storage` part states, before any tracking, the size of what the run will write beyond its final files: the pulse file, with the number of slices that leave the window, the frames of `run.dump_at_comb`, the reductions of the field, and the memory that is resident on a [device](glossary.md#gl-device). Under `run.write_escaped` the first row is that of the pulse and escaped files together. A [comb](glossary.md#gl-comb) of zero is a frame at every integration step, so that the size of the frames is to be read before the run is made ([the input reference](input-reference.md#param-global-dump-at-comb), [](reading-output.md)). The part is omitted where the run writes none of these.

The `work` part states the number of threads, the integration steps, and the product of the macroparticles and the steps. It also states an estimate of the time of the [walk](glossary.md#gl-walk), at rates that were measured on the computer that the row names ([](performance.md#perf-estimate)).

(ug-warnings)=
## The warnings

A line that begins with `!` follows the header where a ratio is outside the range for which the defaults are derived, where a derived wavelength calls for attention or where nothing starts the radiation, and follows the closing block where the run measured one. The command `grep '^ !'` finds these lines in a log. No such line stops the run.

Before the tracking, the conditions are the following.

- The wavelength is derived in a steady state, whose gain is largest at a longer wavelength ([the input reference](input-reference.md#param-wavefront-lambda0)).
- The wavelength is derived from the energy of a bunch file, and the resonance at the energy of the lattice differs from it by more than the Pierce parameter, relative. The line gives the two wavelengths and the two energies.
- The run has more than one slice, its load is a [quiet load](glossary.md#gl-quiet-start) that the program generates, `beam.shot_noise` is false and the field has no seed. Nothing then starts the radiation.
- The slippage exceeds half the window, or the cooperation length is less than two slices. Both are tested in a run of more than one slice.
- The beam size is less than 3.5 grid cells, or the half width of the grid is less than 4.5 beam sizes.
- The gain length is less than five integration steps.
- The slippage of a step exceeds `run.step_slip_max` planes of the field ([the input reference](input-reference.md#param-global-step-slip-max)).
- The slice of the most charge has fewer than 128 beamlets, or, with `beam.shot_noise` on, less than one electron in a beamlet. Both are tested for a [quiet load](glossary.md#gl-quiet-start) that the program generates, and not in the electrons mode.
- A harmonic is carried with `beam.shot_noise` off, in a quiet load.
- The wisdom file holds no plan for the transform of the grid, and the plan that FFTW estimates is used. The line gives the command that measures the plan ([](#ug-cache)).

After the tracking, a line reports a power outside the split angle that exceeds a tenth of the power inside it, at the record where the mode had its peak or at the last record. Further lines name the thin slices at the peak of the mode, by index and position, each with its count of beamlets and its ratio of the two powers. At most eight are named, and one more line counts the rest. The dataset `run/n_thin_slice` of the [statistics file](glossary.md#gl-statistics-file) is their number.

A slice is thin where it carries charge and either holds fewer than 128 beamlets while it holds the electrons for 128, or has a power outside the split angle of more than a tenth of the power inside it. A slice of fewer electrons is not thin by its count, since the sample mode loads such a slice with fewer beamlets by design ([](shot-noise.md#shot-fewer)). A ratio of the window is a mean over the window, and a thin tail does not show in it. A beam that is read from a file with very different numbers of particles from slice to slice is the case in which the lines appear. Such a beam is loaded in the sample mode, which loads a slice from `beam.n_particle` and not from the numbers of the file ([](#ug-convergence)).

## The progress

In a log the progress is a table with one row at the end of each element, and one row every two seconds inside a long element: the percent of the line, `s`, the element, the step within it, the power, the energy, the bunching and the time elapsed. Each value has an SI prefix of its own, so that one column holds the kilowatts of the start-up and the gigawatts of saturation with the same number of digits. The distance `s` is that of Bmad, the arc length along the reference orbit. In a chicane the arc exceeds the chord that the light takes ([](#sec-phasing)).

On a terminal the table is replaced by one line that is rewritten in place: a bar with the percent, `s`, the element, the power, the energy, the bunching and the time. `--progress table` prints the table on a terminal as well, `--progress bar` the line in a log, and `--progress none` neither.

The columns of power, energy and bunching are filled at every setting of the comb `run.comb_ds_save`. Where the statistics file has a row at every record, the values are those of the current record. With `run.comb_ds_save < 0` they are those of the last element end, which are repeated in the rows inside the next element.

## The result

The `result` part states the light at the exit, the position at which the tracking ended, and the report of the run on its own convergence.

The first rows are the peak power in the window at the last record, the energy of the pulse, which is the energy in the window with that of the light that has left it, the energy in the window, and the bunching. The bunching is the mean over the slices of the window at the last record, without a weight.

The following rows separate the power of the field at the split angle. The split angle is the angle that the source filter protects, Eq. [](#eq-filter-edge) of [](#sec-source-filter), or `run.source_filter_angle` where the input file sets it, and it is reported whether the filter is on or off. The power inside the angle is that which couples to the mode. The power outside it is the emission of beamlets that each occupy one point of the grid, which no physical beam produces ([](#sec-convergence)). The rows `outside / inside` state the ratio of the two at the record where the mode had its peak and at the last record. The record of the peak is the first whose power inside the angle is within $10^{-12}$ of the largest along the line. After the last undulator that power is the same at the end of every element, to rounding, and the record is then the end of the undulator ([](validation.md#val-mode-peak)). In the steady-state example, with the filter on, the power outside the angle is a few thousandths of the power at the exit and about a thousandth of the power at saturation, and the page of the example records both ([](generated/examples/steady_state.md)).

Three groups of rows are printed where they apply: the energy of each harmonic that the slippage carried out of the window, with the number of slices that left, the particles that migrated, with the charge that was dropped, under `run.migrate`, and the largest differences of the single-precision copy under `run.fp32_check`.

The `timing` part gives the wall-clock time of the walk by phase, each with its share. A phase of less than 0.5% of the walk is counted in the row `other`. The part then gives the time of the walk with its ratio to the estimate of the header, and the time of the run, with the time of the completion of the pulse file where that is 0.5% of the run or more. A part `threads at work` follows where a key, the environment or the trial of the program set the threads of the loops over the planes of the field ([the input reference](input-reference.md#param-global-loop-threads)).

The `output` part lists the files that the run wrote, each with its size, and a series of frames as one row. The wake file, the file of `wake.write_kernels` and the file of the times of the threads are not in the list ([](#ug-files)).

## The same numbers in the statistics file

The numbers of the boxes are in the statistics file, at full precision and with their units ([](reading-output.md)). The settings are in `params/`, each key with an attribute `origin`. The derived quantities, the sizes of the pulse file and of the frames, and the counts are in `setup/`. The result is in `run/`, whose attributes `files` and `file_bytes` list the output, with the positions and the powers of the split under `run/z_mode_peak`, `run/power_inside_angle_peak`, `run/power_outside_angle_peak`, `run/wide_angle_ratio` and `run/wide_angle_ratio_last`. The arrays over the records and the slices are `field/total/power_inside_angle` beside `field/total/power`, and the angle is `field/total/split_angle`. The times and the number of threads are in `timing/`.

Four kinds of printed number are not in the statistics file: the size of the reductions of the field and the memory resident on a device, of the `storage` part, the particles migrated and the charge dropped, which the migration file holds, and the differences of the single-precision copy, which the file `<out_root>.fp32.txt` holds.

`--verbose` adds to the printout the messages of the setup and of the lattice parser of Bmad, which state how each derived value was obtained, and the table of the time of every phase.

A few texts of the printout are read by checks, above all the texts of the refusals. [](developing.md#dev-refusals) lists them and states the rule for a change to one.
