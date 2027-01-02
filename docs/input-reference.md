---
tags: [reference]
---

# Input reference

This page states what each key of the input file does, what the program does where the key is not set, and what refuses its value. The type, the default, the unit, the bounds and the short meaning of every key are in the tables of the page. The text below a table adds what a row cannot hold, and a key without text is described by its row.

A run is described by one TOML file. Its top level names the lattice, and each of its tables sets one part of the run:

| Table | Subject |
|---|---|
| [the top level](#input-top) | The one key `lattice`, the Bmad lattice file |
| [`[run]`](#group-fel-params) | The models of a step, the part of the line that is tracked, the output, the [backend](glossary.md#gl-device) and the check instruments |
| [`[window]`](#param-slicing) | The longitudinal discretization: the time [window](glossary.md#gl-window) and the [slice spacing](glossary.md#gl-slice-spacing) |
| [`[beam]`](#group-fel-beam-init) | The description of the bunch, its files, and the [load](glossary.md#gl-load) |
| [`[beam.resample]`](#input-beam-resample) | The [resampler](glossary.md#gl-resampler) of a bunch file |
| [`[field]`](#group-fel-wavefront-init) | The field at the start, its grid and its propagator |
| [`[wake]`](#input-wake) | The wake of the vacuum chamber |
| [`[space_charge]`](#input-space-charge) | The solver of the space charge |
| [`[bmad]`](#input-bmad) | The switches of Bmad that Lucifer honors |

The [FEL segments](glossary.md#gl-fel-segment) and the space charge of an element are set in the lattice ([](#lattice-attributes)).

A key that the program does not know, a key in the wrong table, a value of the wrong type and a value outside the bounds of the table are refused when the file is read, and the message states the table in which the key belongs or the keys of the table named. The order of the tables and of the keys in a table has no effect. A key may also be set on the command line, where the same rules apply ([](command-line.md#ug-override)). A value that the program derives is marked in the header of the printout and stated in `<out_root>.resolved.toml` ([](printout.md)).

The tables are generated from the schema of the program, which `lucifer --schema <file>` writes as JSON Schema. The Python package contains that schema as `python/lucifer/schema.json`, and an editor that reads JSON Schema validates an input file with it as the file is typed. `lucifer.Input` is the same schema as typed Python ([](python.md)).

(input-top)=
## The top level

```toml
lattice = "aramis.bmad"
```

```{include} generated/input-keys.md
:start-after: <!-- begin keys-top -->
:end-before: <!-- end keys-top -->
```

An input file without the key is refused.

(group-fel-params)=
## `[run]`

```toml
[run]
out_root = "fel_td"
```

```{include} generated/input-keys.md
:start-after: <!-- begin keys-run -->
:end-before: <!-- end keys-run -->
```

### The models

(param-global-interlude-model)=
**`run.interlude_model`** selects the model of the elements between the [FEL segments](glossary.md#gl-fel-segment). Under `"bmad"`, the default, these elements form the [seam](glossary.md#gl-seam): Bmad tracks the particles, and the field is propagated over the same length ([](#sec-seam)). Under `"genesis"` each element is one [interlude](glossary.md#gl-interlude) step transcribed from Genesis4, which serves to measure the effect of the seam ([](#sec-interlude)). The slippage schedule is the same under both. A bend or a patch is refused under `"genesis"`, and so is a positive [`run.interlude_ds_step`](#param-global-interlude-ds-step).

(param-global-transport-model)=
**`run.transport_model`** selects the transverse map of the averaged segments. Under `"bmad"`, the default, it is the map of Bmad for a periodic undulator ([](#sec-undbmad)). Under `"genesis"` it is the map of Genesis4 ([](#sec-natfocus)), and the rate of the phase is formed as Genesis4 writes it, in the averaged segments and in the interlude model `"genesis"` ([](validation.md#val-phase-rate)). The value `"genesis"` serves the comparisons with Genesis4, whose [tiers](glossary.md#gl-tier) set it. It is refused for an averaged segment with a `tilt` and on the device. The unaveraged mode has no transverse map, and the key does not act on it. [](validation.md#val-transport-maps) records a comparison of the two maps.

(param-global-unaveraged-steps-per-period)=
**`run.unaveraged_steps_per_period`** is the number of [substeps](glossary.md#gl-substep) in one undulator period of an unaveraged segment ([](#sec-unavg-step)). A value below 10 is refused. An averaged segment takes its step from its `ds_step` or its `num_steps` ([](#sec-element)).

(param-global-unaveraged-ramp-periods)=
**`run.unaveraged_ramp_periods`** is the length, in undulator periods, of the [ramp](glossary.md#gl-ramp-end) of the undulator field at each end of an unaveraged segment ([](#sec-unavg-step)). The value 0 takes the default of 2, and the [statistics file](glossary.md#gl-statistics-file) then records 2. A hard edge is obtained by the value `-1` alone. Two ramps that together are longer than the segment are refused when the [walk](glossary.md#gl-walk) reaches the segment, and a run with [`run.load_only`](#param-global-load-only) does not detect them.

(param-global-source-model)=
**`run.source_model`** selects the source of the field equation. Under `"deposit"`, the default, each particle deposits its source on the transverse grid ([](#sec-field)). Under `"coherent"` the source of a [slice](glossary.md#gl-slice) is one Gaussian that has the bunching and the second moments of the slice ([](#sec-coherent-source)). The value `"coherent"` turns the [source filter](glossary.md#gl-source-filter) off. It is refused with an unaveraged segment, with harmonics, with two polarizations, with the [spectral propagator](glossary.md#gl-propagator), on the device, with `run.fp32_check` and for a start without a seed or a field file. The run stops at a slice whose transverse profile is measurably not Gaussian.

### The source filter

(param-global-source-filter)=
**`run.source_filter`** multiplies the transverse Fourier transform of the source by a sigmoid that suppresses the emission at wide angles ([](#sec-source-filter)). The field itself is not multiplied. The filter acts on the averaged segments. It does not act on an unaveraged segment, and `run.source_model = "coherent"` turns it off. Neither combination is refused, and a message under `--verbose` states each. The reason for which the filter is on by default is given in [](#sec-convergence), and its measurements are in [](startup-noise.md).

**`run.source_filter_angle`** is the angle, in radians, at which the sigmoid is one half. Where it is 0, the edge is derived from the protected angle, Eq. [](#eq-filter-edge) of [](#sec-source-filter), and from `run.source_filter_tolerance`. The derivation is refused for a beam without transverse size or without current. A stated angle also replaces the protected angle as the angle at which the statistics divide the power of the field, whether the filter is on or off. `setup/filter_edge_from` of the statistics file states what placed the edge: `tolerance`, `angle` or `cuts`. `setup/filter_mode_angle` and `setup/filter_rho_angle` hold the two angles of the derivation, except where the cuts place the edge.

**`run.source_filter_tolerance`** is the largest fraction of the intensity of the source that the filter may remove within the protected angle. At the default of 0.75 the edge is at the protected angle, and a smaller value moves the edge outward, by Eq. [](#eq-filter-tolerance) of [](#sec-source-filter). The key has no effect where the input file states the angle or the cuts.

**`run.source_filter_width`** is the width of the sigmoid as a fraction of its edge. Two values are refused: a width for which no edge satisfies the tolerance, and a width for which the sigmoid on the axis is below 0.99, which is a width above 0.217. The message states the largest width that is accepted. The second refusal does not apply where the input file states the cuts.

**`run.source_filter_xcut`** and **`run.source_filter_ycut`** place the edge in the two planes in the unit of Genesis4, in which 1 is the angle $\lambda/\Delta x$ of a grid of cell $\Delta x$. They serve the comparison with Genesis4 ([](validation.md#val-source-filter)). The two must be stated together. One without the other is refused where the filter is on, because an edge at zero removes the whole source. The two are also refused together with `run.source_filter_angle`.

**`run.source_filter_mutate`** multiplies the propagated field by the sigmoid in place of the source. It serves the [validation suite](glossary.md#gl-validation-suite), which shows with it that the check of the filter can fail.

### The integration step and the interlude pieces

(param-global-interlude-ds-step)=
**`run.interlude_ds_step`** divides each element of length $L$ between the FEL segments into $\max(1, \lfloor 1.01\,L/\mathrm{ds}\rfloor)$ pieces, where $\mathrm{ds}$ is the value of the key, so that rows of the statistics and frames are written along the element. In each piece the beam is tracked, the field is propagated, the reference phase advances and the slippage of the piece is applied ([](#sec-seam)). At 0, the default, an element is tracked whole. An element with a short-range wake of Bmad is also tracked whole while `bmad.sr_wakes_on` is set. `setup/n_interlude_piece` of the statistics file records the number of pieces. A positive value is refused with `run.interlude_model = "genesis"`.

(param-global-step-slip-max)=
**`run.step_slip_max`** is the largest slippage of one integration step that is accepted, in planes of the field ([](#sec-element)). It applies to a run of more than one slice whose beam has noise: a load with `beam.shot_noise` on or `beam.quiet_start` off, the electrons mode, or a beam from `beam.file`. A step beyond the bound is refused, and the message states the largest `ds_step` and the smallest `window.n_wavelength` that are accepted. A [quiet load](glossary.md#gl-quiet-start) without shot noise is accepted with a warning. The value 0 accepts any step. A derived step is within the bound, unless the slippage of a single period exceeds it. `setup/step_slip` and `setup/step_from` of the statistics file record the slippage of a step and what set the step: `lattice`, `gain`, `slice` for a derived step that this bound limits, or `bmad` where the lattice states no step and none can be derived.

### The plans of the transform and the threads

(param-global-fft-plan)=
**`run.fft_plan`** selects the plan by which FFTW carries out the transverse transform of a plane of the field ([](#sec-numerics)). `"wisdom"`, the default, takes the plan that the source records for the FFTW of the build and a square grid of a power of two from 32 to 2048 points, then a plan of the wisdom file ([`run.fft_wisdom_file`](#param-global-fft-wisdom-file)). Where neither has one, the plan is that of `"estimate"`, and a warning states the command that makes one. `"estimate"` is the plan that FFTW chooses without timing. `"measure"` is a plan that is timed in the run itself, and the last bits of the results may then differ from run to run. The resolved input file and `setup/fft_plan` of the statistics file state the plan that was made.

(param-global-fft-wisdom-file)=
**`run.fft_wisdom_file`** is the file of measured plans from which `run.fft_plan = "wisdom"` takes a plan that the source does not record. `"cache"`, the default, is the file that the environment variable `LUCIFER_FFT_WISDOM_FILE` names, and where the variable is not set it is the file of the cache directory whose name contains the version and the signature of the FFTW of the build ([](#ug-cache)). An empty value, of the key or of the variable, is no file. The command `lucifer --fft-wisdom [<points> ...]` writes the file `"cache"`, and a run reads it once and does not write it.

(param-global-loop-threads)=
**`run.field_solve_loop_threads`** and **`run.stats_loop_threads`** are the numbers of threads at work in the loops of the field solve and of the stats record over the slices. At 0, the default, the program chooses each number in a trial over the first steps ([](performance.md#perf-field-loop-threads)). The number of the field solve applies to the drift of the field between segments as well. The keys act only under the static schedule, which the program sets for slices of nearly equal numbers of particles ([](performance.md#perf-thread-balance)), and the environment variable `LUCIFER_PLANE_THREADS` takes their place where it is set. The printout and `timing/` of the statistics file state both numbers and what set them.

### The part of the line that is tracked

(param-global-track-start)=
**`run.track_start`** and **`run.track_end`** limit the tracking to a part of the lattice. Each is a locator of an element in the syntax of Bmad, and both elements belong to the part. A locator that matches no element, more than one element or an element that is not tracked is refused, and so is a start after the end. The slippage, the phasing between the segments and the geometry of the breaks are computed for the whole lattice at every setting. A run of the first part of a line and a run of the second that continues from its files therefore compose to the run of the whole line ([](validation.md#val-the-programs-own-identities)).

(param-global-continuation)=
**`run.continuation`** states the purpose of the files `beam.file` and `field.file`. With the key off, the files initialize a new run: the reference phase and the [slippage residual](glossary.md#gl-slippage) begin at zero, a [checkpoint](glossary.md#gl-checkpoint) group in either file is ignored, and a beam file written inside an undulator is refused. With the key on, the run continues the one that wrote the files. Both files are then required, they must be the two files of one checkpoint, and `run.track_start` must name the element after the one that the checkpoint completed. Any other case is refused before the tracking. Where the lattice states no step for its FEL elements, the step is derived again from the beam of the dump ([](#sec-element)). The two runs then compose to the run of the whole line where both derive the same step, and the `ds_step` of the lattice makes the step the same in every case. The contents of the group and the conditions are in [](reading-output.md).

(param-global-load-only)=
**`run.load_only`** ends the run after the header. The run parses the lattice, derives the quantities that the input leaves unset, loads the beam and the field, and prints the header of a full run ([](printout.md)). It writes the initial state as `<out_root>-initial.beam.h5` and `<out_root>-initial.wf.h5`, which a later run can read, and a [statistics file](glossary.md#gl-statistics-file) that contains `params/` and `setup/` and no record. A condition that is examined only when an element is tracked is not found by such a run. **`run.write_initial`** writes the same two files in a run that tracks.

**`run.reference_run`** permits a lattice in which no element has an FEL method, which is otherwise refused. Bmad then tracks every element, and the field propagates without interaction. A lattice that has [FEL segments](glossary.md#gl-fel-segment) is tracked in the same way with the key on and off, so that the key does *not* remove their interaction.

**`run.ran_seed`** is the one seed of the generation of the bunch, of the [resampler](glossary.md#gl-resampler) and of the shot noise. With the value 0 the seed is taken from the clock, so that two runs of one input file differ.

### The records and the dumps

(param-global-comb-ds-save)=
**`run.comb_ds_save`** sets the positions of the [comb](glossary.md#gl-comb), at which a row of the statistics file is recorded. The name and the meaning are those of `ds_save` in the `bunch_track_struct` of Bmad, except that the end of an element is a row at every setting. At 0, the default, every position that the tracking reaches is a row. A positive value records a row where $s$ has advanced by that length since the last row, and a negative value records the ends of the elements alone. The key selects among the positions that are reached and adds none. An FEL element reaches one position for each `ds_step`, and any other element its end alone, unless [`run.interlude_ds_step`](#param-global-interlude-ds-step) divides it.

(param-global-dump-beam-at)=
**`run.dump_beam_at`** and **`run.dump_field_at`** name the elements at whose ends the beam and the field are written, in the files `<out_root>-at<n>-<element>.beam.h5` and `.wf.h5`, where `<n>` is the index of the element in the lattice. Each key is a locator in the syntax of Bmad or a list of at most 40, and a locator such as `undulator::*` may match several elements. A locator that matches no element of the lattice is refused. No file is written for an element outside the part of the line that is tracked, or for a marker or another element without length. The files are openPMD ([](#sec-pardump), [](#sec-openpmd)).

(param-global-dump-at-comb)=
**`run.dump_at_comb`** writes the beam and the field as a [frame](glossary.md#gl-frame) at every row of the comb, in the files `<out_root>-<record>.beam.h5` and `<out_root>-<record>.wf.h5`. The number `<record>` has six digits and is the index of the row, so that a frame and its row have one index. `run.comb_ds_save` therefore sets the spacing of the frames, and at 0 a frame is written at every integration step. The `storage` part of the header states the number and the size of the frames before the tracking. The frames do not change the results of the run. The attributes of a frame, the coordinates that it contains and its use as the start of a run are described in [](reading-output.md).

**`run.dump_slice_first`** and **`run.dump_slice_last`** limit the frames of `run.dump_at_comb` to a range of [slices](glossary.md#gl-slice), in the order of the [window](glossary.md#gl-window). The files state the range as `sliceFirst` and `sliceLast`. A frame of a part of the window contains no checkpoint, so that a run cannot be continued from it. The other dumps contain the whole window at every setting. A range that is not inside the window, or whose first slice is after its last, is refused, whether frames are written or not. The time taken by such frames is recorded in [](performance.md#perf-frames-slab).

(param-global-dump-reduced)=
**`run.dump_reduced`** writes projections of the field to the statistics file at every record, for each harmonic and each polarization of the [field set](glossary.md#gl-field-set): the intensity over the transverse grid summed over the window, the intensity as a function of the slice and of $x$ or $y$, and the complex field on the axis of each slice. The datasets are defined in [](BMAD-STATS-EXT-FEL.md), rule F16, and described in [](reading-output.md). The `storage` part of the header states their size before the tracking. The key is refused with a field that is coarser than the slices ([](spectral-field.md#spectral-coarse)).

(param-global-record-environment)=
**`run.record_environment`** adds the name of the user and the working directory to the group `meta/` of the statistics file. With the key off, which is the default, nothing that the program adds to the file identifies a person ([](#sec-meta)).

### The light that leaves the window

(param-global-keep-escaped-field)=
**`run.keep_escaped_field`** retains each plane of the field that the slippage carries beyond the head of the window, in the escaped-field [bank](glossary.md#gl-bank), and writes the whole pulse at the exit as `<out_root>-pulse.wf.h5` ([](#sec-stats)). It is on by default. A run from which no light leaves writes no such file. The `storage` part of the header states the number of slices that will leave and the size of the file. The energies `escaped_energy` and `pulse_energy` are recorded with the key off as well. Backward slippage is refused with the bank on. On the [device](glossary.md#gl-device) under the slice [propagator](glossary.md#gl-propagator) the program turns the bank off, and an input that sets the key to true is refused.

(param-global-write-escaped)=
**`run.write_escaped`** writes in addition the file `<out_root>-escaped.wf.h5`, which contains each plane as it was when it left the window. The group `lucifer/escaped` of the file has the rows of the group `lucifer/pulse` of the pulse file: the position at which each plane left, and its moments. The key is off by default, since the pulse contains the same light at the exit. It is refused with `run.keep_escaped_field = false`, and on the device under the slice propagator.

### Migration

(param-global-migrate)=
**`run.migrate`** transfers a particle at the end of each element to the slice into which its phase has drifted ([](#sec-migration)). It is off by default. A particle that leaves the window is dropped, and `<out_root>.migration.txt` states the number of particles moved and the charge dropped at each event. A run of one slice is unchanged by the key. The key is refused with [`bmad.radiation_fluctuations_on`](#input-bmad), whether the input file or the lattice sets the switch. Its effect on each load is explained in [](migration.md), and the steps of such a run are in [](#ug-migration).

**`run.migrate_check`** performs each pass a second time with the serial routine and stops the run where the two results differ in any bit. It also adds to each row of the migration file the change of the bunching phasor of the window over the pass, apart from the particles dropped, which is zero to rounding where the phases are continuous ([](validation.md#val-slice-migration-under-weights)). It has no effect without `run.migrate`.

### The device

(param-global-device)=
**`run.device`** selects a device backend for the FEL step. `"metal"` runs it on an Apple Silicon GPU in single precision. The beam and the field upload at each FEL element's entry and stay resident through the element. Every integration step is one command buffer (transverse maps, the longitudinal push in a fixed-point phase chart, the source deposit and the FFT field solve). The state returns to the host at the end of the element, and at a position of the stats [comb](glossary.md#gl-comb) whose record the device does not reduce itself ([`run.device_stats`](#param-global-device-stats)). Between those positions the arrays of the host are not current. Combined with `fp32_check` the device instead takes the [lockstep](glossary.md#gl-twin) twin's role. The FP64 run is untouched and the device's per-step divergence goes to the same `.fp32.txt` stream, which is how the backend is judged ([](validation.md#val-device)). The [field set](glossary.md#gl-field-set) rides the device whole: every harmonic member and both polarization planes, though not the two together, which is refused for the CPU as well. The chamber wake of `[wake]` runs with the device: the push adds each slice's decrement of $\gamma$ over the step, formed in double precision at the element's entry ([](validation.md#val-device-wake)). [Slice migration](glossary.md#gl-migration) runs with the device. The pass reads the beam back at the element's last step and re-slices it on the host, and the next element uploads the result. A slice that outgrows the device's particle capacity grows it, which the run reports. The unaveraged mode rides the device too, with three kernels of its own for the quiver-resolving push, the [kick](glossary.md#gl-kick-force) with its deposit and the [ledger](glossary.md#gl-ledger)'s spontaneous term, and the same solve underneath ([](validation.md#val-device-unaveraged)). Everything else the kernels do not cover is refused at setup or first use. That is the coherent source, Bmad element wakes on an FEL element, space charge, spontaneous radiation, the transcribed transport model and the filter's self-test. It is also the escaped-field [bank](glossary.md#gl-bank) under `field.propagator = "slices"`, which the device keeps under the spectral propagator alone, and a transverse grid that is not a power of two from 64 to 1024. Two live polarizations inside the unaveraged mode run on the device as on the CPU. A build without the backend refuses the knob itself. An unsupported configuration stops the run and never quietly takes the CPU path. The backend is built where the toolchain can carry it, which is macOS with a Clang-family Objective-C++ compiler rather than macOS alone, since it is ARC-managed Objective-C++ against the Metal framework. Every other build takes the refusing stub and says so at configure time. `lucifer --version` names what the build in hand carries, either the device it found or the reason there is none. The question needs no run and no input file to answer.

(param-global-device-stats)=
**`run.device_stats`** selects where a run with `run.device` takes the moments of a record of the [stats file](glossary.md#gl-statistics-file) inside an FEL element. Under `"device"`, the default, two kernels reduce the moments of the particles and of the field in single precision, and the state remains on the device. Under `"host"` the state is read back at every record and the moments are taken in double precision. A record does not change the state, so that the final beam and the final field are the same, bit for bit, under both values ([](#val-levels-device-record-moments)). With a record at every step the run is about twice as fast under `"device"`, and faster still where a slice has many particles ([](performance.md#perf-device-records)).

Under `"device"` the values of a record have the accuracy of single precision. The bunching factor is a sum of cosines divided by the charge, and its error is comparable with the spacing of single-precision numbers at 1, $6\times10^{-8}$, whatever the value of the factor. The phase of a bunching factor that is not large compared with this error is therefore not determined. This is the case in the first steps of a [quiet start](glossary.md#gl-quiet-start). The setting `"host"` removes the limit.

The state is read back under both values for the following records.

- The last record of an element, which contains the angles of the field.
- A record beside which a frame is written (`run.dump_at_comb`) or the reduced field is recorded (`run.dump_reduced`).
- The records of a run in which a plane of the field spans several slices.
- The records of an unaveraged segment.

(param-global-device-timing)=
**`run.device_timing`** measures the time of each kind of pass of a step on the device. Each pass is encoded in a compute encoder of its own, whose boundaries are sampled by the timestamp counters of the device, and the group `timing/` of the statistics file gives the seconds and the number of encoders of each kind as `device_pass_<kind>` and `device_pass_<kind>_encoders`. The added boundaries lengthen the run, so that these are not the times of a run without the key ([](performance.md#perf-device-passes)). A device that samples no counter at the boundary of an encoder is refused. The sample buffer holds 2048 passes, and a longer command buffer is committed early, with a warning. The key has no effect without `run.device`.

### Check instruments

The [validation suite](glossary.md#gl-validation-suite) sets the following keys, and no production run does.

(param-global-fp32-check)=
**`run.fp32_check`** advances a single-precision [twin](glossary.md#gl-twin) of the FEL step beside the double-precision step from one state. The largest relative difference of each quantity is written to `<out_root>.fp32.txt` at every step, and the `result` part of the printout gives the worst cases. Under `"lockstep"` the state of the twin is formed again from the double-precision state before every step. Under `"freerun"` its longitudinal state and its field are retained from step to step, so that the differences accumulate. The results of the run itself are unchanged. With `run.device` the device takes the role of the twin. The levels are in [](validation.md#val-fp32-lockstep) and [](validation.md#val-unaveraged-fp32).

The key is refused in the following cases.

- The coherent source or space charge.
- Harmonics, two polarizations or the chamber wake, where the twin is on the CPU.
- A field coarser than the slices, where the twin is on the CPU.
- `"freerun"` in a window of more than one slice, or with an unaveraged segment.
- `"freerun"` under `field.propagator = "spectral"`, where the twin is on the CPU.
- A phase increment of one step that single precision does not resolve, which is found during the tracking.
- A build without the single-precision library of FFTW, `libfftw3f`.

**`run.fp32_mutate`** rounds the longitudinal residual of the twin to eight fewer bits, so that the check of the levels is shown to fail where the twin is wrong.

**`run.device_dep_mutate`** multiplies the scale of the fixed-point deposit of the device by two to the power of the value. It separates the contribution of the quantum to the error of the deposit from the other contributions ([](validation.md#val-device)). A negative value makes the quantum coarser, and one that leaves it fewer than 8 bits below the spacing of single precision is refused at the first step.

**`run.device_wake_mutate`** enlarges by the fraction $2^{-4}$ the decrement of $\gamma$ that the device applies for the chamber wake, so that the check of that wake is shown to fail where the decrement is wrong ([](validation.md#val-device-wake)).

(param-slicing)=
## `[window]`

The table `[window]` states the longitudinal discretization of the run: the [spacing](glossary.md#gl-slice-spacing) of the [slices](glossary.md#gl-slice) and the length of the [window](glossary.md#gl-window). It is explained in [](#sec-window).

```toml
[window]
n_wavelength = 3
window_length = 2.88e-8
```

```{include} generated/input-keys.md
:start-after: <!-- begin keys-window -->
:end-before: <!-- end keys-window -->
```

(param-window-n-wavelength)=
**`window.n_wavelength`** is the spacing of the slices in wavelengths. At 0 it is derived for a time-dependent bunch as the largest whole number of wavelengths, at least one, that exceeds neither a quarter of the cooperation length $\lambda/(4\pi\rho)$ nor a quarter of the rms length of the bunch ([](#sec-window)). The Pierce parameter $\rho$ is that of the first FEL element and of the beam, which the input file describes or `beam.position_file` contains. For a bunch that is not Gaussian the rms length is that of the Gaussian bunch of its charge and peak current. In the steady state it is one wavelength. With `beam.file` the key must state the spacing of the dump.

A beam dump does not contain its spacing, and the key must be given the value with which the dump was written. Another value is refused where the field file contains light, since its planes state their spacing, and is not detected where that field is zero.

(param-window-length)=
**`window.window_length`** and **`window.n_slice`** state the length of the window, as a length or as a number of slices, and setting both is refused. A bunch is centered in a stated window. A warning is printed where the window is shorter than a described bunch, or where particles of a file or of a kept bunch lie outside it. With `beam.file` the window is that of the dump, and a stated number of slices that differs from it is refused. In the sample mode with `beam.position_file` neither key is read, and the number of slices is [`beam.resample.n_slice`](#input-beam-resample).

Where neither key is set, the window of a described bunch in the sample mode or the electrons mode contains the bunch and, ahead of its head, the [slippage](glossary.md#gl-slippage) of the whole line in whole slices. The length of a Gaussian bunch is that beyond which a slice would contain less than one electron, or $8\sigma_z$ where no slice contains one. The window of a bunch of particles, which is a file or a kept bunch, is the extent of the particles, without the slippage. A bunch with no length has one slice, the steady state.

The [statistics file](glossary.md#gl-statistics-file) records the slippage in wavelengths as `setup/slippage_wavelengths`, its terms as `setup/slippage_undulator`, `setup/slippage_interlude` and `setup/slippage_chicane`, and the part of it that a derived window holds as `setup/headroom_wavelengths` and `setup/n_slice_headroom`. The header states the ratio `slippage / window`.

(group-fel-beam-init)=
## `[beam]`

The table `[beam]` states the bunch and the [load](glossary.md#gl-load) that is generated from it. A bunch is described by the keys of its charge, length, emittances and energy spread, or is read from `beam.position_file`. It is divided into slices and loaded according to `load_mode`, `quiet_start` and `shot_noise` ([](#sec-loading)). A run that begins from a dump of slices, `beam.file`, does not use the keys of the description and of the load.

```toml
[beam]
n_particle = 2048
a_norm_emit = 4e-7
b_norm_emit = 4e-7
sig_z = 1.2e-9
sig_pz = 8.8e-5
bunch_charge = 3.0e-14
shot_noise = true
```

```{include} generated/input-keys.md
:start-after: <!-- begin keys-beam -->
:end-before: <!-- end keys-beam -->
```

### The files of the beam

(param-beam-beam-file)=
**`beam.file`** names a dump of slices that Lucifer wrote or that `tests/scripts/convert_genesis.py` converted from Genesis4 ([](#g4-files)). It requires `field.file`, which also gives the wavelength where [`field.lambda0`](#param-wavefront-lambda0) is not stated, and it is refused together with `beam.position_file`. A file that is not openPMD is refused, and the message states the command of the conversion. A frame that was written inside an undulator is refused as well. [`run.continuation`](#param-global-continuation) determines whether the dump initializes a run or continues one.

(param-beam-position-file)=
**`beam.position_file`** names a bunch of particles that is not divided into slices. The keys of the length, the emittances and the energy spread do not act on the particles, nor on the wavelength, the spacing, the step and the grid that are derived from them ([](#sec-window)). A nonzero `beam.bunch_charge` replaces the charge of the file and scales the weight of every particle. A dump of several slices is refused under this key, since its slices are each stated from their own beginning and would coincide if they were read as one bunch. A frame that was written inside an undulator is refused. The bunch is resampled in the sample mode ([](#sec-import)), retained in the keep mode and drawn from in the electrons mode.

(param-beam-write-bunch)=
**`beam.write_openpmd_file`** and **`beam.write_genesis_dist`** write the bunch of particles from which the slices are loaded, before it is divided. The first acts wherever there is such a bunch: with `beam.position_file` under every load, in the keep mode, and with `beam.resample.use_beam_init`. The second acts in the sample mode alone, with `beam.position_file` or `beam.resample.use_beam_init`. A described bunch in the sample mode or the electrons mode is evaluated without a bunch of particles, and neither key then writes a file. No message states that no file was written.

### The description of the bunch

(param-beam-init-contract)=
The keys of the description are fields of the `beam_init_struct` of Bmad, and the table contains every field that can be set. A key for another field, such as `a_emit` or `sig_e`, is refused as an unknown key, and the message lists the keys of the table. The Twiss parameters are those of the beginning element of the lattice. In the sample mode and the electrons mode the loader evaluates the description for each slice, and an emittance that is not positive or a lattice without Twiss parameters is refused. In the keep mode `init_beam_distribution` of Bmad generates `beam.n_particle` particles from it ([](#pl-described)).

(param-beam-sig-z)=
**`beam.sig_z`** and **`beam.z_distribution`** determine the current. `"RAN_GAUSS"` is a Gaussian profile of rms length `sig_z`, evaluated at the centers of the slices. `"GRID"` is a flat profile of the length `z_max` $-$ `z_min`, and `z_max` must exceed `z_min`. In the sample mode and the electrons mode only that difference is used, since the bunch is placed by the window, and a slice at an end of the bunch has the current of the part of it that the bunch covers ([](#pl-described)). The length need not be a whole number of slices. `sig_z` has no effect on a flat bunch. A bunch with `sig_z = 0` that is not `"GRID"` has no length. A charge is a current only over a length, so that `beam.bunch_charge` is refused for that bunch under every load and in every window, and the message names [`beam.current`](#param-beam-current).

(param-beam-current)=
**`beam.current`** states a uniform current in place of `beam.bunch_charge`, and setting both is refused. For a bunch with no length and no window it states the steady state of one slice. In a longer window every slice has that current, and where the window is not stated `sig_z` or the extent of `"GRID"` determines its length. In the keep mode the key states only the steady state of a generated bunch, whose slice of length $\Delta$ then contains the charge $I\Delta/c$. It is refused for a bunch with a length and in a window of several slices. With `beam.position_file` it is refused in the keep mode and the electrons mode, and is not read in the sample mode.

### The load

(param-beam-load-mode)=
**`beam.load_mode`** determines how the bunch becomes the particles of the slices ([](#pl-modes)). In the sample mode `beam.n_particle` is the number of [macroparticles](glossary.md#gl-macroparticle) in a slice, for a described bunch and for a file. It must be a multiple of `beamlet_size`, except for a described bunch without the [quiet start](glossary.md#gl-quiet-start). In the keep mode every particle of the bunch is retained, under the quiet start as a [beamlet](glossary.md#gl-beamlet) of copies. `beam.n_particle` is then the number of particles of the bunch that Bmad generates, it must be stated for a described bunch, and it is not used for a file ([](#sec-keep)).

In the electrons mode every electron is one particle, and the [shot noise](glossary.md#gl-shot-noise) is a property of the load ([](electrons-mode.md)). A value other than the default in `beam.n_particle`, `quiet_start`, `beamlet_size`, `beamlet_min_electrons` or `shot_noise_method` is refused, and `shot_noise` is not read. A steady state is refused, and so is `beam.resample.use_beam_init`. The beam file at the exit is not written unless `run.write_final_beam` is set.

(param-beam-electrons-window)=
**`beam.electrons_window`** and **`beam.electrons_smoothing`** belong to the draw of the electrons from the particles of a bunch file. They are refused under any other load, and also where each particle of the file is already one electron, since such a file is retained as it is. A window shorter than one slice is refused. At 0 the window is derived, is at least one slice, and is recorded in the resolved input file, and the draw has no kernel ([](electrons-mode.md#el-file)).

(param-beam-beamlet-size)=
**`beam.beamlet_size`** is the number of macroparticles in a beamlet. Where `quiet_start` is true and a harmonic above the fundamental is in `field.harmonics`, a size that is not above twice the highest harmonic is refused. Under `shot_noise` a size below 2 is refused for `"weight"`, and a size below 3 for `"first_order"`. With `quiet_start = false` no beamlets are loaded, and every macroparticle has its own coordinates and phase. The rule of the derived size and that of the derived `beam.n_particle` are in [](#sec-quiet).

(param-beam-shot-noise)=
**`beam.shot_noise`** imposes the shot noise of the electrons on the load ([](#sec-noise)). It is on where the input file does not state it, for a run with a seed field as for one without, since the electrons of the beam have the noise in both. The program sets it to false, and marks the value as derived, for the loads on which no noise can be imposed: a run of one slice, a load with `quiet_start = false`, and a run from [`beam.file`](#param-beam-beam-file). A stated value is not replaced. A stated `true` requires a window of two slices or more, and is refused in a steady state. A load whose own noise exceeds the threshold of the [quiet floor](glossary.md#gl-quiet-floor) is refused, with the value in the message, so that noise is not counted twice. A generated load with `quiet_start = false` and a stated `true` is therefore refused in general. A `beamlet_size` too small to have the noise at the highest harmonic of `field.harmonics` is refused, and the message says so where the noise was not stated. A time-dependent run with a stated `false` and no seed field has nothing that starts the radiation, and a line of [warning](#ug-warnings) says so. **`shot_noise_method`** selects the method. `"weight"`, the default, assigns whole numbers of electrons to the macroparticles of the beamlets and is refused without the quiet start. `"first_order"` displaces the phases and applies to any load. One `ran_seed` gives different loads under the two.

(param-beam-min-electrons)=
**`beam.beamlet_min_electrons`** acts in the sample mode. Under `shot_noise` with the quiet start and `"first_order"`, a slice of fewer electrons than its beamlets require at this number is loaded with fewer beamlets and the same charge, and with at least one ([](shot-noise.md#shot-fewer)). The method `"weight"` does not use that rule: it omits a beamlet to which no electron was assigned. At any value above 0 a slice with no charge contains no particles, with or without the noise. At 0 such a slice contains `beam.n_particle` macroparticles of zero weight. The statistics file records the number of slices with fewer beamlets as `setup/n_slice_fewer_beamlets`.

### Check instruments

These keys are not physics input. The [validation suite](glossary.md#gl-validation-suite) sets them.

(param-beam-split-weights)=
**`beam.split_weights`** divides every macroparticle of the load into two at its coordinates, with one third and two thirds of its weight. A collective quantity must then be unchanged ([](#val-levels-tiers)). **`resample_split_weights`** divides the particles of a bunch in the same way before it is sliced, and acts with `beam.position_file`, in the keep mode and with `beam.resample.use_beam_init`. **`gen_test_weights`** acts on a described bunch in the sample mode alone, and requires an even number of beamlets.

(param-beam-swap-beam-xy)=
**`beam.swap_beam_xy`** exchanges the two transverse planes of the loaded beam, for the comparison of a line with the same line tilted by $\pi/2$ ([](#val-levels-two-polarization)).

(input-beam-resample)=
## `[beam.resample]`

The table `[beam.resample]` holds the keys of the [resampler](glossary.md#gl-resampler), which loads the slices from a bunch of particles in the sample mode ([](#sec-import)). The keys have the names of the `&importdistribution` of Genesis4 where an equivalent exists. `window.n_wavelength`, `run.ran_seed` and the keys of the seed field are shared with the generator.

```{include} generated/input-keys.md
:start-after: <!-- begin keys-beam-resample -->
:end-before: <!-- end keys-beam-resample -->
```

The table is read in the sample mode with `beam.position_file` or with `use_beam_init`. The number of slices is `n_slice`, or at 0 the length of the bunch divided by the spacing, to the nearest whole number, and the two keys of the length of the window in [`[window]`](#param-slicing) are not read. With `beam.position_file` the numbers of macroparticles per slice and per beamlet are `beam.n_particle` and `beam.beamlet_size`. The keys `n_particle_per_slice` and `beamlet_size` of this table replace them only under `use_beam_init`, where `beam.n_particle` is the number of particles of the generated bunch, and the first must be a multiple of the second.

(param-beam-resample-slice-width)=
**`beam.resample.slice_width`** is the length of the sampling window as a fraction of the length of the bunch. The particles of the bunch within that length about the center of a slice are those from which the slice is generated. At 0, which is the value where the input file states none, the program derives the length as the shortest that contains 3.5 percent of the charge of the bunch, at most 1 percent of the length of the bunch and at least one slice ([](#pl-window)), and assigns the corresponding fraction to the key. Genesis4 has 0.01 by default. A negative value is refused, and a stated positive value is not replaced. The header prints the length in meters as `sampling window`, and the stats file holds it as `setup/sampling_window`. A warning states the number of particles where a derived window contains fewer than 1000 of them at its densest.

(group-fel-wavefront-init)=
## `[field]`

The table `[field]` states the field at the entrance of the line, its transverse grid and the method by which it is propagated. The field is a Gaussian seed or, where `field.seed_power` is zero, no field, unless `field.file` names a field to be read.

```toml
[field]
lambda0 = 1e-10
seed_power = 5e3
seed_waist_size = 30e-6
```

```{include} generated/input-keys.md
:start-after: <!-- begin keys-field -->
:end-before: <!-- end keys-field -->
```

(param-wavefront-lambda0)=
**`field.lambda0`** is the wavelength of the fundamental. Where the input file leaves it at zero, it is derived as the resonance $\lambda_u(1+a_w^2)/(2\gamma^2)$ of the first FEL element ([](#sec-window)). The Lorentz factor $\gamma$ is that of the lattice for a beam that the input file describes, and the mean of the densest stretch of the bunch for a beam from `beam.position_file`. A stated value is never replaced. A lattice with no FEL element, as in a run with `run.reference_run`, has no resonance, and the run is refused unless the key is stated.

The [header](glossary.md#gl-header) marks a derived value with `*`, and with `--verbose` the program names the element and the energy from which it was derived. Where the FEL elements differ in resonance, as in a taper, it also prints the range of their resonances. Two lines of warning concern a derived wavelength ([](printout.md#ug-warnings)). In a steady state the gain is largest at a wavelength longer than the resonance, and a run for the largest gain states the key.

For a run from [`beam.file`](#param-beam-beam-file) the derived wavelength is that of the field file, because the file of the beam contains the division into [slices](glossary.md#gl-slice) and not the wavelength ([](#sec-pardump)). The field file records the energy of a photon, `photonEnergy`, and the conversion to a wavelength can change the last bit of the value. The records of a run that derives the wavelength in this way then differ by rounding from those of a run that states it ([](validation.md#val-derived-wavelength)), and a run that is to agree with another to the last bit states the key.


(param-wavefront-seed)=
**`field.seed_power`** and **`field.seed_waist_size`** state the power of a seed and the radius at which its intensity is $1/e^2$ of that on the axis. The seed is a Gaussian mode on the axis with its waist at the entrance. Where the power is stated and the waist is left at zero, the waist is derived from the rms size $\sigma$ of the beam and the Pierce parameter as $w_0^2 = (\sigma/\pi)\sqrt{\lambda_s\lambda_u/\rho}$, for which nearly the largest part of the power excites the mode that is amplified ([](#sec-seed)). The [header](glossary.md#gl-header) marks the derived value with `*`, and the statistics file records it as `setup/seed_waist_size`. A stated value is never replaced. A line with no FEL element has no Pierce parameter, and a seed without a stated waist is then refused.

**`field.file`** names an openPMD [wavefront](glossary.md#gl-wavefront) file, or a list with one file for each member of [`field.harmonics`](#param-wavefront-harmonics). It is set together with [`beam.file`](#param-beam-beam-file), and either key without the other is refused. The keys of the seed are then not read, and the file determines the grid and the polarizations of the run. A file is refused where it is not openPMD, where its two polarizations differ in shape, where its wavelength is that of no member of the field set, and where its field is not zero and its planes have another spacing than those of the run ([](#sec-openpmd)).

(param-wavefront-grid)=
**`field.grid_n_pts`** and **`field.grid_half_width`** are derived from the beam where the input file leaves them at zero. The half width is then nine rms beam sizes, and the number of points is the smallest power of two for which the cell is at most a seventh of one, which is 128. Where one of the two keys is stated, the other follows from its part of the rule. The beam size follows from the emittances of `[beam]`, or from those of the particles of `beam.position_file`, and from the Twiss parameters of the lattice, averaged over the FEL elements. The [header](glossary.md#gl-header) marks a derived value with `*`, and the statistics file records the number of points before the rounding as `setup/grid_n_pts_unrounded`. The rule is explained in [](#sec-field).

(param-wavefront-harmonics)=
**`field.harmonics`** lists the harmonics whose fields the run contains, in increasing order and without a repetition. The first must be `1`, because the phase of the particles, the reference phase and the slippage are defined with respect to the fundamental. Any other list is refused. A list of more than one member is also refused with an unaveraged element, with two polarizations and with the coherent source. No quantity of the output is summed over the harmonics. The highest harmonic determines the smallest `beam.beamlet_size` that is accepted. The field set is explained in [](#sec-field-set).

**`field.propagator`** and **`field.n_wavelength`** select the method by which the field is propagated and the spacing of its planes along the [window](glossary.md#gl-window). The [spectral propagator](glossary.md#gl-propagator) accepts a spacing of several slices, which is derived where the key is zero, and the slice propagator accepts that of the slices alone. A stated spacing is refused where it is not a whole multiple of the slice, where it leaves fewer than 8 planes in the window, and where it is coarser than the slice and exceeds a quarter of the cooperation length. The method is explained in [](spectral-field.md), with the configurations that the spectral propagator refuses in [](#spectral-limits).

(input-wake)=
## `[wake]`

The table `[wake]` describes the wake of the vacuum chamber, with the names of the `&wake` namelist of Genesis4. The wake acts in every element of the line, and the wake of a Bmad element is a separate effect ([](#element-wakes)). Each contribution is zero until its own key is set: `conductivity` or `material` for the resistive wall, `gap` for the geometric wake, `hrough` for the roughness and `loss` for a uniform rate. The wake is refused in a run with an unaveraged element. The three wake functions and the convolution with the current are explained in [](#sec-wakes).

```{include} generated/input-keys.md
:start-after: <!-- begin keys-wake -->
:end-before: <!-- end keys-wake -->
```

(param-wake-on)=
**`wake.on`** is the switch of the wake. Where the input file does not state it, the wake is on if a contribution acts, and the value is marked as derived. It is off if none does, and also if every contribution that the input file states is zero, so that a scan of a contribution through zero gives the run without the wake at that point. A stated `false` turns the wake off and leaves the other keys without effect. A stated `true`, or a stated key that describes the chamber, is refused where the input file states no contribution.

(param-wake-radius)=
**`wake.radius`**, **`wake.lgap`** and **`wake.lrough`** are the lengths that describe the chamber. They have no default, and the value 0 means that the length is not stated. The resistive wall, the geometric wake and the roughness are refused without `radius`, a `gap` without `lgap` and an `hrough` without `lrough`. The wake functions are given as functions of these lengths in [](#sec-wakes). A run with `loss` alone requires none of them.

**`wake.material`** replaces the values of `wake.conductivity` and `wake.relaxation` by those of copper or of aluminum, also where the input file states them. **`wake.loss`** is a uniform rate that is added to the rate of the three wakes. It has the sign of a change of energy, so that a negative value is a loss and a positive value a gain.

(param-chamber-wake-model)=
**`wake.model`** names the implementation of the wake. The one value accepted is `"genesis"`, the solver that was transcribed from Genesis4.

(param-write-wake-kernels)=
**`wake.write_kernels`** names a file into which setup writes the three wake functions, in eV per meter and per electron, as functions of the distance behind the source. It has an effect only in a run with the wake. The value at zero distance has half weight, and the sign is negative for a loss. A `z_long` table of Bmad requires the full value and the opposite sign, and the example [`bmad_wake`](generated/examples/bmad_wake.md) contains a table that was prepared in this way.

(input-space-charge)=
## `[space_charge]`

The table `[space_charge]` holds the numerical parameters of the space-charge solver. It does not turn space charge on. Space charge acts in the elements whose [`space_charge_method`](#lattice-attributes) is `slice`, and only where `bmad.csr_and_space_charge_on` is true. Where such an element is present, the run is refused unless `nz` is at least 1 for the short-range field or `longrange` is true for the long-range field, since the solver would otherwise return zero. The two fields are explained in [](#sec-spacecharge).

```{include} generated/input-keys.md
:start-after: <!-- begin keys-space_charge -->
:end-before: <!-- end keys-space_charge -->
```

**`space_charge.ngrid`** is at least 2, since a radial grid of one point has no width between its points. **`space_charge.rmax`** is the least radius of the radial grid. Where a particle is farther than `rmax` from the centroid of its slice, the radius is 1.5 times the largest such distance, so that at zero the extent of the slice alone determines the grid. A slice whose charge is at one transverse point has no extent, and the run is then refused at the step that solves it unless `rmax` is positive.

(param-space-charge-model)=
**`space_charge.model`** names the implementation of space charge. The one value accepted is `"genesis"`, the solver that was transcribed from Genesis4, which solves each slice on a radial grid over azimuthal modes and longitudinal harmonics. What it contains in comparison with the slice model of Bmad is stated in [](#sec-spacecharge).

(input-bmad)=
## `[bmad]`

The table `[bmad]` sets those switches of the `bmad_com` and `space_charge_com` structures of Bmad that Lucifer exposes, and the defaults are those of Bmad. The switches are set before the lattice is read. A lattice file that sets the same switch, as in `bmad_com[csr_and_space_charge_on] = T`, therefore takes precedence over the input file.

```{include} generated/input-keys.md
:start-after: <!-- begin keys-bmad -->
:end-before: <!-- end keys-bmad -->
```

**`bmad.radiation_damping_on`** and **`bmad.radiation_fluctuations_on`** turn on the mean energy loss and the quantum diffusion of the spontaneous radiation, which correspond to `doLoss` and `doSpread` of the `&sponrad` namelist of Genesis4. Both act in the segments of either FEL method and in the elements between them ([](#sec-spontaneous)). `bmad.radiation_fluctuations_on` together with [`run.migrate`](#param-global-migrate) is refused, at the value that the switch has after the lattice has been read: one random number is drawn for each [beamlet](glossary.md#gl-beamlet), so that the [quiet start](glossary.md#gl-quiet-start) is preserved, and migration separates the particles of a beamlet. Either switch is refused with a [device](glossary.md#gl-device).

At the value `false`, **`bmad.sr_wakes_on`** turns off the short-range [wakes of the elements](#element-wakes) without a change of the lattice. A long-range wake is refused at either value of `bmad.lr_wakes_on`. The keys `space_charge_mesh_size`, `sc_min_in_bin`, `rel_tol_tracking` and `particle_sigma_cutoff` are parameters of the space-charge calculation of Bmad. A run whose elements would reach that calculation is refused, so that the four have no effect on a result. An FEL segment whose step equals `bmad.default_ds_step` is refused as a segment without a step ([](#sec-element)).

(lattice-attributes)=
## Lattice attributes

An [FEL segment](glossary.md#gl-fel-segment) has no key in the input file. It is an `undulator` or a `wiggler` element of the lattice, and its attribute `fel_method` selects the model:

| `fel_method` | Meaning |
|---|---|
| `off` | The default. The element is not an FEL segment, and Bmad tracks it with the elements between the segments |
| `averaged` | The equations of motion averaged over an undulator period ([](averaged-model.md)) |
| `unaveraged` | The integration of each particle through the field of the undulator, without an average over a period ([](unaveraged-mode.md)) |

The attribute belongs to Bmad. The parser refuses a value that is misspelled, `show ele` of Tao prints the attribute, and every Bmad program reads a lattice that contains it. It is set on one element or on a class of elements, and segments of the two methods may stand in one line ([](#ug-methods)). `tracking_method` is independent of it, and an FEL segment leaves it at `bmad_standard`.

(attr-fel-tracking)=
The parameters of a segment follow from the attributes of its element: $a_w$ from `b_max` and `l_period`, the helicity from `field_calc` and the integration step from `ds_step` or `num_steps`. The further attributes that are read, and the attributes for which a segment is refused, are stated in [](#sec-element). The transverse maps of the averaged method are chosen for the whole run by [`run.transport_model`](#param-global-transport-model), and the substeps and the ramps of the unaveraged method by [`run.unaveraged_steps_per_period`](#param-global-unaveraged-steps-per-period) and [`run.unaveraged_ramp_periods`](#param-global-unaveraged-ramp-periods).

The attribute `space_charge_method` of Bmad determines whether space charge acts in an element:

| `space_charge_method` | Meaning |
|---|---|
| `off` | The default. No space charge acts in the element |
| `slice` | The two space-charge fields of [](#sec-spacecharge), with the FEL slices as the bins |

`bmad.csr_and_space_charge_on` must be true as well. Where it is false the run tracks without space charge, and a message of setup under `--verbose` states so. The methods `fft_3d` and `cathode_fft_3d` are refused on an FEL segment at either value of that switch. The `csr_method` of a segment is not read, and neither is the `n_bin` of `space_charge_com`, because the slices are the bins.

On an element that is not an FEL segment, a `space_charge_method` or a `csr_method` other than `off` is refused while the switch is true and [`run.interlude_model`](#param-global-interlude-model) is `"bmad"`. Under `"genesis"` the method `slice` applies the same solver between the segments, and any other method has no effect. The reason for the refusal is stated in [](#sec-spacecharge).

(element-wakes)=
### Element wakes

An element with an `sr_wake` of Bmad, either as pseudomodes or as a table `z_long`, acts on the whole time window at once. The conventions and the place of the kick are given in [](#sec-seamwake). The run is refused for a long-range wake and for a wake whose `z_max`, or whose table, is shorter than the window. An unaveraged segment accepts no element wake, and the run then stops at that segment, after setup. The [`[wake]`](#input-wake) of the chamber, a positive `space_charge.nz` and `space_charge.longrange` are refused at setup in a run with an unaveraged segment.

## Outputs

The files that a run writes are listed in [](#ug-files), with the key or the condition for which each is written. Their contents are described in [](reading-output.md), and the exchange of files with Genesis4 in [](genesis4.md).
