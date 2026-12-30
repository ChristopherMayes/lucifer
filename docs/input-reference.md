---
tags: [reference]
---

# Input reference

This page is the normative reference for every key of the input file: its default, its meaning, and what refuses it. A run is one TOML file. Its top level names the lattice, and its tables set the program's structures and two of Bmad's directly, which is Tao's `&tao_params` pattern in TOML. The key tables on this page are generated from the schema the program writes with `lucifer --schema`, so the names, the types, the defaults and the bounds are the program's own, and the prose between them says what the tables do not: what each key is for and what refuses it. The schema is `python/lucifer/schema.json`, carried by the Python package, and an editor that reads JSON Schema validates an input file against it as it is typed. The package's `lucifer.Input` is the same schema as typed Python, described in [](python.md).

| Table | Carries |
|---|---|
| [the top level](#input-top) | The one top-level key, the Bmad lattice file |
| [`[run]`](#group-fel-params) | The run switches: the output root, the models, the [window](glossary.md#gl-window) of the [walk](glossary.md#gl-walk), the dumps, the seed and the check instruments |
| [`[window]`](#param-slicing) | The longitudinal discretization: the time window and the [slice spacing](glossary.md#gl-slice-spacing) |
| [`[beam]`](#group-fel-beam-init) | The bunch description, the load and its switches, the files, and `[beam.resample]`, the [resampler](glossary.md#gl-resampler) |
| [`[field]`](#group-fel-wavefront-init) | The radiation starting condition and the field files |
| [`[wake]`](#input-wake) | The chamber wake, with Genesis4's `&wake` names |
| [`[space_charge]`](#input-space-charge) | The space-charge solver |
| [`[bmad]`](#input-bmad) | The Bmad switches Lucifer honors, `bmad_com` and `space_charge_com` |

Per-element settings are [lattice attributes](#lattice-attributes) rather than input keys. The guides to installing the program and to running it are listed in [](user-guide.md). What the outputs hold is [](reading-output.md). The measured levels are [](validation.md). The physics is the manual, [](fel-physics.md). Every resolved input is echoed into the [stats file](glossary.md#gl-statistics-file)'s `meta/input_echo` as a complete input file, defaults made explicit, and recorded key by key under `params/`.

A key the schema does not name is refused with the keys of its table, so a misspelling cannot pass as a default. A key in the wrong table is refused with the table it belongs in. A value of the wrong type or outside its bounds is refused with what was expected. A key that takes one of a set of names, such as `run.device` or `beam.load_mode`, refuses any other with the set, which the key tables list beside the key. Two sets match in any case, those of `beam.z_distribution` and `wake.material`, and the tables say so. A string longer than the component it fills, a list with more entries than its array and a list entry longer than an element are refused with both lengths, and never cut to fit. A misspelt `run.device` is therefore refused as a name before the run's configuration is checked against the [device](glossary.md#gl-device). An input file is read whole before anything runs. An argument after the input file on the command line, `beam.n_particle=4096`, sets one key through the same schema after the input file and is refused the same way, as [](#ug-override) describes.

(input-top)=
## The top level

```toml
lattice = "aramis.bmad"
```

```{include} generated/input-keys.md
:start-after: <!-- begin keys-top -->
:end-before: <!-- end keys-top -->
```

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

**`run.source_filter_xcut`** and **`run.source_filter_ycut`** place the edge in the two planes in the unit of Genesis4, in which 1 is the angle $\lambda/\Delta x$ of a grid of cell $\Delta x$. They serve the comparison with Genesis4 ([](validation.md#val-source-filter)). The two must be stated together: one that is left at 0 beside a positive one removes the whole source, and no message states so. They are refused together with `run.source_filter_angle`.

**`run.source_filter_mutate`** multiplies the propagated field by the sigmoid in place of the source. It serves the [validation suite](glossary.md#gl-validation-suite), which shows with it that the check of the filter can fail.

### The integration step and the interlude pieces

(param-global-interlude-ds-step)=
**`run.interlude_ds_step`** divides each element of length $L$ between the FEL segments into $\max(1, \lfloor 1.01\,L/\mathrm{ds}\rfloor)$ pieces, where $\mathrm{ds}$ is the value of the key, so that rows of the statistics and frames are written along the element. In each piece the beam is tracked, the field is propagated, the reference phase advances and the slippage of the piece is applied ([](#sec-seam)). At 0, the default, an element is tracked whole. An element with a short-range wake of Bmad is also tracked whole while `bmad.sr_wakes_on` is set. `setup/n_interlude_piece` of the statistics file records the number of pieces. A positive value is refused with `run.interlude_model = "genesis"`.

(param-global-step-slip-max)=
**`run.step_slip_max`** is the largest slippage of one integration step that is accepted, in planes of the field ([](#sec-element)). It applies to a run of more than one slice whose beam has noise: a load with `beam.shot_noise` on or `beam.quiet_start` off, the electrons mode, or a beam from `beam.file`. A step beyond the bound is refused, and the message states the largest `ds_step` and the smallest `window.n_wavelength` that are accepted. A [quiet load](glossary.md#gl-quiet-start) without shot noise is accepted with a warning. The value 0 accepts any step. A derived step is kept within the bound, but is at least one period. `setup/step_slip` and `setup/step_from` of the statistics file record the slippage of a step and what set the step.

### The plans of the transform and the threads

(param-global-fft-plan)=
**`run.fft_plan`** selects the plan by which FFTW carries out the transverse transform of a plane of the field ([](#sec-numerics)). `"wisdom"`, the default, takes the plan that the source records for a square grid of a power of two from 32 to 2048 points, then a plan of the wisdom file ([`run.fft_wisdom_file`](#param-global-fft-wisdom-file)). Where neither has one, the plan is that of `"estimate"`, and a warning states the command that makes one. `"estimate"` is the plan that FFTW chooses without timing. `"measure"` is a plan that is timed in the run itself, and the last bits of the results may then differ from run to run. The resolved input file and `setup/fft_plan` of the statistics file state the plan that was made.

(param-global-fft-wisdom-file)=
**`run.fft_wisdom_file`** is the file of measured plans from which `run.fft_plan = "wisdom"` takes a plan that the source does not record. `"cache"`, the default, is the file that the environment variable `LUCIFER_FFT_WISDOM_FILE` names, and where the variable is not set it is a file of the cache directory ([](#ug-cache)). An empty value, of the key or of the variable, is no file. The command `lucifer --fft-wisdom [<points> ...]` writes the file `"cache"`, and a run reads it once and does not write it.

(param-global-loop-threads)=
**`run.field_solve_loop_threads`** and **`run.stats_loop_threads`** are the numbers of threads at work in the loops of the field solve and of the stats record over the slices. At 0, the default, the program chooses each number in a trial over the first steps ([](performance.md#perf-field-loop-threads)). The number of the field solve applies to the drift of the field between segments as well. The keys act only under the static schedule, which the program sets for slices of nearly equal numbers of particles ([](performance.md#perf-thread-balance)), and the environment variable `LUCIFER_PLANE_THREADS` takes their place where it is set. The printout and `timing/` of the statistics file state both numbers and what set them.

### The part of the line that is tracked

(param-global-track-start)=
**`run.track_start`** and **`run.track_end`** limit the tracking to a part of the lattice. Each is a locator of an element in the syntax of Bmad, and both elements belong to the part. A locator that matches no element, more than one element or an element that is not tracked is refused, and so is a start after the end. The slippage, the phasing between the segments and the geometry of the breaks are computed for the whole lattice at every setting. A run of the first part of a line and a run of the second that continues from its files therefore compose to the run of the whole line ([](validation.md#val-the-programs-own-identities)).

(param-global-continuation)=
**`run.continuation`** states the purpose of the files `beam.file` and `field.file`. With the key off, the files initialize a new run: the reference phase and the [slippage residual](glossary.md#gl-slippage) begin at zero, a [checkpoint](glossary.md#gl-checkpoint) group in either file is ignored, and a beam file written inside an undulator is refused. With the key on, the run continues the one that wrote the files. Both files are then required, they must be the two files of one checkpoint, and `run.track_start` must name the element after the one that the checkpoint completed. Any other case is refused before the tracking. The contents of the group and the conditions are in [](reading-output.md).

(param-global-load-only)=
**`run.load_only`** ends the run after the header. The run parses the lattice, derives the quantities that the input leaves unset, loads the beam and the field, and prints the header of a full run ([](printout.md)). It writes the initial state as `<out_root>-initial.beam.h5` and `<out_root>-initial.wf.h5`, which a later run can read, and a [statistics file](glossary.md#gl-statistics-file) that contains `params/` and `setup/` and no record. A condition that is examined only when an element is tracked is not found by such a run. **`run.write_initial`** writes the same two files in a run that tracks.

**`run.reference_run`** permits a lattice in which no element has an FEL method, which is otherwise refused. Bmad then tracks every element, and the field propagates without interaction. The key does *not* remove the interaction from a lattice that has [FEL segments](glossary.md#gl-fel-segment), which is tracked as it is with the key off.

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
**`run.migrate`** transfers a particle at the end of each element to the slice into which its phase has drifted ([](#sec-migration)). It is off by default. A particle that leaves the window is dropped, and `<out_root>.migration.txt` states the number of particles moved and the charge dropped at each event. A run of one slice is unchanged by the key. The key is refused with `bmad.radiation_fluctuations_on`. Its effect on each load is explained in [](migration.md), and the steps of such a run are in [](#ug-migration).

**`run.migrate_check`** performs each pass a second time with the serial routine and stops the run where the two results differ in any bit. It also adds to each row of the migration file the change of the bunching phasor of the window over the pass, apart from the particles dropped, which is zero to rounding where the phases are continuous ([](validation.md#val-slice-migration-under-weights)). It has no effect without `run.migrate`.

### The device

(param-global-device)=
**`run.device`** selects a device backend for the FEL step. `"metal"` runs it on an Apple Silicon GPU in single precision. The beam and the field upload at each FEL element's entry and stay resident through the element. Every integration step is one command buffer (transverse maps, the longitudinal push in a fixed-point phase chart, the source deposit and the FFT field solve). The state returns to the host at the stats [comb](glossary.md#gl-comb)'s positions and the element end. Between those positions the host arrays are stale by design, so `comb_ds_save` is also the readback knob. Combined with `fp32_check` the device instead takes the [lockstep](glossary.md#gl-twin) twin's role. The FP64 run is untouched and the device's per-step divergence goes to the same `.fp32.txt` stream, which is how the backend is judged ([](validation.md#val-device)). The [field set](glossary.md#gl-field-set) rides the device whole: every harmonic member and both polarization planes, though not the two together, which is refused for the CPU as well. The chamber wake of `[wake]` runs with the device: the push adds each slice's decrement of $\gamma$ over the step, formed in double precision at the element's entry ([](validation.md#val-device-wake)). [Slice migration](glossary.md#gl-migration) runs with the device. The pass reads the beam back at the element's last step and re-slices it on the host, and the next element uploads the result. A slice that outgrows the device's particle capacity grows it, which the run reports. The unaveraged mode rides the device too, with three kernels of its own for the quiver-resolving push, the [kick](glossary.md#gl-kick-force) with its deposit and the [ledger](glossary.md#gl-ledger)'s spontaneous term, and the same solve underneath ([](validation.md#val-device-unaveraged)). Everything else the kernels do not cover is refused at setup or first use. That is the coherent source, Bmad element wakes on an FEL element, space charge, spontaneous radiation, the transcribed transport model and the filter's self-test. It is also the escaped-field [bank](glossary.md#gl-bank) under `field.propagator = "slices"`, which the device keeps under the spectral propagator alone, and a transverse grid that is not a power of two from 64 to 1024. Two live polarizations inside the unaveraged mode run on the device as on the CPU. A build without the backend refuses the knob itself. An unsupported configuration stops the run and never quietly takes the CPU path. The backend is built where the toolchain can carry it, which is macOS with a Clang-family Objective-C++ compiler rather than macOS alone, since it is ARC-managed Objective-C++ against the Metal framework. Every other build takes the refusing stub and says so at configure time. `lucifer --version` names what the build in hand carries, either the device it found or the reason there is none. The question needs no run and no input file to answer.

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
**`window.n_wavelength`** is the spacing of the slices in wavelengths. At 0 it is derived for a time-dependent bunch as the largest whole number of wavelengths, at least one, that does not exceed a quarter of the cooperation length $\lambda/(4\pi\rho)$. The Pierce parameter $\rho$ is that of the first FEL element and of the beam that the input file describes. In the steady state, and for a beam that is read from a file without a description in the input file, it is one wavelength.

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
**`beam.file`** names a dump of slices that Lucifer wrote or that `tests/scripts/convert_genesis.py` converted from Genesis4 ([](#g4-files)). It requires `field.file` and `field.lambda0`, and it is refused together with `beam.position_file`. A file that is not openPMD is refused, and the message states the command of the conversion. A frame that was written inside an undulator is refused as well. [`run.continuation`](#param-global-continuation) determines whether the dump initializes a run or continues one.

(param-beam-position-file)=
**`beam.position_file`** names a bunch of particles that is not divided into slices. The keys of the length, the emittances and the energy spread do not act on the particles. A nonzero `beam.bunch_charge` replaces the charge of the file and scales the weight of every particle. A dump of several slices is refused under this key, since its slices are each stated from their own beginning and would coincide if they were read as one bunch. A frame that was written inside an undulator is refused. The bunch is resampled in the sample mode ([](#sec-import)), retained in the keep mode and drawn from in the electrons mode.

(param-beam-write-bunch)=
**`beam.write_openpmd_file`** and **`beam.write_genesis_dist`** write the bunch of particles from which the slices are loaded, before it is divided. The first acts wherever there is such a bunch: with `beam.position_file` under every load, in the keep mode, and with `beam.resample.use_beam_init`. The second acts in the sample mode alone, with `beam.position_file` or `beam.resample.use_beam_init`. A described bunch in the sample mode or the electrons mode is evaluated without a bunch of particles, and neither key then writes a file. No message states that no file was written.

### The description of the bunch

(param-beam-init-contract)=
The keys of the description are fields of the `beam_init_struct` of Bmad, and the table contains every field that can be set. A key for another field, such as `a_emit` or `sig_e`, is refused as an unknown key, and the message lists the keys of the table. The Twiss parameters are those of the beginning element of the lattice. In the sample mode and the electrons mode the loader evaluates the description for each slice, and an emittance that is not positive or a lattice without Twiss parameters is refused. In the keep mode `init_beam_distribution` of Bmad generates `beam.n_particle` particles from it ([](#pl-described)).

(param-beam-sig-z)=
**`beam.sig_z`** and **`beam.z_distribution`** determine the current. `"RAN_GAUSS"` is a Gaussian profile of rms length `sig_z`, evaluated at the centers of the slices. `"GRID"` is a flat profile of the length `z_max` $-$ `z_min`, and `z_max` must exceed `z_min`. In the sample mode and the electrons mode only that difference is used, since the bunch is placed by the window. A bunch with `sig_z = 0` that is not `"GRID"` has no length. A charge is a current only over a length, so that `beam.bunch_charge` is refused for that bunch under every load and in every window, and the message names [`beam.current`](#param-beam-current).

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
**`beam.shot_noise`** imposes the shot noise of the electrons on the load ([](#sec-noise)). It requires a window of two slices or more, and a steady state is refused. A load whose own noise exceeds the threshold of the [quiet floor](glossary.md#gl-quiet-floor) is refused, with the value in the message, so that noise is not counted twice. A generated load with `quiet_start = false` is therefore refused in general. **`shot_noise_method`** selects the method. `"weight"`, the default, assigns whole numbers of electrons to the macroparticles of the beamlets and is refused without the quiet start. `"first_order"` displaces the phases and applies to any load. One `ran_seed` gives different loads under the two.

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
**`field.lambda0`** is the wavelength of the fundamental. It is required, and it is not derived from the resonance of the lattice, because the first undulator may be detuned. It is required as well where the run starts from a beam dump, since a dump contains the division into [slices](glossary.md#gl-slice) and not the wavelength or the number of wavelengths in a slice ([](#sec-pardump), [`window.n_wavelength`](#param-window-n-wavelength)).

**`field.file`** names an openPMD [wavefront](glossary.md#gl-wavefront) file, or a list with one file for each member of [`field.harmonics`](#param-wavefront-harmonics). It is set together with [`beam.file`](#param-beam-beam-file), and either key without the other is refused. The keys of the seed are then not read, and the file determines the grid and the polarizations of the run. A file is refused where it is not openPMD, where its two polarizations differ in shape, where its wavelength is that of no member of the field set, and where its field is not zero and its planes have another spacing than those of the run ([](#sec-openpmd)).

(param-wavefront-grid)=
**`field.grid_n_pts`** and **`field.grid_half_width`** are derived from the beam where the input file leaves them at zero. The half width is then nine rms beam sizes, the cell is a seventh of one, and the number of points that follows is rounded up to a power of two. Where one of the two keys is stated, the other follows from its part of the rule. The beam size follows from the emittances of `[beam]` and from the Twiss parameters of the lattice, averaged over the FEL elements. The [header](glossary.md#gl-header) marks a derived value with `*`, and the statistics file records the number of points before the rounding as `setup/grid_n_pts_unrounded`. The rule is explained in [](#sec-field).

(param-wavefront-harmonics)=
**`field.harmonics`** lists the harmonics whose fields the run contains, in increasing order and without a repetition. The first must be `1`, because the phase of the particles, the reference phase and the slippage are defined with respect to the fundamental. Any other list is refused. A list of more than one member is also refused with an unaveraged element, with two polarizations and with the coherent source. No quantity of the output is summed over the harmonics. The highest harmonic determines the smallest `beam.beamlet_size` that is accepted. The field set is explained in [](#sec-field-set).

**`field.propagator`** and **`field.n_wavelength`** select the method by which the field is propagated and the spacing of its planes along the [window](glossary.md#gl-window). The [spectral propagator](glossary.md#gl-propagator) accepts a spacing of several slices, which is derived where the key is zero, and the slice propagator accepts that of the slices alone. A stated spacing is refused where it is not a whole multiple of the slice, where it leaves fewer than 8 planes in the window, and where it is coarser than the slice and exceeds a quarter of the cooperation length. The method is explained in [](spectral-field.md), with the configurations that the spectral propagator refuses in [](#spectral-limits).

(input-wake)=
## `[wake]`

The table `[wake]` describes the wake of the vacuum chamber, with the names of the `&wake` namelist of Genesis4. The wake acts in every element of the line, and the wake of a Bmad element is a separate effect ([](#element-wakes)). Each of the three contributions is zero until its own key is set: `conductivity` or `material` for the resistive wall, `gap` for the geometric wake and `hrough` for the roughness. The wake is refused in a run with an unaveraged element. The three wake functions and the convolution with the current are explained in [](#sec-wakes).

```{include} generated/input-keys.md
:start-after: <!-- begin keys-wake -->
:end-before: <!-- end keys-wake -->
```

**`wake.material`** replaces the values of `wake.conductivity` and `wake.relaxation` by those of copper or of aluminum, also where the input file states them. **`wake.loss`** is a uniform rate that is added to the rate of the three wakes. It has the sign of a change of energy, so that a negative value is a loss and a positive value a gain.

(param-chamber-wake-model)=
**`wake.model`** names the implementation of the wake. The one value accepted is `"genesis"`, the solver that was transcribed from Genesis4.

(param-write-wake-kernels)=
**`wake.write_kernels`** names a file into which setup writes the three wake functions, in eV per meter and per electron, as functions of the distance behind the source. It has an effect only with `wake.on`. The value at zero distance has half weight, and the sign is negative for a loss. A `z_long` table of Bmad requires the full value and the opposite sign, and the example [`bmad_wake`](generated/examples/bmad_wake.md) contains a table that was prepared in this way.

(input-space-charge)=
## `[space_charge]`

The table `[space_charge]` holds the numerical parameters of the space-charge solver. It does not turn space charge on. Space charge acts in the elements whose [`space_charge_method`](#lattice-attributes) is `slice`, and only where `bmad.csr_and_space_charge_on` is true. Where such an element is present, the run is refused unless `nz` is at least 1 for the short-range field or `longrange` is true for the long-range field, since the solver would otherwise return zero. The two fields are explained in [](#sec-spacecharge).

```{include} generated/input-keys.md
:start-after: <!-- begin keys-space_charge -->
:end-before: <!-- end keys-space_charge -->
```

**`space_charge.ngrid`** must be at least 2. **`space_charge.rmax`** is the least radius of the radial grid. Where a particle is farther than `rmax` from the centroid of its slice, the radius is 1.5 times the largest such distance, so that at zero the extent of the slice alone determines the grid. A slice whose charge is at one transverse point has no extent, and the run is then refused at the step that solves it unless `rmax` is positive.

(param-space-charge-model)=
**`space_charge.model`** names the implementation of space charge. The one value accepted is `"genesis"`, the solver that was transcribed from Genesis4, which solves each slice on a radial grid over azimuthal modes and longitudinal harmonics. What it contains in comparison with the slice model of Bmad is stated in [](#sec-spacecharge).

(input-bmad)=
## `[bmad]`

The table `[bmad]` sets those switches of the `bmad_com` and `space_charge_com` structures of Bmad that Lucifer exposes, and the defaults are those of Bmad. The switches are set before the lattice is read. A lattice file that sets the same switch, as in `bmad_com[csr_and_space_charge_on] = T`, therefore takes precedence over the input file.

```{include} generated/input-keys.md
:start-after: <!-- begin keys-bmad -->
:end-before: <!-- end keys-bmad -->
```

**`bmad.radiation_damping_on`** and **`bmad.radiation_fluctuations_on`** turn on the mean energy loss and the quantum diffusion of the spontaneous radiation, which correspond to `doLoss` and `doSpread` of the `&sponrad` namelist of Genesis4. Both act in the segments of either FEL method and in the elements between them ([](#sec-spontaneous)). `bmad.radiation_fluctuations_on` together with [`run.migrate`](#param-global-migrate) is refused: one random number is drawn for each [beamlet](glossary.md#gl-beamlet), so that the [quiet start](glossary.md#gl-quiet-start) is preserved, and migration separates the particles of a beamlet. Either switch is refused with a [device](glossary.md#gl-device).

At the value `false`, **`bmad.sr_wakes_on`** turns off the short-range [wakes of the elements](#element-wakes) without a change of the lattice. A long-range wake is refused at either value of `bmad.lr_wakes_on`. The keys `space_charge_mesh_size`, `sc_min_in_bin`, `rel_tol_tracking` and `particle_sigma_cutoff` are parameters of the space-charge calculation of Bmad. A run whose elements would reach that calculation is refused, so that the four have no effect on a result. An FEL segment whose step equals `bmad.default_ds_step` is refused as a segment without a step ([](#sec-element)).

(lattice-attributes)=
## Lattice attributes

An [FEL segment](glossary.md#gl-fel-segment) is an undulator or wiggler carrying Bmad's `fel_method` attribute, and the method is what selects the physics:

| `fel_method` | Meaning |
|---|---|
| `off` | The default. Not an FEL segment, and this program leaves it to the seam |
| `averaged` | The wiggle-averaged model. The production workhorse |
| `unaveraged` | Direct integration through the undulator field, with no period averaging |

It is Bmad's own attribute rather than anything this program registers, so `show ele` prints it, a written lattice keeps it, the parser refuses a misspelling, and every other Bmad program loads the lattice. It is class-settable as any attribute is, `undulator::*[FEL_METHOD] = unaveraged`, and the two settings mix freely in one line. A class statement selects elements by their key, so `undulator::*` does not reach a segment written as a `wiggler`. Bmad gives no message when a class statement matches no element. `tracking_method` is a separate axis and names how one particle crosses the element, as it does everywhere in Bmad. An FEL segment leaves it at `bmad_standard` and is the plain periodic wiggler its field attributes describe outside the FEL walk.

Space charge is per element too, through Bmad's own `space_charge_method` attribute rather than anything this program registers:

| `space_charge_method` | Meaning |
|---|---|
| `off` | The default. No space charge in this element |
| `slice` | The slice-binned longitudinal solve, with the FEL slices as the bins |

`fft_3d` and `cathode_fft_3d` are refused on an FEL element, since their solvers want a three-dimensional grid this walk does not build. On an element that is not an FEL element, any method other than `off`, and any `csr_method` other than `off`, is refused while the master switch is on and the interlude model is `bmad`. The seam tracks one slice at a time through Bmad's `track1_bunch`, whose collective paths need a centroid orbit this program does not carry. Bmad would return the bunch untracked with no error. The transcribed Genesis interlude applies the slice solve itself, so with `interlude_model = "genesis"` a `slice` interlude is tracked. Bmad's master switch applies as it does everywhere else: `bmad.csr_and_space_charge_on` must also be true, and when elements ask for `slice` while it is false the run says so and tracks without space charge. Bmad's `space_charge_com` `n_bin`, set in the lattice file is ignored, because the slices are the bins. Inside the Bmad seam the same attribute drives Bmad's own machinery, so one lattice reads the same way in every Bmad program.

The unaveraged mode's two numbers are run switches, [`run.unaveraged_steps_per_period`](#param-global-unaveraged-steps-per-period) and [`run.unaveraged_ramp_periods`](#param-global-unaveraged-ramp-periods), rather than per-element attributes.

(attr-fel-tracking)=
**`unaveraged`** is a full Newton-Lorentz quiver with no period averaging and no coupling factor anywhere in its inputs. The run writes an energy ledger beside its other outputs. **`averaged`** is the wiggle-averaged model, whose transverse maps are chosen by [`run.transport_model`](#param-global-transport-model). See [](#sec-unaveraged).

The FEL parameters themselves come from the element: `aw` from `b_max` and `l_period`, the helicity from `field_calc`, and the step from `ds_step`. Each is asserted at setup. See [](#sec-element).

(element-wakes)=
### Element wakes

Elements carrying Bmad `sr_wake` definitions, either pseudomodes or a tabular `z_long`, act across the whole time window through slice concatenation. The conventions, the step size, the kick at the middle of an undulator and the refusals are in [](#sec-seamwake). Wakes and space charge are both refused in the unaveraged mode, which does not wire them into its step.

## Outputs

Every output file, and how to read it, is [](reading-output.md). In brief: `<out_root>.stats.h5` is the production statistics file, and `<out_root>.diag.txt` is the text comparison instrument written only under `write_diag`. The end state is dumped as openPMD. The pulse file, and the escaped-field file under `run.write_escaped`, are openPMD wavefront files written beside it, and [](genesis4.md) covers the exchange with Genesis4.
