---
title: Performance
short_title: Performance
tags: [record]
---

This page is a record of measured run times: the phases in which a run spends its time, the dependence of that time on the grid, on the number of particles and on the number of threads, and the times of the [device](glossary.md#gl-device). A measured time belongs to the computer and to the build that produced it, and each table states both. The page is therefore written by hand and is not among the pages of `generated/`.

No test of the [keystone](glossary.md#gl-keystone) or of the Linux CI job judges a wall time ([](validation.md#val-what-is-tested)). The keystone runs five jobs at once and a CI runner shares its hardware, so that neither gives a time that repeats. The times of this page are measured by hand, with the performance benchmark `tests/run_perf_benchmark.sh` and the scripts of `tests/perf/` ([](#perf-reproducing)), on a release build and on a computer that runs nothing else.

The times are taken by the module [`fel_timer_mod`](generated/api.md#api-fel-timer-mod), which accumulates the wall time of each phase between the boundaries of its regions. The `timing` part of the closing block of every run prints the phases that took time, `--verbose` prints the whole table, and the group `timing/` of the [stats file](glossary.md#gl-statistics-file) holds every phase. Every timed region belongs to one phase, so that the phases sum to the [walk](glossary.md#gl-walk) less a remainder, which has a row of its own named `unaccounted`. The remainder was 0.02% of the walk when the timers were introduced, on 2026-09-01, and it is at most 0.008 s in the runs of [](#perf-the-phase-profile), so that the phases account for the walk.

The run outside the walk is recorded in seven entries of `timing/`. Before the walk they are `init_beam` and `init_field`, the times in which the beam and the field are read or built, and `setup`, the remaining time from the start of the process to the walk. After the walk they are `final_beam`, `final_field`, `stats_file` and `final_pulse`, the times in which the beam, the field and the stats file are written at the exit and the pulse file is finished. The run less its walk and those seven entries is the time between the timed regions, which is at most 0.002 s in the runs of [](#perf-the-bank). Two of the times are divided further. `bank` is the part of the slippage phase in which the planes that leave the [window](glossary.md#gl-window) are taken, and `bank_moments` and `bank_write` are its parts. `final_pulse_read`, `final_pulse_drift`, `final_pulse_write` and `final_pulse_group` are the parts of `final_pulse`. `--verbose` prints the entries that took time below the table of the phases, and the `timing` part of the closing block states the time of the pulse file beside that of the run.

No timer is placed inside a parallel region, as the header of `fel_timer_mod` states. The [deposit](glossary.md#gl-deposit) and its transform alternate within the loop over the [slices](glossary.md#gl-slice), as do the gather of the field and the Runge-Kutta step, so that a reading of the clock between them would lengthen the loop that it times. The division of the time between them is taken with a sampling profiler ([](#perf-the-sampling-split) and [](#perf-the-sampling-split-unaveraged)).

The tables of this page are also the measurements to which the rates of the [estimate](glossary.md#gl-estimate) of the run time are fitted. Every run prints the estimate in its header ([](#perf-estimate)). The module [`fel_cost_mod`](generated/api.md#api-fel-cost-mod) holds the rates, one for the particle [push](glossary.md#gl-push) and two for the field solve, and its header states the model. `tests/scripts/fit_cost_rates.py` fits five constants to the stats files of sixteen runs of this page. The largest residual of the walk over those runs is 10.7 percent, in the run of 96 slices with 512 particles per slice. The estimate holds for the computer of these tables, which the line that prints the estimate names, and the `timing` part of the closing block prints the measured walk with its ratio to the estimate. When the tables are measured again, the script is run again and its five constants are entered in the module. A sixth rate is that of a pass of the [spectral propagator](glossary.md#gl-propagator) along $\tau$. It is fitted by `tests/scripts/spectral_field.py cost` from the rows of the table of [](spectral-field.md#spectral-cost), and [](spectral-field.md#spectral-operations) states how the estimate counts the passes, those of the [interludes](glossary.md#gl-interlude) among them, and the planes of a field that is sampled more coarsely than the slices ([](spectral-field.md#spectral-coarse)).

The tables were measured under two toolchains, and the line of conditions over each table names its toolchain, its computer and its day. The tables that were measured again on 2026-10-24 were taken under gfortran 15.3 and clang 21.1 from conda-forge, the toolchain to which the [recorded digits](glossary.md#gl-level) of [](validation.md) have belonged since 2026-10-23. The tables kept from September 2026 were taken under gfortran 13.3 and the clang of 2025-06, and no later measurement has replaced them. Where a table of September is compared with a later one, the comparison is between two toolchains, and the text says so. The tables that were measured again on 2026-11-14 and 2026-11-15 were taken under the recorded plan of the transverse transform, `run.fft_plan = "wisdom"` ([](#perf-the-transform-length)). Every table of an earlier day was taken under the estimated plan of FFTW, the only plan that the program made until then, so that its times on a grid of a power of two are longer than those of the present program.

The line of conditions of every table that was measured before 2026-11-22 says that the table is kept as measured. Such a table keeps the conditions with which it was recorded, and the number of threads, the version of the program or the input file may be absent from its line.

(perf-reproducing)=
## The recipe of each table

The table of the phases ([](#perf-the-phase-profile)) and the series over the number of threads ([](#perf-thread-scaling)) are written by the phases mode of the performance benchmark:

```
./tests/run_perf_benchmark.sh --phases
```

The mode requires neither genesis4 nor MPI. Its runs begin from the [quiet start](glossary.md#gl-quiet-start) of Lucifer with shot noise, and from no imported file. The mode runs the profile at two numbers of slices, runs the smaller window at a series of numbers of threads, and prints both tables. `--npart` sets the number of particles per slice, `--big-slices` the number of slices of the larger window and `--ngrid` the transverse grid, which is 256 by default, and `--no-sweep` omits the series over the threads. The table of [](#perf-particles-and-grid) is written by the same command with `--npart 512` and with `--npart 8192`. The table of [](#perf-the-transform-length) is written with `--grid-scan "128 151 255 256 257"`, which runs the smaller window on each grid three times and takes the shortest walk. The kept tables that state an `ngrid` of 255 were measured before the input files were moved to grids of a power of two, and under the present toolchain the times on the two grids differ by less than 0.3 percent ([](#perf-the-transform-length)).

The table of the device ([](#perf-device)) is written by:

```
./tests/perf/device_table.sh
```

Its four input files, `steady_1x8192.toml`, `sase_24x4096.toml`, `sase_96x8192.toml` and `floor_1x1024.toml`, stand beside the script. The time that a stats record adds to a run on the device ([](#perf-device-records)) is measured with:

```
./tests/perf/device_records_table.sh
```

The GPU time of each pass of the transform along $\tau$ ([](#perf-device-tau)) is measured with:

```
./tests/perf/tau_pass_table.sh
```

The script runs the two SASE windows and `sase_1280x1024.toml` on the device with `run.device_timing = true`, three times each, and prints the run with the fewest busy seconds. The line of averaged and unaveraged segments under the two propagators ([](#perf-device-unaveraged-spectral)) is run by:

```
./tests/perf/unavg_spectral_table.sh
```

The comparison with Genesis4 on one FLASH1 cell ([](#perf-flash1-cell)) requires genesis4 and its MPI launcher, and is run by:

```
./tests/perf/flash1_cell_table.sh
```

The comparison of a Gaussian bunch with a uniform current in the electrons mode ([](#perf-thread-balance)) is run by:

```
./tests/perf/thread_balance_table.sh
```

The script runs the two input files of `tests/perf/thread_balance/` at 1, 2, 4 and 8 threads and at the number of performance cores, three times each, and prints the fastest. `--scale` lengthens the bunch and the [window](glossary.md#gl-window) for a computer with more cores, and `--tsv` appends the rows to `docs/figures/thread-balance.tsv`. With `OMP_SCHEDULE=static` in the environment every loop over slices takes the static schedule. The rows of the node were made with `--threads "16 32 64 128" --scale 4`, with and without that variable, and those of its 300 slices with `--threads 128 --scale 1`.

The phases that pass over the field planes are timed on a node of many cores ([](#perf-field-planes)) with:

```
./tests/perf/node_field_table.sh
```

The script reads the sockets, the NUMA nodes and the third-level caches of the computer from `/sys`, binds one thread to a core, and runs the window of the phases mode with 1024 slices at several grids, placements of the threads and memory policies of `numactl`. Each run appends a row to a table: the wall times of `timing/` of the stats file, the times summed over the threads, the counters of `perf stat` in user mode and the page faults of the process. `--sets` selects the runs. The set `scaling` runs the window on two grids and the two bunches of `tests/perf/thread_balance/` at 16, 32, 64 and 128 threads, and is run once for each of two builds with `--exe`. The set `probe` compiles and runs `tests/perf/node_memory_probe.c`, and the set `profile` takes a sampling profile with `perf record` and the memory of the process by node with `numastat`. `tests/perf/node_field_row.py --print` prints a table.

A loop over slices lasts as long as its slowest thread. `timing/field_solve_wait` of the stats file is the time of the slowest thread of the field solve less the mean of the threads, summed over the steps. On more than one thread, in a step that a stats record follows, a thread of the field solve also takes the passes of that record over the plane it has just solved, where a plane is 2 MB or less. `timing/stats_planes_kept` counts the planes whose passes were taken there. The environment variable `LUCIFER_STATS_PLANE_BYTES` sets another largest plane in bytes for a measurement, and 0 leaves every plane to the record. Their time is recorded with the stats record: summed over the threads in `timing/stats_and_diag_threads` and `timing/stats_field_threads`, and as its mean over the threads in the wall time `timing/stats_and_diag`, by which `timing/field_solve` is reduced.

Where the environment variable `LUCIFER_THREAD_TIMES` names a file, the program writes to it one line for each step: the count of the step, the thread that took the tail slice of the [window](glossary.md#gl-window), and the microseconds of each thread in the loops of the field solve of that step, in their deposit, in their transforms and in the reductions that the thread takes for the stats record. It also writes the addresses of the two tables of the propagator, of the field record, of the two transform buffers of each thread and of the working buffer that the buffered solver of FFTW allocates in each transform, at the first step and at each later step at which an address has changed. At the first step it writes the plan of the transform as FFTW prints it and the thread that planned first.

The script sets the variable for every run and keeps the file, with what `tests/perf/node_field_row.py --thread-times` reads from it: the wait, its division among the threads and among the NUMA nodes, the share of it in the thread of the tail slice, whose plane the slippage last zeroed, and the time of the slowest threads against the median of the threads in the deposit, in the transforms and in the other passes. On Linux each run also leaves what `/proc` states for each thread every five seconds, its processor, its user and system time, its page faults and its counts of the automatic NUMA balancing of the kernel, and the change of the counters of `/proc/vmstat` for that balancing over the run. Every 2.5 seconds it leaves the NUMA node that holds each page of those arrays, which the system call `move_pages` states, and the mappings of the program with their resident memory, their part in huge pages and their pages by node.

The set `wait` runs the window at 64 and 128 threads and repeats the run at 64 threads under two settings of the allocator of the C library, with the memory bound to all nodes by `numactl`, which takes its pages out of the automatic NUMA balancing, and with no transparent huge pages. It then takes a profile by thread and symbol with `perf record`.

FFTW allocates its planner and the twiddle tables of a transform size in the thread that plans first, and the plans of all threads read them there. The program plans in the main thread first, and the environment variable `LUCIFER_FFT_FIRST_THREAD` names another thread for a measurement. The set `owner` runs the window with the main thread planning first, then with a worker thread planning first at 4 to 128 threads, and takes profiles of both by thread and symbol, in cycles and in the fills of the first-level data cache by their source.

The set `record` runs the window on the grids of `--grids` at 32, 64 and 128 threads with the passes of the stats record taken by the record and by the solving thread, in turn.

The threads at work in the loops of the field solve and of the stats record over the slices are chosen by the program in a trial over the first steps ([](#perf-field-loop-threads)), while every other loop keeps the threads of the run. The keys `run.field_solve_loop_threads` and `run.stats_loop_threads` set the two numbers. The environment variable `LUCIFER_PLANE_THREADS` sets them for a measurement without a change of the input file: it holds one number for both loops, or two separated by a comma, that of the field solve first, where 0 is the choice of the program and a number at or above the threads of the run puts every thread to work. The threads at work are spread evenly over the threads of the run, and the others take no slice in those loops. Fewer threads are put to work under the static schedule that the program sets, and every thread stays at work under the dynamic schedule and under `OMP_SCHEDULE`. `timing/field_solve_loop_threads` and `timing/stats_loop_threads` record the threads at work at the end of the walk, `timing/field_solve_loop_threads_from` and `timing/stats_loop_threads_from` what set them, and `timing/field_solve_loop_trial` and `timing/stats_loop_trial` the numbers of threads that a trial timed, each with its shortest step. The wait of the field solve is counted from the mean of the threads at work.

The set `loops` runs the window on the grids of `--grids` at 128 threads with those loops on 128, 64, 32 and 16 threads, against runs started at 64, 32 and 16 threads. The set `rule` runs it at 128, 64, 32 and 16 threads as the program chooses and at 128 threads with every thread at work, in alternation with the executable that `--exe-base` names.

The time of a step of the averaged field solve in five forms of its transforms ([](#perf-solve-form)) is measured with:

```
./tests/perf/solve_form_table.sh
```

The script compiles `tests/perf/solve_form_probe.f90` with the compiler that `FC` names, against the FFTW under `FFTW_ROOT` or `CONDA_PREFIX`, and runs it on 256, 384 and 512 points at one thread and at the number of cores. The first run of a grid measures its plans and writes them to a wisdom file in the work directory, from which the runs of that grid at the other numbers of threads take them. The rows of the M3 Max were made with `--threads 12 --planes 96 --steps 40` and with `--threads 1 --planes 8 --steps 40`, and those of the node with `--threads "16 32 64 128" --planes 1024 --steps 8 --rounds 3`, run twice.

The record of the plan of the transform and the table of the time of one transform ([](#perf-the-transform-length)) are written by `util/make_fft_wisdom.py`, which is run in the environment of the build.

The table of the estimate and the measured walk ([](#perf-estimate)) is printed from `timing/walk` and `timing/estimate_walk` of the stats files of runs that are made one at a time:

```
./tests/scripts/estimate_vs_clock.py tier1=<stats file> tier1_unavg=<stats file> ...
```

The sampling split ([](#perf-the-sampling-split) and [](#perf-the-sampling-split-unaveraged)) is taken on macOS with the profiler `sample` of the system:

```
OMP_NUM_THREADS=12 build-release/bin/lucifer <input>.toml &
sample $(pgrep -n lucifer) 15 1 -file prof.txt -mayDie
```

The averaged input file is that of 96 slices which the phases mode writes. The unaveraged input file is `tests/perf/unavg_sample.toml`, which is run on one thread and sampled for 20 s. The split is read from the section `Sort by top of stack` of the output, which gives for each symbol the samples that were taken in the symbol itself and not in the routines that it calls. The call graph of the output is given for each thread, so that the samples of one routine are divided among the stacks of the threads.

The table of the [frame series](glossary.md#gl-frame) ([](#perf-frames-slab)) is measured from the directory `tests/perf/` with:

```
OMP_NUM_THREADS=12 ../../build-release/bin/lucifer flash1_frames.toml 'run.track_end="UND##1"' run.out_root=<scratch>/f
```

The row `dumps` of the table of the phases is the time of the frames, and the run of the whole line is the same command without `run.track_end`. The frames of two builds are compared dataset by dataset with `h5py`, in the bytes of every dataset and in every attribute except `date` of the beam file.

The vectorization audit ([](#perf-the-vectorization-audit)) is run by:

```
./tests/scripts/vec_audit.sh
```

The script takes the compile command from the makefile of the production build, so that its report describes the binary of that build. The production build is therefore made first.

(perf-the-phase-profile)=
## The phase profile

The table gives the time of each phase of the walk for the two input files that `tests/run_perf_benchmark.sh --phases` writes ([](#perf-reproducing)). Both runs track the whole 6-FODO [Benchmark1-SASE line](glossary.md#gl-aramis) with 2048 particles per slice and a transverse grid of 256 points, on 12 threads and with the [source filter](glossary.md#gl-source-filter) at its default. The window of the first run has 96 slices and that of the second has 504. Each column is one run. The columns headed `2026-11-15` are the record that this one replaces, of the same input files on the same computer, and they are kept as measured on that day.

*Measured 2026-12-10: Apple M3 Max, 12 performance cores, 12 threads, production build of Lucifer at commit `b059a38`, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"`. The input files are the two that `tests/run_perf_benchmark.sh --phases` writes, with no key changed.*

| phase | 96 slices | 2026-11-15 | 504 slices | 2026-11-15 |
|---|---|---|---|---|
| field solve (deposit and FFT) | 11.205 s, 57.1% | 11.324 s, 55.5% | 61.016 s, 64.2% | 60.978 s, 60.5% |
| particle push (transverse maps, RK4) | 3.317 s, 16.9% | 3.929 s, 19.2% | 17.053 s, 18.0% | 21.355 s, 21.2% |
| `= FEL step`, the sum of the phases inside it | 14.601 s, 74.4% | 15.294 s, 74.9% | 78.152 s, 82.3% | 82.378 s, 81.7% |
| stats and diag | 2.441 s, 12.4% | 2.622 s, 12.8% | 12.406 s, 13.1% | 13.776 s, 13.7% |
| slippage, with the [bank](glossary.md#gl-bank) | 2.147 s, 10.9% | 2.089 s, 10.2% | 2.319 s, 2.4% | 2.508 s, 2.5% |
| field drift through the breaks | 0.300 s, 1.5% | 0.289 s, 1.4% | 1.437 s, 1.5% | 1.466 s, 1.5% |
| [seam](glossary.md#gl-seam) interlude | 0.096 s, 0.5% | 0.092 s, 0.5% | 0.488 s, 0.5% | 0.505 s, 0.5% |
| undulator prep (plans, kernel cache) | 0.078 s, 0.4% | 0.040 s, 0.2% | 0.081 s, 0.1% | 0.045 s, 0.0% |
| wake | 0.000 s, 0.0% | 0.000 s, 0.0% | 0.000 s, 0.0% | 0.000 s, 0.0% |
| element end | 0.030 s, 0.2% | 0.030 s, 0.1% | 0.157 s, 0.2% | 0.171 s, 0.2% |
| unaccounted | 0.005 s, 0.0% | 0.004 s, 0.0% | 0.008 s, 0.0% | 0.006 s, 0.0% |
| walk | 19.619 s | 20.419 s | 94.967 s | 100.810 s |
| run, which is the walk with the reads, the setup and the writes | 22.194 s | | 98.313 s | |

A second pair of runs on the same day gives walks of 19.804 s and 93.244 s, so that two columns that differ by 2 percent agree within the spread of one run. With respect to 2026-11-15 the walk is shorter by 0.8 s at 96 slices and by 5.8 s at 504. The particle push is shorter by 0.6 s and 4.3 s, which is 16 and 20 percent. The transverse map of the Bmad transport model was changed on 2026-11-16, the day after that record, and the change shortened the push of the FLASH1 cell by 14 percent ([](#perf-flash1-cell)). The statistics are shorter by 0.2 s and 1.4 s. The field solve is the same within the spread, 11.2 s where it was 11.3 s and 61.0 s where it was 61.0 s, with 59.9 s in the second run at 504 slices. The field solve is the longest phase and takes more than half of the walk at both sizes.

The record of 2026-11-15 was the first under the recorded plan of the transform. The record of 2026-10-24 was made under the plan that FFTW estimates. With respect to that record the field solve of 2026-11-15 took 45 percent of the time at 96 slices, 11.324 s where it had taken 25.152 s, and 49 percent at 504, 60.978 s where it had taken 124.885 s. The walk took 61 percent of the time at both sizes, 20.419 s where it had taken 33.574 s and 100.810 s where it had taken 165.546 s. The greater part of the difference is that of the plan. Until 2026-11-14 every run made the plan that FFTW estimates, which for a grid of 256 points takes 2.2 times as long on twelve threads as the plan that the planner of FFTW finds by timing. Since that day the program makes the second plan from a record of it ([](#perf-the-transform-length)). The drift of the field, which is made with the same transform, became shorter with it, from 0.619 s to 0.289 s at 96 slices.

The remainder of the difference is that of the passes of the solve over a plane. Since 2026-11-15 `fel_field_step` copies a plane once into the work buffer of the thread, where the plane is transformed, multiplied and transformed back, and the last pass writes the plane back. Before that day each transform copied the plane into the buffer and out of it. The source is accumulated in a second buffer that the thread keeps ([`solve_plane`](generated/api.md#api-solve-plane), [`wavefront_fft2_buffers`](generated/api.md#api-wavefront-fft2-buffers)). Under the recorded plan alone, on 2026-11-14, the field solve took 12.494 s at 96 slices and 69.737 s at 504.

The slippage phase contains the time of the bank. Since 2026-10-25 a run keeps the escaped field by default ([`run.keep_escaped_field`](input-reference.md#param-global-keep-escaped-field)), and within the slippage phase the moments of the planes that leave the window at its head are evaluated and the planes are written to the pulse file. With `run.keep_escaped_field = false` the phase takes 0.091 s at 96 slices and 0.093 s at 504, so that the bank takes 2.06 s and 2.23 s of the phase. On 2026-10-24, before the bank was kept by default, the phase took 0.095 s and 0.092 s. The time of the bank is nearly the same at 96 and at 504 slices, because the number of planes that leave is determined by the steps of the line and does not depend on the length of the [window](glossary.md#gl-window): 1184 planes leave in both runs.

The bank takes a second time of that magnitude after the walk, in which `fel_finish_pulse` completes the pulse file. The run less its walk takes 2.58 s at 96 slices and 3.35 s at 504 with the bank, and 0.21 s and 0.78 s with `run.keep_escaped_field = false`, so that the pulse file is completed in 2.37 s and 2.56 s. The bank therefore takes 4.4 s of a run of 22.2 s at 96 slices, and 4.8 s of a run of 98.3 s at 504. [](#perf-the-bank) divides both times into their parts, and in the later of the two programs that it records the bank takes 1.2 s of the first run and 1.3 s of the second. Each of the two input files states a window that is shorter than the slippage of the line. A run whose window contains the slippage, as a derived window does, banks no plane and writes no pulse file ([](diagnostics.md#sec-stats)).

(perf-the-bank)=
## The escaped-field bank

A run that keeps the escaped field spends time on its [bank](glossary.md#gl-bank) in two places. Within the slippage phase of the walk the planes that leave the window are drained: their moments are evaluated and the planes are written to the pulse file. After the walk `fel_finish_pulse` reads each banked plane from the pulse file, drifts it to the exit and writes it at its place in the order of the mesh ([](diagnostics.md#sec-stats)). The entries `bank` and `final_pulse` of `timing/` of the stats file record the two times, and the parts of each are entries of their own.

The measurement compares two programs. Until 2026-12-10 the drain and the finish each treated the planes one after another in one thread. In the later program the planes are treated in blocks of as many planes as the run has threads. `fel_drain_bank` copies each plane that leaves into a block, and when the block is full `fel_flush_bank` evaluates the moments of its planes, one plane in each thread, and writes the block. `fel_finish_pulse` reads one block from each end of the banked planes. Each thread drifts one plane of the first block and the plane of the second block with which it is exchanged, and the two blocks are then written. The headers of the three routines state the method and the memory that the blocks require ([`fel_drain_bank`](generated/api.md#api-fel-drain-bank), [`fel_flush_bank`](generated/api.md#api-fel-flush-bank), [`fel_finish_pulse`](generated/api.md#api-fel-finish-pulse)).

The table gives the times of both programs for the two input files of [](#perf-the-phase-profile), in each of which 1184 planes of 256 by 256 points leave the window. The two programs were run alternately, in three rounds. Each number is the smallest of the three rounds, and the largest follows it in parentheses.

*Measured 2026-12-10: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"`, hdf5 2.2.0, 12 threads. The columns headed `before` are Lucifer at commit `88fa16f` and the columns headed `after` are Lucifer at commit `4df8396`. The input files are the two that `tests/run_perf_benchmark.sh --phases` writes, with no key changed.*

| entry of `timing/` | 96 slices, before | 96 slices, after | 504 slices, before | 504 slices, after |
|---|---|---|---|---|
| `bank`, the drain of the planes inside the slippage phase | 2.060 s (2.138 s) | 0.533 s (0.576 s) | 2.187 s (2.443 s) | 0.550 s (0.566 s) |
| `bank_moments`, the moments of the planes | 1.738 s (1.828 s) | 0.246 s (0.266 s) | 1.839 s (2.091 s) | 0.252 s (0.255 s) |
| `bank_write`, the planes written as they leave | 0.309 s (0.330 s) | 0.260 s (0.285 s) | 0.336 s (0.352 s) | 0.272 s (0.287 s) |
| `final_pulse`, the finish of the pulse file after the walk | 2.381 s (2.441 s) | 0.642 s (0.685 s) | 2.502 s (2.618 s) | 0.752 s (0.914 s) |
| `final_pulse_read`, the banked planes read | 0.127 s (0.130 s) | 0.127 s (0.138 s) | 0.132 s (0.134 s) | 0.134 s (0.170 s) |
| `final_pulse_drift`, the banked planes drifted to the exit | 1.990 s (2.056 s) | 0.214 s (0.222 s) | 2.018 s (2.134 s) | 0.214 s (0.239 s) |
| `final_pulse_write`, the banked planes and the window written | 0.120 s (0.122 s) | 0.159 s (0.184 s) | 0.159 s (0.163 s) | 0.203 s (0.234 s) |
| `final_pulse_group`, the rows of the banked planes written and the file closed | 0.138 s (0.140 s) | 0.138 s (0.139 s) | 0.187 s (0.194 s) | 0.196 s (0.266 s) |
| `bank` and `final_pulse` together | 4.442 s (4.579 s) | 1.182 s (1.261 s) | 4.689 s (5.062 s) | 1.316 s (1.464 s) |
| `slippage`, the phase of the walk | 2.175 s (2.251 s) | 0.646 s (0.702 s) | 2.304 s (2.578 s) | 0.670 s (0.686 s) |
| `walk` | 20.011 s (20.338 s) | 18.621 s (20.059 s) | 92.138 s (102.773 s) | 91.888 s (94.244 s) |
| `run` | 22.606 s (22.989 s) | 19.471 s (20.950 s) | 95.455 s (106.202 s) | 93.527 s (95.809 s) |

In the later program the bank takes 1.18 s at 96 slices where it took 4.44 s in the earlier one, and 1.32 s at 504 slices where it took 4.69 s. The moments of a plane with its angles require three transforms of the plane (`wavefront_params_of_plane`), which took 1.5 ms for each plane in one thread, and the moments of the 1184 planes take 0.25 s where they took 1.74 s. The drift of a plane evaluates the propagator at every point of the grid and transforms the plane twice (`wavefront_drift`), which took 1.7 ms for each plane, and the drifts take 0.21 s where they took 1.99 s. On twelve threads the moments are therefore evaluated in a seventh of the time and the drifts in a ninth.

The reads and the writes of the file are not shorter. The planes amount to 1.24 GB. They are written once as their blocks fill, read once after the walk and written once more there, as in the earlier program. These three passes with the close of the file take 0.68 s of the 1.18 s at 96 slices, where they took 0.69 s. The place of a plane in the file depends on the number of planes that leave, and the distance of its drift depends on the position of the exit. The walk accumulates both quantities step by step, so that neither is known when the first plane leaves. The distance of the drift of a plane enters its propagator, so that a position predicted before the walk that differed from the accumulated one in its last bit would change the pulse. The writes after the walk take 0.16 s where they took 0.12 s, in blocks of twelve planes where the planes were written one at a time. The remainder of `bank` beside its two parts, 0.025 s, is the copy of each plane into its block. The run less its walk and its seven entries outside the walk is 0.001 s at 96 slices and 0.002 s at 504.

The pulse file, the escaped file that `run.write_escaped` adds, the final field, the final beam and the stats file outside `meta/` and `timing/` are identical in every bit in the two programs, in every dataset and every attribute, at 1 thread and at 12. This holds for the two input files of the table, for a field of two polarizations in the unaveraged mode, for a fundamental with its third harmonic, under the [spectral propagator](glossary.md#gl-propagator), for a run that `run.track_end` ends at the second undulator of the line, and for a bunch in the tail half of the window, of whose 187 planes the first 24 to leave are empty. The environment variable `LUCIFER_BANK_BLOCK` sets another number of planes of a block for a measurement, and the [validation suite](glossary.md#gl-validation-suite) requires the files to be the same with blocks of 1, 5 and 1000 planes ([](validation.md#val-bank-blocks)).

(perf-the-transform-length)=
## The transform length

The [tiers](glossary.md#gl-tier) of the [validation suite](glossary.md#gl-validation-suite) and the input files of the performance benchmark run a transverse grid of 256 points. A derived number of points is rounded up to a power of two, so that one input file runs on the CPU and on the Metal field solver without change ([`field.grid_n_pts`](input-reference.md#param-wavefront-grid)). The transform of one plane is made by FFTW, and its time depends on the plan that FFTW makes for it as much as on its length.

The plans that FFTW can make, and the reason for which a run makes its plan from a record, are described in [](#sec-numerics). Until 2026-11-14 the program made the plan that FFTW estimates without timing (`FFTW_ESTIMATE`). Since that day it makes the plan that the planner of FFTW found once at `FFTW_PATIENT`, which is recorded as a wisdom text of FFTW in `src/wavefront_wisdom_mod.f90` for the square grids whose number of points is a power of two from 32 to 2048. The table gives the time of one in-place transform on one thread, as `util/make_fft_wisdom.py` timed it when it wrote the record.

*Measured 2026-11-14: Apple M3 Max, one thread, fftw 3.3.11 from conda-forge, build `nompi_haf1500d_100`, kept as measured.*

| ngrid | estimated plan | recorded plan | ratio |
|---|---|---|---|
| 32 | 1.9 µs | 2.1 µs | 0.9 |
| 64 | 9.0 µs | 9.7 µs | 0.9 |
| 128 | 171 µs | 62 µs | 2.7 |
| 256 | 989 µs | 288 µs | 3.4 |
| 512 | 5.28 ms | 1.29 ms | 4.1 |
| 1024 | 38.1 ms | 6.42 ms | 5.9 |
| 2048 | 132 ms | 35.0 ms | 3.8 |

At 32 and 64 points the two plans take the same time within the spread of the timing, and a run on a grid of 64 points gives the same bits under either plan. From 128 points upward the estimated plan is slower by a factor of 2.7 to 5.9. With twelve threads that each transform their own planes, as in the field solve, the transform of 256 points takes 0.83 ms of thread time under the estimated plan and 0.38 ms under a measured plan, a ratio of 2.2. A plane of that grid occupies a megabyte, and the threads share the memory.

The package fftw 3.3.11 of conda-forge was built again, as `nompi_h24d2f3d_102`, with the routines of FFTW for the NEON vector instructions of the processor. FFTW compares a signature of its own code with that of a wisdom text, and this build refuses the text of the earlier one. Until 2026-12-30 a run of a program linked with it therefore made the estimated plan. Since that day the source records a text for each of the two builds. The nine packages of fftw 3.3.11 that conda-forge had for Apple silicon on that day, with and without MPI, have the signature of one of the two.

*Measured 2026-12-30: Apple M3 Max, one thread, fftw 3.3.11 from conda-forge, build `nompi_h24d2f3d_102`, kept as measured.*

| ngrid | estimated plan | recorded plan | ratio |
|---|---|---|---|
| 32 | 1.2 µs | 1.2 µs | 1.0 |
| 64 | 5.1 µs | 5.3 µs | 1.0 |
| 128 | 62 µs | 36 µs | 1.8 |
| 256 | 628 µs | 198 µs | 3.2 |
| 512 | 3.21 ms | 0.85 ms | 3.8 |
| 1024 | 21.5 ms | 3.99 ms | 5.4 |
| 2048 | 90.3 ms | 24.0 ms | 3.8 |

At 128 points and below, the two plans of this build give the same bits. They have the same arithmetic and differ in the order in which they read and write the memory.

The next table gives the run of `examples/sase`, of 96 slices on a grid of 256 points, on twelve threads. Each row is the shortest walk of three, and the runs of the three rows were made in turn. The program of the first row is built in the environment of the recorded digits, with Bmad 20261122-0. The program of the other two is built in an environment made from `environment.yml`, with Bmad 20261217-0.

*Measured 2026-12-30: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11 from conda-forge, kept as measured.*

| build of fftw | plan in use | walk | field solve |
|---|---|---|---|
| `nompi_haf1500d_100` | recorded | 18.88 s | 11.62 s |
| `nompi_h24d2f3d_102` | recorded | 15.94 s | 8.93 s |
| `nompi_h24d2f3d_102` | estimated | 27.09 s | 19.56 s |

With the later build the run on the estimated plan is longer than the run on the recorded plan by a factor of 1.7, and its field solve by a factor of 2.2.

A further table gives the walk on each grid. The input file is the smaller of the two input files of the phases mode, with 96 slices of 2048 [macroparticles](glossary.md#gl-macroparticle) over the whole line, on 12 threads of a production build, and `grid_n_pts` alone is varied (`tests/run_perf_benchmark.sh --phases --grid-scan`). Each grid is run three times and the shortest walk is given. The column `seconds a point` is the walk divided by the number of points of the grid. On the small grids the greater part of the walk is the work on the particles, which does not depend on the grid. The record does not contain the grids of 151, 255 and 257 points, so that their runs make the estimated plan and state so in a warning.

*Measured 2026-11-15: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"`, kept as measured.*

| ngrid | factors | plan in use | points | walk | seconds a point | walk, 2026-10-24 |
|---|---|---|---|---|---|---|
| 128 | 2^7 | recorded | 16384 | 8.632 s | 5.27e-4 | 12.563 s |
| 151 | prime | estimated | 22801 | 23.356 s | 1.02e-3 | 22.575 s |
| 255 | 3 x 5 x 17 | estimated | 65025 | 32.900 s | 5.06e-4 | 32.418 s |
| 256 | 2^8 | recorded | 65536 | 20.291 s | 3.10e-4 | 32.308 s |
| 257 | prime | estimated | 66049 | 57.328 s | 8.68e-4 | 53.614 s |

On 2026-11-15 the walk on the grid of 256 points takes 62 percent of the walk on the grid of 255 points, where the two were within 0.3 percent of each other under the estimated plan. The walks of the three grids on the estimated plan are 1 to 7 percent longer than on 2026-10-24. On 2026-11-15 the drain of the bank in the slippage phase added about 2 s to a run ([](#perf-the-bank)), and the passes of the solve took less time than on 2026-10-24. A grid whose number of points is prime is the slowest under either plan, since FFTW transforms a prime length by its general algorithm.

A recorded text serves the build of FFTW with which it was measured. On another platform, with another build, and for a grid whose number of points is not a power of two, `lucifer --fft-wisdom` measures the plan once and writes it to a file of the computer, and a run plans from that file as it plans from the record ([`run.fft_wisdom_file`](input-reference.md#param-global-fft-wisdom-file)). The plan of 127 points that the command measured on the computer of these tables took 1.6 s to find.

The transforms of the [spectral propagator](glossary.md#gl-propagator) along $\tau$ are one-dimensional, over the planes of the field and of the [pad](glossary.md#gl-pad), and they are made with the plan that FFTW estimates ([`spectral_fft1_plan`](generated/api.md#api-spectral-fft1-plan)). The last table of this section gives the time of one in-place transform under each plan, timed through the binding of `util/make_fft_wisdom.py`, with the 0.1 µs of the call included.

*Measured 2026-11-15: Apple M3 Max, one thread, fftw 3.3.11 from conda-forge, kept as measured.*

| length | estimated plan | measured plan | ratio |
|---|---|---|---|
| 40 | 172 ns | 168 ns | 1.02 |
| 48 | 190 ns | 177 ns | 1.07 |
| 64 | 218 ns | 173 ns | 1.26 |
| 112 | 324 ns | 330 ns | 0.98 |
| 128 | 410 ns | 308 ns | 1.33 |
| 256 | 647 ns | 579 ns | 1.12 |
| 520 | 1.79 µs | 1.48 µs | 1.22 |
| 1040 | 3.36 µs | 3.06 µs | 1.10 |
| 1296 | 3.93 µs | 3.46 µs | 1.14 |
| 2048 | 5.91 µs | 5.50 µs | 1.07 |
| 4228 | 51.3 µs | 54.1 µs | 0.95 |

The spectral section of the validation suite runs the lengths 40 and 48, at which the estimated plan takes 2 and 7 percent longer than the measured plan. The transform is one part of a pass that also gathers each line across the planes and scatters it back. No example runs the spectral propagator. The estimated plan takes a quarter to a third longer at the lengths 64 and 128, and a seventh longer at 1296, which is the length of the window of 1280 planes of [](#perf-device-tau) with its pad. The length of a transform is determined by the window and the pad of the run, so that a record in the source cannot contain every length, and these transforms are made with the estimated plan.

An earlier version of this section attributed the longer field solve on 256 points, with respect to the 255 points of the record of September 2026, to the treatment of a power of two by the FFTW library. The difference was that of the estimated plan: the same library transforms 256 points 2.2 times faster with a plan that its planner has found by timing. Genesis4 plans with `FFTW_MEASURE`, and the comparison with Genesis4 on a grid of 256 points is recorded in [](#perf-flash1-cell). The times of the particle push and of the field solve as a function of the number of particles, on the same grid, are recorded in [](#perf-particles-and-grid).

(perf-particles-and-grid)=
## The push and the field solve as a function of the number of particles

The time of the field solve and the time of the particle push depend differently on the sizes of a run, so that their ratio is a property of the input file and *not* of the program. The table gives both times for three numbers of particles per slice, on the computer and the line of [](#perf-the-phase-profile), with 96 slices on 12 threads. Each row is one run.

*Measured 2026-11-15: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"`, kept as measured.*

| particles per slice | particle push | field solve | walk |
|---|---|---|---|
| 512 | 1.035 s, 6.1% | 11.276 s, 67.0% | 16.840 s |
| 2048 | 3.929 s, 19.2% | 11.324 s, 55.5% | 20.419 s |
| 8192 | 16.294 s, 44.1% | 12.625 s, 34.2% | 36.922 s |

The time of the push is proportional to the number of particles (1.035 s, 3.929 s and 16.294 s for 512, 2048 and 8192 particles per slice), and the time of the field solve is nearly constant (11.276 s, 11.324 s and 12.625 s). The three transforms of $256^2$ points that a slice requires in each step take the same time for any number of particles that is deposited on the grid. The push and the field solve take equal times near 6200 particles per slice on the grid of 256 points. Under the estimated plan, on 2026-10-24, the field solve took 25 s in all three rows, and the two times were equal beyond 8192 particles per slice.

Because the time of the transforms is constant, the field solve can be divided into its parts without a profiler. A fit of $C + d \cdot n$ to the rows of 512 and of 8192 particles gives $C = 11.19$ s and $d = 1.76 \times 10^{-4}$ s per particle. The slope $d$ is the time of the deposit. It was 2.15e-4 on 2026-10-24 and 2.16e-4 on 2026-11-14, under either plan, since the deposit contains no transform. The loop of the deposit is the same on the three days. In the program of 2026-11-15 the deposit fills an array that the thread keeps, where the earlier programs filled an array that was allocated for each call. At 2048 particles per slice the fit gives 11.19 s for the transforms and the propagator and 0.36 s for the deposit, 11.55 s where 11.324 s is measured, a residual of 2.0 percent for a fit to two points.

[](validation.md#val-particle-path) records a case of 131 slices in which the particle path took the greater part of the run at 8192 particles per slice, while the time of the transforms of the field remained constant. The table of this section shows the same dependence.

(perf-thread-scaling)=
## Thread scaling

The run is 96 slices of 2048 particles per slice through the full line, on one computer and one build at 1, 2, 4, 8 and 12 threads. The implied serial fraction is that of Amdahl's law for a speedup $S$ on $n$ threads, $f = (n/S - 1)/(n - 1)$. It is a property of this run and *not* of the program.

*Measured 2026-11-15: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"`, kept as measured.*

| threads | walk | speedup | efficiency | implied serial |
|---|---|---|---|---|
| 1 | 175.9 s | 1.00 | the reference | |
| 2 | 93.0 s | 1.89 | 95% | 5.7% |
| 4 | 48.7 s | 3.61 | 90% | 3.6% |
| 8 | 26.9 s | 6.54 | 82% | 3.2% |
| 12 | 20.4 s | 8.62 | 72% | 3.6% |

The walk on one thread is 47 percent of the 372.3 s of 2026-10-24, and the speedup on twelve threads is 8.62x where it was 11.22x on that day. The parallel part of the walk became shorter with the transform, while the serial part became longer: the slippage phase, which was serial on the day of the table, contained the drain of the bank, 2.1 s of this run at every number of threads, which is 1.2 percent of the walk on one thread and 10.2 percent of the walk on twelve. Since 2026-12-10 the moments of the banked planes, which were 1.7 s of the 2.1 s, are taken on all threads ([](#perf-the-bank)), and this table was not measured again. The implied serial fraction is 3.2 to 5.7 percent over the sweep, and the estimate takes 3.55 percent, fitted over the whole sweep.

[](validation.md#val-parallelism-openmp-over-slices) records a speedup of 3.97x at 8 threads on 32 slices in a debug build, and states that a run of more slices reaches a larger one. At 96 slices in a production build 8 threads give 6.54x, which agrees with that statement.

The slippage phase with the drain of the bank was the largest serial phase of this record, and the other serial phases this page names account for 0.7% of the walk. Two parallel regions are spawned per integration step (1068 steps, so about 4300 region entries).

The walk of a steady-state run is not shortened by threads. The loops in threads are over the slices, and a steady-state [window](glossary.md#gl-window) has one slice: the unaveraged example took 21.94 s at 1 thread and 21.76 s at 12 on 2026-09-01, before the hoist and the interchange of the loops of the push ([](#perf-the-hoist-measured)) shortened the step of that mode to 60 percent of its time.

The drift of the field through a field-free element is likewise a loop over the slices in threads. A time-dependent line calls `wavefront_drift` once for each field-free element. Until 2026-08-20 the loop over the slices of that call was serial, and a run of 590 slices on 256 points took about 0.5 s for each element on one core, which was the largest serial block of its walk.

(perf-electrons)=
### Every electron of the LCLS window, on 12 and on 128 cores

The run is the example `lcls_electrons` ([](generated/examples/lcls_electrons.md)): the 30.8 pC window of LCLS loaded with `beam.load_mode = "electrons"` ([](electrons-mode.md)), 192,386,391 particles in 300 slices on a 128-point grid, 1254 steps over 132 m with 96 field-free elements between the segments. The runs gave the same exit power, pulse energy and bunching to every digit the program prints.

*Measured 2026-11-21. Apple M3 Max: 12 threads, gfortran 15.3.0, with another program on the same cores for the first hour of the run. NERSC Perlmutter CPU node: two AMD EPYC 7763, 128 cores, 512 GB, 128 threads bound to cores and spread, gfortran 15.3.0 and Bmad from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"` with the plan measured on the node, kept as measured.*

| phase | M3 Max, 12 threads | Perlmutter, 128 threads, one branch | Perlmutter, 128 threads, a branch for each thread |
|---|---|---|---|
| particle push | 4330 s | 970 s | 974 s |
| interludes | 375 s | 1235 s | 133 s |
| statistics | 1253 s | 224 s | 217 s |
| field solve | 746 s | 194 s | 195 s |
| walk | 6704 s | 2623 s | 1519 s |
| memory at the peak | 16.9 GB | 30.9 GB | 31.3 GB |

The M3 Max run and the first node run had one branch of the lattice for all the threads of an interlude, and the second node run has a branch for each thread, which the next section measures. With it the walk on the node is 4.4 times as fast as on the M3 Max, and the interludes are 9 percent of it.

In the first node run the particle push, the statistics and the field solve are 3.8 to 5.6 times as fast as on the M3 Max, and the walk 2.6 times. The interludes are the exception: they take 3.3 times as long on 128 threads as on 12, and are 47 percent of that walk. In an interlude each thread converts one slice at a time to a Bmad bunch of 224 bytes per particle, tracks it through the element with `track1_bunch` and converts it back, 144 MB allocated and written per slice per element. In thread-seconds the push takes 2.4 times as much on the node as on the M3 Max and the interlude 35 times as much, so relative to the push the interlude takes 15 times as many thread-seconds on the node as on the M3 Max. That run was made with one branch for all the threads, and what limited it is measured below. The memory beyond the 13.1 GB of the particles is mostly those bunches, one per thread.

#### The interlude, by part

An interlude takes each slice through Bmad's `track1_bunch`, one slice in each thread. Its time was measured by part on a line of one LCLS undulator and six of its breaks, 18 drifts and quadrupoles, with the same $1.9\times10^{8}$ electrons, on the same node. The parts are summed over the threads, and `timing/` of the stats file records them as `interlude_to_bunch`, `interlude_track` and `interlude_to_slice`.

*Measured 2026-11-21 on the Perlmutter CPU node above, kept as measured.*

| threads | wall time, one branch | wall time, a branch for each thread | `track1_bunch`, one branch | `track1_bunch`, a branch each | to bunches | to slices |
|---|---|---|---|---|---|---|
| 16 | 458 s | 76.3 s | 6480 s | 792 s | 356 s | 46 s |
| 32 | 331 s | 46.7 s | 8960 s | 901 s | 400 s | 78 s |
| 64 | 231 s | 27.0 s | 12720 s | 978 s | 411 s | 177 s |
| 128 | 225 s | 25.6 s | 22640 s | 1277 s | 746 s | 422 s |

The last two columns are with a branch for each thread. With one branch for all the threads the thread time in `track1_bunch` rose with the number of threads, and from 64 to 128 threads the interlude did not get shorter. Bmad's `check_aperture_limit` sets `param%unstable_factor` to zero at each call, twice for every particle, and `param` was the one `lat_param_struct` of the lattice's branch, so every thread wrote one memory location for every particle. At 128 threads the processors retired 0.19 instructions per cycle, with no time in the kernel and six cache misses per particle, and 89 percent of the cycles were on three stores to the stack that follow those two calls. For that measurement each thread tracked through a copy of the element whose branch was its own, and the interlude took 25.6 s where it had taken 225 s.

From Bmad 20261122-0 the same is done inside Bmad. `track1_bunch_hom` tracks with a `lat_param_struct` of the call's own, and `check_aperture_limit` writes the factor only where its value changes. Lucifer requires that release at the earliest and hands `track1_bunch` the lattice's own element from every thread, with no copy of its own ([`track_fel_line`](generated/api.md#api-track-fel-line)). The two columns of a branch for each thread above are the measurement of Lucifer's copies. The interlude was measured again on the node with Bmad's change in their place.

*Measured 2026-11-23 on the Perlmutter CPU node above: Lucifer at commit `af47c37`, which hands `track1_bunch` the lattice's own element, built in the same conda environment with its `bmad` package at 20261122.0. The line, the electrons and the binding of the threads are those of the table above.*

| threads | wall time | `track1_bunch` | to bunches | to slices |
|---|---|---|---|---|
| 16 | 81.7 s | 866 s | 360 s | 45 s |
| 32 | 49.5 s | 980 s | 399 s | 78 s |
| 64 | 28.4 s | 1061 s | 410 s | 182 s |
| 128 | 26.1 s | 1340 s | 743 s | 419 s |

The thread time in `track1_bunch` no longer rises as it did with one branch, where it was 22640 s at 128 threads. It is 5 to 9 percent above the time with Lucifer's copies at each number of threads, and the wall time of the interlude 2 to 7 percent above. The two conversions are the same to 3 percent. The release that carries Bmad's change also carries the quadrupole map with the exact kinematic terms, which adds work in every quadrupole of the line, so the 5 to 9 percent is not assigned to either change. The whole of `lcls_electrons` at 128 threads on that build took 136 s in its interludes, 1027 s in the particle push and 1578 s in its walk, where the run with the copies took 133 s, 974 s and 1519 s. The statistics, the field solve and the memory at the peak were not read from that run.

*Measured 2026-11-23: Apple M3 Max, 12 cores, production build against Bmad 20261122-0, GNU Fortran 15.3.0. `examples/lcls_electrons` at a hundredth of its charge, `beam.bunch_charge=3.082369e-13`, which is $1.9\times10^{6}$ electrons. The program that hands `track1_bunch` the lattice's own element is Lucifer at commit `3af7284`, and the program with a copy for each thread is the commit before it, `76c1418`. The three parts are summed over the threads, and where two values stand they are two runs.*

| threads | the element handed to `track1_bunch` | walk | `track1_bunch` | to bunches | to slices |
|---|---|---|---|---|---|
| 12 | a copy for each thread | 75.6 s, 69.1 s | 23.3 s, 20.3 s | 8.2 s, 7.9 s | 1.4 s, 1.2 s |
| 12 | the lattice's own | 67.2 s, 66.2 s | 21.2 s, 21.4 s | 7.3 s, 8.4 s | 1.3 s, 1.3 s |
| 1 | a copy for each thread | 726 s | 19.6 s | 7.7 s | 1.7 s |
| 1 | the lattice's own | 685 s | 18.6 s | 6.3 s | 1.7 s |

Every array of the statistics file is the same in the six runs. On this computer the thread time in `track1_bunch` at 12 threads is that of one thread with either element, so twelve cores do not show what 128 showed, and the table says only that removing the copies changed neither the result nor the time here.

What remains at 128 threads is divided almost evenly between `track1_bunch` and the two conversions, whose thread time rises with the number of threads as that of `track1_bunch` no longer does. A particle of a Bmad bunch is 224 bytes, and the conversions write and read every one of them for every element.

(perf-thread-balance)=
### A Gaussian bunch compared with a uniform current, by the number of threads

In the electrons mode the number of particles of a slice is the number of its electrons, so that the slices of a Gaussian bunch hold unequal numbers. How the loops over slices are then scheduled, and what bounds the share of the threads that they keep at work, is described in [](electrons-mode.md#el-threads). The two input files of `tests/perf/thread_balance/` are compared here. Both load $1.06\times10^{7}$ electrons of the LCLS beam with `beam.load_mode = "electrons"` into 300 slices of 12 wavelengths on a 128-point grid, and track them with `run.migrate` through four undulators of the LCLS line and the three breaks between them, 15.5 m in 152 steps with 9 field-free elements. `gauss.toml` is a Gaussian bunch of 3.0 kA at its peak in a window of eight rms lengths, whose largest slice holds 3.2 times the mean number of particles. `flat.toml` is the same electrons at a uniform current over the same window. `tests/perf/thread_balance_table.sh` runs both.

*Measured 2026-12-06: Apple M3 Max, 12 performance cores, production builds against Bmad 20261122-0, GNU Fortran 15.3.0, one run at a time. Each row is the faster of two runs. The program before, Lucifer at commit `ea27b57`, has the static schedule in every loop over slices and records the seconds of the threads. The program after has the two changes that this section describes.*

:::{figure} figures/thread-balance.svg
:label: fig-thread-balance
:width: 100%

The wall time of the [walk](glossary.md#gl-walk) as a function of the number of threads, for the Gaussian bunch and for the uniform current. On the M3 Max the two programs are those before and after the schedule of the loops over slices follows the numbers of particles, with $1.06\times10^{7}$ electrons in 300 slices. On the Perlmutter node the bunch and the window are four times as long, 1200 slices, and the program after the change is shown with `OMP_SCHEDULE=static` and without it ([](#perf-thread-balance-node)). The dotted line is the time of the uniform current at the smallest number of threads of the panel, divided by the ratio of the numbers of threads. `docs/figures/thread_balance_figure.py` draws the figure and prints the table from `docs/figures/thread-balance.tsv`.
:::

| bunch | threads | program | schedule | walk | particle push | field solve | statistics | interludes | threads at work in the push |
|---|---|---|---|---|---|---|---|---|---|
| Gaussian | 1 | before | static | 396.6 s | 255.6 s | 52.3 s | 72.6 s | 15.4 s | 1.0 |
| Gaussian | 1 | after | static | 393.3 s | 252.4 s | 51.7 s | 73.7 s | 14.8 s | 1.0 |
| Gaussian | 2 | before | static | 203.7 s | 132.2 s | 26.3 s | 37.0 s | 7.7 s | 2.0 |
| Gaussian | 2 | after | static | 204.6 s | 132.6 s | 26.2 s | 37.6 s | 7.8 s | 2.0 |
| Gaussian | 4 | before | static | 191.2 s | 126.0 s | 23.2 s | 34.8 s | 7.0 s | 2.1 |
| Gaussian | 4 | after | dynamic | 104.4 s | 67.6 s | 13.4 s | 19.2 s | 4.0 s | 4.0 |
| Gaussian | 8 | before | static | 140.8 s | 93.4 s | 16.6 s | 25.4 s | 5.3 s | 2.9 |
| Gaussian | 8 | after | dynamic | 52.8 s | 33.9 s | 6.8 s | 9.7 s | 2.2 s | 8.0 |
| Gaussian | 12 | before | static | 100.2 s | 66.2 s | 11.8 s | 18.2 s | 3.8 s | 4.1 |
| Gaussian | 12 | after | dynamic | 35.8 s | 22.8 s | 4.6 s | 6.7 s | 1.6 s | 12.0 |
| uniform | 1 | before | static | 398.9 s | 260.0 s | 52.4 s | 71.5 s | 14.4 s | 1.0 |
| uniform | 1 | after | static | 400.5 s | 260.8 s | 52.1 s | 72.5 s | 14.4 s | 1.0 |
| uniform | 2 | before | static | 203.8 s | 132.6 s | 26.4 s | 37.1 s | 7.3 s | 2.0 |
| uniform | 2 | after | static | 204.7 s | 133.0 s | 26.5 s | 37.6 s | 7.1 s | 2.0 |
| uniform | 4 | before | static | 104.2 s | 67.9 s | 13.5 s | 19.0 s | 3.6 s | 4.0 |
| uniform | 4 | after | static | 104.7 s | 68.1 s | 13.5 s | 19.3 s | 3.6 s | 4.0 |
| uniform | 8 | before | static | 54.9 s | 35.2 s | 7.0 s | 10.5 s | 2.0 s | 7.8 |
| uniform | 8 | after | static | 54.3 s | 34.9 s | 6.9 s | 10.3 s | 1.9 s | 7.8 |
| uniform | 12 | before | static | 37.3 s | 24.0 s | 4.7 s | 7.0 s | 1.4 s | 11.8 |
| uniform | 12 | after | static | 36.7 s | 23.6 s | 4.7 s | 6.9 s | 1.4 s | 11.8 |

The last column is the time of the loop of the particle push summed over the threads, `timing/particle_push_threads` of the stats file, divided by the wall time of the push.

Before the change the two bunches take the same time on one thread and on two, where each of the two blocks of a symmetric bunch holds half of the particles. From four threads the Gaussian bunch is slower, since the blocks at its center hold most of the particles: 191.2 s on four threads where the uniform current takes 104.2 s, and 100.2 s on twelve where it takes 37.3 s, with 4.1 of the twelve threads at work in the push. The particle push, the field solve, the statistics and the interludes are slower by the same factor of 2.5 to 2.8 at twelve threads. The field solve is among them because it contains the deposit of the source.

After the change the Gaussian bunch runs under the dynamic schedule from four threads and takes the time of the uniform current at every number of threads, 35.8 s and 36.7 s on twelve. The model of [](electrons-mode.md#el-threads) gives 0.34 of twelve threads at work under the static blocks and 1.00 under the dynamic schedule for this bunch, and 1.00 under both for the uniform current, which keeps the static schedule and whose times before and after agree within 2 percent. The limit of the largest slice, Eq. [](#eq-el-share) of [](electrons-mode.md#el-threads), is 94 threads for this window and does not act at twelve. It is measured on 128 threads in [](#perf-thread-balance-node).

An interlude keeps one Bmad bunch for each thread, and before the change it kept the particle array of that bunch whenever the array held the slice. Under the dynamic schedule a thread advances slices of unequal size in turn, and `track1_bunch` visits the unused particles of the array. With the array kept as before, the interludes of the Gaussian bunch took 2.50 s on twelve threads under the dynamic schedule, of which 21.2 thread-seconds were in `track1_bunch`. With the array kept only while it is at most one eighth longer than the slice ([`fel_slice_to_bunch`](generated/api.md#api-fel-slice-to-bunch)) they take 1.58 s and 11.7 thread-seconds, single runs of the same day. The migration pass takes 0.03 s on twelve threads for either bunch.

The stats file outside `meta/` and `timing/`, the pulse, the final field and the record of the migration are the same to the bit before and after the change, for both bunches.

The example `lcls_electrons` is a window of uniform current, for which the model gives 1.00 of twelve threads at work under either schedule, and it keeps the static schedule. At a hundredth of its charge, `beam.bunch_charge=3.082369e-13`, its walk on twelve threads took 66.2 s and 66.0 s before the change and 65.4 s and 65.5 s after it, two runs of each program in turn on the same day, and every array of the stats file outside `meta/` and `timing/` is the same in the four runs.

(perf-thread-balance-node)=
#### The two bunches on 128 cores

The comparison was repeated on a node of 128 cores with the bunch and the window four times as long at the same peak current, `--scale 4` of the script: $4.26\times10^{7}$ electrons in 1200 slices. The program is the one after the change. The program before the change was not built on the node. The rows named `static` are the program after the change with `OMP_SCHEDULE=static` in the environment, under which every loop over slices takes the static blocks. On the M3 Max that setting gave the time of the program before the change, 100.8 s in a single run where that program took 100.2 s, for the Gaussian bunch on twelve threads.

*Measured 2026-12-06. NERSC Perlmutter CPU node: two AMD EPYC 7763, 128 cores, 512 GB, the threads bound to cores and spread, GNU Fortran 15.3.0 and Bmad 20261128.0 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"` with the plan measured on the node. The runs are those of `tests/perf/thread_balance_table.sh --scale 4`. A row of the program after the change is the faster of two runs, and a row under `OMP_SCHEDULE=static` is a single run.*

| bunch | threads | program | schedule | walk | particle push | field solve | statistics | interludes | threads at work in the push |
|---|---|---|---|---|---|---|---|---|---|
| Gaussian | 16 | static | OMP_SCHEDULE | 584.1 s | 420.2 s | 88.4 s | 48.0 s | 26.6 s | 5.2 |
| Gaussian | 16 | after | dynamic | 195.6 s | 138.6 s | 30.9 s | 16.4 s | 9.0 s | 16.0 |
| Gaussian | 32 | static | OMP_SCHEDULE | 320.2 s | 227.9 s | 49.5 s | 27.6 s | 14.5 s | 10.1 |
| Gaussian | 32 | after | dynamic | 108.7 s | 76.8 s | 17.2 s | 9.2 s | 5.0 s | 32.0 |
| Gaussian | 64 | static | OMP_SCHEDULE | 171.5 s | 122.4 s | 26.0 s | 14.2 s | 8.3 s | 20.0 |
| Gaussian | 64 | after | dynamic | 55.4 s | 38.5 s | 8.8 s | 4.8 s | 2.9 s | 64.0 |
| Gaussian | 128 | static | OMP_SCHEDULE | 86.5 s | 59.0 s | 12.6 s | 8.8 s | 5.7 s | 41.8 |
| Gaussian | 128 | after | dynamic | 31.8 s | 19.3 s | 4.9 s | 4.9 s | 2.1 s | 127.7 |
| uniform | 16 | static | OMP_SCHEDULE | 202.6 s | 145.3 s | 31.3 s | 16.6 s | 8.6 s | 15.3 |
| uniform | 16 | after | static | 196.8 s | 139.7 s | 31.2 s | 16.5 s | 8.6 s | 15.8 |
| uniform | 32 | static | OMP_SCHEDULE | 115.1 s | 82.4 s | 17.6 s | 9.6 s | 4.9 s | 29.9 |
| uniform | 32 | after | static | 110.8 s | 78.2 s | 17.5 s | 9.4 s | 5.0 s | 31.4 |
| uniform | 64 | static | OMP_SCHEDULE | 56.4 s | 39.5 s | 9.0 s | 4.9 s | 2.5 s | 62.3 |
| uniform | 64 | after | static | 56.1 s | 39.3 s | 8.9 s | 4.8 s | 2.5 s | 62.6 |
| uniform | 128 | static | OMP_SCHEDULE | 31.9 s | 20.9 s | 5.3 s | 3.5 s | 1.7 s | 118.4 |
| uniform | 128 | after | static | 32.1 s | 21.0 s | 5.3 s | 3.5 s | 1.7 s | 117.9 |

Under the dynamic schedule the Gaussian bunch takes the time of the uniform current at every number of threads, 31.8 s and 32.1 s on 128. Under the static blocks it takes 86.5 s on 128 threads, with 41.8 of them at work in the push, and from 16 to 128 threads it is slower by 2.7 to 3.1. The two rows of the uniform current are the same schedule and agree within 4 percent. The uniform current keeps 117.9 of 128 threads at work in the push, since 1200 slices in 128 blocks give blocks of nine and of ten slices, for which the share of the blocks is $1200/(128\times10) = 0.94$.

The time of a phase summed over the threads is in `docs/figures/thread-balance.tsv`. That of the statistics is the same under both schedules at 64 threads, 304 s for the Gaussian bunch and 293 s for the uniform current, and on 128 threads it is 604 s for the Gaussian bunch under the dynamic schedule and 392 s for the uniform current under the static one. The conversion of the slices to Bmad bunches in the interludes shows the same on 128 threads, 100 s and 52 s. The time of the push summed over the threads does not, 2465 s and 2478 s. What raises the two was not measured. In wall time the statistics of the Gaussian bunch on 128 threads take 4.9 s under the dynamic schedule, 8.8 s under the static blocks and 3.5 s for the uniform current.

With the 300 slices of the M3 Max rows, the largest slice of the Gaussian bunch bounds its loops on 128 threads, where Eq. [](#eq-el-share) of [](electrons-mode.md#el-threads) gives 94 threads.

*Measured 2026-12-06 on the node and with the program of the table above, without `--scale`, the faster of two runs.*

| bunch | threads | program | schedule | walk | particle push | field solve | statistics | interludes | threads at work in the push |
|---|---|---|---|---|---|---|---|---|---|
| Gaussian | 128 | after | dynamic | 13.3 s | 7.7 s | 1.7 s | 2.8 s | 0.8 s | 88.7 |
| uniform | 128 | after | static | 9.9 s | 6.3 s | 1.6 s | 1.2 s | 0.6 s | 98.1 |

The push of the Gaussian bunch keeps 88.7 of 128 threads at work, where the limit is 94. The uniform current keeps 98.1, since 300 slices in 128 blocks give blocks of two and of three slices and the share $300/(128\times3) = 0.78$. The walks differ by 3.4 s, of which 1.6 s are in the statistics and 1.4 s in the push.

The example `lcls_electrons` at its full charge was run once on 128 threads of the node with the same build. Both shares of its 300 slices are 0.78, and it keeps the static schedule. Its walk took 1519.5 s, with 966.9 s in the particle push, 197.9 s in the field solve, 217.2 s in the statistics and 136.1 s in the interludes, and with 97.5 of the 128 threads at work in the push. The run of 2026-11-23 took 1578 s in its walk with Bmad 20261122.0 ([](#perf-electrons)).

(perf-field-planes)=
### The field planes of a window on 128 cores

The field of a time-dependent [window](glossary.md#gl-window) is a [record](glossary.md#gl-record-field) of one plane for each [slice](glossary.md#gl-slice), and a plane of a transverse grid of $n_g$ points is $16\,n_g^2$ bytes: 262 kB at 128 points, 1.05 MB at 256 and 4.19 MB at 512. The field solve and the stats record are loops over the slices in which a thread reads and writes the plane of its slice. On the node of [](#perf-electrons) neither phase became shorter from 64 to 128 threads on a grid of 256 points. This section records what held them, the change that followed and what holds them after it.

The window is that of the performance benchmark with 1024 slices: 2048 particles per slice, slices of three wavelengths, the Aramis line in 1068 steps with a stats record at every step. `tests/perf/node_field_table.sh` makes every run of this section on the node. It binds one thread to a core and puts the same number of threads on every third-level cache of the node, so that 16 threads are one on each cache and 128 are eight on each.

*Measured 2026-12-07. NERSC Perlmutter CPU node: two AMD EPYC 7763, 128 cores, 512 GB in eight NUMA nodes of 16 cores, 512 kB of second-level cache for a core and 32 MB of third-level cache for each eight cores. GNU Fortran 15.3.0 and Bmad 20261128.0 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"` with the plan measured on the node. Every row is a single run. The program before the change is Lucifer at commit `8ff7a13`. The runs of the program in the subsection before the change were made at commit `d58f4a0`, which is that program with the four records of thread time that this section names. The program after the change is Lucifer at commit `f87f6ec`, whose `tests/perf/node_memory_probe.c` gave the table of the rates of memory. These conditions govern every table of this section.*

#### What held the two phases before the change

The first table is the time of a thread on one slice: the time of the loop summed over the threads, divided by the slices and by the steps or the records. Its runs end after the third undulator, 267 steps.

| grid | threads | field solve, a slice in a step | stats record, a slice in a record | instructions in a cycle | field solve, wall time | statistics, wall time |
|---|---|---|---|---|---|---|
| 128 | 16 | 339 µs | 112 µs | 2.10 | 5.9 s | 2.0 s |
| 128 | 64 | 420 µs | 141 µs | 1.90 | 1.9 s | 0.7 s |
| 128 | 128 | 575 µs | 249 µs | 1.38 | 1.3 s | 0.8 s |
| 256 | 16 | 1160 µs | 280 µs | 2.36 | 20.3 s | 5.4 s |
| 256 | 64 | 1702 µs | 756 µs | 1.49 | 10.2 s | 4.4 s |
| 256 | 128 | 3266 µs | 1700 µs | 0.87 | 8.9 s | 4.9 s |
| 512 | 16 | 4717 µs | 816 µs | 2.50 | 82.7 s | 15.9 s |
| 512 | 64 | 11916 µs | 2386 µs | 1.12 | 59.1 s | 13.7 s |
| 512 | 128 | 35126 µs | 6499 µs | 0.41 | 89.6 s | 18.5 s |

The work of a thread on one slice takes 2.8 times as long at 128 threads as at 16 on 256 points and 7.4 times as long on 512 points, while the instructions of the run stay the same. The arithmetic does not slow: on 256 points the thread time of the particle [push](glossary.md#gl-push) is 213, 237 and 238 s at 16, 64 and 128 threads, which is the ratio of the clock rates of the cores, 3.45, 3.08 and 3.04 GHz. In the same three runs the [deposit](glossary.md#gl-deposit) took 38, 50 and 82 s of thread time, the three transforms of the field solve 204, 245 and 368 s, its four other passes over a plane 75, 170 and 443 s, and the two passes of the stats record over a plane 58, 177 and 420 s. `timing/` of the stats file records the four as `field_solve_deposit_threads`, `field_solve_transform_threads`, `field_solve_threads` less those two, and `stats_field_threads`.

A sampling profile of the run on 256 points (`perf record`, user mode) names the routines. `fel_solve_copy`, which is the first read of a plane of the record in the field solve, took 16 s of the 660 s of user time at 16 threads and 218 s of 2074 s at 128. `fel_field_diag`, the first read of a plane in the stats record, took 25 s and 260 s. The two routines that fetch a plane of the record are the two whose time grew by a factor of 10 to 14.

`wavefront_init` wrote the zeros of the record by one thread, and Linux places a page of memory on the NUMA node of the thread that first writes it. At the start of the walk 1079 MB of the 1342 MB of private memory of the process lay on one node (`numastat`), the record being 1074 MB. The node runs the automatic balancing of the kernel, which had spread the pages over the eight nodes 12 s later. No placement lasted, since the record rotates with the [slippage](glossary.md#gl-slippage): a slip moves the plane of every slice by one, the threads took fixed blocks of slices, and this window slips 1184 times along the line. With 64 threads on one socket the field solve took 2331 µs for a slice in a step with the memory as first written, 4029 µs with the memory bound to the nodes of that socket (`numactl --membind`), 5282 µs with it bound to the other socket and 2978 µs with it interleaved over all nodes. Interleaving places the record with no relation to the threads that read it, which is the state that the kernel reaches by itself, and at 128 threads it gave 3165 µs, compared with 3266 µs.

`tests/perf/node_memory_probe.c` measures the rate at which the threads read memory outside their caches, and the rate at which they read and rewrite it. Each thread first writes a block of 64 MB of its own. The threads then work on their own blocks, on the blocks of the threads of the next NUMA node or on those of the threads of the other socket.

| threads | read, own node | read, next node | read, other socket | rewrite, own node | rewrite, next node | rewrite, other socket |
|---|---|---|---|---|---|---|
| 16 | 265 GB/s | 172 GB/s | 99 GB/s | 243 GB/s | 148 GB/s | 81 GB/s |
| 64 | 393 GB/s | 192 GB/s | 124 GB/s | 177 GB/s | 155 GB/s | 89 GB/s |
| 128 | 361 GB/s | 179 GB/s | 118 GB/s | 161 GB/s | 140 GB/s | 84 GB/s |
| 64, one socket | 180 GB/s | 169 GB/s | | 80 GB/s | 74 GB/s | |

The rates are sums over the threads. The node reads no more at 128 threads than at 64, so that a thread reads 16.5 GB/s of its own node's memory at 16 threads, 6.1 GB/s at 64 and 2.8 GB/s at 128. Memory of the other socket is read at a third of the rate of the thread's own node. The stats record reads two planes for a slice in a record, 2.37 TB in the 1105 records of the whole line, in 1326 s of thread time at 128 threads. That is 229 GB/s if both passes fetch the plane from memory and 114 GB/s if the second finds it in a cache, which are the rates of memory of another node.

The sharing of a third-level cache is the smaller effect on 256 points. Sixty-four threads placed eight on each of half the caches took 1962 µs for a slice in a step, compared with 1702 µs for four on every cache, and 32 threads took 1520 µs, compared with 1370 to 1404 µs for three other placements. The buffers that FFTW allocates in each transform are not the limit either: with the allocator of the C library told to keep freed memory, the page faults of a run fell from $7.2\times10^{5}$ to $3.4\times10^{4}$ at 128 threads and the field solve took 6385 µs for a slice in a step, compared with 3266 µs, for a reason that was not found. The system time is 0.3 to 2.5 percent of the user time in every run.

#### The slices taken in the order of their planes

`wavefront_init` writes the zeros of the record in a loop over the planes that is divided among the threads in static blocks, so that each plane is placed on the NUMA node of one thread. The loops over the slices of an averaged step under the default propagator, which are the push, the field solve and the stats record, take the slices in the order of their planes, so that under the static schedule a thread works on the same planes at every step ([`fel_loop_slice`](generated/api.md#api-fel-loop-slice)). The particles of a slice of this window are 115 kB, and its plane on 256 points is 1.05 MB. The order changes no result ([](electrons-mode.md#el-threads)).

Both programs were built on the node and run in turn on the same day by `tests/perf/node_field_table.sh --sets scaling`: the window on 256 points along the whole line, and on 512 points to the end of the third undulator. The exit power, the pulse energy and the bunching that the two programs print are the same to every digit.

| grid | threads | program | walk | particle push | field solve | statistics | field solve, thread time | statistics, thread time |
|---|---|---|---|---|---|---|---|---|
| 256 | 16 | before | 169.1 s | 55.2 s | 83.1 s | 22.8 s | 1286 s | 331 s |
| 256 | 16 | after | 161.4 s | 53.9 s | 80.8 s | 18.9 s | 1269 s | 294 s |
| 256 | 32 | before | 102.8 s | 31.1 s | 48.1 s | 17.1 s | 1476 s | 448 s |
| 256 | 32 | after | 93.3 s | 29.6 s | 45.9 s | 11.3 s | 1441 s | 345 s |
| 256 | 64 | before | 67.6 s | 15.1 s | 30.4 s | 16.3 s | 1719 s | 776 s |
| 256 | 64 | after | 65.8 s | 15.0 s | 35.7 s | 9.0 s | 1572 s | 505 s |
| 256 | 128 | before | 58.4 s | 7.9 s | 28.5 s | 15.6 s | 2948 s | 1474 s |
| 256 | 128 | after | 50.9 s | 7.9 s | 27.3 s | 9.2 s | 2387 s | 1067 s |
| 512 | 16 | before | 120.3 s | 14.5 s | 84.1 s | 16.6 s | 1300 s | 235 s |
| 512 | 16 | after | 114.7 s | 13.6 s | 82.4 s | 13.6 s | 1291 s | 213 s |
| 512 | 32 | before | 95.6 s | 7.8 s | 70.8 s | 12.0 s | 1589 s | 318 s |
| 512 | 32 | after | 69.2 s | 7.5 s | 48.2 s | 8.8 s | 1511 s | 271 s |
| 512 | 64 | before | 80.9 s | 4.0 s | 59.1 s | 12.9 s | 3233 s | 649 s |
| 512 | 64 | after | 69.9 s | 3.8 s | 53.2 s | 8.2 s | 2842 s | 494 s |
| 512 | 128 | before | 117.0 s | 2.1 s | 89.9 s | 18.9 s | 9562 s | 1842 s |
| 512 | 128 | after | 93.1 s | 2.0 s | 74.7 s | 10.9 s | 8890 s | 1324 s |

On 256 points the walk at 128 threads takes 50.9 s where it took 58.4 s, and the statistics 9.2 s where they took 15.6 s. On 512 points the walk takes 93.1 s where it took 117.0 s. The walk is shorter at every number of threads on both grids, by 3 to 13 percent on 256 points and by 5 to 28 percent on 512. The statistics are shorter by 17 to 45 percent. The thread time of the field solve fell in every row, by 19 percent at 128 threads on 256 points, and its wall time fell in every row but one: at 64 threads on 256 points the field solve takes 35.7 s where it took 30.4 s.

Four seconds into a run each of the eight nodes now holds 162 to 231 MB of the private memory of the process. Before the change the first of the twelve undulators of the line took 9 s at 64 and at 128 threads where each later one took 4 to 6 s, by the times that the program prints to the second. After it the first takes 4 s and 3 s. In the profile at 128 threads `fel_solve_copy` takes 74 s of 1581 s of user time and `fel_field_diag` 128 s, where they took 218 s and 260 s of 2074 s.

#### What holds the two phases after the change

The table gives the thread time of the program after the change, by part.

| grid | threads | particle push | deposit | transforms | other passes of the field solve | stats record over planes | stats record over particles |
|---|---|---|---|---|---|---|---|
| 256 | 16 | 853 s | 158 s | 822 s | 289 s | 210 s | 84 s |
| 256 | 32 | 941 s | 183 s | 913 s | 345 s | 251 s | 94 s |
| 256 | 64 | 945 s | 196 s | 947 s | 428 s | 392 s | 113 s |
| 256 | 128 | 946 s | 251 s | 1381 s | 754 s | 887 s | 180 s |
| 512 | 16 | 216 s | 51 s | 941 s | 300 s | 192 s | 21 s |
| 512 | 32 | 239 s | 67 s | 1055 s | 389 s | 247 s | 24 s |
| 512 | 64 | 240 s | 232 s | 1769 s | 840 s | 465 s | 29 s |
| 512 | 128 | 241 s | 783 s | 4538 s | 3568 s | 1284 s | 40 s |

The parts that pass over a plane still take more thread time as the threads increase, and the push does not. The remaining limit is the rate of the memory of the node. A thread addresses 4.7 MB in the field solve of one slice on 256 points and 18.9 MB on 512, compared with the 512 kB of its second-level cache and its share of 4 MB of a third-level cache on which all eight cores are at work. Outside its transforms the field solve reads 6.5 planes and writes 5 for a slice in a step. On 512 points that is 13.2 TB in the 267 steps, which in the 74.7 s of the field solve at 128 threads is 177 GB/s, and the node rewrites 161 GB/s and reads 361 GB/s at 128 threads. The transforms pass over the same planes several times more.

On 512 points the field solve is therefore held by the rate of the memory, the processors retire 0.46 instructions in a cycle at 128 threads, compared with 2.56 at 16, and the walk is shortest at 32 and 64 threads, 69.2 s and 69.9 s, compared with 93.1 s at 128. On 256 points the same count gives 483 GB/s at 128 threads, more than the node moves, so that the third-level caches hold a part of the planes there, and the thread time of the field solve for each thread still falls from 64 to 128 threads, from 24.6 s to 18.6 s.

The second limit is the time that the threads of a loop wait for its slowest thread, which is the wall time of the loop less its thread time divided by the threads.

| grid | threads | field solve, before | field solve, after | statistics, before | statistics, after |
|---|---|---|---|---|---|
| 256 | 16 | 2.7 s | 1.5 s | 2.2 s | 0.5 s |
| 256 | 32 | 2.0 s | 0.9 s | 3.1 s | 0.5 s |
| 256 | 64 | 3.6 s | 11.1 s | 4.1 s | 1.1 s |
| 256 | 128 | 5.4 s | 8.7 s | 4.1 s | 0.9 s |
| 512 | 16 | 2.9 s | 1.7 s | 1.9 s | 0.3 s |
| 512 | 32 | 21.1 s | 1.0 s | 2.1 s | 0.3 s |
| 512 | 64 | 8.6 s | 8.8 s | 2.8 s | 0.4 s |
| 512 | 128 | 15.2 s | 5.2 s | 4.5 s | 0.5 s |

The statistics wait 0.3 to 1.1 s where they waited 1.9 to 4.5 s. The field solve after the change waits 1 to 2 s at 16 and 32 threads and 5 to 11 s at 64 and 128, a third of its wall time on 256 points, although every slice of this window holds the same number of particles and every thread the same number of planes. The time of each thread was not recorded, so that whether the same threads are late at every step is not known, and the cause was not measured in these runs. [](#perf-field-solve-wait) records it. It is the reason for the one row in which the field solve became longer.

Of the numbers of threads that were run, 128 give the shortest walk on 256 points and 32 the shortest on 512 points.

[](#perf-stats-at-solve) records a later change of the passes of the stats record over the planes.

#### A window on 128 points in the electrons mode

The two bunches of [](#perf-thread-balance-node), $4.26\times10^{7}$ electrons in 1200 slices on a 128-point grid, were run with both programs in the same session. The Gaussian bunch runs under the dynamic schedule and the uniform current under the static one.

| bunch | threads | walk, before | walk, after | field solve, before | field solve, after | statistics, before | statistics, after |
|---|---|---|---|---|---|---|---|
| Gaussian | 16 | 197.1 s | 196.6 s | 31.1 s | 30.9 s | 16.6 s | 16.4 s |
| Gaussian | 32 | 108.7 s | 108.8 s | 17.2 s | 17.1 s | 9.2 s | 9.1 s |
| Gaussian | 64 | 55.4 s | 55.4 s | 8.8 s | 8.8 s | 4.8 s | 4.7 s |
| Gaussian | 128 | 31.9 s | 31.9 s | 4.8 s | 4.8 s | 5.1 s | 5.1 s |
| uniform | 16 | 199.8 s | 197.9 s | 31.5 s | 31.3 s | 16.7 s | 16.5 s |
| uniform | 32 | 110.5 s | 111.2 s | 17.7 s | 17.5 s | 9.3 s | 9.4 s |
| uniform | 64 | 61.6 s | 56.2 s | 9.1 s | 9.0 s | 4.8 s | 4.8 s |
| uniform | 128 | 32.4 s | 32.0 s | 5.3 s | 5.3 s | 3.5 s | 3.4 s |

The walk, the push, the field solve, the statistics and the interludes take the same time within 2 percent in both programs, with one exception: the push of the uniform current at 64 threads took 44.7 s before the change and 39.4 s after it, with the same thread time of 2470 s and 2458 s, so that its threads waited in that one run. The statistics of the Gaussian bunch at 128 threads take 5.1 s, compared with 3.5 s for the uniform current, under both programs, the difference that [](#perf-thread-balance-node) left open. Their passes over planes are 58 s of their 621 s of thread time, so that the difference lies in the passes over the particles.

#### The order by planes on the M3 Max

*Measured 2026-12-07: Apple M3 Max, 12 performance cores, production builds against Bmad 20261122-0, GNU Fortran 15.3.0. The program before the change is Lucifer at commit `8ff7a13` and the program after it at commit `9c3ecc2`. The two programs were run in alternation on the two input files of `tests/run_perf_benchmark.sh --phases` while another program held a quarter of one core.*

The computer has one memory, so that the order by planes changes nothing for the planes there, and a slip still moves one slice of every thread to the next thread. At 12 threads the walk of the 96 slices of the performance benchmark took 19.99, 20.96, 20.02, 20.08 and 20.18 s before the change and 20.74, 20.77, 20.43, 20.21 and 20.22 s after it, the medians 20.08 s and 20.43 s, and the field solve 11.47 s and 11.68 s in the median. The walk of its 504 slices took 117.8 s and 99.6 s before and 98.1 s and 97.8 s after. At one thread the walk of 96 slices took 171.6 s and 171.3 s before and 172.3 s and 174.6 s after. On 96 slices at 12 threads the program after the change is 1 to 2 percent slower, which is the spread of the five runs of the program before it, and on 504 slices it is not slower. Every dataset of the stats file outside `meta/` and `timing/`, the final field, the final beam and the pulse are the same to the bit in the two programs, for this window and for the two bunches of `tests/perf/thread_balance/`.

(perf-field-solve-wait)=
### The wait of the field solve on 128 cores

After the change of [](#perf-field-planes) the loops of the field solve on 256 points waited 11.1 s and 8.7 s for their slowest thread at 64 and at 128 threads. This section records which thread was late, what made it late and the change that followed.

*Measured 2026-12-08 on the node of [](#perf-field-planes), with the same compiler, Bmad and FFTW. Every row is a single run of the window of that section on 256 points, 1024 slices along the whole line in 1068 steps, unless the row states another grid or line. The program is the one after the change of that section, with the record of the time of each thread ([](#perf-reproducing)): Lucifer at commit `8b89a9d` in the nine runs of the first subsection, and at commit `74940e6` in the two tables and in the profiles, where the main thread plans first unless `LUCIFER_FFT_FIRST_THREAD` names another. The runs are those of the sets `wait` and `owner` of `tests/perf/node_field_table.sh`. These conditions govern both tables of this section.*

#### The thread that planned the transform first

With the time of each thread recorded at every step, the wait was found in one worker thread. In six of nine runs one worker was the slowest thread in nearly every step from the first to the last, a different thread from run to run, and the loops waited 10.2 to 13.2 s for it at 64 threads, 7.9 s at 128 and 8.0 s at 64 threads on 512 points. In the other three runs no thread took more than 1.04 times the median and the loops waited 1.3 to 1.5 s. The excess of the slow thread was in its transforms alone. In one run it took 25.3 ms per step in them where the median thread took 13.7 ms, 2.7 ms and 2.9 ms in its deposit and 5.5 ms and 6.3 ms in the other passes of the solve.

FFTW keeps one planner and one set of tables of trigonometric constants for the process, and allocates them in the call that plans first. The program makes a plan for each thread ([`wavefront_fft2_plan_threads`](generated/api.md#api-wavefront-fft2-plan-threads)), and the threads planned in the order in which they arrived. The C library allocates for each thread from a region of memory of its own. The tables that the plans of all threads read therefore lay in the region of the thread that had planned first, among the buffers of that thread. In each of the six runs the slow thread, and no other, held 15392 bytes more than another worker between its two transform buffers. In the three runs without a slow thread no worker held them, and the main thread had planned first.

#### With the planning thread chosen

The environment variable `LUCIFER_FFT_FIRST_THREAD` names the thread that plans first. The last column is the time of that thread in its transforms over the median of the other threads.

| threads | plans first | run | field solve | of it wait | transforms, that thread over the median |
|---|---|---|---|---|---|
| 64 | main thread | | 25.6 s | 1.2 s | 1.03 |
| 64 | main thread | repeated | 25.8 s | 1.3 s | 1.04 |
| 128 | main thread | | 21.3 s | 2.5 s | 1.05 |
| 64 | main thread | 512 points, to the end of the third undulator | 52.1 s | 6.5 s | 1.15 |
| 64 | thread 37 | | 35.6 s | 10.7 s | 1.81 |
| 64 | thread 37 | repeated | 35.8 s | 10.9 s | 1.83 |
| 64 | thread 37 | repeated | 35.9 s | 11.1 s | 1.85 |
| 128 | thread 96 | | 26.8 s | 7.8 s | 1.92 |
| 128 | thread 37 | | 27.0 s | 7.9 s | 1.93 |
| 64 | thread 37 | 512 points, to the end of the third undulator | 56.1 s | 9.3 s | 1.47 |
| 64 | thread 37 | `MALLOC_MMAP_THRESHOLD_=131072` | 36.1 s | 11.2 s | 1.86 |
| 64 | thread 37 | `MALLOC_TOP_PAD_`, `MALLOC_TRIM_THRESHOLD_` and `MALLOC_MMAP_THRESHOLD_` raised | 40.4 s | 13.2 s | 1.78 |
| 64 | thread 37 | `numactl --membind=all`, which ends the automatic balancing of the kernel for the process | 37.0 s | 11.2 s | 1.84 |
| 64 | thread 37 | no transparent huge pages | 35.2 s | 10.3 s | 1.79 |

The wait follows the thread that plans first. With a worker first the loops wait 10.3 to 13.2 s at 64 threads and 7.8 s at 128, and the settings of the allocator, the balancing of the kernel and the huge pages change nothing. With the main thread first they wait 1.2 s and 2.5 s, and the walk takes 54.7 s at 64 threads and 44.8 s at 128, compared with 65.5 s and 50.1 s with a worker first.

The excess grows with the number of threads that read the tables. The table gives the runs with thread 1 planning first and the line ended after the third undulator.

| threads | field solve | of it wait | transforms, thread 1 over the median |
|---|---|---|---|
| 4 | 81.6 s | 2.3 s | 1.04 |
| 8 | 42.7 s | 2.5 s | 1.11 |
| 16 | 25.3 s | 5.2 s | 1.43 |
| 32 | 15.2 s | 3.8 s | 1.56 |
| 64 | 8.4 s | 2.2 s | 1.68 |
| 128 | 6.5 s | 1.7 s | 1.78 |

#### The profiles of the thread that planned first

The plan of the node for 256 points holds two buffered solvers of FFTW (`dft-buffered`). A buffered solver allocates a working buffer at the start of a call and frees it at the end ([`wavefront_fft2_plan_buffers`](generated/api.md#api-wavefront-fft2-plan-buffers)): 4864 bytes for each of the 256 rows of a plane, into which the codelet `n2fv_32` writes and from which `memmove` copies, and 33536 bytes once for a plane. The buffers come from the region of the thread. In the thread that planned first they lie 15 kB further into that region than in another worker, after the tables.

In a sampling profile by thread at 64 threads (`perf record` in user mode, thread 37 planning first), thread 37 spends $3.05\times10^{10}$ cycles in `n2fv_32` where the median thread spends $6.4\times10^{9}$, and $9.9\times10^{9}$ where the median thread spends $2.5\times10^{9}$ in `memmove`, on the same instructions within 12 percent. The second profile counts the fills of the first-level data cache by their source (processor event 0x43). Thread 37 takes $1.27\times10^{8}$ fills from the cache of another group of eight cores, where every other thread takes $1.6\times10^{5}$: $6.2\times10^{7}$ of them in `n2fv_32`, $2.8\times10^{7}$ in `memmove`, $1.7\times10^{7}$ in `t2fv_8`, a codelet that reads a table, and $1.4\times10^{7}$ in the routines of the allocator and of the solver that take and return the buffer. With the main thread planning first, thread 37 takes $1.5\times10^{5}$ such fills and the main thread $3.9\times10^{6}$.

The thread that holds the tables thus writes, in every row of every transform, memory that the other cores keep in their caches, and each such write fetches its line back from another core. Whether the other cores hold those lines because a table shares a line with the buffer, or because they read ahead past the end of a table, was not separated.

#### The plan made in the main thread first

`wavefront_fft2_plan_threads` plans in the calling thread before the parallel region, so that the main thread holds the tables. Its region is the heap of the process, and its transforms take 1.03 to 1.05 times the median of the threads where those of a worker took 1.8 to 1.9 times. The plans are the same in either order, and the stats file outside `meta/` and `timing/`, the final field, the final beam and the pulse of the window of the performance benchmark are the same to the bit on the M3 Max, with the main thread and with another thread planning first.

On 256 points the loops of the field solve wait 1.2 s of 25.6 s at 64 threads, near the 0.5 to 1.1 s that the stats record waits, and 2.5 s of 21.3 s at 128 threads, of which no thread holds more than 0.4 s. On 512 points to the end of the third undulator they wait 6.5 s of 52.1 s at 64 threads. Of that, 5.1 s are held by the eight threads of the first NUMA node, each of which takes 1.10 to 1.15 times the median in its deposit, in its transforms and in its other passes alike. The two tables of the propagator, 6.3 MB that every thread reads in every solve, lay mostly on that node, 694 of the 1025 pages of one and at first all 513 pages of the other. The cause of this remainder was not separated.

(perf-stats-at-solve)=
### The reductions of the stats record, taken at the solve

After the change of [](#perf-field-planes) the two passes of the stats record over the field planes took 210, 251, 392 and 887 s of thread time at 16, 32, 64 and 128 threads on 256 points. A thread solves its planes one after another, and the record of the step then reads each of them again. This section records a change of that order, the size of plane up to which the program makes it, and the walk with this change and that of [](#perf-field-solve-wait) compared with the program before both.

*Measured 2026-12-08 on the node of [](#perf-field-planes), with the same compiler, Bmad and FFTW. These conditions are those of the four tables of the node in this section, whose runs `tests/perf/node_field_table.sh` made. The window is that of the section, 1024 slices with a stats record at every step. The program before the changes is Lucifer at commit `9ea873d`. The program with both orders in one executable is Lucifer at commit `6744226`. In the earlier session of the day the program after the changes is Lucifer at commit `d61e18f`, which takes the reductions at the solve on every grid.*

#### The reductions taken by the thread that solves the plane

In a step that a stats record follows, the thread that has solved a plane of the fundamental takes the two reductions of that plane that the record reads, its power with its on-axis intensity and its moments, before it solves its next plane (`fel_field_stat_take` of `src/fel_track_mod.f90`). The record uses them where [`fel_field_stat_kept`](generated/api.md#api-fel-field-stat-kept) finds them, and they are the numbers that the record itself computes from the plane ([`fel_field_stat_take`](generated/api.md#api-fel-field-stat-take)). The record takes its own passes for a plane that the slippage has zeroed after its solve, in a run on one thread, under the spectral propagator, in the unaveraged mode, on the device and beside the [twin](glossary.md#gl-twin). Every dataset of the stats file outside `meta/` and `timing/`, the final field, the final beam and the pulse are the same to the bit as before the change, on the debug and production builds at 1 and 8 threads, for the 21 runs that `the_threads` in `tests/scripts/check_electron_load.py` then made and for the window of the performance benchmark. They are also the same in either order on 256, 384 and 512 points. The time of the reductions is counted to the stats record ([](#perf-reproducing)).

#### Both orders in one executable

The environment variable `LUCIFER_STATS_PLANE_BYTES` sets the largest plane whose reductions the solving thread takes. `tests/perf/node_field_table.sh --sets record` runs the window to the end of the third undulator, 267 steps, with the variable at 0 and at 1 GB, twice each in exchanged order. In each cell the first number is with the reductions taken by the record and the second with them taken at the solve, each the mean of two runs. The two runs of a pair differ by less than 0.6 percent in the thread time of the two phases together.

| grid | threads | walk | field solve | statistics | field solve, thread time | passes of the stats record over planes, thread time | both phases, thread time |
|---|---|---|---|---|---|---|---|
| 256 | 32 | 22.9 s, 22.6 s | 11.5 s, 11.3 s | 2.64 s, 2.43 s | 359 s, 355 s | 58 s, 51 s | 440 s, 430 s, -2.4 percent |
| 256 | 64 | 13.6 s, 12.8 s | 6.5 s, 6.2 s | 2.06 s, 1.39 s | 392 s, 377 s | 93 s, 54 s | 513 s, 457 s, -10.8 percent |
| 256 | 128 | 11.0 s, 10.4 s | 5.3 s, 5.7 s | 2.21 s, 1.23 s | 599 s, 620 s | 209 s, 88 s | 855 s, 753 s, -12.0 percent |
| 384 | 32 | 42.5 s, 41.2 s | 27.4 s, 26.4 s | 4.95 s, 4.54 s | 831 s, 824 s | 129 s, 116 s | 983 s, 965 s, -1.9 percent |
| 384 | 64 | 26.6 s, 27.1 s | 16.4 s, 17.7 s | 3.99 s, 2.98 s | 1005 s, 1077 s | 208 s, 149 s | 1242 s, 1254 s, +1.0 percent |
| 384 | 128 | 32.7 s, 32.5 s | 22.7 s, 23.6 s | 4.99 s, 3.85 s | 2669 s, 2803 s | 547 s, 408 s | 3258 s, 3257 s, -0.0 percent |
| 512 | 32 | 68.6 s, 71.4 s | 47.7 s, 50.7 s | 8.76 s, 8.53 s | 1486 s, 1586 s | 245 s, 236 s | 1755 s, 1849 s, +5.4 percent |
| 512 | 64 | 67.1 s, 66.2 s | 50.0 s, 49.3 s | 8.06 s, 8.15 s | 2902 s, 2931 s | 461 s, 464 s | 3392 s, 3430 s, +1.1 percent |
| 512 | 128 | 92.5 s, 90.3 s | 74.0 s, 70.4 s | 10.88 s, 12.27 s | 8871 s, 8441 s | 1281 s, 1466 s | 10193 s, 9953 s, -2.4 percent |

On 256 points the reductions at the solve shorten the walk at every number of threads, by 1.4, 5.6 and 5.8 percent, and the passes over the planes take 51, 54 and 88 s of thread time where they took 58, 93 and 209 s. On 384 points the two orders are within 2 percent in the thread time of the two phases. The walk there took 41.3 and 41.2 s with the reductions at the solve compared with 41.6 and 43.5 s at 32 threads, 27.0 and 27.2 s compared with 26.6 and 26.7 s at 64, and 32.4 and 32.6 s compared with 32.8 and 32.7 s at 128.

On 512 points the result changes with the number of threads. At 32 threads the walk is 4.1 percent longer with the reductions at the solve, 71.4 and 71.5 s compared with 68.6 s in both runs. The passes over the planes take 236 s compared with 245 s, and the field solve 1586 s compared with 1486 s. The run executes the same instructions within 0.01 percent in 4.1 percent more cycles and counts 4.3 percent fewer cache misses (`perf stat`, user mode). At 128 threads the walk is 2.4 percent shorter with the reductions at the solve, 91.0 and 89.5 s compared with 92.9 and 92.0 s. The passes there take 1466 s compared with 1281 s, and the field solve 8441 s compared with 8871 s. Why the thread time of the field solve rises at 32 threads and falls at 128 was not measured.

The program takes the reductions at the solve where a plane is 2 MB or less, a grid of 362 points or fewer (`fel_stat_plane_bytes$` of `src/fel_field_mod.f90`). On 384 and 512 points the record takes its own passes, as it did before the change. On 512 points the walk is therefore 4.1 percent shorter at 32 threads, and 2.4 percent longer at 128, than it would be with the reductions at the solve.

#### The two changes compared with the program before them

Both programs were built on the node and run in turn, in an earlier session of the same day (`tests/perf/node_field_table.sh --sets scaling`, once for each program): the window on 256 points along the whole line in 1068 steps, and the two bunches of [](#perf-thread-balance-node). Every row is a single run.

| threads | program | walk | particle push | field solve | of it wait | statistics | field solve, thread time | passes of the stats record over planes, thread time |
|---|---|---|---|---|---|---|---|---|
| 16 | before | 162.9 s | 54.4 s | 81.8 s | 2.2 s | 19.0 s | 1273 s | 211 s |
| 16 | after | 161.8 s | 54.2 s | 81.5 s | 1.9 s | 18.1 s | 1273 s | 199 s |
| 32 | before | 93.4 s | 29.6 s | 46.2 s | 1.2 s | 11.2 s | 1438 s | 251 s |
| 32 | after | 92.9 s | 30.7 s | 45.5 s | 1.0 s | 10.3 s | 1424 s | 223 s |
| 64 | before | 65.3 s | 15.1 s | 35.4 s | 10.8 s | 8.9 s | 1572 s | 394 s |
| 64 | after | 51.1 s | 15.0 s | 24.6 s | 1.2 s | 5.8 s | 1500 s | 236 s |
| 128 | before | 50.3 s | 7.9 s | 26.8 s | 8.4 s | 9.2 s | 2358 s | 881 s |
| 128 | after | 41.8 s | 8.1 s | 22.3 s | 3.2 s | 5.2 s | 2447 s | 397 s |

On 256 points the walk takes 51.1 s at 64 threads where it took 65.3 s, and 41.8 s at 128 threads where it took 50.3 s. The loops of the field solve wait 1.2 s and 3.2 s where they waited 10.8 s and 8.4 s, and the statistics take 5.8 s and 5.2 s where they took 8.9 s and 9.2 s. In each of the four runs the solving thread took the reductions of 1092568 planes (`timing/stats_planes_kept`).

| bunch | threads | walk, before | walk, after | field solve, before | field solve, after | statistics, before | statistics, after |
|---|---|---|---|---|---|---|---|
| Gaussian | 16 | 197.2 s | 196.1 s | 31.1 s | 31.0 s | 16.4 s | 16.2 s |
| Gaussian | 32 | 108.8 s | 108.5 s | 17.1 s | 17.1 s | 9.1 s | 8.9 s |
| Gaussian | 64 | 55.4 s | 55.2 s | 8.8 s | 8.8 s | 4.7 s | 4.6 s |
| Gaussian | 128 | 31.8 s | 31.8 s | 4.8 s | 4.9 s | 5.0 s | 4.8 s |
| uniform | 16 | 201.5 s | 200.2 s | 32.0 s | 31.6 s | 16.9 s | 16.5 s |
| uniform | 32 | 115.2 s | 110.6 s | 17.7 s | 17.6 s | 9.2 s | 9.2 s |
| uniform | 64 | 56.3 s | 56.0 s | 9.0 s | 9.0 s | 4.7 s | 4.7 s |
| uniform | 128 | 33.0 s | 32.6 s | 5.2 s | 5.3 s | 3.5 s | 3.6 s |

The walk of the two bunches, on a grid of 128 points, is the same within 1.3 percent in both programs, with one exception: at 32 threads the push of the uniform current waited 5.8 s for its slowest thread in the program before the changes and 1.4 s in the program after them, with the same thread time of 2461 s and 2456 s.

On 512 points the program after the changes leaves the reductions to the record. The table holds its two runs of the table above and two runs of the program before the changes in the same session, to the end of the third undulator.

| threads | program | walk | field solve | of it wait | statistics | field solve, thread time |
|---|---|---|---|---|---|---|
| 32 | before | 68.7 and 69.3 s | 47.7 and 48.0 s | 1.4 and 1.0 s | 8.8 and 8.8 s | 1483 and 1501 s |
| 32 | after | 68.6 and 68.6 s | 47.7 and 47.6 s | 1.2 and 1.2 s | 8.7 and 8.8 s | 1486 and 1486 s |
| 64 | before | 69.0 and 72.1 s | 52.2 and 55.4 s | 6.9 and 9.0 s | 8.1 and 8.1 s | 2903 and 2972 s |
| 64 | after | 67.7 and 66.4 s | 50.7 and 49.4 s | 5.2 and 4.2 s | 8.0 and 8.1 s | 2912 and 2892 s |
| 128 | before | 92.0 and 91.2 s | 73.6 and 72.8 s | 4.0 and 3.4 s | 10.8 and 10.8 s | 8902 and 8881 s |
| 128 | after | 92.9 and 92.0 s | 74.3 and 73.6 s | 5.0 and 4.4 s | 10.9 and 10.8 s | 8877 and 8865 s |

At 32 threads the walk takes the same time in both programs. At 64 threads it takes 67.7 and 66.4 s where it took 69.0 and 72.1 s, and the loops of the field solve wait 5.2 and 4.2 s where they waited 6.9 and 9.0 s. At 128 threads the two runs of the program after the changes took 92.9 and 92.0 s compared with 92.0 and 91.2 s. The thread time of the field solve is the same there, and its loops waited 1.0 s longer in the mean, which is the wait on 512 points that [](#perf-field-solve-wait) did not separate. The program before the changes took 93.1 s in the session of [](#perf-field-planes) and 93.4 s in the earlier session of this day. At 16 threads on 512 points that earlier session, in which the solving thread took the reductions, gave 115.7 s for both programs.

#### The reductions at the solve on the M3 Max

*Measured 2026-12-08: Apple M3 Max, 12 performance cores, production builds against Bmad 20261122-0, GNU Fortran 15.3.0. The program after the changes, Lucifer at commit `6744226`, and the program with the change of [](#perf-field-solve-wait) alone, Lucifer at commit `74940e6`, were run in alternation on the window of the performance benchmark, 96 slices on 256 points along the whole line: ten pairs at 12 threads, five with each program first, and five pairs at one thread. Other programs held about one core of the computer during the runs at 12 threads. Each cell is the median with the smallest and the largest run.*

| threads | program | walk | particle push | field solve | statistics |
|---|---|---|---|---|---|
| 12 | before | 21.29 s (20.58 to 24.57) | 3.44 s (3.33 to 3.95) | 12.11 s (11.79 to 13.77) | 2.74 s (2.66 to 3.01) |
| 12 | after | 20.17 s (19.94 to 22.23) | 3.35 s (3.31 to 3.70) | 11.62 s (11.45 to 12.82) | 2.45 s (2.42 to 2.64) |
| 1 | before | 176.16 s (175.22 to 177.13) | 36.58 s (35.55 to 36.68) | 110.27 s (109.99 to 111.19) | 23.62 s (23.56 to 23.72) |
| 1 | after | 176.32 s (175.94 to 176.69) | 36.49 s (36.34 to 36.64) | 110.42 s (110.20 to 110.53) | 23.69 s (23.65 to 23.77) |

At 12 threads the statistics are shorter in each of the ten pairs, and their passes over the planes take 18.0 s of thread time compared with 20.6 s. The walk and the field solve are shorter in eight of the ten pairs. At one thread the solving thread takes no reductions, for the reason that the header of [`fel_field_stat_arm`](generated/api.md#api-fel-field-stat-arm) gives. A first form of the change took them there as well, and the passes over the planes were then longer in each of five pairs, 15.41 s compared with 15.29 s in the median. In the runs of the table the passes at one thread take 15.49 s compared with 15.48 s. The statistics at one thread take 23.69 s compared with 23.62 s, longer in four of the five pairs by 0.04 to 0.16 s, inside the range of the five runs of either program.

On 512 points at 12 threads along the whole line, in three alternating runs of each program, the field solve took 76.1 s with the reductions at the solve compared with 72.2 s without them, the statistics 10.0 s compared with 12.1 s and the walk 101.8 s compared with 99.5 s. With both orders in one executable, to the end of the third undulator, the thread time of the two phases together changed by -3.0, -3.7, -0.5, -1.5 and +2.8 percent on 256, 320, 384, 448 and 512 points, in the median of three runs.

(perf-field-loop-threads)=
### The loops over the field planes on fewer threads than the run

On 512 points the field solve of the window of [](#perf-field-planes) takes 47.7 s in a run of 32 threads and 74.0 s in a run of 128, and the statistics take 8.8 s and 10.9 s ([](#perf-stats-at-solve)). The particle push is shorter on more threads: it takes 7.5 s at 32 threads and 2.1 s at 128. This section records a run in which the loops that pass over the planes have fewer threads at work than the run has, the trial by which the program chooses their number, and a change of the field solve that removes one pass over the source.

#### Fewer threads at work in a loop

The loops of the field solve over the slices and the loop of the stats record run over units ([`fel_loop_plan`](generated/api.md#api-fel-loop-plan) of `src/fel_track_mod.f90`). Where every thread is at work a unit is one slice, and the loop is that of the program before the change. Where $n$ of the $N$ threads of the run are at work, the team of the run is kept and a unit is one of its threads. The header of the routine states which threads are at work and how they divide the slices. Where $n$ divides $N$ and $N$ divides the number of slices, a thread at work takes its own slices and those of the $N/n - 1$ threads after it, whose planes those threads first wrote ([](#perf-field-planes)). Fewer threads are put to work only under the static schedule that the program sets for slices of nearly equal numbers of particles.

A `num_threads` clause on the loop was not used. The OpenMP library of GCC ends the threads that a smaller team leaves out and starts new threads for the next larger team (`gomp_team_start` of `libgomp/team.c`). A run of 128 threads with 32 in these loops would start 96 threads in every step, and a thread that is started holds no plan of the transform.

The environment variable `LUCIFER_PLANE_THREADS` sets the threads at work ([](#perf-reproducing)). Every dataset of the stats file outside `meta/` and `timing/`, the final field, the final beam and the pulse are the same to the bit with every thread at work and with fewer: for the window of the performance benchmark to the end of the second undulator at 12 threads with the loops on 8, on 6, on 1, on 5 and 3 and on 11 and 7 threads, at 7 threads with the loops on 3, and at one thread, and for a uniform current in `the_threads` of `tests/scripts/check_electron_load.py` at 8 threads with the loops on 3 and 5.

#### The loops on fewer threads, on the M3 Max

*Measured 2026-12-08: Apple M3 Max, 12 performance cores, production build against Bmad 20261122-0, GNU Fortran 15.3.0 with the OpenMP library of LLVM. The window of the performance benchmark, 96 slices of 2048 particles, to the end of the third undulator in 267 steps (`run.track_end = "UND##3"`): runs of 12 threads with the loops on 12, 8, 6 and 4 threads (`LUCIFER_PLANE_THREADS`), and runs started at 8, 6 and 4 threads, in three rounds with the order reversed in the second. A process of the system held about three cores during the runs. Each cell is the median of three runs. The program is Lucifer at commit `81f1922`, the one before the change of the source filter below.*

| grid | threads of the run | threads at work in the loops | walk | particle push | field solve | statistics | field solve, thread time | statistics, thread time |
|---|---|---|---|---|---|---|---|---|
| 256 | 12 | 12 | 4.84 s | 0.83 s | 2.84 s | 0.55 s | 31.7 s | 6.1 s |
| 256 | 12 | 8 | 6.01 s | 0.83 s | 3.81 s | 0.76 s | 29.3 s | 5.8 s |
| 256 | 12 | 6 | 7.38 s | 0.83 s | 4.96 s | 0.99 s | 29.0 s | 5.7 s |
| 256 | 12 | 4 | 10.08 s | 0.84 s | 7.19 s | 1.44 s | 28.3 s | 5.6 s |
| 256 | 8 | 8 | 6.41 s | 1.18 s | 3.82 s | 0.76 s | 29.3 s | 5.8 s |
| 256 | 6 | 6 | 8.24 s | 1.62 s | 4.97 s | 1.00 s | 29.3 s | 5.8 s |
| 256 | 4 | 4 | 11.67 s | 2.34 s | 7.17 s | 1.44 s | 28.0 s | 5.6 s |
| 384 | 12 | 12 | 10.45 s | 0.86 s | 6.57 s | 1.50 s | 74.9 s | 16.2 s |
| 384 | 12 | 8 | 12.60 s | 1.27 s | 8.40 s | 1.61 s | 65.7 s | 12.3 s |
| 384 | 12 | 6 | 15.20 s | 1.15 s | 10.78 s | 1.86 s | 64.2 s | 10.8 s |
| 384 | 12 | 4 | 20.88 s | 1.20 s | 15.68 s | 2.65 s | 62.1 s | 10.3 s |
| 384 | 8 | 8 | 12.66 s | 1.22 s | 8.47 s | 1.63 s | 65.9 s | 12.7 s |
| 384 | 6 | 6 | 15.91 s | 1.63 s | 10.97 s | 1.89 s | 65.1 s | 11.0 s |
| 384 | 4 | 4 | 22.31 s | 2.38 s | 15.78 s | 2.66 s | 62.9 s | 10.4 s |
| 512 | 12 | 12 | 24.54 s | 0.83 s | 18.32 s | 2.74 s | 213.8 s | 30.7 s |
| 512 | 12 | 8 | 26.08 s | 1.39 s | 19.24 s | 2.85 s | 151.2 s | 22.0 s |
| 512 | 12 | 6 | 29.57 s | 1.17 s | 22.62 s | 3.23 s | 133.9 s | 18.6 s |
| 512 | 12 | 4 | 38.85 s | 1.23 s | 30.82 s | 4.38 s | 122.6 s | 17.2 s |
| 512 | 8 | 8 | 25.90 s | 1.23 s | 19.33 s | 2.81 s | 151.8 s | 21.7 s |
| 512 | 6 | 6 | 30.98 s | 1.63 s | 23.53 s | 3.25 s | 138.5 s | 18.9 s |
| 512 | 4 | 4 | 42.19 s | 2.42 s | 32.53 s | 4.51 s | 129.3 s | 17.7 s |

A loop on 8, 6 or 4 threads within a run of 12 takes the time that it takes in a run started at that number. The field solve of the two agrees within 0.3 percent on 256 points and within 1.8 percent on 384, and on 512 points it is 0.5, 3.9 and 5.3 percent shorter within the run of 12. The statistics agree within 3 percent on every grid.

The push of a run of 12 threads takes 0.83 to 0.84 s on 256 points with any number of threads in the loops, where runs of 8, 6 and 4 threads take 1.18, 1.62 and 2.34 s. On 384 and 512 points the push that follows a loop on fewer threads takes 1.15 to 1.39 s where it takes 0.83 to 0.86 s after a loop on 12, with 9.5 to 9.7 s of thread time in both. The threads that took no slice have been put to sleep by the OpenMP library and start the push late. In single runs on 384 points with the loops on 8 threads, `OMP_WAIT_POLICY=active` gave 0.92 s in the push and 8.81 s in the field solve, where the default gave 1.24 s and 8.32 s.

On this computer 12 threads at work are the fastest on the three grids. On 512 points the field solve takes 18.32 s on 12 threads and 19.24 s on 8, in 213.8 s and 151.2 s of thread time.

#### The loops on fewer threads, on 128 cores

*Measured 2026-12-08. NERSC Perlmutter CPU node: two AMD EPYC 7763, 128 cores, 512 GB in eight NUMA nodes of 16 cores, 512 kB of second-level cache for a core and 32 MB of third-level cache for each eight cores. GNU Fortran 15.3.0 with the OpenMP library of GCC and Bmad 20261128.0 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"` with the plan measured on the node. `tests/perf/node_field_table.sh --sets loops`: the window of [](#perf-field-planes), 1024 slices along Aramis to the end of the third undulator in 267 steps, with eight, four, two and one thread on the cores of every third-level cache for 128, 64, 32 and 16 threads. The script was run twice with two rounds each, and its first run ended within its second round. Each cell is the median of the three or four runs that the column of runs counts. The program is Lucifer at commit `fe3d225`, which holds the change of the source filter below.*

| grid | threads of the run | threads at work, field solve | threads at work, stats record | runs | walk | particle push | field solve | statistics | field solve, thread time | statistics, thread time |
|---|---|---|---|---|---|---|---|---|---|---|
| 256 | 128 | 128 | 128 | 4 | 10.20 s | 2.00 s | 5.42 s | 1.22 s | 596 s | 132 s |
| 256 | 128 | 64 | 64 | 4 | 11.03 s | 2.06 s | 6.28 s | 1.42 s | 373 s | 82 s |
| 256 | 128 | 32 | 32 | 4 | 17.34 s | 2.06 s | 11.55 s | 2.45 s | 355 s | 74 s |
| 256 | 128 | 16 | 16 | 4 | 30.26 s | 2.08 s | 22.20 s | 4.63 s | 349 s | 72 s |
| 256 | 64 | 64 | 64 | 4 | 12.84 s | 4.02 s | 6.19 s | 1.40 s | 373 s | 81 s |
| 256 | 32 | 32 | 32 | 4 | 22.96 s | 7.79 s | 11.35 s | 2.41 s | 356 s | 74 s |
| 256 | 16 | 16 | 16 | 4 | 39.98 s | 13.59 s | 20.45 s | 4.24 s | 317 s | 66 s |
| 256 | 128 | 32 | 64 | 4 | 16.86 s | 2.05 s | 11.45 s | 2.09 s | 354 s | 83 s |
| 384 | 128 | 128 | 128 | 3 | 31.90 s | 2.11 s | 21.86 s | 5.02 s | 2459 s | 595 s |
| 384 | 128 | 64 | 64 | 3 | 24.66 s | 1.97 s | 15.96 s | 3.96 s | 968 s | 235 s |
| 384 | 128 | 32 | 32 | 3 | 37.08 s | 1.97 s | 27.45 s | 4.99 s | 837 s | 153 s |
| 384 | 128 | 16 | 16 | 3 | 64.25 s | 2.11 s | 50.56 s | 8.92 s | 781 s | 139 s |
| 384 | 64 | 64 | 64 | 4 | 26.34 s | 3.95 s | 15.90 s | 3.95 s | 962 s | 235 s |
| 384 | 32 | 32 | 32 | 4 | 41.81 s | 7.47 s | 26.67 s | 4.94 s | 829 s | 152 s |
| 384 | 16 | 16 | 16 | 4 | 73.41 s | 14.32 s | 47.67 s | 8.27 s | 743 s | 129 s |
| 384 | 128 | 32 | 64 | 4 | 35.81 s | 2.07 s | 27.11 s | 3.96 s | 838 s | 232 s |
| 512 | 128 | 128 | 128 | 3 | 91.68 s | 1.99 s | 73.26 s | 10.84 s | 8886 s | 1320 s |
| 512 | 128 | 64 | 64 | 3 | 65.66 s | 1.99 s | 50.10 s | 8.06 s | 2834 s | 488 s |
| 512 | 128 | 32 | 32 | 3 | 64.97 s | 2.15 s | 48.47 s | 8.82 s | 1468 s | 268 s |
| 512 | 128 | 16 | 16 | 3 | 106.16 s | 2.05 s | 84.16 s | 14.46 s | 1305 s | 227 s |
| 512 | 64 | 64 | 64 | 3 | 68.53 s | 4.08 s | 51.56 s | 8.03 s | 2828 s | 489 s |
| 512 | 32 | 32 | 32 | 3 | 68.36 s | 7.54 s | 47.47 s | 8.72 s | 1473 s | 268 s |
| 512 | 16 | 16 | 16 | 3 | 115.08 s | 13.91 s | 82.44 s | 13.58 s | 1263 s | 212 s |
| 512 | 128 | 32 | 64 | 3 | 63.05 s | 2.04 s | 47.52 s | 7.99 s | 1474 s | 485 s |

A loop on 64 or 32 threads within a run of 128 takes the time that it takes in a run started at that number. Compared with the run started at 64 threads the field solve is 1.5 percent longer on 256 points, 0.4 percent longer on 384 and 2.8 percent shorter on 512, and compared with the run started at 32 threads it is 1.8, 2.9 and 2.1 percent longer. The statistics agree within 1.7 percent in all six cases. On 16 threads within the run of 128 the field solve is 8.6, 6.1 and 2.1 percent longer than in a run of 16 threads and the statistics are 9.2, 7.9 and 6.5 percent longer, with 10, 5 and 3 percent more thread time in the loops of the field solve. No counter was read for this difference.

The push keeps the threads of the run. It takes 1.97 to 2.15 s in every run of 128 threads, where the runs of 64, 32 and 16 threads take 3.95 to 4.08 s, 7.47 to 7.79 s and 13.59 to 14.32 s. The late start of the push on the M3 Max does not appear here. With the loops on 32 threads the walk on 256, 384 and 512 points takes 17.34, 37.08 and 64.97 s under the default of the OpenMP library, 17.53, 37.11 and 64.08 s under `OMP_WAIT_POLICY=passive` and 17.28, 36.86 and 64.18 s under `OMP_WAIT_POLICY=active`, and the push takes 1.97 to 2.15 s under all three. The processor time of the run on 512 points is 3185 s under the default, 2167 s under the passive policy and 10336 s under the active one, where the run started at 32 threads takes 2193 s: under the default the threads that take no slice wait awake for part of a loop.

The run of 128 threads with fewer threads in the loops is therefore faster than every run started with fewer threads, since it has the loops of that run and the push of 128 threads. On 256 points every thread at work is fastest, 10.20 s, where 64 threads in the loops give 11.03 s and a run of 64 threads 12.84 s. On 384 points 64 threads in the loops give 24.66 s, where the run of 128 threads with every thread at work takes 31.90 s and the fastest run started with fewer threads, at 64, takes 26.34 s. On 512 points 64 and 32 threads in the loops give 65.66 s and 64.97 s, and 32 threads in the loops of the field solve with 64 in that of the stats record give 63.05 s, where every thread at work takes 91.68 s and the runs started at 64 and 32 threads take 68.53 s and 68.36 s. On 512 points the field solve on 64 threads took 49.76, 50.10 and 54.54 s in its three runs and on 32 threads 47.46, 48.47 and 49.04 s, so that the two numbers of threads differ there by less than the runs of one.

#### The number of threads that the program chooses

Under the static schedule of the program, in a run of two or more threads that has at least as many slices as threads, the program chooses the threads at work in the loops of the field solve in a trial, and then those in the loop of the stats record in a second trial ([`fel_loop_trial`](generated/api.md#api-fel-loop-trial) of `src/fel_track_mod.f90`). The first 8 steps of a loop pass with every thread at work. The loop is then timed over 4 steps, and the shortest of the four is its time on every thread. Half as many threads are put to work, one step passes untimed, and the shortest of the next 4 steps is the time on that number. Where it is less than 0.9 of the time on twice the number, the smaller number is kept and halved again. Otherwise the trial ends, and the loop keeps the larger number for the rest of the run.

Three further rules, which the runs of the trial below gave, shorten, lengthen and confirm the steps on a number on trial. Where the untimed step and the step after it both take more than 1.5 times the time on twice the number, the trial ends after those two steps. Where the shortest of the 4 timed steps lies between 0.9 and 1.1 of the time on twice the number, 4 further steps are timed once, and the shortest of the 8 decides. And a smaller number whose time passes is kept only after the larger number has been put to work again for 2 steps, where its time is also less than 0.9 of the shortest of those. The trial of the stats record begins when that of the field solve has ended, since the time of its loop depends on the threads of the field solve where the solving thread takes the reductions of a plane ([](#perf-stats-at-solve)).

The keys [`run.field_solve_loop_threads` and `run.stats_loop_threads`](input-reference.md#param-global-loop-threads) set the two numbers in place of the trials, and 0, their default, is the choice of the program. The input reference states where the printout and the stats file give the two numbers and what set them, and `timing/` of the stats file also records the times of the trial ([](#perf-reproducing)). The drift of the field through a break between undulators (`wavefront_drift`), which transforms every plane of the field twice, has the threads at work of the loops of the field solve. No result depends on the numbers, and every dataset of the stats file outside `meta/` and `timing/`, the final field, the final beam and the pulse are the same to the bit as before the change, with the trial on 8 threads, on 255, 256 and 512 points on the debug and production builds. `the_threads` holds the trial, the keys and the environment variable to that at 8 threads.

The three constants of the trial come from the time of each step of the loops of the field solve in the runs of the table above with every thread at work, which the thread files of the runs hold. The time of a step is that of its slowest thread, and each is compared with the median of the steps after the fortieth.

The first constant is the 8 steps that pass before the first timed step. The first steps of a run take longer than the later ones: the first 3 steps by 8 to 12 percent on 512 points, and the first 7 steps by up to 15 percent on 384 points. From the ninth step on, the shortest of four successive steps on these two grids lies between 0.95 and 1.02 of the median. On 256 points the first 22 to 25 steps take mostly 4 to 15 percent longer, and the shortest of the ninth to the twelfth step is 1.07 and 1.08 of the median in the two runs.

The second constant is the 4 steps of which the shortest is taken. Single steps take much longer than their neighbors and none takes much less. On 256 points 16 and 20 of the 227 later steps of the two runs are more than 15 percent longer than the median, the longest 3.1 and 3.4 times as long, and the shortest step is 0.92 of the median. On 384 and 512 points the shortest step is 0.95 to 0.98 of the median.

The third constant is the tenth by which a step on half the threads must be shorter. It exceeds the 7 to 8 percent by which the timed steps on every thread are longer than the later ones on 256 points, so that the first steps of a run do not make a smaller number of threads appear shorter. The differences that the table gives are larger than a tenth where one number of threads is the faster: on 64 threads the field solve takes 0.73 of its time on 128 on 384 points and 0.68 on 512, and 1.16 on 256. On 512 points 32 threads take 0.97 of the time on 64, which is less than the runs on one number differ, and the trial keeps either according to the steps it times.

Applied to the times of those steps, with the time of a step on a number of threads taken from the run on that number, the trial keeps every thread on 256 points in all 16 combinations of the two runs on each number, with the timed step on 64 threads 1.10 to 1.11 times that on 128. On 384 points it chooses 64 threads in all 16, with ratios of 0.70 to 0.74 for 64 threads and 1.69 to 1.73 for 32. On 512 points it chooses 64 threads in 8 and 32 threads in 8: the two runs on 64 threads differ in their first steps, and the ratios are 0.66 and then 1.00 to 1.01, or 0.78 and then 0.84 to 0.85 with 1.73 to 1.75 for 16 threads. The loops of the field solve then sum to 16.35 to 16.45 s on 384 points, where they sum to 15.85 to 15.91 s on 64 threads throughout and to 21.73 to 22.31 s on 128, and to 50.31 to 50.79 s on 512 points, where they sum to 49.59 to 49.92 s on 64 threads, to 48.30 to 48.90 s on 32 and to 72.50 to 73.10 s on 128.

*Measured 2026-12-09: Apple M3 Max, 12 performance cores, production builds against Bmad 20261122-0, GNU Fortran 15.3.0 with the OpenMP library of LLVM. The window of the performance benchmark, 96 slices of 2048 particles, to the end of the third undulator in 267 steps (`run.track_end = "UND##3"`) at 12 threads: the program before the changes of this section (Lucifer at commit `ee66a82`), the program after them (commit `6930a2c`) with every thread at work in the loops (`LUCIFER_PLANE_THREADS=12`), and the program after them with its trial, in five rounds with the order reversed in the even ones. Other programs used the computer during the fifth round, in which the walks on 512 points took 27.70 to 29.58 s. Each cell is the median of five runs.*

| grid | program | walk | particle push | field solve | statistics | field solve, thread time | statistics, thread time |
|---|---|---|---|---|---|---|---|
| 256 | before the changes | 4.96 s | 0.86 s | 2.91 s | 0.56 s | 32.0 s | 6.2 s |
| 256 | every thread at work | 4.96 s | 0.87 s | 2.89 s | 0.57 s | 31.8 s | 6.3 s |
| 256 | the trial | 4.94 s | 0.87 s | 2.88 s | 0.57 s | 31.8 s | 6.2 s |
| 384 | before the changes | 10.35 s | 0.90 s | 6.61 s | 1.45 s | 74.2 s | 15.9 s |
| 384 | every thread at work | 10.43 s | 0.92 s | 6.63 s | 1.47 s | 73.4 s | 16.0 s |
| 384 | the trial | 10.18 s | 0.88 s | 6.46 s | 1.44 s | 72.7 s | 15.9 s |
| 512 | before the changes | 24.46 s | 0.92 s | 18.16 s | 2.72 s | 210.3 s | 30.6 s |
| 512 | every thread at work | 23.50 s | 0.90 s | 17.28 s | 2.72 s | 201.1 s | 30.4 s |
| 512 | the trial | 23.84 s | 0.93 s | 17.56 s | 2.74 s | 200.8 s | 30.2 s |

On this computer the trial kept 12 threads in both loops in all 15 runs. A timed step of the loops of the field solve on 6 threads took 1.60 to 1.89 times as long as on 12 on 256 points, 1.69 to 1.81 times on 384 and 1.22 to 1.27 times on 512, and a timed step of the loop of the stats record 1.72 to 1.85, 1.24 to 1.28 and 1.13 to 1.20 times as long. Where a step on 6 threads takes more than 1.5 times as long the trial of that number ends after two steps, and the steps of the two loops on 6 threads add at most 0.02, 0.04 and 0.08 s to the walk on the three grids, which is 0.4 percent of it. The walk with the trial takes 4.94 s, 10.18 s and 23.84 s on the three grids, where the walk of the program before the changes takes 4.96 s, 10.35 s and 24.46 s. The five walks of one program range over up to 0.6 s on 256 points, over up to 1.1 s on 384 and over up to 6.6 s on 512 with the fifth round.

#### The trial on 128 cores

*Measured 2026-12-09 on the node of the table of the loops on fewer threads, with its toolchain. `tests/perf/node_field_table.sh --sets rule`: the window of [](#perf-field-planes), 1024 slices along Aramis to the end of the third undulator in 267 steps, in runs of 128, 64 and 32 threads. The program before the changes of this section (Lucifer at commit `ee66a82`) and the program after them with its trial (commit `c55b2a5`) were run in turn, and at 128 threads also the program after them with every thread at work (`LUCIFER_PLANE_THREADS=128`), in two rounds with the order reversed in the second. Each cell is the median of two runs, and the threads at work are those at the end of the walk. The trial of these runs timed 4 steps on every number that it tried and no more, and the drift of the field through a break had every thread at work.*

| grid | threads of the run | program | threads at work, field solve | threads at work, stats record | walk | particle push | field solve | statistics | field solve, thread time | statistics, thread time |
|---|---|---|---|---|---|---|---|---|---|---|
| 256 | 128 | before the changes | 128 | 128 | 10.49 s | 2.12 s | 5.65 s | 1.24 s | 617 s | 134 s |
| 256 | 128 | every thread at work | 128 | 128 | 10.18 s | 2.06 s | 5.43 s | 1.25 s | 593 s | 135 s |
| 256 | 128 | the trial | 128 | 128 | 10.23 s | 2.11 s | 5.47 s | 1.23 s | 595 s | 132 s |
| 256 | 64 | before the changes | 64 | 64 | 12.83 s | 3.75 s | 6.40 s | 1.39 s | 376 s | 81 s |
| 256 | 64 | the trial | 64 | 64 | 12.69 s | 3.76 s | 6.23 s | 1.41 s | 371 s | 80 s |
| 256 | 32 | before the changes | 32 | 32 | 22.92 s | 7.60 s | 11.49 s | 2.42 s | 355 s | 74 s |
| 256 | 32 | the trial | 32 | 32 | 22.87 s | 7.43 s | 11.56 s | 2.47 s | 354 s | 74 s |
| 384 | 128 | before the changes | 128 | 128 | 32.87 s | 2.03 s | 22.81 s | 4.97 s | 2669 s | 591 s |
| 384 | 128 | every thread at work | 128 | 128 | 32.65 s | 1.97 s | 22.63 s | 5.08 s | 2491 s | 596 s |
| 384 | 128 | the trial | 64 | 64 in one run, 128 in the other | 25.97 s | 2.06 s | 16.67 s | 4.49 s | 1038 s | 417 s |
| 384 | 64 | before the changes | 64 | 64 | 26.64 s | 3.77 s | 16.34 s | 3.98 s | 1000 s | 236 s |
| 384 | 64 | the trial | 64 | 64 | 26.42 s | 3.92 s | 15.98 s | 3.98 s | 957 s | 234 s |
| 384 | 32 | before the changes | 32 | 32 | 42.28 s | 7.87 s | 26.72 s | 4.95 s | 830 s | 153 s |
| 384 | 32 | the trial | 32 | 32 | 42.23 s | 7.55 s | 26.99 s | 4.98 s | 828 s | 152 s |
| 512 | 128 | before the changes | 128 | 128 | 93.54 s | 2.09 s | 75.00 s | 10.85 s | 8914 s | 1321 s |
| 512 | 128 | every thread at work | 128 | 128 | 92.37 s | 2.09 s | 73.86 s | 10.82 s | 8866 s | 1321 s |
| 512 | 128 | the trial | 64 | 64 | 65.81 s | 2.01 s | 50.00 s | 8.26 s | 3031 s | 545 s |
| 512 | 64 | before the changes | 64 | 64 | 70.44 s | 3.80 s | 53.86 s | 8.05 s | 2943 s | 489 s |
| 512 | 64 | the trial | 32 | 64 | 64.81 s | 3.96 s | 48.07 s | 8.04 s | 1535 s | 485 s |
| 512 | 32 | before the changes | 32 | 32 | 69.02 s | 8.12 s | 47.53 s | 8.75 s | 1490 s | 268 s |
| 512 | 32 | the trial | 32 | 32 | 69.35 s | 7.59 s | 48.31 s | 8.81 s | 1472 s | 267 s |

In the runs of 128 threads the trial chose the numbers that the times of the earlier steps gave. On 256 points it kept every thread in both loops, with a timed step of the loops of the field solve on 64 threads 1.15 and 1.17 times that on 128. On 384 points it chose 64 threads for the field solve in both runs, with ratios of 0.78 and 0.88 for 64 threads and of 1.57 and 1.35 for 32. On 512 points it chose 64 threads for both loops in both runs, with ratios of 0.68 and 0.66 for 64 threads and of 0.95 and 0.97 for 32 in the field solve, and of 0.78 and 0.79 and then 1.27 and 1.28 in the stats record. In the runs of 64 and 32 threads it kept the threads of the run in every loop but one: on 512 points at 64 threads it chose 32 threads for the field solve, with ratios of 0.85 and 0.83.

A run of 128 threads with the trial takes 10.23 s on 256 points, 25.97 s on 384 and 65.81 s on 512, where the program before the changes takes 10.49 s, 32.87 s and 93.54 s, and where the fastest of its runs on the three numbers of threads takes 10.49 s at 128 threads, 26.64 s at 64 and 69.02 s at 32. The run of 128 threads with every thread at work takes 10.18 s on 256 points, so that the trial adds 0.05 s there.

On 512 points the run of 64 threads with the trial takes 64.81 s, in runs of 64.54 s and 65.09 s, which is 1.00 s less than the run of 128 threads, in runs of 65.33 s and 66.30 s. Its field solve has 32 threads at work and takes 48.07 s, where that of the run of 128 threads has 64 at work and takes 50.00 s, and its push takes 3.96 s where that of the run of 128 threads takes 2.01 s. Two things keep the run of 128 threads from the smaller number. A timed step on 32 threads is 0.95 and 0.97 of a step on 64 threads, which is not shorter by the tenth of the rule. And its first 12 steps pass on 128 threads in 0.27 s each, where a step on 64 threads takes 0.18 s. In the run of 64 threads the first steps on 64 threads take 0.20 to 0.21 s, longer than the 0.18 s that 64 threads take within the run of 128, and a step of 0.17 to 0.18 s on 32 threads is shorter than they are by more than a tenth.

On 384 points the steps that follow the change from 128 to 64 threads are longer than the later steps on 64 threads. The loops of the field solve took 64.7, 70.5, 74.8, 65.1 and 62.0 ms in the five steps on 64 threads of the trial in one run and 64.4, 71.4, 77.8, 79.4 and 72.4 ms in the other, and 58 to 59 ms in the steps after the trial. The median thread took 61.2, 60.0, 59.6, 58.8 and 58.2 ms and 61.6, 60.3, 59.1, 59.1 and 57.0 ms, and 55 to 57 ms afterwards. One thread, a different one in each run, took 65 to 79 ms in three and in four of the steps. The trial therefore read 0.78 and 0.88 where the field solve on 64 threads takes 0.73 of its time on 128 in the table of the loops on fewer threads. The shortest of four steps does not remove a thread that is late for four steps, and one untimed step is fewer than the loop needs on this grid.

The trial of the stats record read 0.894 in one run and 0.901 in the other, on either side of the 0.9 of the rule, where the statistics on 64 threads take 0.79 of their time on 128. The statistics of the two runs took 4.02 s and 4.95 s. On 512 points the loops of the field solve take 177 to 184 ms in each of the five steps on 64 threads and 181 to 185 ms in the median of the later steps. No counter was read for the difference between the two grids.

Where the trial keeps the threads of the run it has passed five steps of each loop on half of them. In the runs of 64 and 32 threads a step of the loops of the field solve on half the threads takes 1.7 to 2.0 times as long, and the five steps of the two loops add 0.11 s and 0.23 s on 256 points, 0.21 s and 0.52 s on 384 and 0.80 s at 32 threads on 512, which is 0.8 to 1.2 percent of a walk of 267 steps. At 64 and at 32 threads the walks with the trial take 12.69 s and 22.87 s on 256 points and 26.42 s and 42.23 s on 384, where those of the program before the changes take 12.83 s and 22.92 s, and 26.64 s and 42.28 s. At 32 threads on 512 points the walk with the trial takes 69.35 s and that of the program before the changes 69.02 s, where the two runs with the trial took 68.71 s and 69.99 s and the two before the changes 68.99 s and 69.05 s.

#### The three further rules of the trial and the threads at work in the drift of the field

The runs of the table above and a run on the M3 Max gave three further rules of the trial ([`fel_loop_trial`](generated/api.md#api-fel-loop-trial)) and one further loop.

The first rule ends the trial of a number after two steps, where the untimed step and the step after it both take more than 1.5 times the time on twice the number. In 116 runs of the two sessions on the node, 191 of the 30900 steps after the fortieth, which pass on one number of threads, took more than 1.5 times the median of their run, and no two successive steps did. The longest step that followed a change of threads on 384 points took 1.35 times a later step on that number, so that a number which is shorter by a tenth reads at most 1.22 times the time on twice the number in such a step. In the runs that keep their threads a step on half of them takes 1.7 to 2.0 times as long, and the trial of that number then takes two steps in place of five.

The second rule times 4 further steps, once, where the shortest of the 4 timed steps lies between 0.9 and 1.1 of the time on twice the number, and the shortest of the 8 decides. On 384 points the trial read 0.88, 0.894 and 0.901 for numbers that take 0.73 and 0.79 of the time, in steps that were longer than the later ones and in which one thread was late. A reading above 0.9 now gives the number 4 steps more, in which the shortest step can only fall. Where a number and its half take nearly the same time, as 64 and 32 threads do on 512 points, the further steps take no more time than steps on the larger number.

The third rule keeps a smaller number only after the larger number has been timed again. Where the time of a number passes, the larger number is put to work again for 2 steps, and the smaller number is kept where its time is also less than 0.9 of the shortest of those. On the M3 Max, in a run during which other programs used the computer, the loop of the stats record on 384 points read 5.86 ms on 12 threads, where four other runs read 3.72 to 3.87 ms, and then 5.09 ms on 6 threads, where they read 4.72 to 4.79 ms. The trial without this rule put 6 threads to work in that run, on which the loop takes 1.25 times as long. Steps on the larger number that follow those on the smaller show a reference that something else made long. A long step among the 2 cannot make a smaller number pass, since the shorter of the two references decides. On the node the 2 steps on 128 threads take 0.18 s more than 2 steps on 64 threads on 512 points and 0.04 s more on 384.

The further loop is the drift of the field through a break between undulators, which transforms every plane of the field twice and multiplies it once. In the runs of the table above it took 0.097 to 0.099 s on 256 points, 0.39 to 0.42 s on 384 and 1.67 to 1.71 s on 512 in the runs of 128 threads, 0.109 to 0.110 s, 0.28 to 0.30 s and 0.97 to 1.01 s in the runs of 64 threads, and 0.18 s, 0.45 s and 0.80 to 0.84 s in the runs of 32. [`wavefront_drift`](generated/api.md#api-wavefront-drift) now puts the threads at work of the loops of the field solve to work in its loop over the planes, by the arithmetic of `fel_loop_plan`.

Every dataset of the stats file outside `meta/` and `timing/`, the final field, the final beam and the pulse are the same to the bit as before the changes of this section, for the window of the performance benchmark to the end of the second undulator on 255, 256 and 512 points, at 1 thread and at 8 with the trial, and at 8 threads with 3 threads at work in the field solve and the drift and 5 in the stats record, on the debug and production builds.

#### The trial with its three rules, on 128 cores

*Measured 2026-12-09 on the node of the table of the loops on fewer threads, with its toolchain, after the runs of the table of the trial on 128 cores. The program is Lucifer at commit `6930a2c`, which has the trial with its three further rules and whose drift of the field has the threads at work of the field solve. The program before the changes is Lucifer at commit `ee66a82`. `tests/perf/node_field_table.sh --sets rule` as for that table, in runs of 128, 64, 32 and 16 threads and in three rounds with the order reversed in the second. Each cell is the median of three runs. The threads at work are those at the end of the walk, and the three runs of every row agree in them.*

| grid | threads of the run | program | threads at work, field solve | threads at work, stats record | walk | particle push | field solve | statistics | drift of the field | field solve, thread time | statistics, thread time |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 256 | 128 | before the changes | 128 | 128 | 10.37 s | 2.03 s | 5.62 s | 1.24 s | 0.10 s | 619 s | 134 s |
| 256 | 128 | every thread at work | 128 | 128 | 10.27 s | 2.08 s | 5.49 s | 1.24 s | 0.10 s | 604 s | 132 s |
| 256 | 128 | the trial | 128 | 128 | 10.16 s | 2.01 s | 5.47 s | 1.22 s | 0.09 s | 589 s | 132 s |
| 256 | 64 | before the changes | 64 | 64 | 12.73 s | 3.75 s | 6.26 s | 1.41 s | 0.11 s | 375 s | 81 s |
| 256 | 64 | the trial | 64 | 64 | 12.83 s | 3.99 s | 6.15 s | 1.39 s | 0.11 s | 371 s | 80 s |
| 256 | 32 | before the changes | 32 | 32 | 22.80 s | 7.43 s | 11.56 s | 2.44 s | 0.18 s | 356 s | 75 s |
| 256 | 32 | the trial | 32 | 32 | 22.74 s | 7.41 s | 11.45 s | 2.45 s | 0.18 s | 355 s | 75 s |
| 256 | 16 | before the changes | 16 | 16 | 39.76 s | 13.54 s | 20.39 s | 4.27 s | 0.32 s | 317 s | 67 s |
| 256 | 16 | the trial | 16 | 16 | 40.64 s | 13.61 s | 21.03 s | 4.27 s | 0.32 s | 318 s | 66 s |
| 384 | 128 | before the changes | 128 | 128 | 33.16 s | 1.96 s | 23.28 s | 4.97 s | 0.40 s | 2659 s | 589 s |
| 384 | 128 | every thread at work | 128 | 128 | 32.05 s | 2.07 s | 22.03 s | 5.04 s | 0.41 s | 2473 s | 594 s |
| 384 | 128 | the trial | 64 | 128 | 26.15 s | 1.98 s | 16.64 s | 4.91 s | 0.30 s | 1052 s | 571 s |
| 384 | 64 | before the changes | 64 | 64 | 26.56 s | 3.76 s | 16.30 s | 3.97 s | 0.28 s | 1002 s | 236 s |
| 384 | 64 | the trial | 64 | 64 | 26.21 s | 3.78 s | 15.87 s | 4.00 s | 0.28 s | 963 s | 235 s |
| 384 | 32 | before the changes | 32 | 32 | 42.23 s | 7.47 s | 27.07 s | 4.95 s | 0.45 s | 831 s | 152 s |
| 384 | 32 | the trial | 32 | 32 | 41.92 s | 7.48 s | 26.71 s | 4.95 s | 0.46 s | 832 s | 152 s |
| 384 | 16 | before the changes | 16 | 16 | 72.78 s | 13.61 s | 47.72 s | 8.35 s | 0.79 s | 742 s | 129 s |
| 384 | 16 | the trial | 16 | 16 | 73.23 s | 13.67 s | 48.11 s | 8.37 s | 0.78 s | 741 s | 130 s |
| 512 | 128 | before the changes | 128 | 128 | 93.79 s | 2.05 s | 75.28 s | 10.84 s | 1.70 s | 8867 s | 1321 s |
| 512 | 128 | every thread at work | 128 | 128 | 92.30 s | 2.00 s | 73.89 s | 10.83 s | 1.69 s | 8882 s | 1320 s |
| 512 | 128 | the trial | 64 | 64 | 64.41 s | 2.10 s | 49.09 s | 8.31 s | 0.98 s | 3047 s | 559 s |
| 512 | 64 | before the changes | 64 | 64 | 68.82 s | 3.80 s | 52.23 s | 8.04 s | 0.98 s | 2925 s | 489 s |
| 512 | 64 | the trial | 32 | 64 | 64.42 s | 3.81 s | 47.92 s | 8.04 s | 0.83 s | 1534 s | 485 s |
| 512 | 32 | before the changes | 32 | 32 | 68.98 s | 7.52 s | 48.07 s | 8.75 s | 0.81 s | 1498 s | 269 s |
| 512 | 32 | the trial | 32 | 32 | 68.66 s | 7.54 s | 47.68 s | 8.77 s | 0.81 s | 1476 s | 268 s |
| 512 | 16 | before the changes | 16 | 16 | 114.88 s | 13.89 s | 81.69 s | 13.78 s | 1.34 s | 1273 s | 214 s |
| 512 | 16 | the trial | 16 | 16 | 115.97 s | 13.89 s | 83.09 s | 13.90 s | 1.36 s | 1270 s | 214 s |

In the runs of 128 threads the trial kept every thread on 256 points, with a timed step of the loops of the field solve on 64 threads 1.13 to 1.14 times that on 128. On 384 points it chose 64 threads for the field solve, with ratios of 0.75, 0.73 and 0.81 for 64 threads, a step on 128 threads again 1.22 to 1.34 times that on 64, and ratios of 1.62 to 1.69 for 32 threads, whose trial ended after two steps. On 512 points it chose 64 threads for both loops. In the field solve the ratios are 0.65 to 0.66 for 64 threads and 0.98, 1.00 and 1.02 for 32 threads after 8 timed steps, and in the stats record 0.77 to 0.79 and then 1.23 to 1.25. In the runs of 64 threads it chose 32 threads for the field solve on 512 points, with ratios of 0.84 to 0.85 and then of 1.75 to 1.84 for 16 threads, and kept 64 threads in every other loop. In the runs of 32 and of 16 threads it kept the threads of the run in every loop, with a step on half of them 1.74 to 2.11 times as long.

A run of 128 threads takes 10.16 s on 256 points, 26.15 s on 384 and 64.41 s on 512, where the program before the changes takes 10.37 s, 33.16 s and 93.79 s. The fastest run of either program on fewer threads is at 64 threads on each grid and takes 12.73 s, 26.21 s and 64.42 s, the last two with the trial. On 512 points the three runs of 128 threads took 64.11, 64.41 and 65.07 s, and the three runs of 64 threads with the trial 63.84, 64.42 and 64.54 s. The field solve of the run of 128 threads has 64 threads at work and takes 49.09 s, and that of the run of 64 threads has 32 at work and takes 47.92 s. The run of 128 threads passes 14 steps on 128 threads, 12 before the trial of 64 threads and 2 to confirm it, each 0.09 s longer than a step on 64 threads, which is 1.3 s. Its push takes 2.10 s, where that of the run of 64 threads takes 3.81 s.

The drift of the field takes 0.98 s on 512 points and 0.30 s on 384 in the runs of 128 threads with the trial, where it takes 1.70 s and 0.40 s before the changes. In the run of 64 threads on 512 points it takes 0.83 s with 32 threads at work, where it takes 0.98 s before the changes.

On 384 points the trial of the stats record read 0.92, 0.93 and 0.91 for 64 threads after 8 timed steps and kept 128 threads in the three runs. The statistics of these runs take 4.91 s. They take 4.00 s in the run of 64 threads, and they took 4.02 s in the one run of the table of the trial on 128 cores that put 64 threads to work in the stats record. The 4 further steps of the second rule did not bring the reading under 0.9. The thread files hold the time of each step of the loops of the field solve and not of this loop, so that it was not measured whether its steps on 64 threads become shorter after the 9 steps of the trial, as those of the field solve do on this grid.

Where the trial keeps the threads of the run it has passed two steps of each loop on half of them. At 16 threads two steps of the loops of the field solve on 8 threads take 0.17 s, 0.35 s and 0.60 s more than two steps on 16 threads on the three grids, and those of the stats record 0.01 s, 0.04 s and 0.07 s, together 0.4 to 0.6 percent of a walk of 267 steps. The walks with the trial take 12.83 s compared with 12.73 s before the changes, 22.74 s compared with 22.80 s and 40.64 s compared with 39.76 s on 256 points at 64, 32 and 16 threads, 26.21 s compared with 26.56 s, 41.92 s compared with 42.23 s and 73.23 s compared with 72.78 s on 384 points, and 68.66 s compared with 68.98 s and 115.97 s compared with 114.88 s on 512 points at 32 and 16 threads.

At 16 threads the walks with the trial are 0.88 s, 0.45 s and 1.09 s longer on the three grids, which on 256 and on 512 points is more than the two steps of the trial. The thread time of the field solve is the same, 318 s compared with 317 s, 741 s compared with 742 s and 1270 s compared with 1273 s, and the rest of the difference is the time for which the loops wait for their slowest thread. In three of the nine runs with the trial at 16 threads, two on 256 points and one on 512, one thread took 4 to 6 percent longer in the loops of the field solve than the median thread, in the first 8 steps of the run, which precede the trial, as in the later steps. Over the steps that pass on every thread the slowest thread was 1.30 s, 1.02 s and 4.83 s behind the median thread in these three runs. In the other runs of both programs it was 0.41 to 0.63 s behind on 256 points and 2.17 to 2.89 s behind on 512.

The third run with the trial on 256 points, which has no such thread, took 40.03 s, where the three runs before the changes took 39.72 to 40.01 s. One run of the program before the changes has such a thread as well: at 32 threads on 384 points one thread took 9 percent longer from the first steps on, and that run took 43.59 s where the other two took 41.94 s and 42.23 s. The part of the loop that is longer differs from run to run. The transforms of the slow thread took 10 percent longer than those of the median thread in one run, and its deposit 26 percent longer in another. No counter was read for the cause, and nine runs of each program do not show whether such a thread is more frequent with the trial.

At 64 threads on 256 points the field solve with the trial takes 6.15 s compared with 6.26 s before the changes, and the walk 12.83 s compared with 12.73 s. The push, which the changes of this section leave as it was, took 3.99 s and 4.00 s in two of the runs with the trial and 3.74 to 3.79 s in the other four runs of the two programs, in 235 to 236 s of thread time in all six. Among the runs of 64 threads on 384 points are a push of 4.05 s with the trial and one of 4.15 s before the changes.

#### The source filter in the pass that adds the source

With the source filter on, `fel_field_step` multiplied the transform of the source by the sigmoid of the filter in a pass of its own, which read the source buffer of the thread and wrote it again, and the pass that multiplies the plane by the propagator and adds the source then read that buffer once more. [`fel_solve_filter_propagate_add`](generated/api.md#api-fel-solve-filter-propagate-add) of `src/fel_field_solve_mod.f90` forms the product with the sigmoid in the second pass, so that the transform of the source is read once and is not written. Every dataset of the stats file outside `meta/` and `timing/`, the final field, the final beam and the pulse are the same to the bit as before the change on 255, 256 and 512 points, at 1 thread and at 8, on the debug and production builds.

*Measured 2026-12-08 on the M3 Max of the table of the number of threads that the program chooses: the program before the change and the program after it, Lucifer at commit `467a7a1`, in alternation on the window of that table, two runs each at one thread to the end of the first undulator, 89 steps, and three runs each at 12 threads to the end of the third. The passes are the thread time of the field solve less its deposit and its transforms. Each cell is the median. The load average of the computer was 13 to 42 during the runs at 12 threads.*

| grid | threads | program | field solve | field solve, thread time | of it the transforms | of it the passes |
|---|---|---|---|---|---|---|
| 256 | 1 | before | 8.92 s | 8.92 s | 7.56 s | 0.95 s |
| 256 | 1 | after | 8.89 s | 8.89 s | 7.61 s | 0.87 s |
| 384 | 1 | before | 20.00 s | 20.00 s | 17.42 s | 2.12 s |
| 384 | 1 | after | 19.90 s | 19.90 s | 17.56 s | 1.89 s |
| 512 | 1 | before | 37.80 s | 37.80 s | 33.53 s | 3.73 s |
| 512 | 1 | after | 37.27 s | 37.27 s | 33.49 s | 3.26 s |
| 256 | 12 | before | 3.74 s | 33.10 s | 27.66 s | 4.00 s |
| 256 | 12 | after | 3.75 s | 33.17 s | 27.97 s | 3.67 s |
| 384 | 12 | before | 7.32 s | 76.25 s | 61.29 s | 12.97 s |
| 384 | 12 | after | 7.21 s | 75.52 s | 60.86 s | 11.84 s |
| 512 | 12 | before | 18.74 s | 213.71 s | 180.48 s | 30.35 s |
| 512 | 12 | after | 18.77 s | 209.92 s | 182.34 s | 24.70 s |

At one thread the passes take 8, 11 and 13 percent less time on 256, 384 and 512 points, and the two runs of a program agree within 0.04 s. The field solve is 0.3, 0.5 and 1.4 percent shorter. At 12 threads the passes take 8, 9 and 19 percent less in the median, and the wall time of the field solve is the same within 1.5 percent, inside the spread of the runs on a computer that other programs were using.

#### The changes compared with the program before them, on 128 cores

*Measured 2026-12-09 on the node of the table of the trial on 128 cores, after the runs of that table. `tests/perf/node_field_table.sh --sets scaling` for the program after the changes, Lucifer at commit `c55b2a5`, and then for the program before them, at commit `ee66a82`: the window on 256 points along the whole line in 1068 steps, the window on 512 points to the end of the third undulator in 267 steps, and the two bunches of [](#perf-thread-balance-node). Every row is a single run of each program. The threads at work are those of the program after the changes, in the loops of the field solve and in the loop of the stats record. The trial of these runs was that of the table of the trial on 128 cores, which timed 4 steps on every number and passed five steps on a number that it then left.*

| case | threads | threads at work | walk, before | walk, after | particle push, before | particle push, after | field solve, before | field solve, after | statistics, before | statistics, after |
|---|---|---|---|---|---|---|---|---|---|---|
| 256 points | 16 | 16 and 16 | 162.06 s | 162.78 s | 54.38 s | 54.68 s | 81.38 s | 82.04 s | 18.28 s | 18.24 s |
| 256 points | 32 | 32 and 32 | 95.19 s | 92.19 s | 32.75 s | 29.82 s | 45.68 s | 45.58 s | 10.28 s | 10.30 s |
| 256 points | 64 | 64 and 64 | 52.50 s | 50.82 s | 16.47 s | 15.06 s | 24.65 s | 24.35 s | 5.77 s | 5.80 s |
| 256 points | 128 | 128 and 128 | 41.43 s | 40.91 s | 8.43 s | 7.96 s | 21.44 s | 21.51 s | 5.35 s | 5.20 s |
| 512 points | 16 | 16 and 16 | 112.34 s | 115.81 s | 13.69 s | 13.73 s | 80.24 s | 83.43 s | 13.49 s | 13.69 s |
| 512 points | 32 | 32 and 32 | 68.56 s | 68.41 s | 7.53 s | 7.55 s | 47.63 s | 47.47 s | 8.75 s | 8.81 s |
| 512 points | 64 | 32 and 64 | 66.59 s | 64.05 s | 4.00 s | 3.83 s | 49.84 s | 47.52 s | 8.06 s | 7.99 s |
| 512 points | 128 | 64 and 64 | 92.97 s | 66.26 s | 1.99 s | 2.12 s | 74.59 s | 50.31 s | 10.86 s | 8.32 s |
| uniform bunch | 16 | 16 and 16 | 201.15 s | 200.09 s | 142.93 s | 141.20 s | 31.96 s | 32.40 s | 16.52 s | 17.00 s |
| uniform bunch | 32 | 32 and 32 | 110.42 s | 110.94 s | 78.21 s | 78.14 s | 17.51 s | 17.95 s | 9.16 s | 9.29 s |
| uniform bunch | 64 | 64 and 64 | 60.67 s | 60.09 s | 43.77 s | 42.90 s | 9.11 s | 9.31 s | 4.72 s | 4.82 s |
| uniform bunch | 128 | 128 and 128 | 33.39 s | 32.17 s | 22.10 s | 20.97 s | 5.44 s | 5.47 s | 3.60 s | 3.51 s |
| Gaussian bunch | 16 | 16 and 16 | 198.68 s | 195.64 s | 141.27 s | 139.20 s | 31.14 s | 30.77 s | 16.35 s | 15.88 s |
| Gaussian bunch | 32 | 32 and 32 | 108.55 s | 108.64 s | 76.85 s | 76.84 s | 17.18 s | 17.08 s | 8.97 s | 9.19 s |
| Gaussian bunch | 64 | 64 and 64 | 55.21 s | 55.14 s | 38.42 s | 38.47 s | 8.79 s | 8.74 s | 4.58 s | 4.50 s |
| Gaussian bunch | 128 | 128 and 128 | 31.57 s | 31.77 s | 19.38 s | 19.40 s | 4.92 s | 4.88 s | 4.62 s | 4.76 s |

On 512 points the run of 128 threads takes 66.26 s where it took 92.97 s, and the run of 64 threads, in which the trial put 32 threads to work in the field solve, 64.05 s where it took 66.59 s. On 256 points along the whole line the trial kept every thread at the four numbers of threads, with a timed step of the loops of the field solve on 64 threads 1.15 times that on 128.

The loops of the Gaussian bunch run under the dynamic schedule, so that no trial is made and every thread stays at work ([](#perf-thread-balance)). Its walks differ between the two programs by -1.5 to +0.6 percent and its statistics by -2.9 to +3.0 percent, which is what single runs of this session differ by. The walks of the uniform bunch and of the window on 256 points differ by -3.6 to +0.5 percent. With the uniform bunch the trial kept every thread, and its five steps on half the threads take 1.04, 0.56, 0.28 and 0.12 s more in the loops of the field solve than five steps on every thread at 16, 32, 64 and 128 threads. The field solve is 0.44, 0.44, 0.20 and 0.03 s longer than before the changes.

On 512 points at 16 threads the walk takes 115.81 s compared with 112.34 s before the changes and the field solve 83.43 s compared with 80.24 s, in 1263 s of thread time compared with 1260 s. The five steps of the trial on 8 threads take 0.60 s each where a step on 16 threads takes 0.30 s, which is 1.47 s of the difference. The other steps take 306 ms in the median compared with 300 ms, with the slowest thread 3.00 s behind the mean of the threads over the walk compared with 1.48 s. The three runs of 16 threads in the table of the loops on fewer threads, which made no trial, took 82.44 s in the field solve in the median.

#### The changes compared with the program before them, on the M3 Max

*Measured 2026-12-09: Apple M3 Max, 12 performance cores, production builds against Bmad 20261122-0, GNU Fortran 15.3.0 with the OpenMP library of LLVM. The program before the changes of this section, Lucifer at commit `ee66a82`, and the program after them with its trial and its three further rules, at commit `6930a2c`, were run in alternation on the window of the performance benchmark, 96 slices of 2048 particles on 256 points along the whole line: five pairs at 12 threads and five at one thread, with the order of the two programs reversed in the even pairs. During the pairs at one thread other programs used the computer: the load average was 5 to 8 in the first three pairs and 34 during the run of the program after the changes in the fourth, which took 177.03 s. Each cell is the median with the smallest and the largest run.*

| threads | program | walk | particle push | field solve | statistics |
|---|---|---|---|---|---|
| 12 | before | 20.43 s (20.38 to 20.91) | 3.42 s (3.38 to 3.55) | 11.85 s (11.76 to 11.98) | 2.47 s (2.46 to 2.52) |
| 12 | after | 20.47 s (20.11 to 20.86) | 3.43 s (3.37 to 3.59) | 11.80 s (11.58 to 11.90) | 2.49 s (2.47 to 2.53) |
| 1 | before | 173.49 s (172.51 to 173.89) | 35.87 s (35.40 to 36.08) | 108.49 s (107.76 to 108.70) | 23.46 s (23.41 to 23.48) |
| 1 | after | 173.86 s (172.81 to 177.03) | 36.22 s (35.58 to 36.44) | 108.37 s (108.08 to 110.83) | 23.51 s (23.47 to 23.97) |

At 12 threads the trial timed each loop on 12 and on 6 threads and kept 12 threads in both loops in all five runs. A timed step of the loops of the field solve on 6 threads took 1.83 to 1.92 times as long as on 12, and a timed step of the loop of the stats record 1.63 to 1.81 times as long, so that the trial of 6 threads ended after two steps. The medians of the two programs differ by 0.04 s in the walk and by 0.01 to 0.05 s in each phase, where the five runs of one program range over 0.5 to 0.8 s in the walk. The thread time of the field solve is 131.1 s compared with 132.3 s, that of the statistics 27.4 s compared with 27.3 s and that of the particle push 37.8 s compared with 37.9 s.

In a run of one thread no trial is made. The walk takes 173.86 s after the changes compared with 173.49 s before them, and in the four pairs other than the fourth it is 0.17 to 0.99 s longer after the changes. The particle push, which the changes leave as it was, is 0.00 to 0.57 s of that difference. The field solve takes 108.37 s compared with 108.49 s. The statistics take 23.51 s compared with 23.46 s and are 0.02 to 0.13 s longer in those four pairs. The same pairs were measured on 2026-12-08 for the program before the three further rules of the trial, with a load average of 1.4 to 3.9: the walk at one thread took 171.89 s compared with 172.35 s, the particle push 35.56 s compared with 35.68 s, the field solve 107.39 s compared with 107.70 s and the statistics 23.37 s compared with 23.34 s. The two measurements agree in the statistics, which are 0.03 to 0.05 s longer after the changes, 0.1 to 0.2 percent, and they differ in the sign of the walk and of the push.

(perf-solve-form)=
### The transforms of the field solve on the planes of the record

With the [source filter](glossary.md#gl-source-filter) on, the averaged field solve passes over a plane of the field three times outside its transforms ([`solve_plane`](generated/api.md#api-solve-plane) in `fel_field_step` of `src/fel_track_mod.f90`). It copies the plane from the field record into a buffer of the thread. It multiplies the transform of the plane by the propagator and adds the filtered source. It divides by the number of points while it writes the plane back to the record. Both transforms of the plane run in place in the buffer. FFTW also transforms from one array into another. A forward transform that reads the plane of the record and an inverse transform that writes it leave only the pass between them, and the division is then taken in the factors of that pass. This section records the time of the three passes in the program and the time of a step of the solve in both forms, measured outside the program on the M3 Max and on a node of 128 cores. On neither computer does the second form take less time on every grid at every number of threads, and the program keeps the first.

#### The passes in the program

`timing/` of the stats file holds the time of the field solve summed over the threads, and of it the time in the deposit and the time in the transforms ([](#perf-reproducing)). The remainder is the time of the three passes. The zeroing of the source array is counted with the deposit (`timing/field_solve_deposit_threads`). A plane has three transforms in a step, that of its source and the two of its field.

*Measured 2026-12-09. M3 Max: 12 performance cores, Lucifer at commit `ae727b8`, which recorded the table and changed no file under `src`, production build against Bmad 20261122-0, GNU Fortran 15.3.0 with the OpenMP library of LLVM, fftw 3.3.11 under `run.fft_plan = "wisdom"`. The window of the performance benchmark, 96 slices of 2048 particles, to the end of the third undulator in 267 steps. Each cell is the median of five runs. Node: the runs of the program after the changes in the table of the trial with its three rules ([](#perf-field-loop-threads)), with 1024 slices. Each cell is the median of three runs. The times are summed over the threads, and the threads at work are those of the loops of the field solve at the end of the walk.*

| computer | points | threads | at work | field solve | deposit | transforms | passes | passes of the field solve |
|---|---|---|---|---|---|---|---|---|
| M3 Max | 256 | 12 | 12 | 31.8 s | 1.4 s | 26.6 s | 3.7 s | 12 percent |
| M3 Max | 384 | 12 | 12 | 72.7 s | 1.8 s | 58.9 s | 12.0 s | 16 percent |
| M3 Max | 512 | 12 | 12 | 200.8 s | 2.8 s | 170.7 s | 27.4 s | 14 percent |
| node | 256 | 16 | 16 | 318 s | 38 s | 206 s | 73 s | 23 percent |
| node | 256 | 32 | 32 | 355 s | 44 s | 228 s | 83 s | 23 percent |
| node | 256 | 64 | 64 | 371 s | 44 s | 233 s | 94 s | 25 percent |
| node | 256 | 128 | 128 | 589 s | 60 s | 345 s | 183 s | 31 percent |
| node | 384 | 16 | 16 | 741 s | 45 s | 531 s | 166 s | 22 percent |
| node | 384 | 32 | 32 | 832 s | 51 s | 592 s | 190 s | 23 percent |
| node | 384 | 64 | 64 | 963 s | 68 s | 625 s | 269 s | 28 percent |
| node | 384 | 128 | 64 | 1052 s | 79 s | 674 s | 300 s | 29 percent |
| node | 512 | 16 | 16 | 1270 s | 51 s | 921 s | 298 s | 23 percent |
| node | 512 | 32 | 32 | 1476 s | 68 s | 1041 s | 366 s | 25 percent |
| node | 512 | 64 | 32 | 1534 s | 78 s | 1065 s | 391 s | 25 percent |
| node | 512 | 128 | 64 | 3047 s | 297 s | 1789 s | 963 s | 32 percent |

The passes are 12 to 16 percent of the thread time of the field solve on the M3 Max. On the node they are 22 to 25 percent where one or two threads are at work on the cores of a third-level cache, and 25 to 32 percent where four or eight are.

#### A step in five forms, on the M3 Max

`tests/perf/solve_form_probe.f90` holds a field record, a propagator, the sigmoid of the filter and, for each thread, the two buffers that a thread of the program holds. It holds no particles. For each plane of the record a step zeroes the source buffer, writes 2048 of its cells and transforms it, as the solve does after its deposit. The step then advances the plane in one of five forms, which the following table defines. The table holds no measurement.

| form | forward transform | inverse transform | passes outside the transforms |
|---|---|---|---|
| of the program | in place in the buffer | in place in the buffer | the copy, the propagator with the source, the division |
| both on the record | from the plane into the buffer | from the buffer into the plane | the propagator with the source |
| both on the record, input overwritten | from the plane into the buffer, by a plan that may overwrite the plane (`FFTW_DESTROY_INPUT`) | from the buffer into the plane | the propagator with the source |
| inverse on the record | in place in the buffer | from the buffer into the plane | the copy, the propagator with the source |
| forward on the record | from the plane into the buffer | in place in the buffer | the propagator with the source, the division |

The passes are the loops of `src/fel_field_solve_mod.f90`, compiled with the options of that file. Where the division has no pass of its own, the propagator and the factor on the source are divided by the number of points beforehand. The plans are measured at the level of the plans of the program (`FFTW_PATIENT`), and every thread runs them on its own buffers and planes. FFTW requires that an array other than the one a plan was made with have the alignment of that one, which its function `fftw_alignment_of` states. On the M3 Max the function gives 0 for every plane of a record that Fortran has allocated and for a buffer that FFTW has allocated, on the three grids. After the same steps the sum of $|E|^2$ over the record agrees among the five forms within two parts in $10^{15}$.

*Measured 2026-12-09: Apple M3 Max, 12 performance cores, GNU Fortran 15.3.0 with the OpenMP library of LLVM, fftw 3.3.11. `tests/perf/solve_form_table.sh` and the probe at commit `ae727b8`, with 96 planes at 12 threads and with 8 planes at one thread ([](#perf-reproducing)): 40 timed steps of each form in each of five rounds, with the order of the forms reversed in the even rounds and each thread bound to a core. The load average of the computer over one minute was 2.3 before the runs and 3.5 after them. The times are summed over the threads. Each cell is the median of the five rounds, the sum is followed by its smallest and its largest round, and the last column is the ratio of the sum to that of the form of the program.*

| points | threads | form | transforms | passes and source | sum | against the form of the program |
|---|---|---|---|---|---|---|
| 256 | 1 | of the program | 0.274 s | 0.039 s | 0.313 s (0.312 to 0.318) | 1.00 |
| 256 | 1 | both on the record | 0.266 s | 0.027 s | 0.293 s (0.293 to 0.295) | 0.94 |
| 256 | 1 | both on the record, input overwritten | 0.267 s | 0.027 s | 0.294 s (0.294 to 0.295) | 0.94 |
| 256 | 1 | inverse on the record | 0.270 s | 0.033 s | 0.303 s (0.303 to 0.306) | 0.97 |
| 256 | 1 | forward on the record | 0.270 s | 0.033 s | 0.303 s (0.302 to 0.303) | 0.97 |
| 384 | 1 | of the program | 0.649 s | 0.079 s | 0.728 s (0.728 to 0.734) | 1.00 |
| 384 | 1 | both on the record | 0.631 s | 0.052 s | 0.682 s (0.681 to 0.688) | 0.94 |
| 384 | 1 | both on the record, input overwritten | 0.634 s | 0.052 s | 0.685 s (0.681 to 0.686) | 0.94 |
| 384 | 1 | inverse on the record | 0.640 s | 0.065 s | 0.706 s (0.704 to 0.706) | 0.97 |
| 384 | 1 | forward on the record | 0.640 s | 0.065 s | 0.706 s (0.704 to 0.706) | 0.97 |
| 512 | 1 | of the program | 1.233 s | 0.132 s | 1.365 s (1.364 to 1.369) | 1.00 |
| 512 | 1 | both on the record | 1.201 s | 0.084 s | 1.285 s (1.281 to 1.289) | 0.94 |
| 512 | 1 | both on the record, input overwritten | 1.200 s | 0.084 s | 1.285 s (1.279 to 1.290) | 0.94 |
| 512 | 1 | inverse on the record | 1.213 s | 0.108 s | 1.321 s (1.320 to 1.329) | 0.97 |
| 512 | 1 | forward on the record | 1.213 s | 0.108 s | 1.320 s (1.320 to 1.324) | 0.97 |
| 256 | 12 | of the program | 3.77 s | 0.63 s | 4.40 s (4.33 to 4.46) | 1.00 |
| 256 | 12 | both on the record | 3.92 s | 0.43 s | 4.36 s (4.35 to 4.42) | 0.99 |
| 256 | 12 | both on the record, input overwritten | 3.88 s | 0.42 s | 4.30 s (4.29 to 4.33) | 0.98 |
| 256 | 12 | inverse on the record | 3.80 s | 0.59 s | 4.40 s (4.36 to 4.40) | 1.00 |
| 256 | 12 | forward on the record | 3.81 s | 0.50 s | 4.30 s (4.27 to 4.33) | 0.98 |
| 384 | 12 | of the program | 9.11 s | 1.95 s | 11.08 s (10.94 to 11.61) | 1.00 |
| 384 | 12 | both on the record | 9.97 s | 1.40 s | 11.37 s (11.35 to 11.70) | 1.03 |
| 384 | 12 | both on the record, input overwritten | 10.06 s | 1.35 s | 11.40 s (11.29 to 12.13) | 1.03 |
| 384 | 12 | inverse on the record | 9.98 s | 1.77 s | 11.74 s (11.56 to 12.93) | 1.06 |
| 384 | 12 | forward on the record | 9.63 s | 1.51 s | 11.11 s (10.79 to 11.58) | 1.00 |
| 512 | 12 | of the program | 25.04 s | 4.65 s | 29.73 s (29.41 to 29.91) | 1.00 |
| 512 | 12 | both on the record | 27.69 s | 3.05 s | 30.68 s (30.44 to 30.75) | 1.03 |
| 512 | 12 | both on the record, input overwritten | 27.67 s | 3.03 s | 30.70 s (30.49 to 30.80) | 1.03 |
| 512 | 12 | inverse on the record | 27.25 s | 3.76 s | 31.01 s (30.98 to 31.19) | 1.04 |
| 512 | 12 | forward on the record | 25.36 s | 3.80 s | 29.28 s (29.00 to 29.63) | 0.98 |

On one thread the form with both transforms on the record takes 0.94 of the time of the form of the program on each grid, and a form with one of them on the record 0.97. The passes fall from 0.039 to 0.027 s on 256 points, from 0.079 to 0.052 s on 384 and from 0.132 to 0.084 s on 512, and the transforms are 3 percent shorter as well.

At 12 threads the passes fall by as much, from 0.63 to 0.43 s, from 1.95 to 1.40 s and from 4.65 to 3.05 s, and the transforms take 3.92 s compared with 3.77 s, 9.97 s compared with 9.11 s and 27.69 s compared with 25.04 s. The sum is 0.99, 1.03 and 1.03 of that of the form of the program, whose five rounds range over 3, 6 and 2 percent. The longer transform is the inverse that writes the plane of the record: with the forward transform in place it takes the transforms to 9.98 s on 384 points and to 27.25 s on 512. With the forward transform alone on the record the sum is 0.98, 1.00 and 0.98. A forward plan that may overwrite the plane changes nothing.

The transforms of a plane take more thread time at 12 threads than at one, 0.98 ms compared with 0.86 ms for the three transforms of a plane of 256 points in the form of the program, 2.37 ms compared with 2.03 ms on 384 and 6.52 ms compared with 3.85 ms on 512. It is in this state, with every core at work on planes of 1 to 4 MB, that the inverse transform into the record takes longer than the inverse transform in the buffer and the pass after it. Which stage of the plan takes the time was not separated.

The planner of FFTW times its candidates, and a second measurement of the same plans can choose another. The same runs were made earlier on the same day with a load average of 3.8. Their plans were those of the table on 384 points and others on 256 and 512, and the form with both transforms on the record took 0.94 of the time of the form of the program on each grid at one thread, and 0.99, 1.02 and 1.08 of it at 12 threads. A plan measured while the other cores are at work was not tried.

#### The five forms on 128 cores

*Measured 2026-12-09 on the node of the table of the loops on fewer threads ([](#perf-field-loop-threads)), with its compiler and FFTW. `tests/perf/solve_form_table.sh` and the probe at commit `ae727b8`, with 1024 planes at 16, 32, 64 and 128 threads: 8 timed steps of each form in each of three rounds, with the order of the forms reversed in the second round. Each thread is bound to a core and the threads are spread, which puts one, two, four and eight threads on the cores of every third-level cache. Every thread is at work, since the probe makes no trial. The script was run twice, so that the plans were measured twice: those of 384 points were the same in the two runs, and those of 256 and of 512 points were not. `fftw_alignment_of` gives 0 for every plane and for a buffer, as on the M3 Max, and the sum of $|E|^2$ agrees among the forms within two parts in $10^{15}$. The times are summed over the threads, and each cell is the median of three rounds. These conditions are those of both tables of this subsection.*

| points | threads | plans | transforms, program | passes and source, program | transforms, both on the record | passes and source, both on the record | sum against the program |
|---|---|---|---|---|---|---|---|
| 256 | 16 | first | 5.91 s | 2.55 s | 6.95 s | 1.37 s | 0.98 |
| 256 | 16 | second | 5.98 s | 2.56 s | 6.96 s | 1.38 s | 0.98 |
| 256 | 32 | first | 6.59 s | 2.93 s | 7.72 s | 1.54 s | 0.97 |
| 256 | 32 | second | 6.52 s | 2.92 s | 7.77 s | 1.55 s | 0.99 |
| 256 | 64 | first | 6.72 s | 3.50 s | 8.26 s | 1.54 s | 0.95 |
| 256 | 64 | second | 6.65 s | 3.18 s | 8.19 s | 1.54 s | 0.99 |
| 256 | 128 | first | 8.70 s | 5.36 s | 14.31 s | 2.49 s | 1.20 |
| 256 | 128 | second | 8.67 s | 5.40 s | 14.13 s | 2.44 s | 1.18 |
| 384 | 16 | first | 16.38 s | 6.02 s | 17.17 s | 3.18 s | 0.91 |
| 384 | 16 | second | 16.03 s | 5.88 s | 17.14 s | 3.06 s | 0.92 |
| 384 | 32 | first | 17.72 s | 6.53 s | 18.59 s | 3.37 s | 0.91 |
| 384 | 32 | second | 17.75 s | 6.48 s | 18.56 s | 3.41 s | 0.91 |
| 384 | 64 | first | 18.74 s | 7.77 s | 23.41 s | 4.17 s | 1.04 |
| 384 | 64 | second | 18.81 s | 7.78 s | 23.57 s | 4.15 s | 1.04 |
| 384 | 128 | first | 44.95 s | 23.62 s | 65.99 s | 20.50 s | 1.26 |
| 384 | 128 | second | 44.68 s | 24.03 s | 66.05 s | 20.52 s | 1.26 |
| 512 | 16 | first | 28.78 s | 9.96 s | 30.49 s | 5.03 s | 0.92 |
| 512 | 16 | second | 29.13 s | 9.91 s | 30.80 s | 5.02 s | 0.92 |
| 512 | 32 | first | 32.24 s | 11.61 s | 36.63 s | 6.65 s | 0.99 |
| 512 | 32 | second | 32.90 s | 11.39 s | 35.83 s | 6.06 s | 0.95 |
| 512 | 64 | first | 48.44 s | 31.19 s | 69.40 s | 16.50 s | 1.08 |
| 512 | 64 | second | 44.34 s | 29.59 s | 67.19 s | 19.43 s | 1.17 |
| 512 | 128 | first | 131.7 s | 123.3 s | 172.9 s | 59.66 s | 0.91 |
| 512 | 128 | second | 116.0 s | 111.6 s | 159.4 s | 54.77 s | 0.94 |

The next table gives the ratio of the sum of each form to that of the form of the program, for the first and for the second measurement of the plans, and the range of the three rounds of the form of the program in each.

| points | threads | both on the record | both on the record, input overwritten | inverse on the record | forward on the record | range of the rounds of the form of the program |
|---|---|---|---|---|---|---|
| 256 | 16 | 0.98 and 0.98 | 0.98 and 0.96 | 0.98 and 0.97 | 1.00 and 1.00 | 0.4 and 0.4 percent |
| 256 | 32 | 0.97 and 0.99 | 1.01 and 0.95 | 0.95 and 0.96 | 0.99 and 1.00 | 1.0 and 1.0 percent |
| 256 | 64 | 0.95 and 0.99 | 0.99 and 0.98 | 0.95 and 0.99 | 0.95 and 1.00 | 4.6 and 3.4 percent |
| 256 | 128 | 1.20 and 1.18 | 1.20 and 1.19 | 1.17 and 1.14 | 0.99 and 0.99 | 2.3 and 0.6 percent |
| 384 | 16 | 0.91 and 0.92 | 0.90 and 0.92 | 0.90 and 0.91 | 0.98 and 1.00 | 5.5 and 0.7 percent |
| 384 | 32 | 0.91 and 0.91 | 0.91 and 0.90 | 0.90 and 0.90 | 1.00 and 1.00 | 0.1 and 0.1 percent |
| 384 | 64 | 1.04 and 1.04 | 1.04 and 1.04 | 1.05 and 1.05 | 1.02 and 1.02 | 1.9 and 0.9 percent |
| 384 | 128 | 1.26 and 1.26 | 1.27 and 1.26 | 1.30 and 1.30 | 1.00 and 1.01 | 0.8 and 0.2 percent |
| 512 | 16 | 0.92 and 0.92 | 0.94 and 0.92 | 0.91 and 0.92 | 1.00 and 1.00 | 0.6 and 0.6 percent |
| 512 | 32 | 0.99 and 0.95 | 0.98 and 0.95 | 0.99 and 0.95 | 1.00 and 1.00 | 0.4 and 0.8 percent |
| 512 | 64 | 1.08 and 1.17 | 1.09 and 1.18 | 1.13 and 1.18 | 0.96 and 1.03 | 9.2 and 3.9 percent |
| 512 | 128 | 0.91 and 0.94 | 0.88 and 0.94 | 0.97 and 0.99 | 0.93 and 0.96 | 0.8 and 1.6 percent |

With one or two threads on the cores of a third-level cache, at 16 and at 32 threads, the form with both transforms on the record takes 0.97 to 0.99 of the thread time of the form of the program on 256 points, 0.91 to 0.92 of it on 384 and 0.92 to 0.99 on 512. With four threads on a cache it takes 0.95 to 0.99 on 256 points, 1.04 on 384 and 1.08 to 1.17 on 512. With eight it takes 1.18 to 1.20 on 256 points, 1.26 on 384 and 0.91 to 0.94 on 512.

The passes take about half their time in that form, except on 384 points at 128 threads, where they take 20.5 s compared with 23.6 s. The transforms take longer in every row: by 5 to 19 percent at 16 and 32 threads, by 23 to 52 percent at 64 and by 31 to 64 percent at 128. On 512 points at 128 threads the passes of the form of the program take 112 to 123 s of 228 to 255 s, a larger part than in any other row, and the form with both transforms on the record takes 57 to 64 s less in the passes and 41 to 43 s more in the transforms.

The program does not run in the state of that row. Its trial puts 64 of 128 threads to work in the field solve on 384 and on 512 points, and 32 of 64 on 512 ([](#perf-field-loop-threads)). At those numbers of threads the form with both transforms on the record takes 1.04, 1.08 to 1.17 and 0.95 to 0.99 of the time of the form of the program. On 256 points the program keeps 128 threads at work, where that form takes 1.18 to 1.20.

The form with the forward transform alone on the record takes 0.93 to 1.03 of the time of the form of the program. It is within 2 percent of it in every row but those of 512 points at 64 and at 128 threads and one of 256 points at 64. Which stage of a plan takes the time of the inverse transform into the record was not separated on the node either.

#### The form that is kept

The program keeps its form. On neither computer does a form with a transform on the record take less thread time on every grid. The form with both transforms on the record takes less on one thread of the M3 Max and with one or two threads on a third-level cache of the node. It takes as long or longer at 12 threads of the M3 Max on 384 and 512 points, and longer with four or eight threads on a cache of the node in every row but two, those of 256 points at 64 threads and of 512 points at 128. Such a form takes the division by the number of points in the factors of the pass, and in the probe its sum of $|E|^2$ agrees with that of the form of the program within two parts in $10^{15}$, which is the size of rounding.

(perf-the-sampling-split)=
## The sampling split, averaged mode

The run of this section has 96 slices of 2048 particles on 12 threads, with the source filter at its default. A sampling profiler recorded the run for 12 s at intervals of 1 ms, which gave 60512 samples. Each sample is assigned to the routine in which the program was executing, exclusive of the routines that it calls, and the routines are grouped into the rows of the table. The column `2026-11-14` is the same measurement of the program before the field solve worked in the buffers of each thread, the column `2026-10-24` is the same measurement under the estimated plan of FFTW, and the column `2026-09-07` is the same measurement under gfortran 13.3.

*Measured 2026-11-15: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"`, kept as measured.*

| | share | 2026-11-14 | 2026-10-24 | 2026-09-07 |
|---|---|---|---|---|
| FFT transform, libfftw3 alone | 41.5% | 40.0% | | |
| FFTW's own copies and allocations (`memmove`, `madvise`) | 3.9% | | | |
| the copies of `wavefront_fft2`, into FFTW's buffer and back | 0.5% | 9.4% | | |
| FFT transform (libfftw3, `wavefront_fft2`), the sum of the three rows above | 45.9% | 49.4% | 73.9% | 68.8% |
| thread wait | 16.4% | 15.2% | 3.7% | 5.1% |
| diagnostics | 8.1% | 7.7% | 5.3% | 5.5% |
| the field solve's passes over a plane (`fel_field_solve_mod`) and the deposit | 6.6% | 5.1% | 2.8% | 4.9% |
| transverse maps (`quad_mat2_calc`, and its `cexp`) | 6.0% | 6.2% | 4.2% | 4.9% |
| longitudinal RK4 and ODE | 5.3% | 5.0% | 4.0% | 3.7% |
| libm sin and cos | 4.1% | 4.4% | 3.0% | 6.5% |
| libm, internals the sampler could not name | 3.3% | 3.6% | 2.8% | |
| allocating and freeing the source array of `fel_field_step` | 0.0% | 2.0% | | |
| everything else | 4.3% | 1.4% | 0.3% | 0.7% |

On 2026-11-14 `wavefront_fft2` copied each plane into the buffer of FFTW and back at every transform, and `fel_field_step` allocated its source array of one megabyte once for each slice at each step. In the program of 2026-11-15 the step copies a plane into the buffer once and works there ([`fel_field_solve_mod`](generated/api.md#api-fel-field-solve-mod)). The copies that remain in `wavefront_fft2`, 0.5 percent of the samples, are those of the drift of the field and of the angular diagnostics, which were not changed. The passes that replaced the copies contain the arithmetic of the solve and one copy, and take 6.6 percent of the samples with the deposit.

The samples of `memmove` and `madvise` that remain belong to FFTW. The recorded plan of a 256-point transform uses the buffered solver of FFTW, which allocates a buffer of its own at the start of each transform and frees it at the end ([`wavefront_fft2_plan_buffers`](generated/api.md#api-wavefront-fft2-plan-buffers)). A part of the samples that the row of 2026-11-14 assigned to the allocation of the source array belonged to that buffer.

The threads wait in 16.4 percent of the samples. On the day of this sample the slippage phase took the moments of the planes of the bank and wrote them in one thread, which was 10.2 percent of this walk ([](#perf-the-bank)), and eleven threads waited during that time.

At the parameters of this section the field solve is 55.5% of the walk by the phase timer, and the transform alone is 41.5% of the samples. An estimate that places the field solve near 10% of a run applies only at a number of particles per slice much larger than that of this run, since the share of the field solve decreases as that number increases ([](#perf-particles-and-grid)).

`quad_mat2_calc` is the quadrupole map of Bmad. It requires a sine and a cosine of one argument for each particle and each plane, which the compiler evaluates together through `cexp`. That call and the `exp` beneath it are most of the 6.0% of the row of the transverse maps. Since 2026-11-16 `fel_transverse_track_bmad` contains the matrix as a transcription and does not call the routine of Bmad ([`plane_mat2`](generated/api.md#api-plane-mat2), [](#perf-flash1-cell)), and this table has not been measured again. The sine and the cosine of libm are those of the phase factor of the deposit and of the ODE, which are evaluated through `fel_sincos`.

(perf-flash1-cell)=
## One FLASH1 cell compared with Genesis4

The two programs are timed on one cell of the FLASH1 example ([](generated/examples/flash1.md)): one planar segment of 165 periods and the intersection of 0.8 m with its doublet, 5.3045 m in all, in steps of one period. Both programs start from the same particles and from the same field of zero amplitude, which Genesis4 generates once: 528 slices of 12 wavelengths, 8192 particles in a slice and a uniform current of 2500 A, on a grid of 256 points. The run has no wake and no space charge, the source filter and the bank are off, and both programs write their final beam and field. Genesis4 runs with one MPI rank for each performance core and Lucifer with one thread for each core. `tests/perf/flash1_cell_table.sh` makes the six runs three times in rotation and prints the shortest wall time of each, as `/usr/bin/time` measures it, with the phases of that run of Lucifer. It also prints the wall time of every round and keeps the stats file of every round of a run of Lucifer.

*Measured 2026-12-10: Apple M3 Max, 12 performance cores, 12 threads for Lucifer and 12 ranks for Genesis4, production build of Lucifer at commit `b059a38` against Bmad 20261122-0, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11, Genesis4 4.6.16 from conda-forge with Open MPI 5.0.11. The input file of Lucifer is `tests/perf/flash1_cell/lucifer.toml`, and the script sets `run.transport_model`, `run.interlude_model`, `run.fft_plan` and `run.out_root` for each row.*

| run | wall | field solve | particle push | plan in use | wall, 2026-11-15 |
|---|---|---|---|---|---|
| Genesis4, ADI solver, 12 ranks | 19.31 s | | | | 19.43 s |
| Genesis4, FFT solver, 12 ranks | 19.32 s | | | | 19.07 s |
| Lucifer, Genesis4's models, `fft_plan = "wisdom"`, 12 threads | 20.73 s | 7.2 s | 10.0 s | wisdom | 20.40 s |
| Lucifer, Genesis4's models, `fft_plan = "estimate"`, 12 threads | 28.26 s | 14.1 s | 10.0 s | estimate | 28.07 s |
| Lucifer, its own models, `fft_plan = "wisdom"`, 12 threads | 21.20 s | 7.1 s | 10.2 s | wisdom | 22.73 s |
| Lucifer, its own models, `fft_plan = "estimate"`, 12 threads | 28.86 s | 14.2 s | 10.3 s | estimate | 30.25 s |

The table is the second of two measurements of that day. The first gave 19.32, 19.25, 20.65, 28.29, 21.32 and 28.79 s for the six rows. In the second measurement the second and the third round of every row agree within 0.10 s. Three rounds were longer. The first run of Genesis4 with the FFT solver took 20.83 s and 20.82 s in the two measurements. The first run of Lucifer in the second measurement took 21.52 s, with 0.8 s more in its field solve. In the first measurement the first two rounds of the third row took 24.13 s and 23.39 s, and their phases had not been kept.

With the transport and interlude models of Genesis4, Lucifer takes 1.07 times the wall time of Genesis4, as on 2026-11-15, and with its own models 1.10 times, where it took 1.19 times. The field solve and the push of the third row are those of 2026-11-15, which were 7.0 s and 10.0 s. The run is a window of uniform current on 12 threads. It keeps the static schedule of the loops over slices and all 12 threads at work in the loops over the planes (`timing/slice_schedule` and `timing/field_solve_loop_threads` of the stats file), so that it is made as it was before the changes of December 2026 to that schedule and to those threads ([](#perf-thread-balance), [](#perf-field-loop-threads)).

Until 2026-11-14 the two ratios were 1.50 and 1.62 under the estimated plan. The estimated plan is that of the rows with `fft_plan = "estimate"`, and it is the plan of a platform that has no recorded plan. Genesis4 plans its transform with `FFTW_MEASURE`, and the plan accounted for 3.8 s of the 9.6 s between the two programs. Under the recorded plan the passes of the field solve accounted for a further 3.9 s of the solve, which took 10.9 s on 2026-11-14 and 7.0 s on 2026-11-15. This run turns the source filter off, and in such a run a plane was copied four times and passed over twice in a step until that day and has been copied once since. With the models of Lucifer the Bmad transport model added 1.9 s to the push on 2026-11-15, when `quad_mat2_calc` was evaluated for every particle at every step. Since 2026-11-16 `fel_transverse_track_bmad` evaluates the same matrix in its own particle loop, with one paired sine and cosine for a particle in the focusing plane and a drift in the plane without focusing ([`plane_mat2`](generated/api.md#api-plane-mat2)). In the table above the push with the models of Lucifer takes 10.2 s, where it takes 10.0 s with those of Genesis4.

The wall time of the third row is divided in the table below and compared with that of Genesis4 with the FFT solver. The parts of Lucifer are entries of `timing/` of the stats file of its third round, and its wall time less `timing/run` is the time of the start and of the end of the process. The parts of Genesis4 are the times at which the lines of its log arrived, in a run of 19.22 s that was made for this division.

*Measured 2026-12-10 under the conditions of the table above.*

| part of the run | Lucifer | Genesis4 | Lucifer less Genesis4 |
|---|---|---|---|
| the start and the end of the process, outside the clock of the program | 0.05 s | 1.18 s | $-1.13$ s |
| the reads of the beam and of the field, and the setup | 1.26 s | 0.19 s | $+1.07$ s |
| the walk, which is the core simulation of Genesis4 | 18.01 s | 17.55 s | $+0.47$ s |
| the writes of the final beam and field | 1.42 s | 0.31 s | $+1.10$ s |
| wall | 20.73 s | 19.22 s | $+1.51$ s |

Three of the four parts are a fixed time for a run with this beam and do not increase with the length of the line. Genesis4 takes 1.14 s to start its 12 ranks under Open MPI before the first line of its log. Lucifer takes 2.2 s more for its files: 1.11 s to read the beam of 363 MB and to slice it, 0.06 s to read the field, 0.10 s of setup, 1.19 s to write the final beam and 0.23 s to write the final field. The beam is read and written by the HDF5 routines of Bmad ([](diagnostics.md#sec-pardump)). A sampling profile of the main thread assigns 5 percent of the read of the beam and 4 percent of its write to the HDF5 library and the kernel. Of the read, 52 percent is in the loops of `hdf5_read_bunch` of Bmad and 23 percent in the copies of the bunch that `hdf5_read_beam` makes for its patches. Of the write, 64 percent is in the loops of `hdf5_write_beam` of Bmad, which forms each of about twenty datasets from the array of particle structures in a pass of its own, and 24 percent in `fel_slice_to_bunch`, most of it in the `init_coord` that it calls for each particle.

The walk is 0.47 s longer than the core simulation of Genesis4, which is 2.7 percent of it. The walk consists of 9.99 s of push, 7.16 s of field solve, 0.61 s of statistics at the six element ends, 0.21 s of interlude and 0.04 s in its other phases. The thread time of the field solve is 68 percent transforms, 20 percent deposit of the source and 12 percent the other passes over a plane (`timing/field_solve_transform_threads` and `timing/field_solve_deposit_threads`). A sampling profile of one rank of Genesis4 over 12 s of its core simulation has 43 percent of the samples in the tracking of the particles ([`Beam::track`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Beam.cpp#L98)), 21 percent in the source of its field solver, 28 percent in FFTW and 7 percent in the loop of [`FieldSolverFFT::FFT`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L64) around the transform. In seconds, the particles take 11.4 s in Lucifer, pushed and deposited, and 11.3 s in Genesis4, tracked and deposited, which is 192 ns and 190 ns for a particle-step on a thread, for $7.1 \times 10^8$ particle-steps. The field takes 5.7 s in Lucifer and 6.1 s in Genesis4. The statistics and the interlude of Lucifer, 0.86 s with the other phases, correspond to 0.1 s in Genesis4, which writes two records in this run where Lucifer writes six.

(perf-the-sampling-split-unaveraged)=
## The sampling split, unaveraged mode

The run of this section has one slice of 16384 particles on a transverse grid of 129 points. It is made on one thread, since the slices are advanced in parallel ([](unaveraged-mode.md#sec-unaveraged)) and the run has one slice. In the table of the phases of this run the unaveraged step is 99.7% of the walk, so that the samples are those of the unaveraged step. Each of the first two columns was sampled for 20 s at intervals of 1 ms. The totals of the two columns differ because the run after the change ended within those 20 s.

*Measured 2026-09-02 for the first two columns under gfortran 13.3, and 2026-10-24 for the third under gfortran 15.3, Apple M3 Max, production build, one thread, kept as measured.*

| | before the hoist | after | 2026-10-24 |
|---|---|---|---|
| libm transcendentals | 52.1% | 15.3% | 18.7% |
| [substep](glossary.md#gl-substep) RK4 (`unavg_push_all`, `unavg_ode`) | 17.6% | 35.3% | 32.7% |
| undulator field, this code's own arithmetic | 8.9% | 27.7% | 15.0% |
| FFT transform and `fel_field_diffract` | 13.0% | 17.8% | 21.9% |
| ramp envelope (`fel_und_envelope`) | 4.8% | 0.0% | 0.0% |
| deposit, this code's own arithmetic | 1.2% | 1.9% | 2.1% |
| everything else | 2.4% | 1.8% | 9.6% |
| total samples | 13302 | 7964 | 8085 |

The third column is the same input file, `tests/perf/unavg_sample.toml`, under gfortran 15.3 on 2026-10-24. The program of that day contained the change of the loop order of 2026-09-02 ([](#perf-the-hoist-measured)) as well as the hoist. The row `everything else` of the third column contains 7.7 points that the sampler attributes to the body of the parallel region of the step, `fel_unavg_step`, where the newer compiler inlines what the older compiler called, and the row of the undulator field is lower by the same amount. The walk took 12.2 s, where it took 21.94 s on 2026-09-01.

Before the change of 2026-09-02 half of the samples of this mode were in libm, and none of them were reached through `fel_sincos`. `fel_unavg_bfield` evaluated `cos(und%ku * s)` and `sin(und%ku * s)` as two separate intrinsics and `fel_und_envelope` evaluated two more, all four for each particle at each stage of the Runge-Kutta method. The argument depends only on the position of the substep and is therefore the same for every particle of the loop. Since the change the four factors that depend on $s$ are evaluated once for each stage of a push and are passed to the routine as arguments ([`fel_unavg_bfield`](generated/api.md#api-fel-unavg-bfield)). This page calls that change the hoist.

The shares of the table do not show how much time the hoist removed, because the total changed as well. The number of samples in libm fell from 6936 to 1221, a reduction of 82%, and the wall time of the step fell by the amounts of the tables of [](#perf-the-hoist-measured).

The row `libm transcendentals` of the column before the hoist contains every transcendental function of libm that the run entered, among them `exp`, `cexp` and the routine of the argument reduction that they share. The sine and the cosine themselves were 13.9% of the run. The hoist removed most of the samples of the row in either case, because the functions of the envelope were also evaluated for each particle.

The time of the unaveraged mode under the spectral propagator was measured on 2026-11-05, on 12 threads, on the line of both methods of [](#perf-device-unaveraged-spectral), with 200 slices of one wavelength at grid 64 and 512 particles in a slice. The walk of the line with the unaveraged segment takes 2.0 s under the slice propagator and 2.8 s under the spectral propagator, and the walk of the line of the same layout with every segment averaged takes 0.8 s and 1.5 s. The passes along $\tau$ are made once in a record step in both modes, since the remainder of the kernel and the ramp are applied once in a record step of the unaveraged mode ([](spectral-field.md#spectral-unaveraged)), and the estimate of the run time counts them in that way ([`fel_cost_count`](generated/api.md#api-fel-cost-count)). The form in which the passes are made at every substep took 6.4 s on the same line and was not adopted.

(perf-the-hoist-measured)=
## The hoist, measured

Two changes of 2026-09-02 to the unaveraged push were timed on the computer and the build of the preceding section, on one thread. Each entry of the two tables is the median of five runs at 2048 particles per slice and of three runs at 16384. The first change is the hoist ([](#perf-the-sampling-split-unaveraged)). It leaves every result identical in every bit, and this was checked: the diagnostics file and the [ledger](glossary.md#gl-ledger) file of the unaveraged example were identical in every byte before and after the change, on 1 and on 8 threads.

*Measured 2026-09-02: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| configuration | before | after | change |
|---|---|---|---|
| 2048 particles per slice | 5.293 s | 4.507 s | -14.8% |
| 16384 particles per slice | 21.842 s | 15.806 s | -27.6% |

The reduction increases with the number of particles. The hoist removes a time that is proportional to the number of particles, and the transform of each substep takes a time that does not depend on that number.

The second change is the order of the loops of the push. Before it, the Runge-Kutta steps of the substep and the arithmetic of the undulator field were 63% of the samples of the mode, with the four stages inside each particle of a `do ip` loop. Since the change the push is ordered by stage: for each stage one loop over the particles of the slice fills the arrays of that stage, and a last loop forms the Runge-Kutta combination (`unavg_push_all` of `src/fel_unaveraged_mod.f90`). For each particle the operations, the values and their order are unchanged, so that the results are identical in every byte, which was checked as for the hoist.

*Measured 2026-09-02: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| configuration | before | after | change |
|---|---|---|---|
| 2048 particles per slice | 4.577 s | 4.217 s | -7.9% |
| 16384 particles per slice | 16.073 s | 13.189 s | -17.9% |

The reduction is attributed to the locality of the accesses to memory and to the time of the calls, and *not* to vectorization. The loops over the particles of a stage are not vectorized, because each iteration calls `unavg_ode`. A form in which the field was written into the loop of the stage was tried on that day and failed the check of identity: the compiler contracts the arithmetic of that form differently from the arithmetic of the called form, and the results differ in the last bits. The call was therefore kept.

After the change of the loop order the samples of the mode are divided as follows: 37.5% in the Runge-Kutta steps of the substep, 21.4% in the transform, 18.8% in the arithmetic of the undulator field, 18.7% in the transcendental functions of the deposit and 2.2% in the weights of the deposit.

(perf-the-sincos-ceiling)=
## An inline sine and cosine in place of the call of libm

The probe of this section is an inline pair of a sine and a cosine with no call of libm, which uses the Cody-Waite reduction and the kernel polynomials of fdlibm. It was placed in `fel_sincos.c` for the measurement and was removed afterwards. A first build of the probe recorded the range of the argument at that call: $[-159.8, 19.0]$ in the averaged run of 96 slices and $[-127.4, 17.1]$ in the unaveraged example. Both ranges lie well inside the range in which a Cody-Waite reduction of two terms is valid. The run with the probe reproduces the exit power, the pulse energy and the bunching of the reference run to every printed digit, so that the difference of the two times is that of the call.

*Measured 2026-09-02: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| case | reference | probe | change |
|---|---|---|---|
| 96 slices, 2048 particles, 12 threads | 23.917 s | 23.158 s | -3.2% |
| 96 slices, 8192 particles, 12 threads | 41.375 s | 38.197 s | -7.7% |
| unaveraged, 16384 particles, serial | 21.937 s | 21.848 s | -0.4% |

The rows of the averaged mode give 3.2% of a run at 2048 particles per slice as a lower bound on the time of the call of libm, where the sampler attributes 8.5% of the samples to the sine and the cosine. The inline polynomial takes a shorter time than the call, and that time does not vanish. The row of the unaveraged mode changes by 0.4%, since that mode did not call `fel_sincos`. Its transcendental functions were the intrinsics of the undulator field and of the envelope of the ramp, which the hoist removed ([](#perf-the-hoist-measured)).

Neither build of the probe is a candidate for the program. `tests/scripts/sincos_audit.c` compares the inline pair with libm over ranges of the argument, and its result excludes the pair:

*Measured 2026-09-02: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| range | worst error | arguments differing |
|---|---|---|
| the measured range, $[-159.8, 19.0]$ | 6 ulp | 34% |
| $\lvert \theta \rvert < 10^4$ | 6 ulp | 34% |
| $\lvert \theta \rvert < 10^5$ | 10 ulp | 34% |
| $\lvert \theta \rvert < 10^6$ | 24 ulp | 34% |
| $\lvert \theta \rvert < 10^8$ | 2681 ulp | 34% |

The routine that the inline pair would replace was accepted with a difference of one ulp on $2 \times 10^{-6}$ of the arguments, which was 73 differences in a sweep of 44M points ([](validation.md#val-particle-path)). The inline pair differs by six ulp on a third of the arguments, which is five orders of magnitude more arguments and six times the error, so that the replacement would *not* be a change at the level of 1 ulp. The error is that of the reduction of two terms and not that of the kernels. A reduction that is accurate to one ulp requires more arithmetic than the reduction of two terms, and the gain that was measured with the reduction of two terms is 3.2%. The range of the argument is also not a constant of the program. The phase $\theta$ contains the common phase that accumulates along the line, so that the arguments of a longer line extend toward the ranges of the table in which the error is larger, and no test of the program would detect the larger error.

A vector form of the pair, in which one reduction serves a whole vector, requires a loop that the compiler vectorizes. The averaged path has no such loop over the particles ([](#perf-the-vectorization-audit)).

(perf-the-vectorization-audit)=
## The vectorization audit

The audit was made with gfortran 15.3.0 from conda-forge at the flags of the production build, which were read from the file `flags.make` of that build: `-O2`, with `-O3` for the file of `fel_track_mod`. At `-O2` gfortran applies its vectorizer with `-fvect-cost-model=very-cheap`. No `-march` is set, so that the program runs on any arm64 processor. The file `src/fel_field_solve_mod.f90`, which was added on 2026-11-15, is also compiled at `-O3`, with `-ffp-contract=off` ([`fel_field_solve_mod`](generated/api.md#api-fel-field-solve-mod)), and is not among the files of the audit.

*Measured 2026-10-24: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, the toolchain the recorded digits belong to, kept as measured.*

| file | vectorized | not vectorized |
|---|---|---|
| `fel_track_mod.f90` | 47 | 251 |
| `fel_unaveraged_mod.f90` | 12 | 77 |
| `fel_collective_mod.f90` | 1 | 49 |

None of the loops over the particles in which a run spends most of its time is among the vectorized loops. The compiler rejects each of them with the same reason, `unsupported control flow in loop`. The report of the audit gives the line of each loop, which changes with every edit of the file, so that the table names each loop by its routine:

*Measured 2026-10-24: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, the toolchain the recorded digits belong to, kept as measured.*

| loop | routine | what blocks it |
|---|---|---|
| the particle loop | `fel_transverse_track` | `fel_apply_focus`, called per particle, branches inside |
| the particle loop | `fel_transverse_track_bmad` | `rot_xy` and `octupole_kick`, called per particle under a condition, with `quad_mat2_calc` until 2026-11-16 and `plane_mat2`, which calls `fel_sincos`, since |
| the particle loop | `fel_advance` | `faw`, `fel_grid_weights_pre` and `fel_runge_kutta`, called per particle, the last of which calls `fel_sincos` |
| the particle loop of the multi-harmonic twin | `fel_advance` | the same |
| the deposit's particle loop | `fel_field_step` | `if (.not. on_grid) cycle`, and the report also names `statement clobbers memory: fel_grid_weights` |

The reasons that the compiler gives most often are `vectorization is not profitable` (112 in `fel_track_mod`), `complicated access pattern` (33) and `unsupported control flow in loop` (31). The first is given mostly for short loops of fixed length over the 6-vector. The third is the reason that is given for the loops of the table.

The five loops have one form. A loop over the particles calls a routine that the compiler does not inline, the routine contains a branch, and the compiler does not vectorize a loop that contains that branch. In the deposit the guard `on_grid` is a mask that is written as a `cycle`.

The source as it stood on 2026-12-11 shows, for three of the five loops, why the loop has the form that the compiler rejects.

The guard of the deposit is a `cycle` because `fel_grid_weights` assigns the indices `ix` and `iy` only for a particle inside the grid. A body executed under a mask would therefore index `crsource` with undefined subscripts for a particle outside the grid, and a masked form of the loop requires indices that are defined for every particle.

`fel_apply_focus` is called from `fel_transverse_track`, which is executed only under `run.transport_model = "genesis"`, and from `interlude_transverse_half` of the transcribed interlude, which is executed only under `run.interlude_model = "genesis"`. The default of both keys is `"bmad"`, and no example sets either key to `"genesis"`. The runs that do are the comparisons with Genesis4: the [tiers](glossary.md#gl-tier) and the checks of the validation suite that select the models of Genesis4, and the rows of [](#perf-flash1-cell) that are run with them. `faw` is called in every run of the averaged mode and has one branch, on `und%sin_t`, which is a property of the element and has the same value for every particle of the loop.

The loops of `fel_advance` call `faw`, `fel_grid_weights_pre` and `fel_runge_kutta` for each particle, and `fel_runge_kutta` calls `fel_sincos` through `fel_ode` at each of its four stages. `fel_sincos` is a C function that calls the paired sine and cosine of libm (`src/fel_sincos.c`). gfortran vectorizes a loop that contains a call where the called routine is inlined or has a vector form. `fel_sincos` is compiled separately from C, and its interface declares no vector form (`declare simd`), so that the directive `!$omp simd` does not vectorize these loops.

(perf-fp32-twin)=
## The single-precision twin, measured

`run.fp32_check` steps a single-precision twin of the advance beside the [FP64](glossary.md#gl-fp32) path and records the divergence of each quantity. The twin of the averaged advance is described under [`run.fp32_check`](input-reference.md#param-global-fp32-check) and in the header of the module [`fel_fp32_mod`](generated/api.md#api-fel-fp32-mod), and that of the unaveraged advance in the header of `unavg_twin_slice` of [`fel_unaveraged_mod`](generated/api.md#api-fel-unaveraged-mod). [](validation.md#val-fp32-lockstep) and [](validation.md#val-unaveraged-fp32) state their checks, and the levels are on the page of levels ([](generated/validation-measured.md#val-levels-fp32-lockstep), [](generated/validation-measured.md#val-levels-unaveraged-twin)). Two measurements of the twin are recorded here and on no other page: the values of its residual guard on slices of few [beamlets](glossary.md#gl-beamlet), and the walk of a run with the unaveraged twin. The default of the key is off, and no example sets it.

The guard is the smallest median, over the slices, of the increment of the phase residual in one step, in units of the spacing of the single-precision residual (`fel_fp32_step_close`). The median of a slice is taken over its particles, and a run is refused where the guard is below 32. The guard is evaluated on the slices of 256 particles or more, which is 32 beamlets of the default size, and on every slice when no slice has that many. The copies of a beamlet have the same energy, so that a slice to which the load gave few beamlets has few samples of the increment ([](shot-noise.md#shot-fewer)).

*Measured 2026-11-10 on the FLASH1 example, 330 steps, under `run.fp32_check = "lockstep"`, with a probe of each slice that was removed after the measurement. Kept as measured, without its build.*

The median of a slice of one beamlet was below the floor of 32 on 0.35 percent of its steps, with a smallest value of 13.5, where its median over the run was 1.6e4. The median of every slice of two beamlets or more was 2.4e3 or more at every step, so that any count from 2 to 128 beamlets gives the same guard on that run. The count of 32 follows from the binomial distribution. Where a tenth of the samples of a slice lie below the floor, the median of 32 samples lies below it with a probability of $1.2 \times 10^{-8}$ for each slice and step, and the median of 16 samples with a probability of $6 \times 10^{-5}$. For increments distributed uniformly from zero, a tenth of the samples lie below the floor when the median is five times the floor.

*Measured 2026-09-10: Apple M3 Max, gfortran 13.3 and the clang of 2025-06, one slice. Kept as measured, without its build.*

On the Benchmark1-SASE segment, with one slice of 2048 macroparticles on a grid of 128 points, the walk took 6.1 s under `run.fp32_check = "lockstep"` and 3.5 s without the twin, a ratio of 1.75. The unaveraged twin repeats the advance in single precision at every substep of a record step, sixty on that segment, and advances a field record of its own through a single-precision transform pair at each ([](validation.md#val-unaveraged-fp32)). The loop of the mode over slices is the parallel one and the window has one slice, so that the two times are those of one thread.

(perf-estimate)=
## The estimate compared with the measured walk

The header of a run states an estimate of the time of the walk, and the closing block states the measured time of the walk with its ratio to the estimate ([](printout.md)). The rates of the estimate are fitted to the tables of the phase profile ([](#perf-the-phase-profile)) and of the particles and the grid ([](#perf-particles-and-grid)), which were measured on the computer of this page, and they hold for that computer (the header of [`fel_cost_mod`](generated/api.md#api-fel-cost-mod)). This section compares the estimate with the measured walk of the eleven tiers of the validation suite and of four examples. Each run was made alone and *not* beside the other jobs of the keystone, since the time of a run on a computer that executes five jobs at once depends on the load of the computer.

*Measured 2026-11-15: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"`, kept as measured.*

| run | filter | measured | estimate | estimate/measured |
|---|---|---|---|---|
| tier1 | off | 0.242 s | 0.259 s | 1.07 |
| tier1_unavg | off | 8.85 s | 15.5 s | 1.76 |
| tier2_bmad | off | 3.09 s | 3.11 s | 1.01 |
| tier2_genesis | off | 3.06 s | 3.11 s | 1.02 |
| td1 | off | 0.45 s | 0.531 s | 1.18 |
| td2_bmad | off | 5.79 s | 6.37 s | 1.10 |
| td2_genesis | off | 5.77 s | 6.37 s | 1.10 |
| tdsase | off | 5.67 s | 6.37 s | 1.12 |
| tdsc | off | 0.507 s | 0.531 s | 1.05 |
| tdwk | off | 0.452 s | 0.531 s | 1.17 |
| weight_split | off | 0.423 s | 0.414 s | 0.98 |
| `sase` | on | 20.8 s | 19.1 s | 0.92 |
| `steady_state` | on | 3.9 s | 3.11 s | 0.80 |
| `taper` | on | 3.92 s | 3.11 s | 0.79 |
| `flash1` | on | 13.9 s | 10.2 s | 0.73 |

Every ratio of the table lies within a factor of two of unity. The table is the output of `tests/scripts/estimate_vs_clock.py` for the fifteen runs ([](#perf-reproducing)). The rates were fitted with the source filter on. By the measurement of 2026-09-07 the rate of the transform that is fitted with the filter on is higher by 58 percent than the rate without the filter, and the rates of the push and of the deposit are unchanged. The time of a run outside the walk, in which the input is read, the beam and the field are generated and the final files are written, is 1 percent of the walk in these runs. The estimate is of the walk alone.

The two groups of rows differ in the column of the filter. The four examples run with the filter on, which is the default, and their ratios lie between 0.73 and 0.92. Every tier is run with the filter off, as are the runs of Genesis4 with which the tiers are compared ([](generated/validation-measured.md#val-levels-tiers)). The field solve of a tier therefore makes two transforms in a step where the solve with the filter makes three ([](source-filter.md#sec-source-filter)), while the rate that the estimate applies to it is that of the solve with the filter. The ratios of the tiers other than `tier1_unavg` consequently lie between 0.98 and 1.18. This excess follows from the setting of the filter and *not* from the computer. On 2026-10-24, with the plan that FFTW estimates and with the rates fitted under that plan, the ratios of the same fifteen runs lay between 0.87 and 1.94.

The ratio of `tier1_unavg` is the largest, 1.76, for a further reason. An unaveraged segment integrates the motion and deposits the source at every substep, of which there are twenty in an undulator period ([`run.unaveraged_steps_per_period`](input-reference.md#param-global-unaveraged-steps-per-period)). The estimate counts each substep as a step (`fel_cost_count`), and the rates by which the count is multiplied are those fitted to runs of the averaged model. The ratios of `steady_state` and of `taper` are 0.80 and 0.79. Each is a run of one slice of 8192 particles over the whole line, in which the push takes a third of the walk. The rate of the push in the estimate is a single constant, fitted over runs of 512, 2048 and 8192 particles in a slice. The ratio of `flash1` is the smallest, 0.73.

(perf-frames)=
## The frame series, measured

This section records the size of a frame of the series that [`run.dump_at_comb`](input-reference.md#param-global-dump-at-comb) writes, the time in which a field frame is read, and the time in which the frames of a run are written, on the computer of the tables above. The input file of the first two tables is that of the `sase` example, with 96 slices of 2048 macroparticles on a transverse grid of 255 points and one frame every 20 m.

*Measured 2026-09-09: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| | size | per unit |
|---|---|---|
| field frame, 96 x 255 x 255 complex128 | 95.3 MB | 1.02 kB per grid point |
| beam frame, 196608 macroparticles | 12.8 MB | 68.2 B per macroparticle |

The 68 bytes of a macroparticle in the beam frame are the records that hold a value for each particle: the two transverse positions, the three components of the momentum, the total momentum relative to that of the reference, the time within the slice, the time offset that places the slice of the particle in the bunch, and the identifier of the particle ([](generated/layouts.md), [](reading-output.md)). The first eight are numbers of double precision and the identifier is an integer of four bytes. In this run the weight was the same for every macroparticle and the longitudinal position was zero, so that both were written as constant records, which occupy no bytes for each particle. The field frame is seven times as large as the beam frame.

The second table gives the size of the field frame, and the time in which it is read, where the frame is compressed and where it is stored in single precision. The compressed field is written in chunks of one slice with the shuffle filter of HDF5.

*Measured 2026-09-09: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| | size | ratio | read |
|---|---|---|---|
| stored, uncompressed | 95.3 MB | | 0.009 s |
| gzip level 1 | 73.2 MB | 1.30x | 0.135 s |
| gzip level 4 | 72.6 MB | 1.31x | 0.139 s |
| float32 | 47.6 MB | 2.00x | |

The field of an FEL at saturation is *not* sparse. The emission of the point-like [beamlets](glossary.md#gl-beamlet) at wide angles occupies the whole grid, and the mantissa of a double-precision number of such a field is nearly random. Compression by gzip therefore reduces the size by a factor of 1.3 and lengthens the read by a factor of about sixteen. A field that is stored in single precision occupies exactly half the bytes and has a relative error of 5.9e-8. The program uses neither form: a field frame is written in double precision and without compression.

The third table gives the time of the frames in a run on the device. The input file is one undulator segment, with 15 slices of 4096 macroparticles on a transverse grid of 256 points on the Metal backend, a [comb](glossary.md#gl-comb) of 0.1 m and 31 records.

*Measured 2026-09-09: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| | frames off | frames on |
|---|---|---|
| walk | 0.134 s | 0.582 s |
| dumps | 0.000 s | 0.402 s, 69.1% |
| stats and diag | 0.027 s | 0.025 s |
| device step | 0.001 s | 0.002 s |

The state of the device is read back to the host at every position of the comb, whether a frame is written there or not ([`run.device`](input-reference.md#param-global-device)). The readback takes about 0.10 s in both runs and is the part of the walk for which the rows of the table do not account. With the frames on, the readback is a sixth of the walk and the writing of the files is two thirds of it. The number of slices of a frame is set by `run.dump_slice_first` and `run.dump_slice_last`, and the number of records by [`run.comb_ds_save`](input-reference.md#param-global-comb-ds-save). The time of a frame of a range of slices is recorded in the next section.

(perf-frames-slab)=
### The time of a frame of a range of slices

Until 2026-10-30 the field frame of a range of slices was cut from a copy of the whole window, as was every field frame within an unaveraged segment. `fel_dump_frame` copied the window and propagated every slice back by half a substep through `fel_field_diffract_by` on one thread. The copy was then rotated into the order of time, and the range was cut last. For a window of 4212 slices on a transverse grid of 128 points, 1.1 GB were copied and rotated and 4212 transform pairs were made on one thread, while the other eleven threads waited, for a frame of 12 slices. Since that day the frame is a copy of the slices that it writes and of no others, each slice is taken from its record through `fel_field_index`, and the slices are propagated in parallel (the header of `fel_dump_frame` of [`fel_io_mod`](generated/api.md#api-fel-io-mod)). The frame of the whole window within an unaveraged segment is written in the same way. The frames of the two programs are identical in every dataset for a range of 12 slices, for a range of 61 slices that crosses the [rotation seam](glossary.md#gl-rotation-seam) of the record, and for the whole window. The final files of the beam and of the field and the statistics file are identical as well.

The input file is `tests/perf/flash1_frames.toml`. It describes FLASH1 with one wavelength in a slice, 4212 slices of 4096 macroparticles on a transverse grid of 128 points and the undulators under the unaveraged model with 20 substeps in a period, on the Metal backend. With `comb_ds_save = 0.00546` a frame of 12 slices is written at every FEL step. The run of the table has `run.track_end = "UND##1"`, which is the first segment, and writes 826 frames.

*Measured 2026-10-30: Apple M3 Max, production build, gfortran 15.3 and clang 21.1 from conda-forge, the toolchain the recorded digits belong to, kept as measured.*

| phase | whole-window copy and carry | [slab](glossary.md#gl-slab) alone |
|---|---|---|
| unaveraged step | 173.1 s | 139.7 s |
| stats and diag | 77.3 s | 90.4 s |
| dumps, 826 frames | 1869.5 s, 87.4% | 11.2 s, 4.3% |
| unaccounted | 19.7 s | 18.6 s |
| walk | 2140.0 s | 260.2 s |
| estimate | 235.4 s | 235.4 s |

A frame took 2.26 s before the change and takes 0.014 s after it, so that the 826 frames, which are 5.7 GB, are written at 170 times the rate, in a walk of 260 s where the walk took 2140 s. The times of two other phases differ between the two runs, although the change did not alter their code. The statistics take 90 s after the change where they took 77 s, and the unaveraged step takes 140 s where it took 173 s. It is not known why these two times differ. The walk without the frames is 270 s before the change and 249 s after it, where the estimate of the header is 235 s.

On the whole line, with 5185 frames, the walk took 13115.5 s on 2026-10-30 before the change, of which 11282.1 s were the frames, where the estimate of the header was 1412.4 s. After the change the walk takes 1607.3 s, of which 58.4 s, or 3.6 percent, are the frames. The walk without the frames was 1833 s and is 1549 s, which is 1.10 of the estimate. A frame of the whole of the same window, with 1.1 GB of field and 1.2 GB of beam, takes 4.8 s after the change where it took 8.4 s before it, in a run of 10 frames at `comb_ds_save = 0.5`. One copy in the order of time is made in place of a copy and a rotation, and the slices are propagated on twelve threads. The remaining time is that of the writing of the file.

At the entrance and at the exit of an unaveraged segment, `unavg_field_to_midpoint` propagates every record of the window by half a substep through the same routine, likewise in parallel. The line has 74 such propagations and 5185 frames.

`fel_field_diffract_by` forms the table of its phase factor exp(K2 dz) anew for every slice. The table of 128 by 128 points takes 0.13 ms and the transform pair takes 0.23 ms, so that the table is about a third of the propagation of a slice. A form of the loop that computes the table once was built and measured, and it was *not* adopted. In every form in which the routine received the table from its caller, the compiler at `-O3` translated the multiplication of the record by the table with other rounding, and it issued fused complex multiplications where the earlier build had separate instructions. On a grid of 255 points the level of `tier1_unavg` on the production build changed from 6.984652e-02 to 6.984636e-02, together with three further rows of the unaveraged model, while a grid of 128 points gave identical files. The debug build reproduced every digit. The routine was therefore left unchanged, and the recorded digits did not move.

(perf-interlude-steps)=
## The pieces of an interlude, measured

[`run.interlude_ds_step`](input-reference.md#param-global-interlude-ds-step) divides an element between two [FEL segments](glossary.md#gl-fel-segment) into pieces, so that rows of the statistics and frames are written along it ([](validation.md#val-interlude-steps)). In each piece the beam of every slice is tracked and the field of every slice is propagated ([](between-segments.md#sec-seam)). This section records the time of a run as a function of the number of pieces. The line is three undulators of 0.6 m with two pipes of 0.6 m between them. The window has 32 slices of 512 macroparticles on a transverse grid of 128 points, with `comb_ds_save = 0.02`, on 12 threads with a production build, and each time is the smallest of three runs.

*Measured 2026-09-10: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| `interlude_ds_step` | pieces an element | walk | rows |
|---|---|---|---|
| 0, the default | 1 | 0.285 s | 2016 |
| 0.06 | 10 | 0.325 s | 2592 |
| 0.02 | 30 | 0.427 s | 3680 |

The second table gives the times of the phases in the first and in the last run of the first table.

*Measured 2026-09-10: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| phase | whole | cut at 0.02 |
|---|---|---|
| field drift | 0.004 s over 2 regions | 0.101 s over 60 |
| seam interlude | 0.001 s over 2 | 0.020 s over 60 |
| stats and diag | 0.035 s | 0.055 s |
| the FEL step | 0.240 s | 0.244 s |

The time of the FEL step is the same in the two runs to 0.004 s, as it must be, since the pieces lie outside the FEL elements. The propagation of the field through the interludes is 1.3% of the walk where the elements are whole and 24% where each is divided into thirty pieces. It makes one transform pair for each slice in each piece, where the tracking of the beam in a piece is that of one bunch for each slice. The additional time of a run with pieces is therefore determined by the number of slices of the window and by the number of pieces in an element, and the larger part of it is the diffraction of the field and *not* the transport of the beam. The increase of the rows from 2016 to 3680 adds 0.020 s to the statistics.

The switch `bmad.sr_wakes_on` of Bmad ([](input-reference.md#input-bmad)) selects the path of every element of a line that has a short-range wake. With the switch on, such an element is tracked as one bunch of the whole window ([](collective-effects.md#sec-seamwake)) on one thread, and it is *not* divided into pieces. With the switch off no wake acts (`fel_interlude_wake` of [`fel_struct`](generated/api.md#api-fel-struct)), and every interlude is tracked in the loop over the slices, which runs in threads. On a line of 103 elements, of which 74 are pipes with a wake, in a run of 12 threads, this one switch therefore selects between the two paths for the whole lattice.

(perf-device)=
## The device compared with the CPU

The Metal backend ([](validation.md#val-device)) is compared with the CPU path on the same input files. Each input file is one Aramis undulator segment of 3.99 m in 89 steps, on a transverse grid of 256 points in the first three rows of the table and of 64 points in the last row, with `comb_ds_save = -1`, so that the CPU run and the device run both take the statistics at the end of the element alone. The table gives the walk in seconds, the shortest of three runs, on the M3 Max (12 performance cores for the CPU, production builds). The device-busy column is the sum of the times between the start and the end timestamps of the command buffers of the backend. The difference between the device wall clock and the device-busy seconds is the [host](glossary.md#gl-device) side of each step, dominated by the dispatch floor.

*Measured 2026-11-15: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11 under `run.fft_plan = "wisdom"`, kept as measured.*

| case | CPU, 12 threads | device wall | device busy | ratio | 2026-10-24 |
|---|---|---|---|---|---|
| steady state, 1 x 8192 particles | 0.257 s | 0.055 s | 0.019 s | 4.7x | 7.3x |
| SASE window, 24 x 4096, slippage live | 0.583 s | 0.117 s | 0.061 s | 5.0x | 6.1x |
| SASE window, 96 x 8192 | 2.502 s | 0.346 s | 0.270 s | 7.2x | 9.1x |
| dispatch floor: 1 x 1024, ngrid 64 | 0.029 s | 0.038 s | 0.013 s | 0.8x | 0.7x |

The input files are `steady_1x8192.toml`, `sase_24x4096.toml`, `sase_96x8192.toml` and `floor_1x1024.toml` in `tests/perf/`, and `tests/perf/device_table.sh` prints the table. The last column is the ratio of 2026-10-24, when the CPU ran the estimated plan of FFTW and its walks were 0.436, 0.758, 3.509 and 0.032 s. The device transforms on the GPU and makes no FFTW plan, so that its seconds changed by the spread of the measurement, and the ratios fell with the walks of the CPU. The other tables of this section and of the sections on the device below were measured before 2026-11-14, and their CPU columns are under the estimated plan and the solve that copied each plane into and out of every transform.

The chamber wake adds one addition for each particle to the push and adds no pass, and the device-busy seconds do not resolve it. The second table gives the two SASE windows with the wake of the wake tier of the validation suite on, measured by the same script on the same day as the columns without the wake.

*Measured 2026-11-13: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, kept as measured.*

| case | device busy, wake off | device busy, wake on | device wall, wake off | device wall, wake on |
|---|---|---|---|---|
| SASE window, 24 x 4096, slippage live | 0.066 s | 0.063 s | 0.134 s | 0.132 s |
| SASE window, 96 x 8192 | 0.284 s | 0.280 s | 0.396 s | 0.384 s |

The CPU walks of the two windows were 1.063 and 3.870 s with the wake off and 1.059 and 3.874 s with it on. The differences are inside the spread of three runs.

The [field set](glossary.md#gl-field-set) is measured in the averaged mode on the planar segment of the harmonics check (3.96 m, 88 steps), since a helical segment couples only the fundamental and a set has one member there. The window is the one of 96 slices and 8192 particles a slice of the first table, on a transverse grid of 256 points with `run.comb_ds_save = -1`.

*Measured 2026-09-12: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| case | CPU, 12 threads | device wall | device busy | ratio |
|---|---|---|---|---|
| fundamental only | 3.344 s | 0.269 s | 0.185 s | 12.4x |
| harmonics 1, 3 | 5.249 s | 0.503 s | 0.365 s | 10.4x |
| two polarizations (tilt 0.3) | 4.502 s | 0.418 s | 0.296 s | 10.8x |

A second member adds 87% to the wall clock of the device and 57% to that of the CPU. A second plane adds 55% to the wall clock of the device and 35% to that of the CPU. On the device the transforms of the added planes take their full time, and the gather and the deposit loop over the members for each particle. On the CPU the field solve is the smaller share of the step, so that the ratio falls by no more than a fifth. Each row is the walk of a production build, the least of two runs.

The schedule of the readbacks is the other setting that was measured. The runs of the rows above read back at the element end only. With `run.comb_ds_save = 0`, a stats row at every step, and `run.device_stats = "host"`, the beam and the field are read back at every step, as the output of Genesis4 is evaluated at the steps that its `output_step` sets. The 96 x 8192 case is measured at that finest comb, with the conversion loops of the readback first serial and then parallel over slices ([`fel_device_readback`](generated/api.md#api-fel-device-readback)).

*Measured 2026-09-12: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| comb = 0, walk | host stats | readback | per stats row |
|---|---|---|---|
| serial readback: 1.231 s | 0.425 s | 0.409 s | ~10 ms |
| parallel readback: 0.897 s | 0.412 s | 0.181 s | ~7 ms |

The same input file takes 0.303 s on the device at `run.comb_ds_save = -1` and 4.41 s on the CPU at comb 0. The finest comb therefore multiplies the walk of the device path by three and adds a tenth to the walk of the CPU path. The parallel loops removed the time of the conversion arithmetic and no more, as a scan of the number of threads shows. The readback takes 0.371 s at one thread, 0.195 s at four and 0.185 s at twelve, which is a plateau of the memory bandwidth. The time that remains is that of the bytes, roughly 70 MB of FP32 transfers and their FP64 stores per record, about 2 ms on this computer, and the number of threads does not change the number of bytes. The stats of a record are reduced on the host from the arrays that the readback returns, and the analysis (Twiss, emittance, the bunch parameters at the element end) is made on the CPU as well.

(perf-device-records)=
### The moments of a record on the device

Under [`run.device_stats = "device"`](input-reference.md#param-global-device-stats), the default, the moments of a record are reduced on the GPU, and 53 numbers per slice and 7 per plane of the field are read in place of the particles and the field ([`fel_device_moments`](generated/api.md#api-fel-device-moments)). The table compares runs with no record inside the segment (`run.comb_ds_save = -1`) with runs that have a record at every step (`run.comb_ds_save = 0`) under the two values of the key. The input files are `sase_96x8192.toml` and `steady_1x8192.toml`, the latter with 1048576 particles, on one Aramis segment of 89 steps and a transverse grid of 256 points. The three runs of an input file are made in turn, five times, and each row is the run with the shortest walk. The stats column is the time of the records on the host, which excludes the readback.

*Measured 2026-12-31: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, fftw 3.3.11, computer otherwise idle.*

| slices x particles | records | walk | stats | device busy |
|---|---|---|---|---|
| 96 x 8192 | none in the segment | 0.340 s | 0.019 s | 0.258 s |
| 96 x 8192 | every step, `"host"` | 0.911 s | 0.374 s | 0.256 s |
| 96 x 8192 | every step, `"device"` | 0.410 s | 0.024 s | 0.276 s |
| 1 x 1048576 | none in the segment | 0.200 s | 0.042 s | 0.096 s |
| 1 x 1048576 | every step, `"host"` | 4.402 s | 3.620 s | 0.231 s |
| 1 x 1048576 | every step, `"device"` | 0.643 s | 0.084 s | 0.427 s |

The records of the segment add 0.57 s to the walk of the window under `"host"` and 0.07 s under `"device"`. For the single slice they add 4.2 s and 0.44 s. The loop of the records on the host is parallel over slices, so that a single slice is reduced by one thread, while the kernel of the device divides the particles of a slice among 256 threads.

The first input file was measured on a second computer as well.

*Measured 2026-12-24: Apple M1 Max, 8 threads, production build, gfortran 15.3 and clang 21.1 from conda-forge, the shortest walk of five.*

| slices x particles | records | walk | stats | device busy |
|---|---|---|---|---|
| 96 x 8192 | none in the segment | 0.622 s | 0.041 s | 0.483 s |
| 96 x 8192 | every step, `"host"` | 1.435 s | 0.663 s | 0.480 s |
| 96 x 8192 | every step, `"device"` | 0.706 s | 0.046 s | 0.515 s |

(perf-device-spectral)=
### The spectral propagator on the device

The same four input files were run under `field.propagator = "spectral"` ([](spectral-field.md), [](validation.md#val-device-spectral)). The plane of the field was held at the slice of the window, so that each row is compared plane for plane with the row of the slice propagator, and the 96-slice window was run once more with the plane left to the derivation, which gave 20 planes of 5 slices. The rows of the slice propagator were measured again on the same day, so that the rows of the two propagators are compared under one line of conditions. The script is the same, `tests/perf/device_table.sh`, and it prints the rows of each propagator as a table of its own.

*Measured 2026-11-05: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, computer otherwise idle, kept as measured.*

| case | propagator | CPU, 12 threads | device wall | device busy | ratio |
|---|---|---|---|---|---|
| steady state, 1 x 8192 particles | slices | 0.436 s | 0.053 s | 0.016 s | 8.2x |
| steady state, 1 x 8192 particles | spectral | 0.565 s | 0.055 s | 0.018 s | 10.3x |
| SASE window, 24 x 4096, slippage live | slices | 1.083 s | 0.111 s | 0.053 s | 9.8x |
| SASE window, 24 x 4096, slippage live | spectral, 24 planes | 2.390 s | 0.495 s | 0.100 s | 4.8x |
| SASE window, 96 x 8192 | slices | 3.803 s | 0.357 s | 0.264 s | 10.7x |
| SASE window, 96 x 8192 | spectral, 96 planes | 8.192 s | 0.796 s | 0.367 s | 10.3x |
| SASE window, 96 x 8192 | spectral, 20 planes derived | 3.305 s | 0.310 s | 0.161 s | 10.7x |
| dispatch floor: 1 x 1024, ngrid 64 | slices | 0.032 s | 0.038 s | 0.012 s | 0.8x |
| dispatch floor: 1 x 1024, ngrid 64 | spectral | 0.048 s | 0.038 s | 0.010 s | 1.3x |

Under the spectral propagator the step on the device takes 1.9 times the GPU time of the step under the slice propagator on the 24-slice window and 1.4 times on the 96-slice window. On the CPU the same ratio, taken on the walk, is 2.2 on both windows. On 2026-11-04 the ratios on the device were 3.4 and 3.0. The transform along $\tau$ then computed its array indices with integer division at run time and filled the threadgroup memory with two buffers. [](#perf-device-tau) describes that transform and the one that replaced it, with the GPU time of each.

The spectral wall clock on the device exceeds its GPU time by about 0.4 s on the 24-slice window, more than under the slice propagator. The difference is the writing of the pulse file that the escaped-field [bank](glossary.md#gl-bank) fills, which is 119 MB and 194 MB on the two SASE windows. The device run under the slice propagator writes no such file, and the spectral run on the CPU writes the same one, as the slippage phase of the `timing` part of each run states. Since 2026-12-10 the planes that leave the window are drained in blocks on all threads ([](#perf-the-bank)), and this table was not measured again.

On the 96-slice window the derived sampling leaves 20 planes of the field and a [pad](glossary.md#gl-pad) of 16, so that the GPU time on the device is smaller than that of the slice propagator on 96 planes, and the wall clock is 0.31 s where the run at one plane a slice took 0.80 s. A window of one slice is one plane with no pad, so its transform along $\tau$ reduces to the multiplication by the kernel, and the steady-state rows agree.

The run-time estimate of the header uses a GPU rate of its own for the transform along $\tau$, `fel_cost_tau_device$`, fitted from the two SASE rows at one plane a slice. The fit divides the GPU time in excess of the row of the slice propagator by the operation count that the estimate uses, which is the number of grid points times log2 of the transform length times the number of passes. The two rows give 1.9e-11 s and 1.2e-11 s, and the constant is their mean, 1.5e-11 s. The rows differ because the difference of GPU time also contains the transverse transforms of the 16 planes of the pad, which are a larger share beside 24 planes of the window than beside 96.

(perf-device-tau)=
### The transform along tau on the device

A pass along $\tau$ of the spectral propagator ([](spectral-field.md)) is a forward and an inverse Fourier transform of length $n$, the number of planes of the window plus the 16 planes of the pad, at each of the $N^2$ points of the transverse grid ([](spectral-field.md#spectral-operations)). Between the two transforms each mode $\kappa$ is multiplied by the paraxial kernel at $k_0 + \kappa$, or in a pass of the slippage by the [phase ramp](glossary.md#gl-ramp-phase) $e^{-i\kappa\Delta}$. On the device the transform is evaluated in threadgroup memory, the memory on the chip that the threads of one threadgroup share. One threadgroup transforms $B$ lines together, where a line is the field along $\tau$ at one point of the transverse grid, so that the threadgroup reads $B$ adjacent cells of each plane at once.

This table gives the GPU time of those passes, measured with `run.device_timing = true`, on three windows at one field plane a slice: the two SASE windows above and a window of 1280 slices, `sase_1280x1024.toml`. Each is one Aramis segment of 89 steps on a transverse grid of 256 points. The planes column is $n$, and the lines column is $B$. The segment makes two passes in each step, that of the kernel and that of the slippage, and one more at its end, 179 in all. The timing instrument encodes each pass with a timestamp at its boundaries, which the production path does not, so that its times are longer than those of a production run. The share is the GPU time of the transform divided by the sum of the GPU times of all the passes. Each row is the one of three runs with the least GPU time. The first three rows are the transform as it was before any change, and the last three are the transform that replaced it, measured the same day.

*Measured 2026-11-05: Apple M3 Max, production build, gfortran 15.3 and clang 21.1 from conda-forge, computer otherwise idle, kept as measured.*

| window | planes | lines | walk | GPU time | transform along $\tau$ | share |
|---|---|---|---|---|---|---|
| 24 x 4096, before | 40 | 32 | 0.634 s | 0.212 s | 0.1445 s | 60.0% |
| 96 x 8192, before | 112 | 16 | 1.308 s | 0.877 s | 0.5681 s | 57.8% |
| 1280 x 1024, before | 1296 | 1 | 18.983 s | 18.057 s | 14.539 s | 73.4% |
| 24 x 4096, after | 40 | 32 | 0.477 s | 0.096 s | 0.0305 s | 24.5% |
| 96 x 8192, after | 112 | 16 | 0.791 s | 0.368 s | 0.0781 s | 16.8% |
| 1280 x 1024, after | 1296 | 1 | 5.669 s | 4.793 s | 1.3290 s | 20.4% |

The earlier transform read the factorization of $n$ from a parameter block at run time. Each term required two integer divisions and two remainders for its index in the array and its index in the table of twiddle factors, which a GPU evaluates in many instructions. Each stage of radix $R$ was evaluated as $R$ separate sums of $R$ terms, so that a stage of radix 4 made 16 complex multiplications for every four outputs. Two buffers of $Bn$ complex values filled the 32 KB of threadgroup memory.

The new transform forms its sequence of stages when the run starts and compiles the sequence into the kernel, with one call for each stage in which the radix and the stride are constants, so that the compiler resolves every division. A stage of radix 2, 3, 4, 5 or 7 is a butterfly. One thread loads the $R$ inputs of one butterfly, multiplies all but the first by the twiddle factors of the stage, and forms the $R$-point transform of the result. For radix 4 the butterfly requires three complex multiplications and eight complex additions, since the factors of the 4-point transform are $\pm 1$ and $\pm i$. A larger prime factor retains the direct sum, so that a length of any factorization is transformed. Every twiddle factor is an entry of one table $W_n[k] = e^{-2\pi i k/n}$, rounded once from double precision. The inverse transform is the forward transform of the complex conjugate, conjugated again on output.

The stages are evaluated in place in one buffer. Each thread holds the outputs of its butterflies in registers until a barrier ensures that every thread of the threadgroup has read its inputs. A pass of the slippage that crosses a whole plane also evaluates the plane that enters the pad, a sum over the $n$ modes at each grid point, for the escaped-field bank. In the earlier transform one thread for each line made that sum. In the new transform all 256 threads of the threadgroup share the sum and add their partial sums.

The GPU time of the transform along $\tau$ is smaller by the factors 4.7, 7.3 and 10.9 on the three windows, and its share falls from about three fifths to about a fifth. On the 1280-slice window the transform takes 1.33 s of the 4.79 s of GPU time of the run, and the remainder is the work of the slice step on 1296 planes.

The number of lines and the threadgroup memory were varied separately, in measurements of 2026-11-05. Each time that follows is the GPU time of the transform with the instrument on, the least of three runs. With the compiled stages but still two buffers, the transform took 0.0348 s, 0.1231 s and 2.072 s on the three windows. With one buffer, the time depends on the threadgroup memory that one threadgroup holds. On the 96-slice window 8 and 16 lines, 7 and 14 KB, take 0.0795 s and 0.0786 s, and 32 lines, 28 KB, take 0.135 s. On the 24-slice window 32 lines in 10 KB take 0.0301 s and 64 lines in 20 KB take 0.0340 s. The measurement is consistent with occupancy: the less threadgroup memory one threadgroup holds, the more threadgroups a GPU core can keep resident to hide the latency of their memory accesses. The limit of one core was not itself measured.

The rule of the program is one buffer of at most half the threadgroup memory, 16 KB on an M3 Max, and $B$ is the largest power of two that fits, up to 64, which the `Device` message of `--verbose` states. On the 1280-slice window two lines in 20 KB take 1.341 s and one line in 10 KB takes 1.326 s. The reading of two adjacent cells of each plane together does not shorten the transform of the long window, so that a threadgroup transforms one line there.

(perf-device-passes)=
### The time of each pass of a step on the device

The following table gives the time on the device of each pass of a step. The key [`run.device_timing`](input-reference.md#param-global-device-timing) encodes each pass into its own compute encoder with a timestamp at its boundaries, and the entry of the key describes the sampling of the counters and the limit of its sample buffer. The M3 Max reported the sampling at the boundaries of a dispatch as absent, so that an encoder is timed and not a dispatch. The input file is the full Aramis line, 12 segments and 1068 steps, with one slice, a transverse grid of 256 points, the source filter on and `comb_ds_save = -1`. The readbacks are therefore made at the ends of the elements, and the steps of each element are encoded in one command buffer. Each row is the best complete run of five, and not a minimum taken pass by pass, with the spread over the five runs beside it. The column `zero` is the clear of the source accumulator, and the column `the six` is the sum of the six passes. The transverse map is encoded twice in a step, and the filter and the solve are four dispatches each, so that those columns sum more encoders than the others.

*Measured 2026-09-09: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| particles a slice | walk | busy | transverse | push | zero | deposit | filter | solve | the six | spread |
|---|---|---|---|---|---|---|---|---|---|---|
| 1024 | 0.953 s | 0.311 s | 0.0278 s | 0.0273 s | 0.0143 s | 0.0201 s | 0.0831 s | 0.0871 s | 0.2597 s | 12.5% |
| 8192 | 0.875 s | 0.256 s | 0.0197 s | 0.0184 s | 0.0116 s | 0.0142 s | 0.0577 s | 0.0605 s | 0.1821 s | 27.7% |
| 131072 | 1.800 s | 0.312 s | 0.0482 s | 0.0423 s | 0.0147 s | 0.0825 s | 0.0590 s | 0.0614 s | 0.3081 s | 7.1% |

The instrument adds time of its own to a run, and the following table measures it. The same three loads were run with the timing off and with it on, each the best of five runs. The last column is the ratio of the busy time with the timing on to the busy time with it off.

*Measured 2026-09-09: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| particles a slice | walk off | walk on | busy off | busy on | busy |
|---|---|---|---|---|---|
| 1024 | 0.611 s | 0.912 s | 0.1120 s | 0.2920 s | 2.61x |
| 8192 | 0.683 s | 0.882 s | 0.1240 s | 0.2580 s | 2.08x |
| 131072 | 1.700 s | 1.800 s | 0.2740 s | 0.3170 s | 1.16x |

The times of the per-pass table are therefore those of the instrument and not those of a production run. At the two smaller loads the encoder boundaries add about as much time as the passes themselves take. The shares are affected less than the times, with one bias. A pass bears one boundary for each encoder, so that the one encoder of the deposit in a step carries less of the added time than the four of the filter or the four of the solve, and the share of the deposit is therefore a lower bound. On that reading the deposit is 7.7 percent of the six at 1024 and 8192 particles a slice and 26.8 percent at 131072, where the added time is smallest. The filter and the solve together are two thirds of the six at the two smaller loads. The load scan of [](#perf-device) gives the same conclusion from the walk: the time of a step is dominated by the passes over the grid and not by the passes over the particles until the load is very high.

(perf-device-fixed-point)=
### The time of the fixed-point deposit on the device

The time that the fixed-point deposit adds was measured on the same three loads and the same input file as the two tables above, with the timing off in both builds, so that the boundaries of the instrument do not enter. Each value is the best of five runs. The float deposit is the build before the accumulator was changed. The columns `busy` and `walk` that name no build are the ratios of the fixed-point build to the float build.

*Measured 2026-09-10: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| particles a slice | busy, float | busy, fixed point | busy | walk, float | walk, fixed point | walk |
|---|---|---|---|---|---|---|
| 1024 | 0.1120 s | 0.1390 s | 1.24x | 0.611 s | 0.649 s | 1.06x |
| 8192 | 0.1240 s | 0.1640 s | 1.32x | 0.683 s | 0.733 s | 1.07x |
| 131072 | 0.2740 s | 0.3550 s | 1.30x | 1.700 s | 1.800 s | 1.06x |

The fixed-point deposit takes a quarter to a third more time on the device with those input files, and six to seven percent more wall-clock time. With a single slice the time of a step is dominated by the dispatch of the host and not by the device, so that the backend is busy for only about a sixth of the walk. The increase of the walk is therefore at the lower end of its range with this input file, and the same comparison is made below on a window that keeps the device busy.

The following table gives the time on the device of each pass after the change, with the input file and the procedure of the per-pass table above, so that the passes are compared by measurement.

*Measured 2026-09-10: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| particles a slice | walk | busy | transverse | push | zero | deposit | filter | solve | the six | spread |
|---|---|---|---|---|---|---|---|---|---|---|
| 1024 | 0.820 s | 0.227 s | 0.0157 s | 0.0162 s | 0.0150 s | 0.0162 s | 0.0605 s | 0.0507 s | 0.1743 s | 26.4% |
| 8192 | 0.891 s | 0.236 s | 0.0188 s | 0.0176 s | 0.0187 s | 0.0187 s | 0.0664 s | 0.0571 s | 0.1974 s | 3.8% |
| 131072 | 1.898 s | 0.356 s | 0.0452 s | 0.0399 s | 0.0230 s | 0.1347 s | 0.0692 s | 0.0593 s | 0.3713 s | 3.4% |

The two per-pass tables were measured on different days, so that the passes which the change does not alter show whether the tables can be compared. At 8192 and 131072 particles a slice the times of the columns `transverse`, `push` and `solve` are 0.94 to 0.97 of the earlier ones, which is close enough for the other columns to be compared. At 1024 the same times are 0.56 to 0.59 of the earlier ones and the spread of the row is 26 percent, so that the row at 1024 supports no comparison. In the two rows that can be compared, the clear takes 1.6x the earlier time, and the deposit 1.3x at 8192 and 1.6x at 131072. The time of the filter, whose first pass converts the accumulated source, is longer in both rows as well. The deposit makes one atomic addition for each component and a second where the high word of the accumulator changes, where the float deposit made one. The clear writes twice the words, and the pass that converts reads four integers where it read two floats.

The time that the fixed-point deposit adds where the device limits the run was measured on one Aramis segment, with 96 slices on a transverse grid of 256 points, with shot noise and `comb_ds_save = -1`. With that window the backend is busy for about 68 percent of the walk instead of a sixth. The two builds are the build before the accumulator was changed and the build after it, with the timing off in both. Each value is the best of five runs after a warm-up run that was discarded.

*Measured 2026-09-10: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| slices x particles | walk, float | walk, fixed point | walk | busy, float | busy, fixed point | busy |
|---|---|---|---|---|---|---|
| 96 x 1024 | 0.329 s | 0.385 s | 1.17x | 0.226 s | 0.283 s | 1.25x |
| 96 x 8192 | 0.357 s | 0.466 s | 1.31x | 0.244 s | 0.337 s | 1.38x |

The table above was measured with the clear in its first form, which wrote one word for each thread. On this window the clear was the largest single pass at 0.0863 s of 0.328 s busy, a quarter of all the time on the device, since it writes the accumulators of 96 slices of 256 by 256 points in every step. The clear is a memory fill, so that its time is determined by the width of a store. With four words for each thread the clear takes half the time, 0.0427 s. The same widening of the clear of the float deposit changes the walk by the factors 0.99x and 1.01x, which is no change, because that clear writes half the words and did not limit the run. The reduction therefore belongs to the fixed-point deposit alone.

With the clear widened in both builds and the test of the lower limit of $\gamma$ in the kernel of the deposit, six pairs of runs were made, alternating between the two builds, so that a drift of the computer affects both.

*Measured 2026-09-12: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| slices x particles | walk, float | walk, fixed point | walk | busy, float | busy, fixed point | busy |
|---|---|---|---|---|---|---|
| 96 x 1024 | 0.318 s | 0.348 s | 1.09x | 0.217 s | 0.239 s | 1.10x |
| 96 x 8192 | 0.366 s | 0.405 s | 1.11x | 0.248 s | 0.293 s | 1.18x |

The fixed-point deposit lengthens the walk by six to seven percent where the dispatch of the host dominates and by nine to eleven percent where the device does. The fraction of the walk for which the backend is busy determines where in that range an input file lies. The test of $\gamma$ in the kernel, one comparison and one branch for each particle, is included in those times, and the walk does not resolve its contribution.

The result of the fixed-point deposit is recorded in [](validation.md#val-device): two runs of one input file are identical in every array of the statistics file, where 54 of the 127 arrays differed between two runs of the float deposit on 2026-09-09.

(perf-device-precise)=
### Precise math functions on the device

The kernels compile with safe arithmetic and precise single-precision math functions. Before macOS 15 one option, `fastMathEnabled = NO`, set both. From macOS 15 Metal sets them apart, as `mathMode` and `mathFloatingPointFunctions`, and the functions default to fast. Until 2026-10-29 the backend set `mathMode` alone, so on macOS 15 and later its sine and cosine were the fast ones, while a build with an older SDK compiled the precise ones. The backend now sets both, and two device runs of one input file still agree on every array ([](validation.md#val-device)).

The time that the precise functions add is measured on the input file of the per-pass table of [](#perf-device-passes): the full Aramis line, one slice, a transverse grid of 256 points and `run.comb_ds_save = -1`, in five runs of each build in alternation. The walk is the best of five and the busy time the median, both with the timing off. The per-pass seconds are medians with `run.device_timing` on.

*Measured 2026-10-29: Apple M3 Max, production build, gfortran 15.3 and clang 21.1 from conda-forge, with Spotlight indexing on the host throughout, kept as measured.*

| particles a slice | functions | walk | busy | transverse | push |
|---|---|---|---|---|---|
| 8192 | fast | 0.789 s | 0.138 s | 0.0165 s | 0.0165 s |
| 8192 | precise | 0.807 s | 0.145 s | 0.0195 s | 0.0198 s |
| 131072 | fast | 1.910 s | 0.321 s | 0.0415 s | 0.0404 s |
| 131072 | precise | 1.915 s | 0.331 s | 0.0476 s | 0.0457 s |

The transverse map and the push are the two passes that evaluate sine and cosine, and they take 13 to 20 percent longer. The deposit, the filter and the solve are unchanged. The walk is 2.3 percent longer at 8192 particles a slice and 0.3 percent longer at 131072, where the deposit and the field dominate. The device-busy time is 3 to 5 percent longer.

(perf-device-unaveraged)=
## The unaveraged mode on the device

A second polarization plane adds the work of one more plane: every field plane is transformed, and the [kick](glossary.md#gl-kick-force) gathers from one more plane and deposits into one more. On the one-segment unaveraged input file at 89 record steps, forcing the second plane raises the busy time of the device from 0.250 s to 0.295 s and the walk from 0.325 s to 0.372 s. The increase is 18% of the busy time of the device and 14% of the walk. The four times were measured on 2026-09-12. The kernels are the same kernels with a branch, so a run with one plane executes none of the added work.

On the CPU the mode is parallel over slices and over nothing else ([](unaveraged-mode.md#sec-unaveraged)), so the ratio of the time of the CPU to the time of the device depends on the number of slices of an input file. Both regimes are measured, a window of 32 slices and a single slice, and only the single slice shows the parallelism that the CPU leaves unused. The input file is one 4 m Aramis segment in the unaveraged mode, with 89 record steps of 60 substeps, a transverse grid of 128 points and [`run.comb_ds_save`](input-reference.md#param-global-comb-ds-save) at its default, in production builds on the M3 Max. Each entry is the best of five after a discarded warm-up, with the spread over the five beside it.

*Measured 2026-09-10: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| slices x particles | CPU | device | ratio | device busy | busy share of the walk |
|---|---|---|---|---|---|
| 32 x 512, 12 threads | 8.508 s, 3.8% | 0.941 s, 13.1% | 9.0x | 0.833 s | 89% |
| 32 x 4096, 12 threads | 16.662 s, 3.0% | 1.573 s, 3.1% | 10.6x | 1.308 s | 83% |
| 1 x 2048, one core of twelve | 3.687 s, 1.5% | 0.365 s, 3.6% | 10.1x | 0.299 s | 82% |
| 1 x 16384, one core of twelve | 12.616 s, 1.0% | 0.455 s, 2.9% | 27.7x | 0.335 s | 74% |

The single-slice rows compare the device with a CPU that uses one core of twelve, since a run of one slice has one thread of work on the CPU. The difference is largest in the last row: the device carries eight times the particles of the row above it in 25% more time, while the time of the CPU is 3.4 times longer. The rows of 32 slices compare the device with twelve CPU threads, and their ratios are near ten. The backend is busy for three quarters to nine tenths of the walk in every row. The walk of this mode is therefore set by the time of the device and not by the dispatch of the host, unlike the walk of the single-slice input files of the averaged path.

The next table gives the time of the device in each pass, measured with [`run.device_timing = true`](input-reference.md#param-global-device-timing). The input file is the 32-slice one above, under the same conditions, in one complete run. The half push runs twice a substep and the solve is four dispatches ([`fel_device_unavg_step`](generated/api.md#api-fel-device-unavg-step)), so those lines carry more encoders than the others, and the energy baseline of the record step adds one dispatch to the quiver line.

*Measured 2026-09-10: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| particles a slice | busy | solve | zero | quiver | kick | spont | the five |
|---|---|---|---|---|---|---|---|
| 512 | 1.568 s | 0.7011 s | 0.1895 s | 0.1521 s | 0.1407 s | 0.1702 s | 1.354 s |
| 4096 | 1.722 s | 0.5098 s | 0.1475 s | 0.2990 s | 0.4431 s | 0.1248 s | 1.524 s |

The kernels that this mode adds are the quiver, kick and spont lines. They are 34% of the five at 512 particles a slice and 57% at 4096, where the solve and the clear are 66% and 43%. The sampling of the mode on the CPU shows the same crossover ([](#perf-the-sampling-split-unaveraged)). There the transform is 21% of the mode at 16384 particles a slice, and the field solve is the largest part of the mode at a low load. The spontaneous reduction of the ledger is 8 to 13% of the five, which is the time on the device of banking that term.

The timing adds to this table what it adds to the per-pass table of the averaged path ([](#perf-device-passes)): every dispatch is encoded in an encoder of its own, and a run without the timing has no boundary between them. A substep of this mode is nine dispatches, which are the clear, the two half pushes, the kick, the spontaneous reduction and the four of the solve. A record step of 60 substeps is 541 dispatches with its energy baseline, and the 89 record steps of the segment are 48,149. The command buffer of a record step holds those 541 encoders, which is fewer than the 2048 that the sample buffer holds, so that the timing commits no command buffer early. The busy time is 1.568 s and 1.722 s with the timing on, where the runs of the first table, without the timing, have 0.833 s and 1.308 s. The seconds of the per-pass table therefore contain the time of the encoder boundaries, and the table is a measurement of the shares of the passes.

The time that the fixed-point deposit adds is measured again in this mode. The mode deposits twenty times an undulator period where the averaged path deposits once a record step, and the measurement shows whether the higher rate changes the result of the averaged path ([](#perf-device-fixed-point)). The fixed-point accumulator of the program is compared with an accumulator narrowed to one 32-bit atomic a component and a two-word clear, which has the memory accesses of the float accumulator. The input files are those of the first table, with the timing off in both builds, and each entry is the best of five.

*Measured 2026-09-10: Apple M3 Max, production build, gfortran 13.3 and the clang of 2025-06, kept as measured.*

| slices x particles | walk, narrow | walk, fixed point | walk | busy, narrow | busy, fixed point | busy |
|---|---|---|---|---|---|---|
| 32 x 512 | 0.897 s | 0.901 s | 1.00x | 0.776 s | 0.819 s | 1.06x |
| 32 x 4096 | 1.421 s | 1.598 s | 1.12x | 1.140 s | 1.327 s | 1.16x |
| 1 x 16384 | 0.427 s | 0.488 s | 1.14x | 0.300 s | 0.353 s | 1.18x |

The fixed point adds zero to fourteen percent to the walk and six to eighteen percent to the busy time of the device, which is the range that the averaged path measured for the same change. The added time depends on the load of one deposit and not on the rate of the deposits. An input file with few particles a slice has almost no added time, because its added time is that of the clear and not that of the atomic additions. The result of the fixed point is in [](validation.md#val-device-unaveraged): two device runs of one unaveraged input file, one at 4 threads and one at 8, agree on their diag and ledger files bit for bit.

(perf-device-unaveraged-spectral)=
### The unaveraged mode under the spectral propagator

The mixed line of the validation suite is an averaged segment, a pipe, an unaveraged segment, a pipe and an averaged segment, and it is run over 8 slices of one wavelength with 512 macroparticles a slice on a transverse grid of 64 points ([](validation.md#val-device-unaveraged), [](generated/validation-measured.md#val-levels-device-unaveraged-spectral)). The table gives the walk of that run under the slice propagator and under the spectral propagator, on the CPU and on the device. The input file is `tests/perf/unavg_sandwich_8x512.toml`, the propagator and the device are set on the command line, and `tests/perf/unavg_spectral_table.sh` prints the table with the best walk of three runs of each case. The run is small, so that the walk on the device is mostly the dispatch and the readback of the host, and the GPU time is a third of the walk.

*Measured 2026-11-06: Apple M3 Max, 12 performance cores, production build, gfortran 15.3 and clang 21.1 from conda-forge, computer otherwise idle, kept as measured.*

| side | propagator | walk | GPU time |
|---|---|---|---|
| CPU, 12 threads | slices | 0.126 s | |
| CPU, 12 threads | spectral | 0.235 s | |
| device | slices | 0.117 s | 0.051 s |
| device | spectral | 0.156 s | 0.058 s |

On the device the spectral propagator adds 14 percent to the GPU time of the run, which is the time of the remainder pass and of the slip pass, each made once a record step beside the passes of the 20 substeps ([`fel_device_unavg_remainder`](generated/api.md#api-fel-device-unavg-remainder)). It adds 33 percent to the walk, which is the time of the two passes that the host makes on the last record step of the segment and of the planes of the [pad](glossary.md#gl-pad) in every readback. On the CPU the spectral propagator adds 87 percent to the walk, since the two passes transform every line of the window and the pad through FFTW in FP64 and the record step of the run is short.
