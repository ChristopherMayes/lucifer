---
tags: [record]
---

# Validation: what is checked, how, and at what measured level

Lucifer's physics is transcribed from Genesis 1.3 Version 4 (Genesis4) and validated against it from bitwise-identical starting states. This page is the measured record: the rule every commit obeys, the [tier](glossary.md#gl-tier) table with its [recorded digits](glossary.md#gl-level), the [check sections](glossary.md#gl-validation-suite) that run on every validation pass, and what each measurement pins, subsystem by subsystem.

The physics itself is the manual, [`fel-physics.md`](fel-physics.md): every equation the program integrates, each subsystem's Genesis4 provenance, and which check pins it. This page carries the numbers. Where a section here touches physics it links to the manual section.

(val-record)=
## The two kinds of number in this record

Every [keystone](glossary.md#gl-keystone) measures the levels of the tiers and of the checks again, on the debug build and on the release build, and writes them in the tables of [](generated/validation-measured.md). A keystone fails when one of them differs from the committed table, so those tables hold for the commit of the page. They belong to an Apple M3 Max under macOS, to gfortran 15.3 and clang 21.1 from conda-forge, and to the Genesis4 4.6.16 release ([](#val-second-toolchain)). The captions of the figures of the tiers are written and compared in the same way.

The numbers in the text of the sections were measured once and are kept as measured. Some are levels that a keystone of an earlier day measured. The others come from a run that no keystone makes: a mutation of the source, a sweep, a run time, a comparison before and after a correction. A section that holds such a number states in a line under its heading whether a keystone measures its levels again, and the days on which the other numbers of its text were written. A day is that of the commit that first wrote the number in this page. The compilers and the reference of a kept number follow from its day:

| written | compilers | reference |
|---|---|---|
| before 2026-09-03 | gfortran 13.3 and the clang of 2025-06, from conda-forge | a build of Genesis4 from its source before the 4.6.15 release, named by `$GENESIS4` |
| 2026-09-03 to 2026-10-22 | the same | Genesis4 4.6.15 |
| 2026-10-23 to 2026-11-07 | gfortran 15.3 and clang 21.1, from conda-forge | Genesis4 4.6.15 |
| since 2026-11-08 | the same | Genesis4 4.6.16 |

The computer is an Apple M3 Max of 12 performance and 4 efficiency cores unless a section names another. The commit, the seeds and the number of threads of a kept number are given where the text states them, and they were otherwise not recorded.

(val-what-is-tested)=
## What is tested, and where

The keystone is the run every commit passes before it is merged. It runs five jobs at once: the [validation suite](glossary.md#gl-validation-suite) on the debug build and again on the release build, Bmad's own regression suite, the [wavefront](glossary.md#gl-wavefront) validation and the examples. Each job must pass its tolerances. The keystone then regenerates the generated pages and requires them to equal the committed ones, so a recorded digit that moves fails it. A commit that means to change a generated page, with a new check row or a changed file layout, reviews and commits the page, and the next keystone must reproduce it exactly. `tests/test_keystone.py` runs it, and [](#dev-keystone) gives the commands.

The validation suite is `tests/run_fel_validation.sh` with its check scripts. It holds the Genesis4 tiers and the check sections below. The Linux CI job runs it too, on both builds at its tolerances, and is not a keystone.

| Test | Compares against | Build | Runs in | Judges |
|---|---|---|---|---|
| The Genesis4 tiers, in the validation suite | Genesis4 4.6.16, both codes started from the same dumps | debug and release | the keystone and the Linux CI job | each tier's largest relative difference against its tolerance |
| The check sections, in the validation suite | identities, closed forms, independent routes to one number, invariance under a change that must not matter, and refusals | debug and release | the keystone on both builds, and the Linux CI job on the release build at every run and on the debug build at a push to `main`, weekly and on a dispatch | each check's measured value against its stated bound |
| The recorded digits | the committed generated pages: the tables in `docs/generated/validation-measured.md`, the tier figures' captions in `docs/generated/validation-figures.md`, the captions of the undulator-radiation figures in `docs/generated/undulator-spectrum.md` and the example pages written from `examples/measured.tsv` | debug and release | the keystone alone | that the regenerated pages equal the committed ones |
| Bmad's regression suite | Bmad's own `output.correct` files | Bmad's debug binaries | the keystone alone | the Bmad build Lucifer links against |
| The wavefront validation, `tests/wavefront/run_validation.sh` | openPMD-beamphysics and an in-Fortran reference propagator | debug in the keystone, debug and release in CI | the keystone and the Linux CI job | the largest relative difference against its tolerance |
| The examples, `examples/run_examples.sh` | the [bank](glossary.md#gl-bank) bytes each run's [stats file](glossary.md#gl-statistics-file) states | release in the keystone, debug and release in CI | the keystone, and in CI steady_state alone from each build's installed `lucifer` | that each example runs and writes its record, with the notebook, link, glossary and retired-word checks |
| The page checks, `tests/scripts/check_*.py` | the pages against themselves: every relative link resolves, every reference to a label names a label that the manual defines once (`check_labels.py`, which also reads the sections that the comments of the source cite, and which fails on a link with no text to a label that stands on a paragraph, since the site has no title or number to write for it), a glossary word is linked at its first use, no retired word stands, every page of the contents declares its kind in the `tags` of its front matter (`check_page_kinds.py`), and every image a page shows is named in `docs/figures/sources.tsv` with the script that draws it (`check_figure_sources.py`) | none | the examples job of the keystone and the docs job of CI | that no page fails a check. An image drawn by a hand-run script fails where the hash of its script and of the files it reads differs from the recorded one |
| The performance benchmark, `tests/run_perf_benchmark.sh` | Genesis4's wall clock on the same line, and Lucifer's own phases | release | an idle computer, by hand | wall clocks, recorded with their toolchain and day in [`performance.md`](performance.md) |
| The [spectral propagator](glossary.md#gl-propagator)'s measurements, `tests/scripts/spectral_field.py all` | `field.propagator = "spectral"` against the [slice](glossary.md#gl-slice) propagator, Genesis4 and an exact solution | release | by hand, on a completed validation pass's work directory, into the record `docs/generated/spectral/measured.json` | the tables and figures of [`spectral-field.md`](spectral-field.md), which the keystone regenerates from the record; the mode's keystone check is the `spectral` section below |
| The electrons drawn from a bunch file, `tests/scripts/measure_electrons_file.py` | the electrons mode from the description of the same bunch, and Genesis4 4.6.16 under `one4one` from the same file | release | by hand, on two lines with a seed of 100 MW | the radiated energy against `beam.electrons_window`, the number of particles of the file and the file itself, recorded in [](electrons-mode.md#el-window), [](electrons-mode.md#el-files) and [](electrons-mode.md#el-file-gain). The checks of the load in the keystone are the `electron-load` section below |

No test in the keystone or in the Linux CI job judges a wall clock. The validation suite prints each section's run time, and nothing reads it. Each keystone job has a one-hour timeout, which stops a hung run. The performance benchmark is the one timing measurement, and it runs on an otherwise idle computer because a shared CI runner gives clocks that do not repeat.

The Linux CI job builds both configurations, each in a job of its own on its own runner, and neither stops the other when it fails. The debug build is there because `-fbounds-check` turns an out-of-bounds read into a failure instead of a wrong number. Five wake cases once failed on Linux by reading past the end of a one-element vector, which the macOS allocator had answered with a number that happened to work. The release build is there because it is the build the conda-forge package ships, and it differs in what the debug build cannot reach: every file at `-O2` where the debug build has `-O0`, with the floating-point contraction an optimizing compiler does. Both builds compile `fel_track_mod` at `-O3` with the paired-sincos shim. The CI job asserts tolerances and not the recorded digits, since a different FFTW and HDF5 change the last digits by construction ([](#val-second-toolchain)). A check that fails on the release build and not on the debug build is a defect of the release build, and its tolerance is not widened to pass it.

(val-linux-ci)=
### The Linux CI job's time

*Measured 2026-11-06 and 2026-11-08 on GitHub's hosted Linux runners of four cores, with the two builds of `.github/workflows/lucifer-linux.yml` against the conda-forge `bmad` package and gfortran 15.3 from conda-forge. Each table states its day and the threads of its runs. Kept as measured.*

A runner has four cores and starts with an empty home directory. On the run of 2026-11-06 the validation suite took 3130 s on the debug build and 2120 s on the release build, about an hour end to end for the debug job. The suite's own timing lines put the debug build's time at 378 s for the Genesis4 reference set, generated cold on every run, 351 s for the eleven tiers at once, and 2370 s for the 23 check sections, run one at a time. Two changes shorten it, and neither changes what is checked: every section runs on both builds and asserts its tolerance as before.

The reference set is a pure function of the reference binary, its pinned version and the input files, and the suite caches it under a key of those three. `tests/run_fel_validation.sh --reference-key` prints that key without running anything, and the job restores the set from the repository's cache under it before the suite and saves it after a run that had to generate it. The set is 196 MiB, the two builds share it, and a restored set takes the reference phase from 300 to 380 s to under a second. The step summary states the key and whether it was restored. A cache is scoped by the ref that saved it: a pull request's run reads what its own merge ref and `main` saved, and a push to `main` saves the set every later pull request reads, so a pull request opened before `main` holds a set misses on its first run and hits on the next.

The check sections ran one at a time because a check run is written for four threads and the suite runs the allocation over four sections at once. On four cores that is one. The job's dispatch inputs set the sections at once and the allocation, so the rule was measured on the runner with every other setting fixed, in one round of runs made side by side, the reference set restored in all of them:

| sections at once, threads each | debug suite | debug sections | release suite | release sections |
|---|---|---|---|---|
| 1, 4 (the earlier rule) | 2318 s | 1975 s | 1725 s | 1455 s |
| 2, 4 | 1642 s | 1410 s | 1174 s | 959 s |
| 4, 4 | 1602 s | 1341 s | 1418 s | 1187 s |
| 4, 2 | 2466 s | 2081 s | 1314 s | 1091 s |

*Measured 2026-11-06 in one round of runs. The first column states the sections at once and the threads of each.*

Two sections at once with four threads each, eight threads on four cores, takes 0.71 of the earlier rule's suite on the debug build and 0.68 on the release build. Four at once does no better, and four at once with two threads each does worse on the debug build. A section is mostly many short Lucifer runs, which keep four threads busy only part of the time, so a second section fills the idle cores. The spectral section is the longest whatever the rule, 697 to 1146 s at two at once, since it runs its Lucifer runs one after another, and the sections cannot finish before it. So the suite allocates eight cores on a computer with fewer than eight, and the rule of the allocation over four gives two sections at once with four threads each. A computer of eight cores or more, and the keystone, which hands each pass its share, are unchanged. The header states the allocation, the computer's own count where they differ, the sections at once and the cores each hands its pools.

A runner's speed moves by a third between runs: the same settings took 1680 s and 2318 s on the debug build in two rounds an hour apart, and the spectral section 506 s and 846 s. So a change is measured against a baseline run beside it and not against an earlier day's run. Against the earlier rule in the same round, with the reference set restored, the two changes take the suite to about 0.6 of what it was on both builds, 1642 s against about 2670 s on the debug build and 1174 s against about 2060 s on the release build, the earlier runs' 300 to 380 s for the reference set added back to that round's baseline. The debug job's suite still takes 1.4 times the release job's, more than a third longer, since its build is `-O0` with bounds checks.

On a pull request the debug job passes `--no-sections` to the suite. The suite then runs the reference set, the refusals, the eleven tiers, thread independence and the tier comparison, and none of the check sections. On a push to `main`, on the weekly schedule and on a dispatch the debug job runs every section. The release job runs every section on every event. So a pull request waits on the release job alone, and every section still runs on the debug build at every merge.

What the pull request's form gives up is where one class of defect is found. A read past the end of an array that only `-fbounds-check` turns into a failure, reached only through a check section and shown only on Linux, fails the run on the push after the merge and not the pull request. The keystone runs every section on the debug build before every push, so a defect that macOS shows as well is still caught before the merge.

The job is named `validation, debug build` in both forms, since the branch protection on `main` requires the check by that name. The suite's step name and the step summary state the form. A dispatch with the input `no_sections` set runs the pull request's form, which is how it is measured. Under the option the suite's header says no section runs, and every section's row in the results file is a skip with the reason `not run: --no-sections`. `report_validation.py` refuses that file, so the [levels](glossary.md#gl-level) page is written from full runs alone.

The two forms were measured in one round on 2026-11-08: the pull request's own run and two dispatches of the same commit, with `no_sections` on and off, started within 8 s of one another, the reference set restored in all three.

| run | debug job | debug tiers, sections | release job | release sections |
|---|---|---|---|---|
| the pull request | 7.0 min, no section | 196 s, none | 30.2 min | 1326 s |
| dispatch, `no_sections` on | 8.4 min, no section | 203 s, none | 30.4 min | 1280 s |
| dispatch, `no_sections` off | 46.2 min, every section | 348 s, 2115 s | 28.5 min | 1155 s |

The debug job in the pull request's form took 7.0 and 8.4 minutes, and the pull request took as long as its release job, 30.2 minutes. The full debug job beside them took 46.2 minutes, 2115 s of it in the check sections, of which the spectral section took 1753 s. Earlier rounds gave the full debug job 29 to 39 minutes, so the gain is read inside this round: the pull request waited 30.2 minutes where the full debug job took 46.2. A pull request now waits on the release job's check sections, 1155 to 1326 s here, the longest of them spectral at 790 to 966 s and spontaneous at 460 to 593 s.

The spectral and spontaneous sections' shorter inputs ([](#val-spectral), [](#val-spontaneous-emission-the-two)) were measured on 2026-11-08 in one round: a dispatch of `main` as the baseline, a dispatch of the branch and the pull request's own run, created within 6 s, the reference set restored in all three.

| run | debug sections | debug job | release sections | release job |
|---|---|---|---|---|
| dispatch of `main`, the baseline | 2128 s: spectral 1773, spontaneous 816, source-filter 506 | 46.5 min | 1135 s: spectral 768, spontaneous 508, source-filter 318 | 28.4 min |
| dispatch of the branch | 887 s: spectral 282, spontaneous 381, source-filter 296 | 22.8 min | 879 s: spectral 242, spontaneous 358, source-filter 400 | 22.9 min |
| the pull request | none, 11.1 min | | 957 s: spectral 224, spontaneous 450, source-filter 362 | 25.3 min |

The debug build's section block took 0.42 of the baseline's and the release build's 0.77 in the dispatch pair and 0.84 on the pull request's own runner, which is the pull request's time, 25.3 minutes against 28.4 for the baseline's release job. On the release build the block is the sections' work over two at once, and the spectral section was 768 s of the baseline's 2232 and is 224 to 282 s after, so the block fell by a quarter and not by half. The spontaneous section is then the longest at 358 to 450 s, its remaining runs the unaveraged mode at the reference grid and the three `runge_kutta` references, and the source-filter section is next at 296 to 400 s, whose long run is the filter's cross-code check against Genesis4 over the whole line.

(val-the-keystone-rule)=
## The keystone rule

*No keystone measures a number of this section again. Its run times were written on 2026-09-03 and 2026-09-13 and are kept as measured, each table with its fields.*

Every commit is validated before it is merged, and the tiers hold their recorded digits. A moved digit is a bug and not a new baseline. The generated [HDF5 file layouts](generated/layouts.md) page is held to the same diff under a different rule. A moved line there is a change to the files this program writes, to explain, review, regenerate and stage. It is neither a bug nor proof that a schema changed, since the regeneration shows only that the page agrees with the output and cannot show that the change was reviewed. The keystone runs from the root of the Lucifer repository, with `BMAD_DIR` naming a Bmad checkout and the interpreter of the `bmad-fel-validate` environment. Its commands, those of one job by hand and those of the regeneration are the steps of [](#dev-keystone).

The build script builds the Bmad distribution and then Lucifer against it with Lucifer's own CMake, into `build-debug/` and `build-release/` at the repository root ([](#dev-distribution)). The keystone stays on that distribution build, and not on the conda-forge `bmad` package of [](#building), because the package is a production build of Bmad: the debug pass runs Bmad bounds-checked as well as Lucifer, and the regression job reads Bmad's suite and its debug binaries from the checkout, and the package carries neither. A Lucifer built against the package runs the validation suite at its tolerances, which is what the Linux CI job does. The Bmad release is a minimum, declared in `BMAD_RELEASE`. The build script and the suite's preflight both run `util/bmad_release_check` against the checkout, and the preflight runs its self-test first. The Linux CI job installs the conda-forge `bmad` package from `environment.yml`, runs the same check on the package's prefix, and builds Lucifer against it. A green run there certifies that release and no later one. The suite takes four locations: the Lucifer source, which is its own tree, the Bmad source with its regression suite and debug binaries (`BMAD_DIR`, else `DIST_BASE_DIR`, else the Lucifer source's parent), and the two Lucifer binary directories (`LUCIFER_DEBUG_BIN`, `LUCIFER_PRODUCTION_BIN`), which default to `build-debug/bin` and `build-release/bin`. openPMD-beamphysics is a package in the validation environment, 0.16.3 or later, and *not* a location. A relative value is taken against the directory the suite was started in. Every job is handed the resolved absolute values, since the jobs run from the Lucifer source. A `BMAD_DIR` naming a directory with no `util/dist_source_me` is passed over with a note, since `dist_source_me` uses that name as a loop variable and leaves it at the checkout's `util/` once sourced. The shell scripts take the same rule from `util/locations.sh`, which they source.

The suite launches the five jobs at once, each from an absolute working directory into its own log under a fresh artifact directory it names, and keeps every outcome, a launch that failed and a job that timed out included. Five tests read those outcomes, one each. A sixth regenerates the twelve page sets and requires the diff to be empty: the validation tables, the Fortran and the Python references, the schema with its models and key tables, the example pages, the startup-noise tables, the spectral propagator's tables and figure captions, the shot-noise tables, the layouts, the tier figures with their captions, the undulator-radiation figures with theirs and the table of the radiation that migration adds. It verifies for itself that all five passed before it runs a generator, so it cannot pass on a partial run and does not lean on test order. Selecting one test still runs all five jobs, xdist is refused, and a job past its hour is killed as a process group. The five jobs are those of [](#dev-keystone-jobs), unchanged. The suite launches them from fixed directories, where a retyped recipe can launch the validation suite from a directory an earlier command moved into and report a complete keystone from a partial run.

The five run at once because they share only a source tree they read: separate work directories, separate output roots, and no shared state anywhere else. No job reads a wisdom file of the computer or writes outside its own directory, and the three files the program and the suite keep in the cache directory are listed in [](#ug-cache). On an M3 Max the whole thing takes 7.7 minutes with the Genesis references cached and 9.2 without, against 25 minutes with every step in sequence and the references regenerated twice per run. The references are cached because they are a pure function of the reference binary and the input files that make them. The cache key names both and the pinned version besides, and each run says whether it hit or missed. Deleting `~/.cache/lucifer/genesis-refs` is always safe, and one cold run fills it again.

| step | cached | cold |
|---|---|---|
| both validation passes, regression, wavefront and examples, concurrent | 458 s | 551 s |
| the regeneration below | 2 s | 2 s |
| total | 7.7 min | 9.2 min |
| the same work in sequence, before this arrangement | 25 min | 25 min |

*Measured 2026-09-03: Apple M3 Max, 12 performance and 4 efficiency cores, gfortran 13.3 from conda-forge, the five jobs at once. Kept as measured.*

Those are the shell recipe's measurements. The pytest suite's first three runs on the same computer took 11.2 to 11.6 minutes. That is a separate observation. The cache state, the computer's load and the check sections were not matched between the two recipes, and the difference is not attributed to anything until they are.

The examples job runs its directories a few at a time. A directory is the unit and never an input file, because the import example's second input file reads the openPMD file its first input file writes. Directories share only the lattice files they read. Every input file's return code, elapsed time and exit line are collected in the worker that ran it. The table is printed after every worker has finished, in the order a one-worker run prints it. An input file that left no outcome at all is printed and fails the job, which is the case a schedule that silently skipped a directory would otherwise pass.

The examples job was measured alone on an M3 Max of 12 performance cores, with no other keystone job running:

| workers | 1 | 2 | 3 | 4 | 6 |
|---|---|---|---|---|---|
| seconds | 390 | 293 | 262 | 255 | 248 |
| peak resident memory (GB) | 0.5 | 0.7 | 0.9 | 1.3 | 1.6 |

*Measured 2026-09-13: Apple M3 Max, 12 performance cores, gfortran 13.3 from conda-forge, twelve threads a run. Kept as measured.*

The default is one worker per four performance cores, at most three, which is three on that computer. One example run is already parallel and draws 8.4 cores on average and 11.7 at its peak, so the fourth worker finds little idle capacity and shortens the job by 7 seconds. Every input file ran on the twelve threads the OpenMP runtime chose for it, which the `work` part of the run header states and the runner does not set. That count is the same at every worker count. The directory, input file, exit status and exit line columns were identical across every schedule from one worker to six, the sequential run included.

Inside a keystone the examples job takes two workers, which the suite passes to it. While the validation suite's check sections ran in sequence the examples were not on the critical path, and capacity they took came from the two validation passes that were. At three workers the examples job finished in 347 s against 570 s at one. Every other job slowed, two runs at each setting. The debug pass went from 694 s to 748 s, the production pass from 472 s to 542 s, the regression suite from 155 s to 245 s and the keystone from 11.6 to 12.5 minutes. With the check sections concurrent the passes finish sooner. At one worker the examples job then finished last, 592 s of a 592 s keystone. At two workers the keystone took 573 s and the debug pass finished last, and the two runs that followed took 579 s and 575 s.

The validation suite's check sections run several at once after the tiers. Each section runs in its own directory under the work directory, with the lattices and reference input files it may read copied in. The source-filter section alone also takes the converted reference it compares against. Nothing a section writes is read by another. The two sections that read the tiers' outputs, thread-independence and tier-comparison, keep their places. The output is printed after every section has finished, in the order the script lists them, each with its own wall time. A results row is written for a pass or a skip and never for a failure, so a results file with a section missing names the section that did not pass. A section that left no record did not run, and that fails the pass too.

Each check a section's script makes is recorded as well as judged. Beside the line it prints, the script calls `checkrec.record` with the check's name, the value it measured, the bound it held the value to, the sense of the comparison and its verdict. A script may add a statement of what the value is, what it is compared with and the reason for the bound, and a paragraph on what its section checks. The validation suite names the file each section records into, and after the section passes it appends those lines to the results file beside the section's outcome, each as `check|` followed by the record as JSON. `report_validation.py` pairs the two builds' records by section and by name and writes one table per section into the generated page, with the statements as numbered notes under the table. `level_number.py` writes each number of that page as a decimal or as a mantissa and a power of ten, and refuses a number that does not read back at its printed digits. The measured levels and the account of what each compares are thus written by the scripts that measured them ([](generated/validation-measured.md)). `report_validation.py` refuses a name recorded twice in one build and a check recorded in one build and not the other. A script run by hand, with no record file named, writes no record and behaves as it did.

The cores a pass may spend are one allocation, `--cpus`, and the sections of a pass spend it once between them. A check run takes four threads, so the allocation over four is the number of sections run at once. Each section hands the allocation over that count to the pools inside its check script through `LUCIFER_CPU_BUDGET` (`tests/scripts/pool.py`). A pass run by hand takes the performance cores. In a keystone the suite hands each pass the full count, the examples two workers, and the regression suite and the wavefront validation one process each. That is above the core count at its widest and is a measured choice. The [device](glossary.md#gl-device) is one resource across both passes, so their device sections take turns under one lock (`tests/scripts/with_lock.py`) while the CPU sections of either pass carry on beside them. The wait is printed. The debug pass waited 17 to 24 s for the production pass's device section on each of four concurrent keystones.

Three keystones before and three after were measured on the same M3 Max, at matched cache state with the computer otherwise idle:

| | before, sections in sequence | after, three sections at once a pass |
|---|---|---|
| keystone wall time (s) | 696, 690, 689 | 573, 579, 575 |
| debug pass (s) | 696, 690, 689 | 572, 578, 575 |
| examples job (s) | 568, 566, 562 | 461, 458, 453 |

*Measured 2026-09-13: Apple M3 Max, 12 performance and 4 efficiency cores, gfortran 13.3 from conda-forge, each pass with the allocation that the text states. The run times from here to the end of the paragraph on the critical path are of the same day and computer. Kept as measured.*

Ordering the tier blocks, below, took the keystone to 523 to 529 s.

The wall times are the comparison. Utilization and memory are supporting observations with one baseline sample, since the sampler failed silently on two of the three baseline runs. The one sampled baseline averaged 978% CPU of the computer's 1600% over the run, and the three concurrent runs averaged 1210%, 1218% and 1217%. Peak resident memory summed over every Lucifer, reference and check process was 4.3 GB on the sampled baseline and on each of the three concurrent runs.

The debug pass alone, with no other job running, took 365 s against 692 s under the old schedule inside a keystone, and its concurrent phase took 233 s.

With both passes reaching their tier blocks at the same moment, eleven single-thread processes each is twenty-two on twelve cores. The block then took 216 to 225 s inside a keystone against 115 s alone. The suite lets the debug pass, which finishes last, through the block first and holds the production pass at its own block until a marker says the first is done (`--tiers-marker` and `--wait-tiers`). The held pass runs its setup meanwhile. The wait is bounded at 900 s and says which way it went, so a pass whose partner died before writing the marker runs its tiers rather than waiting out the keystone. Over three keystones the keystone took 523, 525 and 529 s against 573, 579 and 575 s with the blocks overlapping. The debug block took 168 to 172 s. The production pass waited 169 to 173 s and then took 134 s of its own, and the two passes finished within 5 s of each other. Mean CPU rose from 1210 to 1218% to 1278 to 1319% of 1600%. Peak resident memory fell from 4.3 GB to 3.4 to 3.5 GB, since eleven Lucifer processes run at that moment rather than twenty-two.

Widening one section's allowance was measured and rejected. The spontaneous section ends the debug pass's concurrent phase, and its check script's pool, sized from the four cores a section is given, ran its thirteen-run scan one at a time. With half the pass's cores the section fell from 326 s to 230 to 245 s, and the keystone rose to 626, 637 and 640 s. A section holding half the allocation leaves room for one other beside it rather than two, and mean CPU fell to 1067 to 1121%. The pass was already spending its allocation: its sections reserved 3984 core-seconds of the 3996 a 333 s phase at twelve cores can hold. Moving cores between them gains nothing and removes parallelism. Equal shares stand, and the phase is 328 to 337 s.

The critical path is the debug pass, at 523 to 529 s of a 523 to 529 s keystone, and inside it the concurrent phase, which the spontaneous section at 318 s still ends. The device lock adds 44 to 49 s of waiting in one pass or the other, inside a phase that ends later than the wait does.

Every section runs in every keystone. Nothing in the keystone is behind a flag, and the keystone has no shorter mode. A shorter run that checks less is what a keystone exists to prevent. The suite's `--no-sections` option belongs to the Linux CI job's debug build on a pull request ([](#val-linux-ci)), and `tests/test_keystone.py` never passes it.

The sixth test regenerates the documentation that is generated and requires no diff. Both halves are the check. The diff alone asks only whether someone hand-edited a generated file, and a page that no longer describes the code passes it. The generators are one step, which the suite's regeneration test runs, and [](#dev-regeneration) lists them.

Regenerate then diff checks that the committed generated pages agree with what the current sources generate. It does not detect a page hand-edited in the working tree: the regeneration overwrites the edit, and the diff then compares the regenerated page with the committed one, which agree. The keystone removes such an edit and leaves the tree consistent. What the step does catch is a committed page whose source has moved, or a source that changed without its page being regenerated and committed. A word moved in a routine header fails the diff, which prints the page.

The Linux CI job (`.github/workflows/lucifer-linux.yml`) is a different check, and a green run of it is not a completed keystone. The CI job builds Lucifer's Debug and Release configurations against the conda-forge `bmad` package, a production build of Bmad with no regression suite, and asserts the validation suite's tolerances on each rather than the recorded digits, which belong to the computer that recorded them. The CI job establishes portability and physics agreement within tolerance under those two build configurations. The keystone establishes both builds, all five jobs, the regeneration and agreement with the recorded results, and only the suite above does that. Widening the CI job to the full suite would need a decision about platform-specific numerical expectations, and that decision has not been taken.

The startup-noise generator writes the measured tables of [](startup-noise.md) from the JSON that `tests/scripts/startup_noise.py` commits beside its figures, one file for each line, and the page includes each table from the generated file. `startup_noise.py` runs on demand and never in the keystone, so the regeneration renders the committed record with no run, and the page's provenance table says which commit, build, backend and day measured it.

The spectral generator does the same for [](spectral-field.md): `tests/scripts/spectral_field.py all` measures the propagator and writes the record `docs/generated/spectral/measured.json`, and `report_spectral.py` writes the page's tables, its figures and its three diagrams from that record, each caption carrying the numbers its figure draws. The figures stay out of the diff as the example figures do, and the captions are diffed, so a moved curve fails the keystone through its caption.

The shot-noise generator writes three tables of [](shot-noise.md) from the closed forms in `tests/scripts/shot_noise_ratio.py`, which is arithmetic and takes no run, and the table of the spectrum's bands from the record `docs/generated/shot-noise/spectrum.json`. `tests/scripts/shot_noise_spectrum.py` writes that record. It runs on demand and never in the keystone, since it loads a Gaussian bunch at 48 seeds in each of four ways, the two methods, the [quiet start](glossary.md#gl-quiet-start) with no shot noise and neither, and takes a few minutes on a dozen cores, and it refuses to write a record whose weight load is more than 0.05 from the shot noise in any band. `shot_noise_figures.py` then draws the page's thirteen figures: seven from the closed forms alone, two from the closed forms with measured points, and four from the record. The points of those two figures, `ratio.svg` and `weight.svg`, are the shot-noise rows of the levels page, which `report_validation.py` has written by then. The check's levels are diffed on the levels page, the bands on the generated table, and the figures stay out of the diff.

The undulator-radiation generator draws the seven figures of the record of [](undulator-spectrum.md) and writes their captions and the page's table from `undulator_spectrum.json`, the curves that the `undulator-spectrum` section of the release build's pass wrote in its work directory ([](#val-undulator-spectrum)). Each caption carries the largest differences of its figure at two significant figures, so a curve that moves fails the regeneration through its caption, and the figures stay out of the diff as the tier figures do. The three figures of the formulas alone on that page are drawn by `docs/figures/undulator_spectrum_figures.py`, which is run by hand and reads no run.

The layouts generator runs four small input files with the executable it is handed, in a scratch directory of its own. It prints the hierarchy of eight of the files they wrote: every group, dataset, link and attribute, with no dataset values, and the values of two attributes left out by name, `date` and `softwareVersion`. It writes the page whole after every fixture ran. A failed fixture therefore fails the regeneration test, keeps its log beside the jobs' logs, and leaves the committed page as it was. The independent view of the same files is HDF5's own tool, which shows what the printer does and the values besides:

```
h5dump -H run-000005.beam.h5           # the hierarchy, datatypes and attributes, no data
h5dump -a /lucifer/checkpoint/checkpointFormat run-final.beam.h5
```

The page covers the files the writers produce. The files a check forges to provoke a refusal, a stripped residual or a missing [checkpoint](glossary.md#gl-checkpoint) member among them, are the check's own and are not printed.

The measured levels in this document are written by the validation suite that measured them, so a moved digit is a failing command rather than a discrepancy someone has to notice while reading. The validation suite's `examples` section generates the example pages into its own directory and compares them with the committed ones, so a stale committed page fails that section. The regeneration above is the one write into the tree.

The diff names the Markdown. The figures in `docs/generated/examples/` are committed beside the pages and deliberately excluded. A plotting-library upgrade rewrites every one of them byte for byte without changing any physics, and a check that fails on that is a check that gets switched off. `examples/run_examples.sh` writes them, and the examples check asserts that each page's figure exists rather than what it contains.

The regression suite reports 54 passed and 3 skipped. The build is made in the `bmad-build` environment. The validation suite runs its Python in `bmad-fel-validate`, which also carries the `genesis4` the comparison runs against, from conda-forge and pinned in `tests/environment-validate.yml`. The validation suite takes that one rather than searching PATH, because the levels recorded here belong to the build that produced them. `--genesis <path>` or `$GENESIS4` names a different one, which the version check then has to accept. It refuses whatever does not report the recorded version, however it was named.

The levels here were measured against the Genesis4 4.6.16 release. The validation suite refuses a reference reporting any other version rather than running against it, printing the one it found and the one it wants. The failure it prevents is silent: a different reference moves the recorded digits while every tolerance still passes. Three properties of 4.6.16 are load-bearing. It carries the CODATA electron rest energy, which is also Bmad's `m_electron`. Releases to v4.6.14 carried a value 2.14e-7 above it and loosened the transcription tiers by several percent of their own value ([](genesis4.md) states the constant and the size). And it seeds each stochastic stream from the global slice index, which this project contributed upstream, so noise realizations differ from every earlier release. And it propagates the transverse field on the wavenumbers the transform carries at either grid parity, the correction of [](#val-the-transverse-grid), which this project contributed as well, so the reference inputs run the power-of-two grids the rest of the tree runs. The digits below were re-recorded on each of those migrations, and which of them moved is stated in the changelog with the reason. The regeneration check refuses to absorb a reference change either way: it shows up as a non-empty diff on the generated table rather than as quietly different digits. Only environments this project created are used. An unrelated `devel` environment on PATH once caused an HDF5 mismatch, and the same class of mistake is why the reference's own variant is chosen to match the HDF5 its environment already runs.

Debug and production binaries are never bit-comparable to each other, and only like builds are compared.

(val-second-toolchain)=
### The same checks on a second toolchain

*No keystone measures a number of this section again. Its numbers are those of the first runs of the Linux job, written from 2026-10-23 to 2026-10-30, and are kept as measured.*

Every level in this document was measured on one computer, an M3 Max running macOS, with one toolchain, gfortran 15.3 and clang 21.1 from conda-forge, since a digit depends on the compiler as it depends on the computer. A second platform finds a class of defect the first one hides. Five wake cases once failed on Linux because a steady-state run read past the end of a one-element vector, and the macOS allocator had been answering with a number that happened to work. `.github/workflows/lucifer-linux.yml` builds the debug and the release configuration on Linux and runs the validation suite and the wavefront validation on each. The debug build is what reaches that read, since `-fbounds-check` turns it into a failure rather than a wrong number. The release build is the one users run, at `-O2`.

Both builds are made against the conda-forge `bmad` package with the two cmake lines of [](#building). Bmad ships on conda-forge, so the package is the configuration most users run, and a check against what is delivered reaches more than a check against a configuration only the off-site distribution assembles. The keystone stays on the distribution build, for the reason [](#val-the-keystone-rule) gives.

That run asserts the tolerances and not the digits. A different FFTW and HDF5 give different last digits by construction, so the levels recorded here stay a property of the computer that recorded them. On the debug build's first run all eleven tiers passed, four of them on digits identical to the ones above and seven moved in their last places. On the first run of both jobs, on 2026-10-30, both passed every tier and every check section but the device section, which skipped as it does on any Linux runner. The debug job took 23.7 minutes on a four-core runner, of which the validation suite is 21.8, and the release job 31.6 minutes, of which the validation suite is 28.9. The two jobs run at once, so the run takes as long as the slower one. It runs on every push to the default branch, on demand and weekly, and a later push cancels a run in progress. Bmad's own `ci.yml` builds the whole distribution on every push to Bmad.

The device section is the one section allowed to skip, and it skips there with its reason printed and recorded: a Linux build carries the refusing stub, so it has no backend to judge. The skip keys on what `lucifer --version` answers, which names the backend the build carries and the computer under it, so a computer with a usable backend cannot skip. It skips in both jobs. A results file recording that skip cannot write the generated table, which `report_validation.py` refuses. That table lists every section that ran, and a run one section short would undercount them.

(val-crossidentities-not-reference-files)=
## Identities and reference files

Almost nothing here is checked against a stored expected-output file. A reference file records what the code did once. An identity records what must be true of any correct implementation, and it stays valid when the code is rewritten underneath it. So the checks are conservation laws, closed forms, independent routes to the same number, invariance under a change that must not matter (thread count, weight splitting, a no-op), and refusals that state what they reject.

A check that has never failed on a real defect is untested, so several here carry their own mutation record: what was broken deliberately, and how loudly the check noticed. A measurement without a stated tolerance is not a check, so every number below is paired with the level it is held at.

(val-the-transverse-grid)=
## The transverse grid and its parity

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-device) and [](#val-levels-diagnostics)). The other numbers of the text were written from 2026-09-09 to 2026-11-08 and are kept as measured.*

Every input file the validation suite runs carries a power-of-two transverse grid, and the derived count rounds up to one ([`field.grid_n_pts`](input-reference.md#param-wavefront-grid)), so an input file runs on the CPU and on the Metal field solver unchanged. The LCLS example shows the consequence: 300 slices of 4096 [macroparticles](glossary.md#gl-macroparticle) at grid 128, one input file, and the two backends give 7.407 TW against 7.404 TW on exit power and 253.674 uJ against 253.561 uJ on pulse energy. That is a relative 4.1e-4 and 4.5e-4, inside the device's own 5.1e-4 band. Before the grids moved the same input file derived 127 points on the CPU and 128 on the device, so no such comparison could be made at all.

Those grids are what made a defect in the field solver's propagator reachable. The transverse wavenumbers were built as an offset index, which falls on whole multiples of the fundamental only when the point count is odd. On an even count every mode was propagated half a step out and the constant mode at half a step rather than at zero, and the error grows with the mode. The kernel now builds the wavenumbers the transform carries. On an odd grid the two tables are the same one, so the change is bit-identical there and every digit recorded on an odd grid is unmoved, checked by building both and running one input file in one directory. On an even grid it is a correction of 1.4e-1 peak normalized on the 57 m line at 256 points.

Genesis4 builds the same table the same way, so this was transcribed faithfully and the defect is upstream. The two codes therefore agreed with each other on an even grid, at 1.4e-6, while both were wrong, and no comparison against the reference could find it. The one tier that compares two models of the same thing inside Lucifer found it, the Bmad [seam](glossary.md#gl-seam) against the transcribed [interlude](glossary.md#gl-interlude), since the seam moves the field with `wavefront_drift`, whose wavenumbers were right at both parities.

Until Genesis4 4.6.16 four places held an odd grid for the reference's sake, each saying so where it was written, since a comparison against Genesis4 at levels between 1e-6 and 1e-3 had to run where the reference was right: the five Genesis reference input files under `tests/genesis4/`, the harmonic and phasing checks, and the saturation demo. Against 4.6.15 at 64 and 256 the harmonic tier read 1.4e-3 against a 1e-6 level and the phasing curve 1.0e-6 against the same. 4.6.16 carries the correction, which this project offered upstream, and those four places run powers of two since, the reference input files and the harmonic tier at 256 and the phasing scans at 128. Against 4.6.16 the harmonic tier reads 1.2e-7 at 256 where 255 gave 5.3e-8, the phasing curve 2.4e-8 at 128 where 151 gave 1.9e-8, and each of the eleven tiers stays in its own order: tier1 reads 1.6e-6 at 256 where 255 gave 1.8e-6, and td2_bmad 4.0e-2 where 255 gave 3.4e-2, the number the kernel's correction gave at 256 before the reference carried it. The changelog lists every digit that moved with the grid. Two odd grids remain, both Lucifer's own. `lucifer_smoke_test` with its input-file counterpart stays at 63 to keep the odd-grid path itself under test, since a user may write an odd count and an imported Genesis field can carry one, and the unaveraged coupling probes stay at 129 for the effect of parity measured two paragraphs on. The device refuses an odd grid and names the nearest supported size, which `check_device` asserts.

The other four checks that run Genesis4 compare [loaders](glossary.md#gl-load), formats and short propagations rather than a long field solve, and ran powers of two throughout: the distribution import, the SASE startup cross-check, the beam format check and the device's own Genesis comparison. Their levels measured the reference's defect at even parity. The device's Genesis anchor at grid 64, the CPU's level against the reference on a short planar segment, read 8.4e-7 while both codes carried the defect, 6.4e-5 once Lucifer's kernel was corrected, and 8.4e-7 again against 4.6.16, and the device's own rows against that reference moved from 6.3e-5 to 1.5e-5 on P1 ([](#val-levels-device)). The two startup cross-checks at 256 moved by under 4e-4 in ln ratio.

A power-of-two grid has an effect of parity of its own, apart from the reference. On an even count the axis falls between four cells. A beam on the axis then reads a centred field low by the cell squared over twice the waist squared through the bilinear gather, and the deposit returns the same deficit. An odd count puts a cell on the axis. `check_diagnostics.py` measures that effect on the steady-state example's input file, at its 256 points and at 255 with the cell held, as the exit power's relative difference, and the row is in [](#val-levels-diagnostics). The checks whose reference is an analytic value of a field the beam samples on the grid were each run at both parities of one cell. The unaveraged coupling probes moved by half their tolerance and run on an odd grid for it ([](#val-the-unaveraged-mode-fc)). The in-cone startup moved by a tenth of its tolerance. Its target comes from the startup-noise page's input file on the same 256 points, which today's binary reproduces. The seed containment, the spontaneous capture, the coherent source's limit identity and the harmonic one-step deposit moved by far less. The numbers are in the changelog.

(val-validation-from-one-command)=
## The measured levels of the tiers and of the checks

*Every keystone writes the tables of levels again, on both builds, and they are a page of their own ([](generated/validation-measured.md)). The numbers of the table of attributions were written from 2026-08-01 to 2026-12-15 and are kept as measured.*

The validation suite runs Genesis4 six times (full line and single segment, steady state and time dependent, plus the collective tiers). It converts each chain's initial dumps to openPMD, which is the only format Lucifer reads, runs Lucifer for every tier and check, and prints the largest relative difference of each check. It fails if the genesis4 binary is missing, and likewise without openPMD-beamphysics installed in the validation environment, which performs the conversion. There is no comparison without either, so there is nothing to skip to. Genesis4 must be built with FFTW, since the validation suite runs with `fft_fieldsolver=true`. Lucifer transcribes the FFT solver, and Genesis4's default ADI solver is out of scope.

Both codes start from the same Genesis4 `&write` dumps, so the initial state is bitwise identical and no loader is reproduced. Genesis4 records diagnostics once at the start and once per integration step, with each interlude element being a single step. Lucifer records at the same z positions (per slice, in time-window order, for the time-dependent tiers). The measured levels of the tiers and of the checks are recorded in [](generated/validation-measured.md).

The table below says what the level of each tier means, which the digits cannot say on their own:

| Tier | Attribution |
|---|---|
| `tier1` | The impedance-constant floor. With Genesis4's own constants transcribed it was 2.8e-11, which is what makes the floor an attribution rather than a guess |
| `tier1_unavg` | A measured model difference (sin² ramps against hard edges, no averaging, integrator structure), dominated by the final-field phase. The power curve agrees at 6.2e-3 and per-particle gamma at 3.1e-8, and theta shows a near-constant offset of 5.6e-3 rad with 6.1e-4 rad rms about its mean |
| `tier2_genesis` | The constants floor through full gain. With Genesis4's constants it was 5.9e-8 |
| `tier2_bmad` | A measured transport model difference, located and measured below. The power curve is 1.3e-2 |
| `weight_split` | Fortran against itself, so constants-independent |
| `td1` | The constants floor |
| `td2_genesis` | The constants floor |
| `td2_bmad` | The tier2_bmad transport model difference with slippage interleaved |
| `tdsase` | The constants floor. Exit total power agrees at 1.9e-6 |
| `tdsc` | The epsilon_0-truncation floor of Genesis4's longRange, 8.85e-12 |
| `tdwk` | The impedance floor |

Particle ordering is preserved by both codes (no sorting happens without one4one), so the final dumps compare particle by particle, and not only statistically, in every tier.

(val-tiers-drawn)=
### Figures of the tiers

*Every keystone draws the figures of this section again and writes their captions. The numbers of the text were written from 2026-08-01 to 2026-08-18 and are kept as measured.*

Each tier below is Lucifer drawn over Genesis4, with the difference beneath each curve, and `weight_split` is Lucifer over Lucifer. `tests/scripts/report_tier_figures.py` draws them through `lucifer.plot.compare` from the production pass's work directory, the same function a user calls on a run of their own ([](python.md#python-compare)), and writes each caption's numbers from the arrays the figure draws. The keystone regenerates the captions with the other generated pages and requires no diff, so a curve that moves fails it through its caption. The figures themselves stay out of the diff, as the example figures do, since a plotting library upgrade rewrites every one of them with no physics moving. A difference is divided as its axis label says, and the caption gives the largest in each block at two significant figures, the tier's level, its tolerance and which quantity sets the level. The power and bunching rules are the ones `compare_fel.py` checks, so where the level is the power or the bunching, the caption's number is the level.

```{include} generated/validation-figures.md
```

Every output of the validation suite is written in its work directory, and [](#dev-tier-figure) gives the two commands that draw a tier from a kept work directory. The second figure of `tests/scripts/plot_fel_compare.py` overlays the final field, and it shows what a phase-dominated tier number is made of. For `tier1_unavg` it shows an amplitude overlay indistinguishable by eye, a −0.03 rad on-axis phase offset, and the 6.9e-2 difference localized at the beam center, which is the freshly radiated model-dependent part.

The `weight_split` check is Fortran against itself. It exists because Genesis4 cannot test the weighted paths: its dump format has no weights, so every cross-code comparison sees the uniform case, where a bug like using one particle's weight for all is invisible. Collective observables are linear in the weights, so the split run must reproduce the unsplit one to round-off. The weight-dropping mutation fails this check at 2.4e-1.

(val-tier2-bmad)=
### The difference of the tier `tier2_bmad`

*Every keystone measures the level of the tier again ([](#val-validation-from-one-command)). The other numbers of the text were written on 2026-07-31 and are kept as measured.*

The divergence localizes to the quadrupoles: after the first quad the bunching phase steps by 2.1e-3 rad while the transverse beam sizes still agree to 2.5e-11. The mechanism is the path-length term. Genesis4 advances theta through an interlude element as a single step whose path-length term `(px^2+py^2)/(2 gamma^2)` is sampled once, at mid element (transverse half step, then the theta step, then the second half, in [`TrackBeam::track`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/TrackBeam.cpp#L8) and the drift case of [`BeamSolver::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L13)). Bmad's z advance integrates the same term exactly through the quad map. In a quad px changes substantially across the element, so midpoint sampling differs from the integral at the ~10 percent level of the ~0.01 rad px^2 contribution: the observed 2e-3 rad per quad. Through exponential gain and twelve quads this compounds to the 1.3e-2 power difference at saturation.

The proof is `tier2_genesis`: the identical build with only the interlude model swapped to the transcribed Genesis4 step collapses the difference by six orders of magnitude. Nothing else changes between those runs, so nothing else contributes at that level. Where the two transport models differ, Bmad's is the better one (the exact integral). The validation suite measures the difference against Genesis4. It does not prefer Genesis4's answer.

The residual budget for `tier2_genesis`'s own 1e-8 is rounding differences in the interlude theta advance. Genesis4 evaluates `ks*(1 - 1/beta_z)` per particle (a ~4e-9 cancellation carrying ~1e-16 absolute rounding) inside its RK4 bookkeeping. The transcription evaluates the same expression but sums the step differently. The RK4 collapses exactly when the slope is theta independent, and is collapsed. Multiplied by `ks*L` this is microradians of per-particle phase noise per interlude, amplified through gain. The per-particle theta medians say the same: 6.4e-14 rad for the typical particle, with a chaotic separatrix tail (see below).

(val-transport-maps)=
### The two transverse maps of the averaged model

Recorded on 2026-08-12, before the manual separated its measurements from its explanations, and kept as it was recorded. The averaged model was run with the transverse map of Bmad and with the map that was transcribed from Genesis4 ([](#sec-undbmad)), over the full time-dependent line with 32 slices and 90 records. The largest relative difference of the power along the line was $5.0\times10^{-5}$, and the total power at the exit differed by $3.0\times10^{-7}$. The on-axis intensity differed by $7.3\times10^{-4}$, the spot sizes by $6.7\times10^{-6}$ and the wrapped bunching phase by at most $1.3\times10^{-2}$ rad. The run with the map of Bmad took 3.8% longer. The routine of that map was rewritten on 2026-11-16 ([](performance.md#perf-flash1-cell)), so that this time is that of a routine that has been replaced. The computer, the compiler and the number of threads were not recorded.

### The phase theta in the comparison

*Every keystone prints the differences of the phase again and judges none of them. The numbers of the text were written on 2026-07-31 and are kept as measured.*

The final per-particle theta difference is printed with max, rms and median but does not check the comparison. theta is a bucket phase. At saturation neighboring trajectories separate exponentially, so the worst-particle difference measures Lyapunov amplification and not implementation quality. `tier2_genesis` shows it: median 6.4e-14 rad against max 2.0e-5. Its collective effect is checked, through the bunching curve and the final field.

(val-phase-rate)=
### The rate of the phase and the rounding of Genesis4

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-unaveraged)). The other numbers of the text were written on 2026-12-15 and are kept as measured.*

Genesis4 writes the rate of a particle's phase as `xks * (1. - 1. / btpar0) + xku` ([`BeamSolver::ODE`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L161)). The number `1/btpar0` is within 1e-8 of one at the energy of the [Benchmark1-SASE line](glossary.md#gl-aramis), so its difference from one is rounded at 1.1e-16 of one, and the phase of a particle is rounded by about 2e-7 rad at every step at 0.1 nm. Until 2026-12-15 the averaged push of Lucifer was that expression, operation for operation. The two codes therefore rounded alike, and the tiers held their difference at the floor of the constants.

The averaged push now forms `1 - 1/btpar0` by the identity of Eq. [](#eq-thetarate) of the manual, which takes no difference of numbers near one, and the rate is rounded at 1.1e-16 of `xku`. Under [`run.transport_model = "genesis"`](input-reference.md#param-global-transport-model) the push and the Genesis4 interlude model keep Genesis4's expression. Every comparison with Genesis4 sets that key, as it did before for the maps, so each tier compares the transcription with its source. The routine was compiled again with the two forms in it and rounds differently in the last bit, so that `tier2_genesis` reads 1.365479e-05 on the production build and 1.365605e-05 on the debug build where it read 1.365597e-05 on both, `weight_split` reads 3.5e-13 where it read 3.6e-13, and the other tiers hold the levels they had to the digits of the table of [](#val-validation-from-one-command) or to one unit of the last.

The new form was compared with Genesis4 once, on 2026-12-15, under the transcribed maps and before the key kept Genesis4's expression. The comparison then holds the rounding of Genesis4:

| Tier | Level with Genesis4's expression | Level with the identity |
|---|---|---|
| `tier1` | 1.568854e-06 | 2.552361e-04 |
| `tier2_genesis` | 1.365597e-05 | 3.968597e-04 |
| `td1` | 8.357080e-07 | 1.752983e-05 |
| `td2_genesis` | 2.293948e-06 | 8.541511e-05 |
| `tdsase` | 2.365384e-06 | 8.264439e-05 |
| `tdsc` | 2.373113e-04 | 2.409215e-04 |
| `tdwk` | 8.949320e-07 | 4.908073e-06 |

In `tier1` the power curves of the two codes then agree at 4.6e-6 and the level is the final field's. The phases of the particles differ by a median of 4.1e-6 rad with an rms of 1.8e-6 rad about the mean, so that the rounding of Genesis4's expression has a mean as well as a spread. `tier1` would leave its tolerance of 1e-4 if it ran the identity, which is why the key keeps the expression for it.

The planar steady-state tier of [](#val-harmonic-fields-and-the) shows what that rounding radiates. Its third harmonic starts dark in a quiet beam, whose [beamlets](glossary.md#gl-beamlet) cancel the harmonic's bunching. Genesis4 gives 1.93e-4 W of third harmonic at the exit of the segment, and Lucifer with Genesis4's expression gives the same to the tier's level. Lucifer with the identity gives 1.11e-10 W. The third harmonic of that Genesis4 run is therefore the radiation of the rounding of the phase, six orders above what the run radiates without it. The quantity under the root holds the field's term at the particle's own phase, so the particles of a beamlet round differently once the seed acts on them, and their third-harmonic bunching no longer cancels.

`check_unaveraged.py` holds the identity in both modes by the response of the exit power to the current ([](#val-the-unaveraged-mode-fc)). With Genesis4's expression the averaged run failed the first of its two rows at 4.0 against 3e-2: the central differences of the power at steps of 1e-8 and 1e-7 of the current had the wrong sign. With the identity the two rows are in [](#val-levels-unaveraged). The measured numbers of the examples, none of which sets the key, changed by 1e-5 to 1.5e-3 with the identity, and those of the three inputs of `examples/space_charge` that radiate from rounding alone, at 1e-15 W, by up to a factor of two.

(val-mutations)=
### Mutations of the source

*The mutations of this section were made by hand in the source, and no keystone repeats them. Their numbers were written from 2026-07-31 to 2026-08-11 and are kept as measured.*

Mutations verify these checks. Dropping the factor 2 on the source term fails tier1 at 3.5e-1. Dropping the conjugation in the field gather fails at 2.8e-2. Using one particle's weight for every deposition, invisible to every Genesis4-based tier, fails the split-weight check at 2.4e-1. One sensitivity was knowingly traded away with the move to Bmad constants. The near-degenerate replacement of `sqrt(faw2)` by `faw` in the deposition is a 1.5e-10-level effect that the transcription-era 1e-10 check caught. It now sits below the 2e-6 constants floor and is not detectable by the Genesis4 comparison. Recovering that class of sensitivity is a job for Fortran-against-Fortran regression baselines (the weight_split pattern) and not for tighter Genesis4 checks.

The time-dependent checks were mutation-tested the same way. A slippage rotation that never fires fails td1 at 1.0e10 (elementwise per-slice power). Zeroing the wrong slice at rotation fails td1 at 1.0e9. Dropping the drift autophasing fails td2_genesis at 1.9e8. The fourth sensitivity is a measurement rather than a mutation. Guarding the end-of-lattice autophasing the way the mid-lattice case is guarded (one wavelength short on the final step) fails td1 at 0.84 of the final field, which is how Genesis4's unguarded `+1` on the final step shows. The elementwise per-slice power comparison is what makes these loud. A one-slice misalignment puts finite power against near-vacuum slices, so the failure signature is orders of magnitude and not percent.

The element-parameter path was mutation-tested the same way. A spurious `1/sqrt(2)` on the helical aw (the rms-convention error, exactly the mistake a translator would make) kills the gain outright and fails tier1 at 1.0 relative. Deriving helicity from the wrong attribute (element key instead of `field_calc`) fails identically. Removing the `b_max` assertion is caught by the refusal check. The lattice still dies, but on an unrelated downstream message instead of the assertion's own, which the check's grep rejects.

The thread-independence check catches its class too. Reintroducing a shared source accumulator across slices (the state of the code before the parallel step was merged) puts the 1-thread and 8-thread runs apart by 7.0 relative in power, while the mutated 1-thread run is identical to the pristine one. That is the defining property of this bug class: invisible to every single-threaded check, every Genesis4 tier included, and caught only by comparing across thread counts.

(val-shot-noise-under-weights)=
## Shot noise under weights

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-shot-noise), [](#val-levels-sase-startup) and [](#val-levels-import)).*

The [shot noise](glossary.md#gl-shot-noise) of a load is described in [](#sec-noise), and [](shot-noise.md) derives its level in closed form for the two methods of the loader, the weight load and the first-order [kick](glossary.md#gl-kick-noise). Two sections of the validation suite check it. The section `shot-noise`, `tests/scripts/check_shot_noise.py`, compares loads of many seeds with the closed forms and involves no reference code. The section `sase-startup`, `tests/scripts/check_sase_startup.py`, compares the power at start-up with that of Genesis4, where each program loads its own beam with its own random numbers. Their tables on the page of levels, [](#val-levels-shot-noise) and [](#val-levels-sase-startup), state what each check compares and give its level.

The tables of `shot-noise` are in nine parts. Under the first-order kick the noise is held to its closed form at the kicked harmonics, for a [beamlet](glossary.md#gl-beamlet) of many electrons, of few and of less than one, with equal and with unequal weights of the beamlets ([](#val-levels-shot-noise-first-order)), and for the loads whose groups the loader did not make ([](#val-levels-shot-noise-other-loads)). The weight load is held to its level, to the charge of the input file and to the statistics of a draw of whole electrons ([](#val-levels-shot-noise-weight)). A slice of several wavelengths is held to a load over all of its periods ([](#val-levels-shot-noise-slice-fill)). The number of beamlets of a slice of little charge is held to its rule ([](#val-levels-shot-noise-fewer-beamlets), [](#val-levels-shot-noise-unreduced-slices)). The size and the number of the beamlets that the loader derives where the input file states none are held to their rules ([](#val-levels-shot-noise-beamlet-size), [](#val-levels-shot-noise-particle-count)). The last part compares the power within an angle as the statistics file records it with that of the field file ([](#val-levels-shot-noise-mode-split)).

These checks are statistical, since the random numbers of a load are its own. The [tier](glossary.md#gl-tier) `tdsase` is their complement: Genesis4 generates the beam with its noise and writes it, and both programs track the same particles from a dark start through the whole line, so that start-up from noise is also compared element by element. The two programs discretize the transverse plane and the load in the same way, and the tiers fix one grid and one number of particles, so that no check of this section detects a dependence of the SASE power on either. That dependence is measured in [](startup-noise.md). The script `tests/scripts/shot_noise_monte_carlo.py` evaluates the closed forms by a draw without a run of the program, and no keystone runs it ([](shot-noise.md#shot-monte-carlo)).

Three mutations of the source each failed the check that was written for it, and the changelog entry of 2026-12-21 records their levels with the other numbers that this section gave from one measurement ([](changelog.md)).

(val-the-load-path)=
## The load path

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-load) and [](#val-levels-beam-format)).*

One path loads the beam from a bunch that `beam_init` generates or that `beam.position_file` names, and [](#sec-loading) describes it. The section `load` of the validation suite, `tests/scripts/check_load.py`, checks the load against the bunch, and the section `beam-format`, `tests/scripts/check_beam_format.py`, checks the files of a beam and of a field. Their tables on the page of levels, [](#val-levels-load) and [](#val-levels-beam-format), state what each check compares and give its level.

The tables of `load` are in four parts. The keep mode is held to the bunch that it retains, to the charge of the bunch and to the placement of its copies within their slices ([](#val-levels-load-keep)). Loads that already have noise, and a dump in slices that is named as a bunch, must be refused ([](#val-levels-load-refusals)). The power at start-up of a Gaussian bunch inside a cone of angles is compared with that of a flat [window](glossary.md#gl-window) ([](#val-levels-load-in-cone)). A steady state that is stated by its current, [`beam.current`](input-reference.md#param-beam-current), must have that current, and a charge with no length must be refused ([](#val-levels-load-steady-state)). The first two parts and the last are exact. The third is one draw of the shot noise at one [random seed](glossary.md#gl-seed-random) or the mean of four, and its bound is wide accordingly. The mean over twelve seeds is recorded in [](shot-noise.md#shot-min-measured).

Of the tables of `beam-format`, the part on a field file that is read as an import belongs to this section ([](#val-levels-beam-format-field-import)). A file that another program wrote may state its samples and its grid in other units, with the factors `unitSI` and `gridUnitSI`, and may hold a `y` component that is shaped unlike `x`, neither of which a file of this program does. The part holds that the factors are applied, that the second file is refused, and that the [source filter](glossary.md#gl-source-filter) of a run that imports its field takes its cutoff from the spacing of the file, as the description of `field.file` in [the input reference](input-reference.md) states. The other parts of `beam-format` are the subject of [](reading-output.md).

The checks of the load do not cover the [resampler](glossary.md#gl-resampler) and the electrons mode, which have sections of their own ([](#val-distribution-import-a-bunchstruct), [](#val-electron-load)). The defects that these checks were written for are recorded in the changelog entries of 2026-09-12 and of 2026-11-24, and the entry of 2026-12-21 records the other numbers that this section gave from one measurement ([](changelog.md)).

(val-electron-load)=
## The electrons load

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-electron-load)).*

The electrons mode, `beam.load_mode = "electrons"`, is described in [](electrons-mode.md). The section `electron-load` of the validation suite, `tests/scripts/check_electron_load.py`, holds the load to the properties of independent electrons. Its tables on the page of levels, [](#val-levels-electron-load), are in fifteen parts, each with a paragraph on its runs, and state what each check compares and give its level.

For a described bunch no reference code enters. The `one4one` load of Genesis4 is the same physics from another generator, and a comparison with it could hold only the statistics that the checks hold already. For a bunch file the load is compared with the `one4one` import of Genesis4, which enlarges the particles of the file by another rule ([](electrons-mode.md#el-file-genesis)).

Together the checks establish the following. The number of the particles is the charge over $e$ and their weights sum to the charge, for a described bunch, for a file, for a file of unequal weights and for a file in a stated window. The phases have the noise of independent electrons at the harmonics and between them, and the sums of neighboring slices are uncorrelated. The electrons drawn from a file have in each slice the share of the charge of its candidates and the covariance of Eq. [](#eq-el-draw), with and without the kernel, and the fit removes a chirp of the energy and follows a mean that is curved over the sampling window. The sampling window is the length that Eq. [](#eq-el-window) gives, where the number of particles limits it and where the cooperation length does. The keys that the mode does not read are refused. A run with migration gives the same beam and field at 1 thread and at 8 and under either schedule of the loops over slices, and the pass in threads leaves the slices of the serial pass.

Two checks compare the pulse energy after one undulator, as means over 8 seeds: of the electrons mode with the weight load, and of the electrons drawn from a file with those of the described bunch. Their bound of 0.3 on the ratio is five standard errors, which a level of the noise wrong by a factor of two would not pass. The comparison over the whole line and 48 seeds is in [](electrons-mode.md#el-compare). The checks do not determine the dependence of the gain on the number of particles of a file or on the form of the bunch, which the records of [](electrons-mode.md#el-file-measured) measure, and no check judges the time of the migration pass ([](electrons-mode.md#el-measured)). The changelog entry of 2026-12-21 records the numbers that this section gave from one measurement ([](changelog.md)).

(val-distribution-import-a-bunchstruct)=
## The resampler of a bunch

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-import)).*

The resampler, which loads a bunch from a file into the slices of the sample mode, is described in [](#sec-import). The section `import` of the validation suite, `tests/scripts/check_import.py`, compares it with the `importdistribution` of Genesis4 on one bunch that both programs import. Its table on the page of levels, [](#val-levels-import), states what each of its checks compares and gives its level.

The random numbers of the resampler are those of Bmad and not those of Genesis4, and the checks are divided accordingly. Where no random number enters, a check is held to rounding: the current of each slice against that of Genesis4, the invariance of the import when every particle is divided into two coincident copies of unequal weight, the agreement of the two routes by which a bunch reaches the resampler, and the identity of a tracked run at 1 thread and at 8. Where a random number enters, a check is statistical: the Twiss parameters and the emittance of the central slices against those of the description, and the power at start-up against that of Genesis4, where each program resamples the file with its own random numbers. Two further rows compare the current of the loader of a described bunch, and of the import of the same bunch, with the Gaussian of the description.

The checks do not cover the keep mode and the electrons mode, which do not pass through the resampler ([](#val-the-load-path), [](#val-electron-load)). No check compares the particles that the deletion and the interpolation give with those of Genesis4, since the random numbers of the two programs differ. The assignment of the phase over one spacing of a beamlet was replaced by an assignment over the whole wavelength, and every check passed. The two are equivalent, since the copies of a beamlet make a phase that is uniform over the wavelength uniform over one spacing as well. Three other mutations of the source each failed the check that was written for it, and the changelog entry of 2026-12-21 records their levels ([](changelog.md)). The example `import` runs the resampler on a bunch that Bmad generates and tracks the beam from a dark start through the whole line.

(val-slice-migration-under-weights)=
## Slice migration under weights

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-migration)).*

[Slice migration](glossary.md#gl-migration), `run.migrate`, is described in [](#sec-migration). The section `migration` of the validation suite, `tests/scripts/check_migration.py`, checks the pass on beams of weighted macroparticles. Its table on the page of levels, [](#val-levels-migration), states what each of its checks compares and gives its level.

Genesis4 migrates only under its `one4one` load, so that no check of the section compares with Genesis4, and each is an identity of the pass. Together the checks establish five properties. The charge in the window and the charge dropped at its ends sum to the initial charge at every record. The weighted phasor of the whole beam is continuous through every pass. After the last pass the phase of every particle lies within the window of its slice. A pass over a beam whose phases do not move changes no bit of the output. A pass at the end of an undulator that is displaced by its `z_offset` reads the phase that the undulator has restored ([](#val-phasing-between-segments-measured)). A pass that does not adjust the position of a moved particle has the first two properties and not the third.

The first run of the section sets `run.migrate_check`, under which the pass in threads and the serial pass are compared bit for bit at every pass. The same comparison on a beam of independent electrons, and the identity of a run with migration at 1 thread and at 8, are checks of [](#val-electron-load). The checks of the pass on the device are in [](#val-device).

The checks do not determine the radiation that migration adds to a load of beamlets, which is measured in [](migration.md#mig-measured). Three mutations of the source each failed the check that was written for it, and the changelog entry of 2026-12-21 records their levels ([](changelog.md)).

(val-wakes-and-space-charge)=
## Wakes and space charge: kernels, convolution and the solvers

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-collective) and [](#val-levels-tiers)).*

The wake of the chamber and the space charge are described in [](#sec-wakes) and [](#sec-spacecharge). Both are transcribed from Genesis4, and they are compared with Genesis4 by the tiers `tdwk` and `tdsc` ([](#val-levels-tiers)). The checks of `tests/scripts/check_collective.py` involve no run of Genesis4. They compare runs of Lucifer with one another or with a closed form, and they are in seven parts:

- the energy of a cold beam, which changes by the work of the wake alone ([](#val-levels-collective-energy)),
- the evaluation of the convolution again after the [slice migration](glossary.md#gl-migration) has changed the current, by a move between slices ([](#val-levels-collective-stale-wake)) and by a loss of charge from the window alone ([](#val-levels-collective-drop-only)),
- the independence of the fields from the division of a particle into coincident copies ([](#val-levels-collective-charge)),
- the long-range field of a slice of one particle, which is the field of a point charge ([](#val-levels-collective-long-range)),
- the refusal of a short-range solve that has no radial scale and of a grid outside its domain ([](#val-levels-collective-refusals)),
- the short-range solve on a slice whose charge is at one transverse point ([](#val-levels-collective-collapsed)).

Together the parts establish that the rate of energy loss is applied as the run records it, that it follows the current of the window, and that the two solvers act on the charge of a slice and not on the number of its macroparticles. They include the states of a slice that the migration produces: no charge, one particle, and charge at one transverse point.

The parts do not compare a wake function or the short-range field with a closed form. The accuracy of the three wake functions and of the two fields rests on the tiers, and the resistive-wall wake function is compared in addition with the wake routines of Bmad ([](#val-bmad-element-wakes-across)). The agreement of a tier with Genesis4 is limited by the constants of Genesis4, whose collective routines contain constants of fewer digits than its FEL routines. The bound of each tier allows for the term that the tier enables:

| Term | Constant of Genesis4 | Relative difference from the constant of Bmad | Tier |
|---|---|---|---|
| resistive-wall and geometric wake functions | `vacimp = 376.73` | 8.3e-7 | `tdwk` |
| roughness wake function | `e = 1.6e-19`, `eps0 = 8.854e-12` | 1.4e-3 of that function | `tdwk` |
| long-range space charge | `eps0 = 8.85e-12` | 4.7e-4 | `tdsc` |

(val-bmad-element-wakes-across)=
## Bmad element wakes across the whole bunch

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-seam-wake), [](#val-levels-collective) and [](#val-levels-diagnostics)).*

The method and the conventions of Bmad are described in [](#sec-seamwake). An element with a short-range wake of Bmad acts on the whole window: the slices are concatenated into one bunch, and the wake routines of Bmad are applied to that bunch without change. The checks of `tests/scripts/check_seam_wake.py` therefore test what Lucifer supplies, which is the position and the charge of every particle in the coordinate of the window and the place at which the kick is applied. They are stated in [](#val-levels-seam-wake). Each kick is the difference between a run with the wake and the same run without it.

Together the checks establish four properties:

- The direction of the window is that of Bmad. The kick of a constant wake follows its closed form in the charge ahead of each slice, no particle ahead of all charge is kicked, and the chamber wake of `wake.on` acts on the same slices.
- The amplitude is that of the wake function, for a table as for a pseudomode. The resistive-wall wake function of [](#sec-wakes), given to Bmad as a `z_long` table, produces the kick of a convolution of the same table with the particles. On a beam that the slices resolve, that kick agrees with the rate of energy loss of `wake.on` within the deficit of half a slice at the head of the window that [](#sec-wakes) derives.
- The kick is linear in the charge and does not depend on the division of a particle into copies, and a run does not depend on the number of threads.
- The wake of an element that a superposition divides is applied once.

A slice is filled over its whole length ([](#sec-quiet)), so that neighboring slices touch. Four of the checks are stated for slices that touch, and the notes of the table give the form of each.

Two identities of the energy under the chamber wake are checked with the collective terms ([](#val-levels-collective-energy)). The rule for an element of zero length ([](#sec-seam)), and an element with a wake that is divided while `bmad.sr_wakes_on` is off, are checked by `tests/scripts/check_diagnostics.py` ([](#val-levels-diagnostics)).

The checks are of a longitudinal wake on an undulator of one step and on a pipe that follows it. They include no transverse wake and no wake in an interlude under the interlude model of Genesis4. The kick of the pipe is compared with that of the same pipe undivided and not with a closed form.

(val-the-unaveraged-mode-fc)=
## The unaveraged mode

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-unaveraged) and [](#val-levels-diagnostics)). The other numbers of the text were written from 2026-08-18 to 2026-12-18 and are kept as measured.*

The [ledger](glossary.md#gl-ledger)'s closure depends on the order inside a [substep](glossary.md#gl-substep), and the order was wrong for a field that diffracts. The source was added to the record after the diffraction. The beam was charged the cross term against the field the kick read while the record gained the cross term against the diffracted field, and the difference is first order in the substep's diffraction phase. The broad seed the ledger check used diffracts little in a substep and closed at 1.0e-5. A seed of 100 um waist left 1.2 percent of the turnover in the ledger at 20 substeps a period and 0.6 at 40. The source is now added to the record the kick read and the pair diffracts together, on the CPU, in the [FP32](glossary.md#gl-fp32) [twin](glossary.md#gl-twin) and in the device's solve, whose first pass adds the fixed-point source as it reads. With every column of the ledger the sum of the 100 um seed closes at rounding at 20 and at 40 substeps, as that of the broad seed does, at the levels in [](#val-levels-unaveraged). The sum of the beam's energy and the field's alone closes at the deposit's own energy on both seeds, which halves from 20 to 40 substeps ([](#val-energy-change)).

Closure is not order. The record the step advances is the substep's midpoint field, and the segment's own planes are half a substep from it. The record is therefore carried onto the midpoint at entry and back at exit, and a frame written inside the segment is carried back for the write. Before those carries the record kept its plane's name and not its plane. A fixed-grid refinement of a diffracting seed then converged at first order in the complex field and the particle energies alike, at 20 to 160 substeps a period. `check_unaveraged.py` refines the 100 um seed on a fixed grid and reads the error of each resolution against the finest. The field sits at 2.0e-8, 2.9e-9 and 6.8e-10 at 20, 40 and 80 substeps a period, the particle energies at 6.0, 0.38 and 0.024 eV. The observed orders between the resolutions are in [](#val-levels-unaveraged), with a floor of 1.7 on the first pair.

A frame written inside the segment is carried back onto its plane on a scratch copy, and the live record is not touched. The first version carried the live record back and forward again, two transform pairs whose rounding left 5e-15 of the field behind in the continuing run. Across 48 mixed-line cases with frames on against off no particle moved, and the field moved by that much. A diagnostic that steers the run it observes by a little is the same failure as one that steers it by more, so the copy is taken. The whole-window frame of an averaged element keeps its in-place rotation, which is a permutation and exact. `check_unaveraged.py` runs the mixed line with frames every 0.1 m, five of them inside the unaveraged segment. `check_device.py` runs the one-plane and two-plane unaveraged input files on the device and the CPU. Each holds the final beam and field identical to the bit against the same run with no frames.

The physics, conventions and provenance are in the manual, [](#sec-unaveraged). MINERVA (Freund and van der Slot) is the published existence proof for this physics. Only its published work was used, and nothing here is compared against a MINERVA run.

`fel_method = unaveraged` is per element, so unaveraged segments mix with averaged ones in a single line. It integrates the particles through the undulator's real field, the full Newton-Lorentz quiver, by RK4 at `run.unaveraged_steps_per_period` (default 20, floor 10 on the convergence measured below). The radiation field enters as a Strang-split kick, and the source is built from the actual quiver current. Nothing from the averaged coupling path appears in it (the validation suite greps `fel_und_coupling|faw` out of the module), so the averaged mode's inputs become measurements. Entry and exit are sin² amplitude ramps (`run.unaveraged_ramp_periods`, default 2) with continuous slope, so the quiver vanishes at the segment ends where the averaged and unaveraged momentum conventions coincide. The beam carries a `quiver_in_px` convention flag that every averaged and seam entry asserts. In a mixed line those handoffs happen at real internal boundaries, and the mixed-line check exercises them. The ledger is conserved on the middle segment, the mixed-against-averaged exit is compared, and a wake on the unaveraged segment is refused. The mode is parallel over slices with the averaged path's guarantees, and the validation suite checks that results are bit-identical across thread counts. Wakes, space charge and element wakes are refused. Each run writes `<out_root>.ledger.txt`.

`check_unaveraged.py`, in the validation suite, measures these, self-referenced or closed-form, and the levels are in [](#val-levels-unaveraged) and, for the frames, [](#val-levels-diagnostics):

- the energy ledger on the strong-seed probe, and on the 100 um seed at 20 and 40 substeps a period,
- the ledger with every column, on the same probes, at a seed of 10 kW, and at 10 kW with radiation damping on,
- the ledger's internal consistency, the kick side against the realized beam change, at seeds of 100 MW and of 10 kW,
- the order of the split,
- the ballistic dark run (B does no work), with the ramp handoff of emittance, orbit and mean px,
- fc against the closed forms for the planar and helical fundamentals and the planar third harmonic,
- the convergence of fc with the steps per period,
- the full-segment gain curve against the averaged default,
- a frame's own bunching and transverse centroid against the stats row's,
- the exit power against the current at relative steps of the current from 1e-12 to 1e-6.

The last of these holds the rounding of the push. The segment of the gain curve runs at 3000 A and at that current changed by relative steps of 1e-12 to 1e-6 of both signs, and the response is the central difference of the exit power over twice the step. A change of the current of one part in 1e-12 changes every particle's charge and nothing else at the start, so the exit power of a run whose arithmetic is rounded at the size of its quantities changes in proportion, by the response times the step. The first row holds the response at steps of 1e-9 to 1e-7 against that at 1e-6. The second holds the change of the power at steps of 1e-12 to 1e-10 against the response times the step. Until 2026-12-15 the push formed the rate of the lag as the difference $\gamma/u_s - 1/\beta_0$ of two numbers within 1.3e-8 of one, whose rounding is 1.7e-9 rad a stage at 0.1 nm. That rounding changed with the last bit of any input: a step of 1e-10 of the current changed the exit power by 1.4e-6 of itself, and the response at a step of 1e-9 was 1.9e3 times that at 1e-6, whose sign was wrong. On that program the two rows read 1.9e3 and 1.4e-6 against their bounds of 3e-2 and 1e-11. The push now forms each term less one in closed form (Eq. [](#eq-unavgrate) of the manual), and the rows hold the levels in [](#val-levels-unaveraged). The averaged run of the same segment is held by the same two rows, and [](#val-phase-rate) gives what they showed of the averaged push.

Two choices on merit depart from the references' conventions, and both are measured. The source deposits with `1/u_s` (and not Genesis4's averaged `1/gamma`), making kick and source exact energy duals. The sum of the beam's energy and the field's then closes 65× closer than with `1/gamma`, at the deposit's own energy ([](#val-energy-change)), while the period-averaged limit moves only ~5e-9. The magnetic push is explicit RK4 because fourth order is what makes fc measurable at the table's level with 20 steps/period. Its non-symplecticity is measured at gamma exact / emittance ≤ 3.3e-6 over the longest Benchmark1-SASE segment (266 periods, 5320 steps), and the ballistic check holds it should production-length unaveraged runs appear.

The JJ Bessel factor and its h=3 counterpart emerge from the raw dynamics at the level in [](#val-levels-unaveraged), the first independent check on `fel_und_coupling`'s closed forms, and on the harmonic-load rule. The beamlet quiet start cancels every harmonic below `beamlet_size`, so `nbins = 8` is quiet at h=3 and no quadrature load is needed for this measurement. The h-probe is the same undulator with the field at `lambda1/h`: the mode is harmonic-agnostic.

Each mutation fails its named check. Flipping the E·v kick sign fails the ledger at 2.0 (energy created) and the gain comparison at 0.69, while the magnitude-blind fc checks pass it, which is why the ledger is check zero. A hard-edge entry (`run.unaveraged_ramp_periods = -1`, the explicit sentinel) fails the orbit-handoff check at 3.2e-5 m, 19 sigma of the probe beam. Note: the exit momentum re-absorbs the quiver at integer-period lengths, so the orbit, and not the exit mean px, is the reliable instrument. Skipping the exit handoff flag is refused at the first seam element.

The ramp phase jump at each segment end compensates the slippage the [ramps](glossary.md#gl-ramp-end) lose against the hard-edged contract. Without it, the per-segment ln-power deviation against the averaged mode over the six segments of the Benchmark1-SASE line is 0.0000, +0.08, +0.005, +0.02, +0.01 and +0.13. The first segment is immune, since nothing is bunched yet. Compensating continuously inside the ramp instead changes the gain by -0.9% on the first segment, doubling with ramp length, so the jump is discrete and at the ends.

The ramps also shorten the length over which the field of the undulator is coupled to the beam, and the jump does not compensate that. At the default ramps of two periods the power was lower by about 2% in $\ln P$ for each segment of 266 periods of the Benchmark1-SASE line, and the loss increased with the length of the ramps. This number was recorded before the manual separated its measurements from its explanations, and it is kept as it was recorded. Its day, its build and the number of its runs were not recorded with it.

Under the spectral propagator ([](spectral-field.md#spectral-unaveraged)) the record step's substeps diffract each slice at $k_0$ as they do, and after them the kernel's remainder at $k_0 + \kappa$ and the ramp run once over the window and its [pad](glossary.md#gl-pad), where the [walk](glossary.md#gl-walk) rotates the record under the slice propagator. The form with the kernel and the ramp at every substep was measured on the mixed line and not taken, at 1.3e-1 of the peak field from the slice propagator's run and 3.5 times the walk, where this form sits at 5.4e-2, the level the all-averaged twin's own two runs set, 4.5e-2. The ledger under the ramp counts the pad's planes in its field column and the energy the sponge removes in its escaped column. Light between the window's head and its next crossing sits in the pad and in neither of the other columns, up to a plane's energy at a time and 12 percent of the eight-slice window's field at a record, so a ledger on the bank's count read 1e-2 while a seeded window without charge conserved its energy to 2e-8. Read on the pad, the ledger closes at the level in [](#val-levels-unaveraged). The section runs the line of the mixed-line check on the time-dependent window under the propagator: the ledger's closure with its rows confined to the unaveraged segment, the exit power against the slice propagator's unaveraged run, and the refusals of the device with the mode, since the device's unaveraged kernels step the slice propagator, and of a field coarser than the slice, whose message names the slice. The FP32 twin without the device is refused under the propagator as it is for the averaged mode.

(val-unaveraged-kept)=
### Statements kept from the physics manual

Three measurements of the unaveraged model stood in the physics manual and in no record. They were made before the manual separated its measurements from its explanations, and they are kept here as they were stated. Their days, their builds, their computers and the numbers of their runs were not recorded.

- A step of the unaveraged model took about 30 times the run time of a step of the averaged model.
- On the saturation demo ([](#val-the-saturation-demo)) the power of the unaveraged run grew about 2% per meter faster in $\ln P$ than that of the averaged runs. The difference did not depend on the number of particles or on the number of substeps in a period.
- A symplectic integrator of second order required about 100 steps in a period for the accuracy of the coupling factor that the fourth-order Runge-Kutta method reaches with 20.

The two planar probes of the measurement of the coupling factor have 12 and 20 periods, each with ramps of two periods (`tests/bmad/unavg_probe_planar_a.bmad` and `tests/bmad/unavg_probe_planar_b.bmad`).

(val-energy-change)=
### The energy of a record step, and the ledger at a weak seed

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-unaveraged)). The other numbers of the text were written on 2026-12-16 and are kept as measured.*

Until 2026-12-16 the unaveraged step formed $\gamma$ from the stored $p_z$ at the entry of a record step, added each kick to it, and formed $p_z$ from $\gamma$ at the exit. The ledger formed the energy of a particle as $\sqrt{\hat P^2 + 1} - \gamma_0$, and `apply_radiation` added its loss through $\gamma$ as the step did. Each of these rounds at the last digit of $\gamma$, 1.8e-12 at the energy of the Benchmark1-SASE line, for every particle in every record step and whatever the size of the kick. The ledger therefore closed only where the exchange of a record step was large compared with that rounding. The step now adds the sum of its kicks to $p_z$ by Eq. [](#eq-unavgenergy) of the manual, the ledger forms $\gamma - \gamma_0$ from $p_z$, and `apply_radiation` adds its loss in the form of the step.

The table gives two rows of the ledger of the helical probe of `check_unaveraged.py` (`unavg_probe_helical_b.bmad`, a steady state of 3000 A, 20 substeps a period, a seed of 400 um waist) as a function of the power of the seed. The first is the sum of every column, $E_{\mathrm{beam}} + U + U_{\mathrm{esc}} - U_{\mathrm{sp}} + E_{\mathrm{rad}}$, and the second the kick side against the realized change of the beam's energy, the internal row. Each is given over the turnover of the field, $\sum|dU|$, which is proportional to the power of the seed and is 2.15e-17 J at 100 MW. The runs are of the production build (gfortran 15.3.0) on 2026-12-16, of the program before the change (commit 82fb99d) and after it.

| Seed | Row | Before | After |
|---|---|---|---|
| 100 MW | every column | 1.18e-5 | 5.4e-8 |
| 100 MW | internal | 1.48e-5 | 5.6e-10 |
| 10 kW | every column | 3.6e-2 | 8.9e-7 |
| 10 kW | internal | 9.2e-2 | 3.7e-6 |
| 1 W | every column | 2.8e2 | 6.1e-3 |
| 1 W | internal | 1.0 | 2.1e-2 |
| 10 kW, radiation damping on | every column | 5.5e-2 | 5.5e-6 |

After the change the rows grow as the inverse of the power of the seed, which is the rounding of $p_z$ over a turnover that falls with the power. With radiation damping on, the radiated energy is 1.9e9 times the turnover at 10 kW, and the row is 2.9e-15 of the radiated energy. The form of the step and the form of the ledger are both required. With either alone the rows at 100 MW and at 10 kW stayed within a factor of four of their values before.

The sum of the beam's energy and the field's alone, which the first row of the check holds, is 1.27e-5 of the turnover at 100 MW and 1.25e-5 at 10 kW after the change. That level is the deposit's own energy, the column $U_{\mathrm{sp}}$, which is 1.277e-5 of the turnover at 20 substeps a period on this probe, and 1.282e-5 at 20 and 6.40e-6 at 40 on the seed of 100 um waist. Before the change the row read 5.9e-6 at 100 MW, which was that term less a rounding of nearly its size, and this page gave the level as the floor of the conversion between $\gamma$ and $p_z$. The sum with every column on the seed of 100 um waist closes at 3.8e-9 at 20 substeps a period and 6.1e-9 at 40, where it closed at 3.9e-7 and 4.5e-7.

The time-dependent ledgers of the suite start from noise, where the exchange is small, and each is the sum of every column. On the production build that of `check_unaveraged.py` closes at 4.5e-13 of its turnover where it closed at 5.4e-10, that of the mixed line under the spectral propagator at 1.1e-11 where it closed at 3.1e-9, that of the crossed undulator at 3.8e-12 where it closed at 2.3e-9, that across the chicane at 1.5e-13 where it closed at 2.8e-11, and that with radiation on ([](#val-spontaneous-emission-the-two)) at 1.3e-14 where it closed at 1.7e-12. The dark run of the ballistic check, in which no kick acts, leaves the energy of every particle unchanged in every digit, where the conversion left 4.8e-16 of $\gamma$. Of the 1355 levels of the suite on that build, 34 differ at their printed digits from their values before, none leaves its bound, and no tier differs at its printed digits. The levels are in [](#val-levels-unaveraged) and the tables beside it.

The two rows of the response of the exit power to the current read 1.0e-2 and 3.2e-13 in the unaveraged mode on the production build, where they read 3.0e-3 and 1.3e-13. The difference is one realization of the rounding of the run and not a change of its level: at base currents of 3000, 3000.01, 2999.97 and 3000.05 A the second row was 1.3e-13, 8.5e-14, 5.1e-13 and 2.9e-12 before the change and 3.2e-13, 1.2e-13, 6.3e-13 and 1.3e-12 after it. The run time of the unaveraged step on `tests/perf/unavg_sample.toml` on one thread is 1.01 to 1.02 of its value before: in three sets of five runs of each program, on an M3 Max with other processes at work, the least times were 12.02, 12.20 and 12.23 s against 11.94, 12.01 and 12.02 s.

The averaged push converts $\gamma$ to $p_z$ as before. The form of Eq. [](#eq-unavgenergy) was measured in it on 2026-12-16 and is not in the program: the two response rows of the averaged mode read 8.7e-3 and 9.1e-13 with it, against 4.4e-3 and 5.1e-13 without.

(val-two-polarizations-vector-radiation)=
## Two polarizations

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-two-polarization)).*

The field of two polarization components is described in [](#sec-vector). No reference code and no reference file enters its checks: each is a symmetry of the model or an identity between two runs of the program. The checks of `tests/scripts/check_two_polarization.py` are in six parts:

- the rotation of a line of two undulators by a quarter turn, in both models ([](#val-levels-two-polarization-rotation)),
- the crossed undulator in a steady state, whose second segment radiates into the component $\hat E_y$ from the bunching of the first ([](#val-levels-two-polarization-crossed)),
- the crossed undulator in a window with slippage: the energy ledger over both components, the files of the pulse and of the escaped field, and the number of threads ([](#val-levels-two-polarization-crossed-window)),
- the two representations of the field of a helical undulator and the handedness of its polarization vector ([](#val-levels-two-polarization-helical)),
- the refusals of a `tilt` ([](#val-levels-two-polarization-refusals)),
- a field of two components that is read from a file ([](#val-levels-two-polarization-import)).

Together the parts establish that the second component is the image of the first under the rotation, that a tilted undulator neither amplifies nor absorbs the component perpendicular to its own, and that the two components are coupled through the bunching of the beam alone. The part on the helical undulator establishes that the polarization vector of the averaged model selects the circular polarization that the Lorentz force of the unaveraged model selects. It compares the modulation of the energy by seeds of both circular polarizations, because the total power is the same for the two and a comparison of powers cannot distinguish them.

The checks contain no comparison with another code and none with a closed form of the radiated power. The power of the component $\hat E_y$ of the crossed undulator is required to be present, and the two models are compared in it within a wide bound. A planar undulator at a `tilt` other than a quarter turn is not checked. Harmonics with two components are refused ([](#val-levels-harmonics-refusals)), so that no check of a harmonic has a second component. The crossed undulator on the [device](glossary.md#gl-device) is recorded in [](#val-levels-device).

(val-harmonic-fields-and-the)=
## Harmonic fields and the openPMD wavefront

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-harmonics)).*

The members of the [field set](glossary.md#gl-field-set) at the harmonics are described in [](#sec-field-set), and the openPMD file of a radiation field in [](#sec-openpmd). The checks of `tests/scripts/check_harmonics.py` are in six parts:

- the powers of the fundamental and of the third harmonic along a planar undulator in a steady state, compared with Genesis4 from the particles and the fields of Genesis4 ([](#val-levels-harmonics-tier)),
- the attributes of a written file, compared with the text of the `Wavefront` extension of openPMD, and its complex values ([](#val-levels-harmonics-wavefront-file)),
- the readers and the writers of the file, which are the routines of Lucifer and the class `Wavefront` of openPMD-beamphysics ([](#val-levels-harmonics-readers)),
- the ratio of the powers that one step deposits into the two members from a field of zero, compared with the sum over the particles ([](#val-levels-harmonics-deposit)),
- a time-dependent run with a harmonic at two numbers of threads, and the sizes of its pulse files ([](#val-levels-harmonics-time-dependent)),
- the combinations that are refused ([](#val-levels-harmonics-refusals)).

A harmonic enters the model through its coupling factor, through the phase $h\theta$ in the kick and in the deposit, and through its own diffraction. The deposit of one step tests the first two to rounding, without a reference code. The comparison with Genesis4 tests all three along an undulator, at the accuracy of a transcribed path. The second and the third part establish that a file of Lucifer satisfies the standard as its text is written, independently of the routine that writes the file, and that the two implementations of the format read the files of each other.

The checks are of the third harmonic of a planar undulator alone. The third harmonic of the comparison with Genesis4 begins from a field of zero and a beam whose bunching at that harmonic cancels, so that both codes radiate it from the rounding of the phase that [](#val-phase-rate) describes, and the row compares the two codes in that radiation. The rows on a required attribute test its presence and not its value. The reader of the class `Wavefront` is compared with a copy that the same class wrote, the rows on the reader of Lucifer read the fundamental alone, and the row on the number of threads compares the final field of the third harmonic alone. No check of this section runs the example of harmonic generation from a strong fundamental, whose page is [](generated/examples/harmonics.md).

(val-phasing-between-segments-measured)=
## Phasing between segments

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-phasing) and [](#val-levels-migration)).*

The phase of the beam relative to the field between two undulator segments, and the delay of a chicane, are described in [](#sec-phasing). The checks of `tests/scripts/check_phasing.py` are in five parts:

- three scans, of the gap between the segments in each mode of time tracking and of the `z_offset` of the second undulator ([](#val-levels-phasing-scan)),
- the scan of `z_offset` compared with a scan of the `PHASESHIFTER` element of Genesis4, both codes beginning from the same particles and the same field ([](#val-levels-phasing-phase-shifter)),
- a chicane between the segments in both modes, with its delay computed from an independent trace of the orbit, and the energy ledger of the unaveraged model across it ([](#val-levels-phasing-chicane)),
- the slices that a chicane sends to the [bank](glossary.md#gl-bank) in a time-dependent run ([](#val-levels-phasing-chicane-slices)),
- the lattices that are refused ([](#val-levels-phasing-refusals)).

Together the parts establish the statements of [](#sec-phasing). In the relative mode the bunching phase at the next segment does not follow the gap, and it follows a displacement at the analytic slope. In the absolute mode a change of the gap acts as the displacement does. The comparison with Genesis4 establishes the sign of the displacement and that the phase acts on the interaction, since the exit power of the two codes agrees over the scan. The chicane is checked against a geometry that the program does not use: the delay of the trace determines the phase in the absolute mode, and the number of slices that a time-dependent run sends to the bank in the relative mode.

The displacement and the [slice migration](glossary.md#gl-migration) are checked together in `tests/scripts/check_migration.py`, which runs a displaced element with and without migration and requires every particle to remain in its slice ([](#val-levels-migration)).

The scans read the bunching phase at one record of the second undulator, and in the scans of the gap that record is the end of the gap for the two longest gaps. The row on the number of threads compares four threads with eight, although its name states one. The time-dependent chicane is run at delays in the middle of the interval between two whole numbers of wavelengths, and no check places a delay at a whole number. The checks do not include a chicane in a time-dependent run in the absolute mode, a patch, or a line of more than two segments.

(val-spontaneous-emission-the-two)=
## Spontaneous emission: the two FEL modes against Bmad's own radiation

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-spontaneous)).*

The relation of each model to the classical rate of the loss of energy to spontaneous emission, and the radiation switches of Bmad, are described in [](#sec-spontaneous). Genesis4 does not enter the checks, since its agreement with the averaged model is the subject of the tiers. The reference is the classical rate, whose coefficient is that of [`Incoherent.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Incoherent.cpp#L56) of Genesis4, and the `runge_kutta` tracking of Bmad with radiation damping evaluates it independently. The checks of `tests/scripts/check_spontaneous.py` are in two parts:

- the loss of the beam with the radiation switches off, under the tracking of Bmad and in each model ([](#val-levels-spontaneous-loss)),
- the damping and the fluctuations in each model with the switches on, the number of threads, and the energy ledger with the radiation on ([](#val-levels-spontaneous-switches)).

The first part establishes that the classical rate is reproduced by an integrator that contains no FEL model, that the averaged model takes no energy from the beam for its emission, and that the unaveraged model takes the part of it that the grid represents. The evidence for the last statement is the dependence of the loss on the angle that the grid represents: the loss increases with the solid angle as the angular distribution of undulator radiation predicts, within a factor of two. The second part establishes that each model applies the damping at the classical rate and the fluctuations at the variance of quantum diffusion, and that the random numbers of the fluctuations do not depend on the number of threads.

The magnitude of the part that the unaveraged model takes is held to a wide range and is not compared with a prediction. The script prints the fraction of the angular distribution of a dipole within the angle of the grid beside it, and that fraction is several times the measured one, since the distribution of a dipole is approximate at an undulator parameter near one. The reference of the damping in the unaveraged model contains the loss that the same model has without the switch, so that the row tests the explicit term alone. The fluctuations are measured on a beam without energy spread, because the growth of the variance of a beam with a spread is below the sampling error of that variance. The checks are of a helical undulator alone.

(val-undulator-spectrum)=
## Undulator radiation: one undulator against its formulas

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-undulator-spectrum) and [](#val-levels-device)).*

The spontaneous radiation of one undulator is compared with the closed forms of undulator radiation, and [](undulator-spectrum.md) contains the formulas, the runs and the measurements. The references are formulas alone, which `tests/scripts/undulator_radiation.py` evaluates, and neither Genesis4 nor the tracking of Bmad enters. The checks of `tests/scripts/check_undulator_spectrum.py` are in six parts:

- one slice of negligible size and energy spread in a planar and in a helical undulator: the planes of the pulse, the fundamental peak of the on-axis spectrum and its intensity, and the displacement and the intensity of the peak at each transverse wavenumber ([](#val-levels-undulator-spectrum-one-slice)),
- the emittance and the energy spread of a beam, a window shorter than the slippage, and slices of three wavelengths ([](#val-levels-undulator-spectrum-beam)),
- the source filter ([](#val-levels-undulator-spectrum-source-filter)),
- the spectral propagator ([](#val-levels-undulator-spectrum-spectral)),
- the unaveraged model ([](#val-levels-undulator-spectrum-unaveraged)),
- a bunch of many slices at several seeds ([](#val-levels-undulator-spectrum-bunch)).

The first part establishes that each period deposits a source proportional to the bunching of the slice, that the field advances by one plane in each period, and that the source contains the coupling factor of each type of undulator, the wavelength and the energy in the combination of the closed form. It establishes as well what the model does not contain. The default propagator gives the red shift with angle to first order, and neither model applies the angular factor of undulator radiation ([](#und-scope)). The rows that record these two differences have ranges about the values of the formulas, so that a change of the model in either respect fails them. The part on the spectral propagator establishes that it places the peak on the resonance. The last part establishes that the radiation of a bunch is the sum of that of its slices, and that its energy on the axis is that of one electron multiplied by the number of electrons, within the scatter of the seeds.

The runs of a beam with emittance or energy spread are each one realization of a random spectrum, and their bounds are correspondingly wide. In those runs the rows on the frequency of the maximum cannot fail, because the maximum is sought within an interval narrower than the bound. With the source filter on, the on-axis spectrum is compared with the bounds of the run without the filter and not with that run. The harmonics above the fundamental and the polarization away from the axis are not examined ([](#und-not-examined)). On the [device](glossary.md#gl-device) the undulator of 55 periods is run in the averaged model alone, by `tests/scripts/check_device.py` ([](#und-device)).

(val-element-offsets)=
## An element's offsets, kx and kicks, against Bmad's own tracking

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-element-offsets) and [](#val-levels-device)).*

The attributes `x_offset`, `y_offset`, `kx`, `hkick` and `vkick` of an FEL element are described in [](#sec-element). Each acts as it does in the tracking of Bmad, and the checks compare both models with that tracking, without Genesis4. The checks of `tests/scripts/check_element_offsets.py` are in four parts:

- the offsets and the `kx`, each model compared with `bmad_standard` and with `runge_kutta` of Bmad ([](#val-levels-element-offsets-focusing)),
- the kicks, each model compared with the attribute itself ([](#val-levels-element-offsets-kicks)),
- all the attributes together, compared with the sum of their separate effects ([](#val-levels-element-offsets-composition)),
- the refusals of a `kx` on a helical element and of a pitched element ([](#val-levels-element-offsets-refusals)).

Every comparison is of the change that an attribute produces at the exit of the element, particle by particle, and not of the orbit itself. The first part establishes that the averaged model focuses about the offsets and divides the focusing by `kx` as the map of `track_a_wiggler` does, and that both models agree with the integration of the planar field. The unaveraged model is compared with that integration through the factor $1 - \tfrac54\,l_{\mathrm{ramp}}/L$ of its ramps ([](#sec-unaveraged)). The second part establishes that a kick changes the momentum by the attribute in both models.

The kicks are compared with their definition and not with a tracker of Bmad. The script prints the corresponding ratios of `bmad_standard` and of `runge_kutta` and does not check them, because the treatment of a kick on a wiggler in Bmad has changed between releases. The two refusals match the message and do not examine the exit status. The value of the composition weights the two pairs of coordinates by a ratio of maxima over all four, so that it is not the relative difference that its name states. The checks are of one planar undulator. The probe with all the attributes on the [device](glossary.md#gl-device) is recorded in [](#val-levels-device).

(val-the-coherent-source-simplex)=
## The coherent source (SIMPLEX hybrid)

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-coherent-source)). The other numbers of the text were written from 2026-08-18 to 2026-08-22 and are kept as measured.*

The coherent source, `run.source_model = "coherent"`, is described in [](#sec-coherent-source). The section `coherent-source` of the validation suite, `tests/scripts/check_coherent.py`, compares it with the deposit of the particles. Its table on the page of levels, [](#val-levels-coherent-source), states what each of its checks compares and gives its level.

Two numbers were measured once, and no check records them. On a dark start the power of the coherent model is about 175 times too low, because the spontaneous emission that starts a SASE process is spatially incoherent and the model omits it, and the program therefore refuses the combination. The coarse step of SIMPLEX, 12 periods in a step, changes the logarithm of the power by 2.6e-3 on the configuration of the section. A taper and harmonics were not tested at coarse steps.

(val-the-programs-own-identities)=
## The program's own identities

*Every keystone makes the checks of this section again, on both builds ([](#val-levels-program-structure) and [](#val-levels-diagnostics)). The table of [](#val-levels-program-structure) records no number, since each of its checks is an assertion. The two numbers of the last paragraph were written between 2026-08-23 and 2026-10-22 and are kept as measured.*

The checks of this section are of properties of the program that do not depend on the physics of a run: the library and the return of its errors ([](#dev-structure)), the reader of the input file and the command line ([](#ug-command-line)), the Python package ([](python.md)), the records of a stats file, and the continuation of a run from a checkpoint ([reading the output](reading-output.md)). The checks of `tests/scripts/check_program.py` are in thirteen parts:

- the tracker called as a library, twice in one process and on a lattice that it must refuse ([](#val-levels-program-structure-library)),
- the refusals of the reader of the input file ([](#val-levels-program-structure-input-refusals)),
- the version, the keys set on the command line and a command without an argument ([](#val-levels-program-structure-command-line)),
- a run through the Python package ([](#val-levels-program-structure-package)),
- the examples of the page on the package ([](#val-levels-program-structure-python-page)),
- the records that `run.comb_ds_save` selects ([](#val-levels-program-structure-comb)),
- a run of a part of the line, and its continuation over the rest ([](#val-levels-program-structure-window)),
- a continuation across a [slippage residual](glossary.md#gl-slippage) ([](#val-levels-program-structure-residual)),
- a continuation across the slice migration and the chamber wake ([](#val-levels-program-structure-migration)),
- a continuation across a short-range wake of a Bmad element ([](#val-levels-program-structure-element-wake)),
- a continuation across each boundary of an unaveraged segment, with the nine continuations that are refused ([](#val-levels-program-structure-unaveraged-boundary)),
- the column of the method in the lattice table of a stats file ([](#val-levels-program-structure-method-column)),
- the absence of a reference to a file that is not distributed ([](#val-levels-program-structure-citations)).

Together the parts establish three statements. The program is the library preceded by the reader of the input file: a run with no input file reproduces the run of the program, the tracker keeps no state from one call to the next, and an error of the library returns to its caller. An input that the program cannot apply is refused with a message that names the fault, in the input file and on the command line alike, and the Python package gives the results and the messages of the program without change. A run that is stopped at the end of an element and continued from its checkpoint reproduces the run that was not stopped. The last statement is established in a steady state, across a residual of the slippage, across the migration with and without the chamber wake, across an element wake that the continuation must apply once and not twice, and across the entrance and the exit of an unaveraged segment. The same checkpoint read without `run.continuation` is an initialization, so that the declaration, and not the contents of the files, selects the mode.

A continuation is compared with the whole run to $10^{-10}$ of each quantity, the bound that the rounding of the dump format requires. Identity is required of the ids, of the populations of the slices, of the slice of every particle, and of the positions and the numbers of moves of the migration events. The two rows on the escaped energy across the residual hold it to $10^{-5}$ of the escaped energy of the whole run, where the rows across the migration hold the same quantity to $10^{-10}$. The row on the sensitivity to a shift of the phase shows that the recorded margin is the shift at which a decision of the migration changes, and it shows nothing about the agreement of a continuation with the whole run. A row on a refusal matches a part of the message with a nonzero exit status ([](#dev-refusals)). Every run of the script is made at four threads. A long-range wake is refused at setup, and no continuation across one is checked.

The validation suite makes seven further checks of a refusal in `tests/run_fel_validation.sh`, which print a line and record no row. Six lattices, each the one segment of a Benchmark1-SASE line with one defect, must each be refused with the message of that defect ([](#sec-element)). A lattice from which the attribute `fel_method` of the one segment is removed has no [FEL segment](glossary.md#gl-fel-segment), and the run must be refused with a message that names the attribute and its two values.

The whole-window row at an element end moves each slice's moments into the window's chart with the $(z, p_z)$ shear $J_{56} = L\, \partial\beta/\partial p_z$. Without the shear the cov$(v, z)$ cross terms of the whole-window sigma matrix carry a 4e-6 relative error, against 2e-13 on every other entry, and the whole-window normal-mode decomposition reads invalid.

(val-parallelism-openmp-over-slices)=
## Parallelism over slices

*Every keystone runs the section `thread-independence` again, which holds the equality across the numbers of threads. The run times of the table were written on 2026-08-11, from a debug build of gfortran 13.3, and are kept as measured.*

Slices are independent within an integration step. The only cross-slice operations are slippage (an index rotation, applied serially between steps) and the per-beam `phi0` advance (one scalar, computed before the loop). The slice loops of `fel_track_und_step` and `fel_track_interlude_genesis` are therefore plain `parallel do` regions, and the work of the parallel step was making the per-slice step safe to run concurrently:

- The FFTW plan cache in `wavefront_mod` is threadprivate: each thread owns its plans and its aligned work buffer. Plan creation stays inside a named critical section (FFTW's planner is globally serialized), while plan execution touches only the calling thread's buffer.
- The field-solve kernel (`fel_k2`) is built once, serially, by `fel_field_kernel_init` before any parallel loop, and is read-only ever after. `fel_field_step` errors on a mismatch rather than rebuilding, so nothing writes module state inside a parallel region. The source accumulator is a local of `fel_field_step`, one per invocation.
- The Bmad-seam interlude loop runs one slice per thread. `track1_bunch`'s own particle-level region (`track1_bunch_hom`, on by default via `global_com%mp_threading_is_safe`) nests inside it and runs serial per thread with nesting off, the OpenMP default. With radiation fluctuations on the loop stays serial, since the draws come from one shared RNG stream whose order must stay fixed.

Because each slice's arithmetic is identical regardless of which thread runs it (no cross-slice reductions exist in the step loop), the result is bit-identical across thread counts, and the validation suite checks that. The time-dependent single-segment configuration reruns with `OMP_NUM_THREADS=8` against the 1-thread run, requiring the diag file byte-equal and every dump dataset exactly equal. (Whole-file `cmp` of HDF5 would false-alarm on object-header timestamps. The comparison is per dataset.)

The scaling was measured on the full 6-FODO line, 32 slices x 2048 particles (Apple Silicon, debug build):

| Threads | Wall time | Speedup | Efficiency |
|---|---|---|---|
| 1 | 129.6 s | 1.00 | the reference |
| 2 | 74.4 s | 1.74 | 87% |
| 4 | 46.4 s | 2.79 | 70% |
| 8 | 32.6 s | 3.97 | 50% |

It saturates near 4x at 8 threads. Two parallel regions are spawned per integration step, and on this computer 8 threads includes efficiency cores. With 32 slices there is also little schedule slack: 4 slices per thread at 8 threads. Production-size runs (hundreds to thousands of slices) have more parallel work per serial byte, so this is the floor of the scaling rather than its ceiling.

[](performance.md#perf-thread-scaling) measures the same curve at 96 slices in a production build and gets 6.54x at 8 threads and 8.62x at 12, which holds that claim. It also measures what the serial fraction is made of: the slippage phase with the bank's writes is the largest serial phase, 1.2 percent of the one-thread walk and 10.2 percent of the twelve-thread walk.

### Run time against Genesis4 at 12 workers

*No keystone measures a run time. The table was written on 2026-08-11: Apple M3 Max, 12 performance cores, production builds, gfortran 13.3 from conda-forge, 12 threads against 12 ranks. Kept as measured.*

One command reproduces this measurement on any computer:

```
./tests/run_perf_benchmark.sh
```

It detects the performance-core count (`--workers N` to override) and sizes the window to 4 slices per worker so Genesis4 does not pad. It finds the MPI launcher that matches the Genesis4 binary's own linkage, since an OpenMPI `mpirun` aborts an MPICH-linked genesis4 on sight. It times all four runs with one external clock, and refuses to print a table unless the two codes' answers agree at the documented seam level first.

The measurement is a 48-slice run, full line, 2048 particles per slice, identical starting dumps, production/release builds on both sides, on an M3 Max with 12 performance cores. The slice count is divisible by the worker count, so Genesis4 does not pad its window. The answers agree at the documented seam level (4.0e-2) before any timing is quoted:

| | Serial | 12 workers | Parallel speedup |
|---|---|---|---|
| Genesis4 (MPI) | 152.7 s | 35.8 s (12 ranks) | 4.3x |
| `lucifer` (OpenMP) | 123.6 s | 19.4 s (12 threads) | 6.4x |

This table was measured on a 255-point grid, before the input files moved to power-of-two grids. On a 256-point grid Genesis4's measured plan of the transform is faster than the estimated plan Lucifer made until 2026-11-14, and the comparison there, with the recorded plan, is [](performance.md#perf-flash1-cell).

Lucifer is 1.2x faster serial and 1.85x faster at 12 workers. The parallel gap is the time of communication. Genesis4's 12-rank run spent 68 s of system time on the per-step MPI slippage ring exchange and diagnostics gather, where Lucifer's slippage is an index rotation in shared memory, with nothing to communicate.

(val-bank-blocks)=
## The escaped-field bank in blocks

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-diagnostics)). The other numbers of the text were written on 2026-12-10 and are kept as measured.*

The planes that leave the [window](glossary.md#gl-window) are held in a block of as many planes as the run has threads. When the block is full, each thread takes the moments of one of its planes and the block is written, and after the walk the banked planes are read, drifted to the exit and exchanged into the order of the mesh, a block from each end of them at a time ([](performance.md#perf-the-bank)). Each plane is treated as it would be alone, and the transform follows one plan in every thread ([](#val-fft-plan)), so that no file may depend on the number of planes of a block. The environment variable `LUCIFER_BANK_BLOCK` sets that number for a measurement.

`check_diagnostics.py` holds this on one segment of the Benchmark1-SASE line in the unaveraged mode with `run.write_escaped`, at 8 threads. 267 planes leave the window, an odd number, so that one plane remains in the middle of the exchange. With blocks of 1 plane, of 5 planes, which leaves a part of a block at each end of the count, and of 1000 planes, which holds every plane until the walk has ended, every dataset of the stats file, of the escaped file and of the pulse must be the same as with the block of the run.

A second check holds each banked plane of the pulse to the corresponding plane of the escaped file, which is the plane as it left the window. That plane is carried from its transmission position to the exit by a propagator that the check writes out, with the transform of numpy, and must agree with the plane of the pulse to $10^{-12}$ of its peak. The place of each plane in the mesh, its transmission position and its drift are thereby held plane by plane. The energy of the planes in their order is held separately.

In a third run the bunch fills the tail half of the window and no seed is present, so that the planes that leave first are empty. Those planes must be zero in both files and the last planes of the mesh, their moments must be those of an empty plane, and the files must again be the same with blocks of 1 and of 1000 planes. The levels are in [](#val-levels-diagnostics).

(val-fft-plan)=
## The plan of the transverse transform

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-fft-plan)).*

The plans that FFTW can make for the transverse transform, and the key that chooses among them, are described under [`run.fft_plan`](input-reference.md#param-global-fft-plan). `tests/scripts/check_fft_plan.py` runs one time-dependent probe under each value of the key, and [](#val-levels-fft-plan) states each check with its level.

Together the checks establish three statements. A run under the recorded plan or under the estimated plan is reproduced in every byte of its arrays, at one thread and at eight. The plan that a run made is the plan that its stats file and its resolved input file name, on a grid that the recorded text contains and on one that it does not. A wisdom file is written once by `lucifer --fft-wisdom`, is read by the runs that follow, and is not read where [`run.fft_wisdom_file`](input-reference.md#param-global-fft-wisdom-file) is empty. Where the FFTW of the build does not accept the recorded text, the script requires the run under `wisdom` to give the arrays of the run under `estimate`, in place of the check that the two differ.

The checks are of grids of 127 and 128 points alone. A run under `measure`, and a run that plans from the wisdom file, is compared with the estimated plan in the energy of the window and in no other quantity, since the plan of either can differ from one run of the script to the next. The script prints the time of the field solve on a 256-point grid under each value of the key, and no check judges it.

The validation suite and `examples/run_examples.sh` set `LUCIFER_FFT_WISDOM_FILE` to an empty value where the environment does not define it, so that no wisdom file of the computer that records the digits reaches one of them. The Linux CI job runs `lucifer --fft-wisdom 32 64 128 256 512` before the suite and names the file that the command wrote in that variable. Its sections therefore plan from a file measured on the runner, and the job asserts the same tolerances.

(val-solve-rounding)=
## The rounding of the field solve

*No check of the validation suite belongs to this section alone. The levels of every section were recorded with the rounding that it describes.*

The averaged field solve multiplies a plane by the propagator of the step, divides it by the number of points of the transform and adds the source. The module [`fel_field_solve_mod`](generated/api.md#api-fel-field-solve-mod) contains these passes, and its header states how the source determines the rounding of each of their operations ([](diagnostics.md#sec-numerics)). The digits of the averaged solve therefore do not depend on the choice of the compiler between a fused operation and two separate ones.

No check examines the instructions of the compiled file. The checks of [](#val-levels-fft-plan) establish that two runs of one build give the same bytes, and the keystone establishes that an edit which leaves the arithmetic unchanged reproduces the recorded digits. The absence of a fused operation from the compiled passes was established once, by a disassembly. The changelog records it under 2026-12-22, with the changes of the last bit that an edit caused before the passes were written in this form, and it records the change of the passes under 2026-11-15.

(val-rounding-kept)=
### Statements of rounding kept from the physics manual

Three magnitudes of amplified rounding stood in the physics manual. They were measured before the manual separated its measurements from its explanations, and they are kept here as they were stated. Their days, their builds and their computers were not recorded.

- The transformation of the stored momentum to $\gamma$ and back at each step changes $\gamma$ by about one unit in the last place a step. With the constants of Genesis4 transcribed, the difference of `tier1` from Genesis4 was 2.5e-12 before the transformation was introduced and 2.8e-11 after it. The second number is the level of the table of [](#val-validation-from-one-command).
- The evaluation of $a_w$ from the lattice attribute `b_max` and back changes $a_w$ by one unit in the last place, which grows to 3.4e-12 over the line.
- The Fawley noise kick was moved from one source file to another, with its statements and the order of its random draws unchanged. The phases of the kicked particles changed by one to two units in the last place. Through 57 m of gain on the SASE example the difference grew to 1.2e-4 in the phase of the bunching and to 1.1e-9 in the power, and every recorded number held at the precision at which it was stated.

(val-particle-path)=
## The run time of the particle path

*No keystone measures a run time. The numbers of this section were written on 2026-08-22, from builds of gfortran 13.3 from conda-forge on the Apple M3 Max, and are kept as measured.*

A real 42 m case (131 slices) at 2048 particles/slice ran at parity with Genesis4 (96 vs 94 s, 12 threads vs 12 MPI ranks, same computer back-to-back). At 8192/slice it did not (164 vs 99 s). The per-element time stamps and an in-wiggler profile put the gap in one place: the FEL step's particle path (the RK4 + gather), whose time quadrupled with the particles while the per-slice field FFTs (~68 s) stayed constant. [](performance.md#perf-the-transform-length) measures that crossover as a table, and [](performance.md#perf-the-phase-profile) is the standing phase profile every run records in `timing/` of its stats file and prints in the `timing` part of its closing block.

`programs/lucifer_advance_bench.f90` (built as `lucifer_advance_bench`) times the path serially at fixed state -- measured (min-of-5, this computer): full fel_advance 152 ns/particle-step, the RK4+ODE alone 87.5, the four sin/cos pairs the ODE evaluates 48. A clang -O3 twin of the same verbatim RK loop runs 68 ns, and its sincos loop 13.7 ns. The gap is codegen and libm rather than physics (macOS gfortran has no vectorized libm and emits scalar calls).

Two changes were adopted as one value change, since each gains nothing alone and together full fel_advance drops to ~108-125 ns and the real case 164 -> 143 s:

- per-file `-O3` on `fel_track_mod` (CMakeLists `set_source_files_properties`), and
- the paired-sincos shim (`code/fel_sincos.c`): one libm call for the (sin, cos) pair at the ODE's three call sites.

The change is at the 1-ulp level. gfortran's sin/cos intrinsics differ from libm's sincos by one ulp on ~2e-6 of arguments (measured: 73 mismatches in a 44M-point sweep of the theta domain. The C-side test of __sincos against libm sin/cos was clean, so the divergence is gfortran's intrinsic lowering), and -O3 re-contracts floating arithmetic. Per the tier contract, the full validation suite re-ran and every tier holds its Genesis4 tolerance. Four recorded values moved at the ulp-amplified level (tier1_unavg 6.934012e-02 -> 6.933979e-02, tier2_genesis 1.772017e-05 -> 1.771895e-05, tdsase 2.292890e-06 -> 2.292906e-06, weight_split 7.917158e-13 -> 3.508953e-13). The other seven are unchanged.

The interludes (the seam) track slice-parallel where they can. The per-slice track1_bunch loop runs one slice per thread (coarse granularity instead of per-particle inner threading), bit for bit at any thread count against the serial baseline (checked at 1 and 8 threads on tier2 and td2). Two boundaries remain, both deliberate. Radiation fluctuations keep the serial loop, since they draw from the one shared RNG stream inside track1, whose order must stay fixed. Wake-carrying elements were always whole-window concatenations (manual [](#sec-seamwake)), so lattices whose interludes all carry wakes see no change. Note: the scratch bunch is block-local inside the loop body and *not* an OMP `private` variable. gfortran left a `private` copy of the allocatable-component derived type improperly initialized (a deterministic 2x bunching shift, present even at one thread), while a block-local declaration gets Fortran's own default initialization.

The production (-O2) and debug (-O0) trees were never bit-identical to each other (FP contraction). The bit-for-bit keystone is a within-tree contract, and the validation suite runs the debug tree. The remaining gap to Genesis4 on the 8192 case (143 vs 99 s) sits in the per-slice field FFTs and the wake-path interludes. The clang-twin numbers bound what further particle-path codegen work could still gain (~68 ns vs ~125 per particle-step).

(val-source-filter)=
## The source filter, against Genesis4's own

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-source-filter) and [](#val-levels-device)).*

The filter of the source is described in [](#sec-source-filter). It is transcribed from Genesis4 and is checked as every transcribed path is: both programs run the same input from the same particles and the same field, so that the difference that remains is the fidelity of the transcription. The checks of `tests/scripts/check_source_filter.py` are in five parts:

- the run against Genesis4, with an unfiltered run and two altered filters that must each differ from the reference ([](#val-levels-source-filter-genesis4)),
- the settings that are refused ([](#val-levels-source-filter-refusals)),
- the edge that `run.source_filter_tolerance` places ([](#val-levels-source-filter-tolerance)),
- the containment of a seed within the default edge ([](#val-levels-source-filter-containment)),
- the segments on which the filter acts ([](#val-levels-source-filter-scope)).

The first part establishes that the filter is transcribed to the accuracy of the path in which it acts. The filtered run agrees with Genesis4 at the level at which the tier `tdsase` agrees with the same input without the filter ([](#val-levels-tiers)). The three runs that must differ establish that the comparison depends on the filter, on the quantity that the sigmoid multiplies and on the position of its edge. The other four parts check the rules of Lucifer for the edge and for the extent of the filter, which have no original in Genesis4.

The comparison with Genesis4 is made at the defaults of Genesis4, for which the edge of the sigmoid is outside the grid. It therefore tests the gradual decrease of the sigmoid and not an edge within the grid. The checks do not establish that the derived edge is the right one for a given beam. The measurements on which the factor of the protected angle was chosen are in [](startup-noise.md#sn-method).

On the device the filter takes a different route to the same quantity. The CPU multiplies the sigmoid onto the source inside the field's own transform pair, which it has to spare. The device's fused solve adds the source in real space in its last pass, so the source is filtered in place first by four passes of its own and the solve is left exactly as it was. The two are compared on a time-dependent 256-point input file of eight slices. Genesis4's reference chain is a 255-point grid and the Metal solver takes powers of two, so the device cannot join the Genesis4 comparison, and a 64-point grid carries almost no emission beyond the edge for a filter to remove. The window power agrees and the filter removes wide-angle power, at the levels in [](#val-levels-device). The mutation hook is the CPU check's own and the device refuses it, since it carries no second solve to make wrong. The check is `tests/scripts/check_device.py`, section `device`.

(val-spectral)=
## The spectral propagator, against the slice propagator

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-spectral)). The other numbers of the text were written from 2026-11-03 to 2026-11-08 and are kept as measured.*

The spectral propagator is described in [](spectral-field.md) and in [](#sec-slippage). Genesis4 has the slice propagator alone, so that the spectral propagator has no reference but the slice propagator of Lucifer. The section `spectral` of the validation suite, `tests/scripts/check_spectral.py`, compares the two on the steady-state tier and on the SASE tier, and compares a pulse in a pipe with the result that the transform gives exactly. Its table on the page of levels, [](#val-levels-spectral), states what each of its checks compares and gives its level.

One measurement was made once, and no check records it. In a run over the whole line, the difference of the derived coarse field from one plane for each slice was 8.0e-2 at the end of the line and between 5e-2 and 2e-1 at the ends of the undulators along it.

(val-fp32-lockstep)=
## The FP32 particle path in lockstep

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-fp32-lockstep)).*

The single-precision twin of the averaged advance, the forms in which it carries the energy, the phase and the detuning, and its two modes are described under [`run.fp32_check`](input-reference.md#param-global-fp32-check) and in the header of the module [`fel_fp32_mod`](generated/api.md#api-fel-fp32-mod). The checks of `tests/scripts/check_fp32.py` are in eight parts:

- the levels of one step in a steady state, with the guard of the residual and the round trip of the renormalization ([](#val-levels-fp32-lockstep-steady)),
- the double-precision results of a run with the twin and without it, and the response of the levels to `run.fp32_mutate` ([](#val-levels-fp32-lockstep-instrument)),
- the freerun mode, in which the twin retains its state from one step to the next ([](#val-levels-fp32-lockstep-freerun)),
- the levels on a time-dependent window, and the record of the instrument at one thread and at eight ([](#val-levels-fp32-lockstep-window)),
- the refusal of a wake ([](#val-levels-fp32-lockstep-wake)),
- the steady state under the spectral propagator ([](#val-levels-fp32-lockstep-spectral-steady)),
- the window under the spectral propagator ([](#val-levels-fp32-lockstep-spectral-window)),
- the two refusals under the spectral propagator ([](#val-levels-fp32-lockstep-spectral-refusals)).

Together the parts establish three statements. The single-precision forms of the averaged step reproduce the double-precision step, over one step, within the ceilings of the five quantities, under the slice propagator and under the spectral propagator. The instrument does not change the run that it observes. An error introduced into the twin raises the levels of the phase, of the source and of the field. A lockstep level is the error of one step, since the state of the twin is formed again from the double-precision state before every step, and it therefore does not increase along a run. The levels of the source and of the field are nearly equal in every case, so that the error of the deposit exceeds that of the single-precision transform. In a steady state under the spectral propagator the levels are those of the slice propagator, since the transform along $\tau$ then has length one.

The guard of the residual is the check that showed the need for a moving reference of the longitudinal residual. With a reference that did not move, the guard refused the steady state of the first part, and the changelog records the event under 2026-09-02.

The ceilings have no derivation, and the levels lie well under them. The two rows of the mutation compare a level with the same level of the run without the mutation, so that a mutated level is not required to exceed its ceiling. The columns of the transverse coordinates are not checked, since the transverse maps remain in double precision and the twin receives their results rounded. The freerun mode is checked on one segment in the regime of exponential gain, where the difference of the exit power is required to be positive and at most $10^{-2}$. No check measures the freerun mode through saturation, and the changelog records the one measurement of it under 2026-09-02 and 2026-12-22. Of the five configurations that are refused with the twin on the CPU, the section runs the wake alone. A build without the single-precision library of FFTW refuses the key, and the builds of the validation suite contain the library, so that no check reaches that refusal.

The twin of this section repeats the averaged advance of the fundamental in one polarization. The unaveraged advance has a twin of its own ([](#val-unaveraged-fp32)), and the device takes the role of the twin in [](#val-device).

(val-device)=
## The Metal backend

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-device)). The other numbers of the text were written from 2026-09-02 to 2026-10-29 and are kept as measured.*

Slippage on the device keeps the fundamental's bookkeeping for every member of the [field set](glossary.md#gl-field-set), and the energy it transmits out of the window is recorded per member as `run/escaped_energy_h<h>` of the stats file, since the unaveraged ledger was otherwise its only reader. The device's own routine once formed the transmitted slice's light time from the member's wavelength alone, where `sample` counts fundamental wavelengths. A third harmonic's escaped energy then came out a third of what left the record, while the surviving field and the window power were right. The routine takes the harmonic number as the CPU's does. The check holds the device's escaped energy to the CPU's on the time-dependent harmonic input file: the fundamental to six digits and the third harmonic at the level in [](#val-levels-device), against the factor of three the defect gave. The check is `check_device.py`, section 7c.

[`run.device = "metal"`](input-reference.md#param-global-device) runs the FEL step on an Apple Silicon GPU. The seam is one C interface (`device/lucifer_device.h`) behind `iso_c_binding`, one Objective-C++ file behind that, and a stub that refuses on every other platform, naming the toolchain it would need. No Metal type or call appears anywhere else, so a second backend is a new implementation of the same interface plus one CMake branch. The design is this project's own prior work, the Genesis 1.3 v4 backends on branch `gpu/metal-engine` (commit 4919b01, unmerged upstream). The transform kernels, the one-command-buffer step and the buffer-sync rule transcribe `MetalEngine.mm` from that branch. The physics kernels transcribe Lucifer's own `fel_fp32_mod` twin and the Bmad transverse map, so the arithmetic the device runs is the arithmetic the lockstep instrument already measured.

The source deposit is the second place this backend carries fixed point, and for a different reason. Float addition is neither associative nor commutative, so a deposit that adds atomically into a cell answers differently depending on the order threads arrive. Two runs of one input file differed by 2.0e-7 on a field power and 1.6e-8 at the exit. That is far inside the band against the CPU and is not an accuracy problem. But it prevents every device output from being compared exactly, which is why the migration no-op was once measured against the spread between two identical device runs. Integers do not have that property. The deposit accumulates in ticks of a power-of-two scale and converts once where its first consumer reads it. That is the first of the filter's source passes when the filter is on, and the solve's last pass when it is off, since nothing transforms the source then. Sixty-four bits are carried as two 32-bit words, this hardware having no 64-bit atomic of any kind. Every low addend is unsigned, so the carry count is a property of the sum rather than of the order. Thirty-two bits would not serve. A scale that keeps the worst case inside an int leaves a quantum that loses to the float accumulation it replaces by a factor of seven. Sixty-four bits beat it by the same factor, and the four configurations in the table below hold at the float deposit's own levels. The bound is every macroparticle of the run in one cell in phase at an eighth of the lowest gamma the run loaded. That gamma is measured over the beam rather than assumed of the reference, and the eighth is then margin for what tracking can take off a particle, which is of order rho and a thousand times smaller. The run's charge gives the bound at setup, the element's source scale and the roll-off complete it at the first step, and `--verbose` prints the scale, that origin and the headroom there, with the headroom recorded as `run/device_deposit_bits` in the stats file. On the segment of the Benchmark1-SASE line the scale is 2^24 ticks per volt per metre against a bound of 2.7e11 V/m, and the quantum sits below the FP32 spacing of the bound by the margin in [](#val-levels-device).

The roll-off is the kernel's own and not a simpler stand-in for it. The kernel takes the particle's offset from the undulator axis, rotates it when the segment is tilted, and forms the roll-off from that. The bound therefore takes the box half width plus the axis offset and puts the whole of that radius against the larger of the two curvatures. Bounding each axis at the half width with no offset and no rotation is short by up to four and a half in the roll-off term and about twelve percent in the bound.

That floor is checked in the kernel, where the deposit happens. A readback cannot do it. It sees the state at an element's last step, so a particle is free to cross the floor and come back before anything looks, and a breach found there is found after that element's deposits have already used the bound. The kernel tests every particle before its contribution is converted or accumulated, drops one that fails, and records a fault that survives to the next drain. The test is written so that a gamma which is not a number fails it. On seeing the fault the host stops the run at that readback, which is ahead of any stats row, dump or exit line drawn from the step, so nothing computed across a breached interval is written. Raising the floor above the beam demonstrates it: the run exits non-zero, names the floor and the lowest gamma read back, and writes no output file. Guarding in the kernel also covers the twin, which is never resident and whose readback a host check never reaches.

What the quantum contributes is measured rather than bounded. The deposit's scale can be shifted by whole bits, which moves the quantization and leaves the phase and the FP32 arithmetic beside it alone, so the source row's composition can be read off directly. On the cancelling-phase input file the row at the derived scale is in [](#val-levels-device), and it is the same to every digit with the quantum 20 bits coarser, a factor of a million. It first moves at 22 bits coarser, to 0.9998x, reads 1.0011x at 24 and reaches 1.0555x at 29, which is the last shift the headroom refusal allows. Until 2026-12-15 the row was unmoved at 24 bits coarser and first moved at 26: the double-precision run that the row is measured against then carried the rounding of the rate of the phase ([](#val-phase-rate)), under which a coarser quantum was not resolved. So the floor of eight bits sits where quantization begins to change the row by a few percent, and at the thirty-seven bits the derivation delivers it changes nothing the row can resolve. Both ends are asserted, the row unmoved at 20 bits coarser and the run refused at 30.

Two refusals guard the scale, and they guard different things. The headroom refusal catches a quantum that would not beat the float accumulation it replaced. It cannot catch everything, because the scale is chosen against the same bound the headroom is measured against, so their product always falls in one binade and the headroom reads 37 bits whatever the input file. No input file reaches that refusal, and raising the minimum past 37 is what fires it. What the headroom cannot see is a scale the kernel cannot hold. The scale and its reciprocal reach the kernel in single precision. A bound below about 5e-20 volts per metre sends the scale past the largest float, and a bound above about 4e56 sends its reciprocal there. Either would deposit through an infinity with the headroom still reporting 37 bits. Both are refused explicitly. Neither is reachable by an input file with charge in it, the tested input files sitting some thirty orders inside the nearer edge, and the refusal is demonstrated by forcing the scale past what a float holds.

One deliberate divergence from the reference backend is stated where the citation is: the longitudinal state is a 64-bit fixed-point phase and not an absolute FP32 theta, in ticks of $2\pi/2^{32}$ off a static FP64 per-slice reference. The low 32 bits are the phase modulo one radiation period at a uniform 1.5e-9 rad, the high bits count whole periods, and a bucket crossing is exact integer arithmetic. The uniform quantum is what lets the reference stay static for a whole element where the FP32 residual of [](#val-fp32-lockstep) needed a moving one. Bucket wraps are modular arithmetic and are asserted exactly, on the device's own arithmetic at every setup. A bucket shift and its return must be bit-exact and the extracted phase must never see the shift, a statement no tolerance is allowed to soften.

The backend is judged by the lockstep machinery with the device in the twin's role. `device = "metal"` with `fp32_check = "lockstep"` leaves the FP64 run untouched (diag byte-identical, on against off). The device advances every step from the shared pre-step state, whole -- its own transverse maps, push, deposit and field solve -- with the rows in the same `.fp32.txt` stream. The ceilings are three times the recorded CPU-twin levels above, absorbing that Metal's precise-math sincos is not libm and its fused ops round differently. The transverse rows get their own recorded levels, since the CPU twin refreshed those from FP64 and the device runs its own FP32 maps. A jump against the refreshed reference is a kernel bug by definition. The measured levels, worst over the run, are in [](#val-levels-device) for a steady state of 1024 particles and for a SASE window of 8 slices x 1024 with slippage live. They were taken on an M3 Max, both builds agreeing, on the check cases of `check_device.py` at grid 64.

The guard column is the median per-step phase increment in ticks of the fixed-point quantum. Its floor plays the same silent-z role as the residual guard above. The mutation hook reaches the kernels themselves. `fp32_mutate` perturbs the detuning resonance inside the shader by one part in $2^{12}$ and coarsens the uploaded phase. The theta and source levels each move by well over a decade, so the ceilings catch a wrong kernel constant and not just a wrong upload.

End to end the two roles corroborate each other. The freerun twin (state resident and compounding, single-slice window) is compared on exit power with the CPU run's diag rows. The production run (`fp32_check` off, the device is the run, beam and field resident through each element with readbacks only at the stats [comb](glossary.md#gl-comb)'s positions) agrees at the same level on the same input file. That is the freerun-measured order reached twice by different routes, and the levels are in [](#val-levels-device). Wall times against the CPU are in [](performance.md#perf-device), with the dispatch floor stated.

The validation suite's section `device` holds these, and the levels are in [](#val-levels-device):

- the lockstep levels inside the recorded ceilings, in steady state and time dependent,
- the phase-increment guard, and the bucket wraps exact on device arithmetic,
- the FP64 outputs untouched with the device twin on against off,
- the perturbed kernel constant moving the recorded levels, and freerun compounding past lockstep on the phasor,
- the freerun and production exit power against the CPU,
- the refusals of radiation, harmonics together with two polarizations, an unknown backend and an unsupported grid,
- for the field set, the harmonic lockstep rows and the per-member rows, the read-only proof, the mutation and freerun compounding,
- the harmonic production P1 and P3 against the CPU, on a bunched beam and on the time-dependent window,
- the one-step deposit's P3/P1 against the Bessel closed form, the device against one Genesis time-dependent harmonic reference at grid 64, and the quiet-start dark harmonic's P1 against the CPU,
- for two planes, the two-plane lockstep rows, the read-only proof and the mutation,
- the crossed production Px and Py against the CPU, in steady state and time dependent with slippage, and the crossed isolation and afterburner floor,
- for migration, the migrating lockstep rows on the heavy-migration input file at 16 slices with the capacity growing under it, and the read-only proof,
- the accounting of conservation, phase continuity and window residency with the device resident, the heavy-migration window power against the CPU, the grown rectangle and the no-op,
- for the deposit, two runs of one input file identical on every array of the statistics file, with the filter on and off,
- the fixed-point deposit against the CPU's FP64 deposit on cancelling phases, unequal weights, charge in few cells and the largest load, each no worse than the float deposit it replaced.

The field set rides the device whole. Every harmonic member and both polarization planes are resident, stored member-major with one propagator per member, and the step's constants carry each member's harmonic number, coupling $f_c(h)$ and deposit scale plus the element's polarization pair. The push gathers every member at $h\theta$ and sums them into every RK stage, `fel_ode_multi`'s structure in the FP32 reformulation. The deposit writes every member's source at $e^{-ih\theta}$. The transform runs over every plane with its member's propagator, and the polarization factors apply at the field add as `fel_field_step` writes them. Every member rides the one fixed-point phase, at $h$ times it, so the exact-wrap assertion covers the set, and every plane slips together. With one member and one plane every kernel is the single-field arithmetic it was, term for term, and the eleven recorded levels above did not move. Harmonics together with two live polarizations is refused for the device as for the CPU.

The instrument judges every member. The device twin fills the phasor, source and field rows as the worst over members, so the stream keeps its ten columns and its ceilings, and the footer of `<out_root>.fp32.txt` adds each member's own worst for attribution. A member's phasor and deposit are compared at $h\theta$ through `fel_fp32_deposit64` unchanged, and every member's source and field rows are normalized by the fundamental's field, the run's power scale. That normalization is a measured decision. A harmonic's own norm cannot serve, because on a quiet start the CPU cancels the harmonic bunching to FP64 roundoff while the device's FP32 phase leaves it at $\sim 10^{-7}$ of the charge. The first attempt read 6 to 8 on a deposit whose end-to-end power agreed at $10^{-3}$. The harmonic's fidelity lives in its phasor row, which needs no field normalization, and in the end-to-end harmonic power against the CPU.

That floor is the one thing the set does not resolve, and it is recorded. The device's harmonic bunching error is $\sim 2\times10^{-7}$ of the charge, three times the fundamental's phase error as $h = 3$ predicts. Where the harmonic's true bunching sits above that, the device is right. The shot-noise time-dependent window puts $b_3$ at $1/\sqrt{N}$ and the device agrees on $P_3$ with the CPU at the level in [](#val-levels-device), and a strongly bunched beam does as well. Against one time-dependent Genesis reference with shot noise, imported by the CPU and the device alike at grid 64, the device agrees on $P_1$ and $P_3$ at the levels in the same table, above the CPU's own. Where the true bunching sits below the floor, the device radiates the floor instead. On the planar steady-state tier input file with a quiet start and a dark third harmonic, whose $b_3$ is $\sim 10^{-8}$, the device's $P_3$ is 139 times the CPU's while $P_1$ holds its band. No guard refuses that case, because the same configuration with a strong seed bunches the beam past the floor within the segment (`examples/harmonics/` climbs nine decades and agrees at 4.6e-4). The phasor row states the floor per member, and a user compares it with the bunching the run is after. Steady-state Genesis holds no shot noise, which is why the reference here is time dependent.

Slice migration runs with the device resident, and no kernel is involved. `fel_migrate_slices` touches no field and runs on the host at an FEL element's last step. When the beam is resident there the pass reads the beam and the field set back first and then releases residency, since the host is then authoritative and the field came back with it. The comb readback and the element end that follow find nothing resident, so the readback moves rather than doubles, and the next element uploads the re-sliced beam. Migration grows a slice's arrays, and the device's particle buffers are a rectangle sized at setup to the largest fill. An element entry or a twin step whose largest fill exceeds the capacity grows the rectangle, growth only and without a shader recompile, and says so in the run's output. The checks are `check_migration.py`'s own input files at the device's grid. Conservation and phase continuity hold on the device run by construction, since the pass runs on read-back arrays, and the check proves the order. The run migrates past 73,000 moves with conservation and continuity at the levels in [](#val-levels-device). The heavy-migration window's exit power against the CPU is in the same table. The lockstep instrument runs on a migrating time-dependent input file with the twin re-staging every step across the changed fills and the capacity growing under it, and the ten rows sit inside the ceilings above at the single-field levels. The no-op check is byte identity on the device as it is on the CPU, the fixed-point deposit having made two device runs of one input file agree bit for bit. A frozen-phase run with migration enabled reports zero moves, its final beam matches the migrate = F device run exactly, and two migrate = F device runs match each other exactly. One property of the instrument is recorded here. The source and field rows normalize by the slice's own post-solve field. On a quiet-start input file without shot noise every slippage feeds the tail slice a field at FP64 roundoff, so those rows read 0.4 on a deposit whose end-to-end power agreed at 4e-4. The input file the check runs carries a seed and shot noise, as the time-dependent lockstep input file above does, and the rows read what the table records.

One property was inherited from the reference backends and no longer holds here. Their deposits accumulate with device atomic adds whose ordering is not fixed, so two runs of one step differed in the source's last bit or two, and no device output could be asserted byte-identical against another device run. The fixed-point accumulator above ends that, and the two-run comparison covers every array of the statistics file. Everything the kernels do not cover is refused at setup or first use, and a build without the backend refuses the knob itself with the stub's own message. Which build that is comes from detection rather than from the platform. The backend needs macOS and a Clang-family Objective-C++ compiler, since it is ARC-managed Objective-C++ against the Metal framework, and a macOS build whose Objective-C++ compiler is a GNU one takes the stub like any other. The configure output names the backend it built, and a capability-free build was measured to produce byte-identical physics to a full one.

(val-device-wake)=
## The chamber wake on the device

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-device-wake)). The other numbers of the text were written on 2026-11-13 and are kept as measured.*

The application of the chamber wake on the device is described in [](#sec-wakes). Its checks are those of the function `wake` of `tests/scripts/check_device.py`, in the section `device` of the validation suite. Their table on the page of levels, [](#val-levels-device-wake), states what each of them compares and gives its level.

The sizes of the decrement in units of the spacing of a single-precision number were evaluated once, for two configurations. The energy offset of a particle is of the order of the beam's energy spread, $\sigma_\gamma = 1.0$ for the beam of the Benchmark1-SASE line at $\gamma_0 = 11358$, where a single-precision number is spaced by $2^{-23} = 1.2\times10^{-7}$. On the section's window the mean loss rate is 1.9 keV/m and one step of 0.045 m lowers $\gamma$ by $1.7\times10^{-4}$, 1400 spacings, so one addition is rounded by up to a part in 2800 of itself, in either direction. Over the 89 steps of the segment and the 8192 particles the rounding averages down, and the energy removed over the 3.99 m agrees with the CPU's to 2.8e-5 of itself. On the `sase_wake` example, a 0.5 mm chamber with a mean loss rate of 74 keV/m, one step lowers $\gamma$ by $6.5\times10^{-3}$, 55000 spacings, and the energy removed over the 57 m line, $7.29\times10^{-4}$ of the beam's momentum, agrees with the CPU's to 9.0e-7 of itself.

(val-device-spectral)=
## The spectral propagator on the device

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-device)). The other numbers of the text were written on 2026-11-04 and are kept as measured.*

`run.device = "metal"` with `field.propagator = "spectral"` ([](spectral-field.md)) runs the spectral propagator's field half on the device: the kernel pass along $\tau$ over the window and its pad, the slippage as the ramp, the bank fed by the planes the slip passes read at the pad's first slot, and the field coarser than the beam's slices. The step's command buffer carries the push, the deposit and the filter as before, then the forward transverse transform of every plane, the window's and the pad's, the pass along $\tau$ with the kernel at $k_0 + \kappa$, the inverse transverse transform and the source add, in the order of `fel_spectral_apply`. The slip passes follow the step, at most one slice each as on the CPU, every one a pass along $\tau$ alone: the ramp to the crossing, the plane at the pad's first slot read by the direct sum into a bank slot, the ramp on, and the sponge on the pad. The host keeps the slippage state in FP64 as it keeps it for the CPU, forms each pass's shifts from it, downloads the crossed planes after the passes, adds their energy to the ledger and appends them to the bank for the pulse file, so the pulse file row of the header's `storage` part holds on the device. The coarse field's push gathers the two planes about a slice by `fel_field_sample`'s weights and its deposit scatters onto them by the same weights over the slices a plane, `fel_spectral_deposit_coarse`'s, in fixed point.

The transform along $\tau$ has no length of its own on the CPU, where FFTW takes any, and the device transforms the window and its pad as one length, which is a power of two only by accident. The pass is a mixed-radix Stockham transform of that length in threadgroup memory. Its stages are planned at setup, 4 first, then 2, 3, 5, 7 and the odd primes of what is left, and compiled into the kernel, so every index of a stage is formed from literals. A stage of radix 2, 3, 4, 5 or 7 is a butterfly: a thread takes the R inputs of one butterfly, multiplies all but the first by the stage's twiddle, and writes the R outputs of the R-point transform, whose own factors for 2, 3 and 4 are sums and sign changes. A larger prime is a direct sum, each output over its R terms. Every twiddle is an entry of the one table $W_n[k] = e^{-2\pi i k/n}$ at an exact integer index, so no angle but the ramp's is formed in single precision, and the ramp's is at most $\pi$. The inverse transform is the forward one on the conjugate spectrum, conjugated again at the write. A threadgroup transforms as many lines, transverse grid points, as one buffer of that length leaves room for in half the threadgroup memory, up to 64, so that adjacent cells of a plane are read together. The stages run in place in that buffer, each thread holding its outputs in registers across the stage's barrier. Half the memory is the limit because the measurement of the number of lines found it the fastest ([](performance.md#perf-device-tau)). A window and pad longer than the memory transforms, 2048 planes on an M3 Max, is refused with both counts. The resident record is counted byte for byte before anything is allocated, against the device's recommended working set, and a record that does not fit is refused with the bytes it needs and the bytes the device offers, which the `device` row of the header's `storage` part states below the pulse file's.

The instrument judges it as it judges the slice propagator, with the device in the twin's role, and one thing is read differently. The slice path reads the twin's rows after the solve and before the rotation. Under the ramp the field moves toward the head at every step, more than two slices a step on the segment of the Benchmark1-SASE line, so after the slip the tail slices hold the residue of a shift, two hundred times less field than before it. A source row normalized by that residue read 2.1e-3 where the slice path reads 6.3e-6, with the numerators equal. The rows are therefore read after the CPU's kernel pass and deposit and before either record slips, which `fel_spectral_step_field` and `fel_spectral_step_slip` allow, the CPU's step being the two in sequence. Read there, the rows sit at the slice path's own levels on the steady state and on the time-dependent window, and under the propagator the harmonic members and the two polarization planes hold their levels too. The levels are in [](#val-levels-device).

The production run agrees with the CPU's own spectral run inside the slice path's band, steady and time dependent. The bank's ledger is closed on a seeded window without charge through the segment, where a drift conserves the energy that entered: the window's energy at the exit plus the escaped energy closes on the device at the CPU's level, the two closures 4e-7 apart, the pulse file holds the same planes, and the escaped energies agree to 4e-7. The SASE tier's grid of 255 points does not run on the device, so the field coarser than the slices is checked on the section's own window of 48 slices at the derived default, 9 planes of 6 slices, against the CPU's coarse run per slice. Two device runs of one input file agree bit for bit on every array of the statistics file, the pass along $\tau$ carrying no atomic. The lockstep rows' ceilings are three times the CPU twin's levels under the propagator ([](#val-levels-fp32-lockstep)), the rule the other device ceilings follow, and the device's rows sit inside them: its steady field row reads 1.5e-5 against the CPU twin's 1.3e-5, and its time-dependent one 6.3e-6 against 5.1e-6. The transverse rows keep the device's own ceilings, since the CPU twin's transverse maps stay FP64. Freerun without the device is refused under the propagator. The check is `tests/scripts/check_device.py`, section 14, and the wall clocks are in [](performance.md#perf-device).

(val-device-unaveraged)=
## The unaveraged mode on the device

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-device), [](#val-levels-unaveraged) and [](#val-levels-two-polarization)). The other numbers of the text were written from 2026-09-10 to 2026-11-05 and are kept as measured.*

The mode resolves the undulator quiver, so a record step is `nsub` Strang substeps of half magnetic push, radiation kick with its source deposit, half push, and the slice's own diffract and source add ([](#sec-unaveraged)). Three kernels are the mode's own and everything else in the step is the kernels the averaged path already had.

What is reused carries most of the step, which is why the device's code for the mode is small. The four-pass solve, the accumulator's clear, the fixed-point deposit's scatter, the residency and staging, and the tick phase chart with its exact-wrap assertion are unchanged. What is new is the quiver-resolving push, the kick with its deposit, and the ledger's spontaneous reduction. Their share of the device's own seconds is measured in [](performance.md#perf-device-unaveraged), and it moves with the load exactly as the CPU's split does: 34% of the device time at 512 particles a slice and 57% at 4096.

Three quantities do not depend on the particle and are built in FP64 on the host, once a substep rather than once a particle, which is the hoist `docs/performance.md` measures. The envelope $g$, its slope, and $\cos(k_u s)$ and $\sin(k_u s)$ at the four RK stage positions of each half push arrive as eight `float4` a substep. The optical carrier's base $e^{i\Psi_\text{mid}}$ arrives per substep per slice, reduced modulo $2\pi$ first, since $\Psi_\text{mid}$ reaches some 1700 radians over a segment and no float carries that. The propagator $\exp(K_2 \delta)$ is the entry `fel_field_diffract` reads, at the substep rather than at the record step.

The lag is the one state variable of the push that no other line reads: $d\tau/ds$ depends on $\gamma$, $u_x$ and $u_y$ alone. The push therefore integrates it from zero over a substep and adds the increment to the 64-bit tick accumulator, so the lag is carried exactly and no arithmetic ever differences the increment against a lag that grew. That is what the FP32 twin of [](#val-unaveraged-fp32) could not do, and its guard on the residual is the measurement of the error it left there. The residual's own quantum overtakes the per-substep change on a long window, where a tick is $2\pi/2^{32}$ of a radiation period whatever the window. The kick then reads the lag as an angle in $[-\pi, \pi)$, where FP32 spacing is finest, exactly as the averaged push reads its own.

The deposit's bound is this mode's own. A contribution here carries $|j|/u_s$ where the averaged deposit's carries a roll-off over $\gamma$, so the bound is the run's whole charge times the largest ratio the kernel is allowed to meet. The quiver sets that ratio. $|j|$ reaches $\sqrt{2}\,a_w$ at the peak of a planar wiggle, the betatron momentum adds a hundredth of it on the checked input files, and $u_s$ falls no lower than the gamma floor the device measured at setup. One rest momentum of headroom on the numerator covers a transverse momentum no FEL beam has. The kernel checks the ratio on every particle and refuses the run through the same fault the averaged deposit's gamma floor uses, so the bound is checked rather than assumed. On the check's input files the scale is $2^{26}$ ticks per V/m against a bound of $6.6\times10^{10}$ V/m, the quantum below the FP32 spacing of the bound by the same margin as on every input file ([](#val-device), [](#val-levels-device)).

The encoder shape is the averaged step's, repeated. One record step is one command buffer holding eight dispatches a substep: the accumulator's clear, a half push, the kick with its deposit, a second half push, the ledger's reduction and the solve's four passes. One more dispatch a record step takes the energy baseline. A 60-substep step therefore encodes 481 dispatches and an 89-step segment past 42,000, which is why the per-pass instrument commits early many times over on this mode and says so.

The readback cadence is the comb's for the beam and the field, as it is on the averaged path, and one record step for the ledger. The stage factors and the carrier rotators are host writes into buffers the device is reading, so the command buffer drains once a record step before they are written. The ledger's two terms are read there because that drain has already been made. The device is busy for three quarters to nine tenths of the walk on every input file measured ([](performance.md#perf-device-unaveraged)), so the drain is not what this mode waits on.

The ledger's two terms cross the seam differently, and neither reduces with a float atomic. $\gamma$ changes only in the kick, exactly, so the record step's beam-energy change is $\sum w (\gamma_\text{end} - \gamma_\text{start}) m_e$ and the host forms it in FP64 from two readbacks in its own order. The spontaneous term $4\sum|\text{src}|^2$ has no such shortcut and reduces on the device. One threadgroup owns one chunk of one slice and one accumulator slot, reduces its chunk in threadgroup memory over a fixed pairing, and adds the result into its own slot as a compensated pair. Nothing is contended, so the arithmetic runs in one order, and two device runs of one input file give one answer. The check holds that on a time-dependent window at 4 threads against 8.

The measured levels are worst over the run, with the device in the twin's role on one segment of the Benchmark1-SASE line at grid 64 and 1024 macroparticles a slice, 89 record steps of 60 substeps. Ceilings are three times the first measurement, `check_device.py`'s own convention. Under the spectral propagator the mixed line's rows are held instead to three times the CPU twin's levels on the same input file under the propagator ([](#val-levels-unaveraged-spectral)), the rule the averaged rows follow, and the device's rows sit inside them: its field row reads 5.8e-6 against the CPU twin's 7.7e-6, read after the substeps where the CPU twin's is read after the remainder pass too. The rows are the transverse pair and the momentum pair in the quiver chart, pz, theta, the phasor, the ledger's source column, the field and the guard in ticks a record step. They are taken on a steady state and on an 8-slice window. The FP64 diag and ledger are byte identical with the twin on against off, and the production exit power is held against the CPU. The levels are in [](#val-levels-device).

The theta row is better than the CPU twin's and the phasor row better than its ([](#val-levels-unaveraged)), which is the tick chart's own doing. The ledger row is wider on the window because it is scaled by the energy the record step turned over, and on a dark-start shot-noise window a slice can turn over almost nothing.

The mutation moves what it reaches. The hook coarsens the uploaded lag accumulator by 65536 ticks, which is $9.6\times10^{-5}$ rad, and the residual angle the kick reads. The phasor, theta and field rows each move by more than a decade, and the moved levels are in [](#val-levels-device). The transverse rows do not move, and they should not: $\gamma$ changes only in the kick, so a phase perturbation reaches $x$ and $p_x$ at second order. The hook was once a no-op in the shader, returning its argument unchanged. It took its step as a fixed fraction of the argument, which makes the ratio the same integer for every argument.

What this mode's ceilings are set by is arithmetic that predates it. An FP32 forward transform, propagator multiply and inverse transform lose about $1.3\times10^{-7}$ of the field's energy every time they run, systematically and in the same direction, where the FP64 pair drifts by $1.6\times10^{-12}$ over 5340 applications. With the charge set to $10^{-30}$ C, so that the repeated diffract is the only thing acting on the field, the loss is $-1.273\times10^{-7}$ a pair at grid 64, $-1.295\times10^{-7}$ at 128, $-1.499\times10^{-7}$ at 256 and $-1.787\times10^{-7}$ at 512. That is roughly linear in the butterfly stage count. The averaged mode runs the pair once a record step and a 12-segment line therefore loses $1.4\times10^{-4}$ of the field energy, which sits under every ceiling that mode records. This mode runs it `nsub` times, so one 89-step segment of 60 substeps loses $7.2\times10^{-4}$, and on the weakly seeded steady input file that is the whole of the exit power's divergence from the CPU ([](#val-levels-device)). The check measures the per-pair loss on both input files and holds it in a band, so a pair that stopped being nearly unitary would show. The rate those four grids give is about 0.17 of an FP32 quantum a butterfly stage over the $2\log_2 n$ stages of a pair, $1.22\times10^{-7}$ to $1.83\times10^{-7}$ against the measured $1.27\times10^{-7}$ to $1.79\times10^{-7}$. The `storage` part of the run header states the projected loss of one pair and of the pairs a field record sees over the line, substeps included, and the stats file holds the rate as `setup/device_pair_loss` and the counts as `setup/n_fel_step` and `setup/n_unaveraged_substep`: 5340 pairs and $6.5\times10^{-4}$ on the one-segment unaveraged input file, 89 pairs and $1.1\times10^{-5}$ on the averaged one. The check holds the count to the input file's and the projection within a factor of two of what the same run measured. The rate is one computer's fit to four grids, which is what the factor of two allows for.

The unaveraged energy ledger therefore does not close on the device at the level it closes on the CPU, and the reason is that loss rather than the device code. On the CPU the ledger closes at the levels in [](#val-levels-unaveraged). On the device it cannot close better than the transform's accumulated loss. On an input file whose per-record energy exchange is comparable to one FP32 quantum of the field's own energy it says nothing at all. The ledger input file of `check_unaveraged.py` has a per-record $|dU|$ of $1.1\times10^{-18}$ J against a quantum of $2.0\times10^{-18}$ J on a field holding $3.3\times10^{-11}$ J, and a single-precision ledger cannot resolve an exchange that small, whatever the port does. The ledger's internal consistency, the kick-side column against the realized beam change, does hold on the device: 2.8e-6 against the CPU's own level in [](#val-levels-unaveraged), since both sides of that comparison come from the same FP32 energy offsets.

The [frame series](glossary.md#gl-frame) rides the comb here as it does everywhere. The comb's positions are where the resident state comes back to the host, so a frame is written from arrays the readback refreshed rather than from stale ones. The check holds that: with `dump_at_comb` on, a device run writes the same nine beam frames and nine field frames the CPU run writes, at the same $s$ exactly. What a frame must carry is the chart. A frame taken inside the segment holds the undulator quiver in `px`, which is a common offset of order $a_w/\gamma$ and reaches the value in [](#val-levels-device) where the averaged chart sits near 1e2. `felMethod` names the chart, so a reader cannot mistake one for the other. The comparison is on the mean and not the spread, since an rms is blind to exactly the quantity the chart adds. The device's mean tracks the CPU's at the level in the same table, which is the FP32 round trip of the chart rather than the transform loss that sets the power band above.

Two live polarizations ride the device in this mode as they ride the CPU. The mode needs no polarization vector, since the two real kinetic momenta work against and deposit into their own field components. The kick gathers both planes with the same four weights, fills a source plane for each, and each plane meets the diffraction with its own source. The crossed line is the input file, an x set then a y set, and its rows sit inside the one-plane ceilings ([](#val-levels-device)), the field row both planes summed. The FP64 stream is byte identical with the twin on against off, the mutation moves the rows it reaches, and in the production role the x plane agrees with the CPU at the level in the table. The y plane carries 1.3e-4 of the x plane there, the afterburner's transfer, and agrees at a few percent of its own value. That is what single precision does to a weak coherent transfer, and it is far from the 1 a plane that went dark would read. That case occurred: the second plane's propagator once asked for a member the kernel buffer does not hold, and its record came back an exact zero while the first plane and the field's total stayed in family. The transform pair takes from the set what it takes from one plane, since the loss is each plane's own, and the two losses are in the table.

The handedness the mode selects is checked on the device, since a total power cannot tell two circular polarizations apart. A cold beam through the helical probe is driven by a uniform seed as the scalar envelope and as each circular pair of the same total intensity. The device reproduces the scalar seed's rms energy modulation with the pair (1, +i) near the CPU's own level, and leaves the beam unmodulated with the pair (1, -i) at the CPU's own residue to three digits. The levels are in [](#val-levels-device) and [](#val-levels-two-polarization).

Harmonics, wakes, space charge and the coherent source are refused for the mode on both. `fp32_check = "freerun"` stays refused for the mode, since freerun compounds a single-precision state across steps and this twin carries none.

Under the spectral propagator ([](spectral-field.md#spectral-unaveraged)) the device's record step keeps the CPU's form. The substeps run as above, the source add and the diffraction at $k_0$ on the window's planes of each polarization block alone, since the pad's planes wait for the pass along $\tau$ as they do on the CPU. After the last substep the record step encodes the kernel's remainder, $\exp(-i\,dz\,k_\perp^2 (1/2k(\kappa) - 1/2k_0))$ over the window and its pad, as the forward transverse transform of every plane, the transform along $\tau$ with the remainder's factors in the table the kernel pass reads ([](#val-device-spectral)), and the inverse transverse transform with nothing added. The slip passes follow through the same passes the averaged step takes, with the crossed planes banked. The ledger's pad and sponge columns need the field's energy before and after the two passes, and the record is resident, so a reduction kernel sums $|E|^2$ over every plane into one slot a threadgroup before the remainder pass and again after the slip passes, and the host adds the slots in FP64 in index order, the window's planes and the pad's apart. On the segment's last record step the two passes run on the host after the exit handoff, where the CPU runs them. The twin's rows are read after the substeps, where this mode's twin reads them, since the twin's record is rebuilt from FP64 each record step and the remainder pass is the kernel pass of [](#val-device-spectral) with another table.

The mixed line of [](#val-the-unaveraged-mode-fc) holds it: an averaged segment, a pipe, an unaveraged segment, a pipe and an averaged segment over 8 slices of one wavelength at 512 macroparticles a slice. The twin's rows sit at the probe's own levels under either propagator, the source row at 3.5e-2 against 3.7e-2 under the slice propagator, since the probe's short unaveraged segment turns over little energy a record step, and the guard at 2.7e6 ticks on both. The mutation moves the theta, phasor and field rows by two to three decades. The FP64 diag and ledger are byte identical with the twin on against off. In the production role the exit power agrees with the CPU's unaveraged spectral run to 1.9e-5, the pulse file holds the CPU's 147 planes, and two device runs at 4 threads against 8 give every array of the statistics file identical. The ledger on the device closes at 3.7e-4 of the energy the record steps turned over, against 4.2e-4 under the slice propagator on the same probe, the FP32 transform pairs' own loss as above, where the CPU closes at 8e-9 and 1e-9. The pad and sponge columns themselves agree with the CPU's to 3e-7 of the sponge's total. The levels are in [](#val-levels-device).

(val-unaveraged-fp32)=
## The unaveraged advance in single precision

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-unaveraged)).*

The single-precision twin of the unaveraged advance is selected by [`run.fp32_check`](input-reference.md#param-global-fp32-check), as that of the averaged advance is ([](#val-fp32-lockstep)). The forms in which it carries the rate of the lag, the energy, the lag and the phase are described in the header of `unavg_twin_slice` of the module [`fel_unaveraged_mod`](generated/api.md#api-fel-unaveraged-mod) and in that of `fel_fp32_unavg_ode` of [`fel_fp32_mod`](generated/api.md#api-fel-fp32-mod). Its checks are two parts of `tests/scripts/check_unaveraged.py`:

- the twin on one segment in a steady state, with the seven columns of its record, the double-precision results of the run with the twin and without it, and the refusal of the freerun mode ([](#val-levels-unaveraged-twin)),
- the same columns on a line of averaged and unaveraged segments under the spectral propagator, among the other checks of that line ([](#val-levels-unaveraged-spectral)).

The twin advances every substep of a record step from the state that the step received, and the two results are compared where the record step ends. A substep is internal to the integrator, and the end of a record step is the point at which the double-precision path and a device exchange their states, so that the columns measure what a kernel of a device must reproduce. The particles of the twin read the double-precision field throughout. The five columns of the particles and the column of the ledger therefore measure the particle path alone, and the column of the field measures the arithmetic of the field alone, over the sixty substeps of a record step of that segment. The parts also establish that the twin does not change the run that it observes.

Two statements of the source refer to this section. On a state of the middle of the segment, the rate of the lag formed in single precision as the difference $\gamma/u_s - 1/\beta_0$ is zero, since the difference is a small fraction of the spacing of single-precision numbers at one. The headers give the magnitudes, and the changelog records the measurement under 2026-09-10. The column of the ledger is divided by the energy that the kicks of a record step moved and not by the net energy of the step, in which the gains and the losses nearly cancel. The changelog records under the same day the ratio that the net energy gives.

The bounds of the columns have no derivation, except that of the ledger under the spectral propagator, which is three times its first measurement. On the line under the spectral propagator each value is the largest over the rows of all three segments, and the twin of the averaged advance writes the rows of the two averaged segments. A level of that part is therefore not a level of the unaveraged twin alone. The program holds the guard of the residual of the lag at or above 32 units of its spacing in a substep, and no check records the reading of the guard. Three mutations of the twin were made by hand, and no check repeats them: the rate of the lag formed as the difference, the energy stored without its offset, and the source of a substep without its factor of two. The changelog records the first two under 2026-09-10 and the third under 2026-12-22. The freerun mode is refused for the unaveraged advance, since its twin retains no state from one record step to the next. The checks of a device in the role of the twin are in [](#val-device-unaveraged).

(val-the-coarsestep-measurement)=
## The coarse-step measurement

*No keystone makes this sweep, which `tests/run_delz_sweep.sh` runs by hand. Its numbers were written on 2026-08-11 and are kept as measured.*

The manual summarizes this in [](#sec-numerics).

SIMPLEX's reference case integrates twelve undulator periods per step with the [slice spacing](glossary.md#gl-slice-spacing) matched so slippage is one slice per step -- an order of magnitude fewer steps than one-step-per-period. Whether that economy transfers to this integrator is measured by `run_delz_sweep.sh`. Genesis4 generates one time-dependent initial state (32 slices of spacing `12*lambda0`, shot noise on). Lucifer runs the full line from that same dump at `ds_step` of 1, 2, 3, 6 and 12 periods (two-line wrapper lattices overriding `ds_step`), so every run shares one shot-noise realization and the differences are pure integration error. That sharing is what the measurement rests on, and it holds whichever realization the reference produces. The numbers below stand as measured against a Genesis4 predating the 4.6.15 seeding change. A rerun on the current reference draws a different realization and would move them in their own right, which is a property of the comparison rather than of the integrator. Total power at the twelve undulator-segment exits, against the one-period run:

| `ds_step` | max over exits | at saturation |
|---|---|---|
| 2 periods | 1.3e-1 | 1.5e-2 |
| 3 periods | 2.5e-1 | 2.8e-2 |
| 6 periods | 5.1e-1 | 2.1e-2 |
| 12 periods | 7.0e-1 | 2.6e-1 |

The max-over-exits error lives in the exponential-gain region, where a step-size error is a quasi-systematic gain-length shift. Fitted there, convergence is roughly first order (pairwise p of 1.7, 1.1, 0.5). The saturation error is oscillatory (post-saturation power oscillates, so a small phase shift moves the sampled value) and fits no clean order.

Saturation power holds to ~3% up to six periods per step, and the twelve-period matched configuration misses it by 26%. SIMPLEX's step-size economy is tied to its semianalytic field advance and does not transfer to this Genesis4-style integrator as is. `ds_step` of two to three periods is the operating point here. Six periods is defensible when only saturation power matters.

(val-interlude-steps)=
## The interlude's own steps

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-diagnostics)). The other numbers of the text were written from 2026-09-10 to 2026-11-23 and are kept as measured.*

Tao's comb carries two halves. `save_a_bunch_step` selects among the positions a tracker already reaches, and `tao_lattice_calc_mod`'s beam-track loop cuts an element into `max(1, int(1.01 L / ds))` pieces with `element_slice_iterator` where Lucifer would otherwise cross it in one map. `comb_ds_save` here was the first half alone. An FEL element reaches one position per `ds_step`, so the comb had a fine grid to select from inside a wiggler. An interlude was one `track1_bunch` call over the whole element, so it reached one position, its end, and no comb setting added another. A frame series therefore had particles through a wiggler and a single frame through a break. `run.interlude_ds_step` is the second half.

Each piece tracks the beam through its own sliced element, drifts the field by its own length, advances the common phase at the reference rate over it and takes its share of the element's slippage. Slippage is an accumulator in whole slices, so the pieces sum to the element's own and the ring rotates where the light actually passes a slice rather than at the element's end. A chicane's chord-versus-arc correction is a property of the whole break and is applied at its last element, so it is applied at that element's last piece and the pieces sum to what the element did before.

What the pieces must not do is change the answer, and two comparisons on a wiggler, quadrupole, pipe, wiggler line hold that at the levels in [](#val-levels-diagnostics). In the first the pipe alone is cut, and the exit power and the exit `sigma_x` agree with those of the whole-element run. A pipe is a drift, and the map of a drift composes exactly. In the second the quadrupole is cut as well, and the run agrees with a lattice split by hand into the same pieces, five sub-quadrupoles and ten pipes. The pieces come from Bmad's own `element_slice_iterator` rather than from splitting the lattice by hand, which is why an element's fringes stay at its own ends instead of appearing at every cut. Each hand-split sub-quadrupole has `fringe_type = full`, so the agreement also shows that what the iterator's construction changes is below notice at FEL beam sizes, the fringe kick being cubic in a transverse offset of order ten microns.

The cut quadrupole is not compared with the whole quadrupole, since Bmad's quadrupole map does not compose exactly. The `bmad_standard` map of a quadrupole without multipoles is one step of a fourth-order split of the paraxial map and the exact kinematic remainder. The whole quadrupole carries the splitting error of one step and each of its pieces a smaller one, so that a run with pieces is the more accurate of the two. Before Bmad 20261122-0, the earliest release Lucifer builds against, the map was the paraxial one, which composes exactly, and the cut run reproduced the whole-element run to 1e-13 in the exit power.

*Measured 2026-11-23: Lucifer at commit aadcf97, release build against the conda-forge package of Bmad 20261122-0, Apple M3 Max. The line is that of the check, with the quadrupole of 0.2 m at `k1 = 8`.* Just after the pipe, the particle coordinates of the whole-element run differ from those of a run with the quadrupole in 80 pieces by 4.5e-17 m rms in x and by 2.5e-20 m rms in z. With the quadrupole in two pieces the differences are smaller by factors of 17 and 14, and in three pieces by factors of 89 and 67, which is the fourth power of the length of a piece. With the pipe in ten pieces and the quadrupole whole, the exit power and the exit `sigma_x` are those of the whole-element run to 1e-13. At `interlude_ds_step = 0.04` the exit `sigma_x` of the cut run differs from that of the whole-element run by 2.2e-11. The power of the two runs agrees to 1e-15 as far as the end of the pipe and differs along the second wiggler by between 1.7e-11 and 6.9e-9, with 1.0e-9 at the exit. Over quadrupole strengths from `k1 = 2` to `k1 = 80` the difference of the coordinates rises steeply and without exception, and the difference of the exit power does not: it is 1.8e-13 at `k1 = 4`, 1.0e-9 at `k1 = 8`, 5.0e-10 at `k1 = 16` and 8.3e-10 at `k1 = 80`. The exit power of the whole-element run is therefore not held to that of the cut run by a tolerance.

Off is the default and off is the path every run took before the setting existed. An input file naming `interlude_ds_step = 0` reproduces an input file that never names it byte for byte in the diag stream and on every array of the statistics file but the input echo and the timestamp. That is what lets the recorded tier digits stand unmoved. The single-piece branch keeps `z_now = z_now + L` where the several-piece branch takes each boundary from the element's start, so the walk and the setup's record-count precompute reach the same z bit for bit and the stats arrays stay exact-sized.

Two configurations decline the cut, and the shape of both is Tao's. An element carrying a Bmad short-range wake is tracked whole. That wake is a once-per-passage kick of the element's length and pieces would make it one kick a piece, which is the judgment Tao makes where CSR or space charge would see a cut. The chamber wake needs no such refusal, being an energy loss proportional to the length applied additively in gamma, so its pieces sum to the element's own kick. `interlude_model = "genesis"` refuses the setting, that model being a transcription of Genesis's own interlude whose step is the element.

The rows and frames were counted on the checks' own line, a quadrupole of 0.2 m and a pipe of 0.4 m at `interlude_ds_step = 0.04` and `comb_ds_save = 0.02`, and the counts stand in [](#val-levels-diagnostics). The whole element has no row and no frame strictly inside the quadrupole or the pipe, the cut run has several of each with one frame a row under `dump_at_comb`, and the exit power agrees with that of the hand-split lattice.

There is one thing Tao does not do and this program does. Tao's comb gives statistics along an element but its beam dumps stay at element ends, `ix_slice == -1` guarding both the internal save and the dump file. `dump_at_comb` writes a frame at every comb row, so with the pieces on a frame is written wherever a row is, which is what a movie through a break wants.

(val-mode-peak)=
## The mode peak on a plateau

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-diagnostics)). The other numbers of the text were written on 2026-11-24 and are kept as measured.*

The run reports the split between the mode and the wide-angle emission at the record where the power inside the split angle is largest, `run/z_mode_peak` of the statistics file, and the bunching at that record, `run/bunching_peak` ([](#ug-output)). After the last undulator of a line that power does not change. A drift and a quadrupole alter the field by rounding alone, so that the records at the ends of those elements hold the same power to a few parts in $10^{16}$. `fel_stats_convergence` takes the first record whose power is within $10^{-12}$ of the largest, which on such a plateau is the end of the undulator. It took the strict maximum before, which among those records is decided by the last bit of the field, and the bunching differs from one of them to the next, since the beam drifts. `example_record.py` takes the peak of the window power, `peak_power_s` of `examples/measured.tsv`, by the same rule.

`check_diagnostics.py` holds the rule on one segment of the Benchmark1-SASE line followed by a drift, a quadrupole and a drift, in a run from noise. The power inside the split angle must agree to $10^{-12}$ at the three records from the end of the undulator, and `run/z_mode_peak` must be the first of them, at 3.99 m. The levels are in [](#val-levels-diagnostics).

*Measured 2026-11-24: Lucifer at commit 03919e7 and the same source with the rule, release builds against Bmad 20261122-0, gfortran 15.3.0.* On the line of the check the three records differ by at most $3\times10^{-16}$ of the power. With the strict maximum `run/z_mode_peak` was 4.51 m at the values 999, 1001 and 1004 of `run.ran_seed` and 4.43 m at 1000, 1002 and 1003. With the rule it is 3.99 m at all six.

Of the 30 runs of `examples/run_examples.sh`, 22 have two or more records within $10^{-12}$ of the largest mode power, three to five records each, with a spread of at most $9\times10^{-16}$. The strict maximum had chosen a record other than the first in 20 of them. The nearest record below a plateau is $3\times10^{-11}$ under it, in `flash1`, and $4\times10^{-3}$ or more in every other run, so that the distance $10^{-12}$ lies a factor of a thousand above the one and a factor of thirty below the other. The window power has such a plateau in ten runs, and its strict maximum was a record other than the first in nine. With the rule 49 values of `examples/measured.tsv` moved: `mode_peak_s` and `bunching_peak` in the 20 runs and `peak_power_s` in the nine. The bunching at the peak changed by between 0.03% and 7.8%, the largest in `taper`, where the peak moved from 56.76 m to 56.24 m. No other value moved.

The examples were also run with the rule against the conda-forge packages of Bmad 20261023.0, 20261120.0 and 20261122.0. The first two give the same table to every digit. Between the second and the third, `mode_peak_s` and `peak_power_s` agree in 28 of the 30 runs, where the strict maximum had moved `mode_peak_s` in ten runs and `peak_power_s` in two. The two runs that differ are `lucifer_off.toml` and `lucifer_gate_off.toml` of `space_charge`, a quiet load without shot noise whose power, $10^{-15}$ W, is amplified rounding. Their mode power itself differs between the two releases, by 0.8% at its peak, and its largest record is at the end of a different undulator.

(val-step-slip)=
## The step against the spacing of the slices

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-diagnostics)). The other numbers of the text were written on 2026-11-24 and are kept as measured.*

A plane of the field is coupled to the slices beneath it for one integration step and is then moved by the slippage of that step. Where the slippage is $r$ planes the start-up power is $r$ times too large ([](#sec-element)). [`run.step_slip_max`](input-reference.md#param-global-step-slip-max), 1.05 by default, bounds a derived step and refuses a stated one beyond it where the beam carries noise.

`check_diagnostics.py` holds five rows on one segment of the Benchmark1-SASE line in a window of eight slices of one wavelength, at the levels in [](#val-levels-diagnostics). At the segment's step of three periods a start from noise must be refused, with the slippage of 2.99 planes and the largest accepted `ds_step` in the message. The same input at a step of one period must be accepted. With no step stated in the lattice, the derived step must slip at most 1.05 planes, and `setup/step_from` of the statistics file must be `slice`. A quiet load with a seed field at three periods must be accepted with the line `! step slippage / plane = 2.99, above 1.05`. Before the bound the first was accepted, the derived step was 0.0596 m, four periods, and the last gave no line.

When the bound was introduced, 24 of the 500 runs of more than one slice in the validation suite slipped the field by more than 1.05 planes a step with a beam that carries noise: thirteen of `check_diagnostics.py`, five of `check_device.py`, and two each of `check_harmonics.py`, `check_spectral.py` and `check_unaveraged.py`. They run windows of one wavelength per slice at a step of three periods, or a loaded pulse at 1.9 slices a step, and their rows hold identities and not a level. Each sets `run.step_slip_max = 0` and is the run that was recorded. No example slips more than 0.9963 planes a step in a run of more than one slice.

*Measured 2026-11-24: Lucifer at commit 03919e7, release build against Bmad 20261122-0, gfortran 15.3.0, four threads.* The example `sase`, with `run.track_end=UND##4` and the values 101 to 108 of `run.ran_seed`, at `window.n_wavelength` of 1, 2, 3 and 6 and with `ds_step` of `UND` in `examples/aramis.bmad` at 0.045, 0.03 and 0.015 m, which are steps of 2.989, 2 and 1 periods. The numbers are the pulse energy at the ends of the four undulators divided by that of a reference run, as the ratio of the means of the eight random seeds with its standard error.

| wavelengths per slice | step, periods | planes a step | reference | 3.99 m | 8.74 m | 13.49 m | 18.24 m |
|---|---|---|---|---|---|---|---|
| 1 | 2 | 2.00 | 1 wavelength, 1 period | $2.01 \pm 0.15$ | $2.01 \pm 0.18$ | $2.01 \pm 0.20$ | $1.92 \pm 0.26$ |
| 1 | 2.989 | 2.99 | 1 wavelength, 1 period | $2.99 \pm 0.21$ | $2.89 \pm 0.19$ | $2.61 \pm 0.21$ | $2.28 \pm 0.28$ |
| 3 | 2.989 | 1.00 | 1 wavelength, 1 period | $1.14 \pm 0.08$ | $1.14 \pm 0.09$ | $1.13 \pm 0.12$ | $1.15 \pm 0.20$ |
| 6 | 2.989 | 0.50 | 3 wavelengths, 2.989 periods | $0.95 \pm 0.07$ | $0.93 \pm 0.07$ | $0.99 \pm 0.10$ | $0.96 \pm 0.16$ |
| 2 | 2.989 | 1.49 | 3 wavelengths, 2.989 periods | $1.31 \pm 0.07$ | $1.26 \pm 0.08$ | $1.12 \pm 0.12$ | $0.92 \pm 0.15$ |
| 1 | 2.989 | 2.99 | 3 wavelengths, 2.989 periods | $2.63 \pm 0.16$ | $2.53 \pm 0.14$ | $2.30 \pm 0.19$ | $1.98 \pm 0.28$ |

At the end of the first undulator the energy is proportional to the number of planes a step from one plane upward, and it does not depend on that number below one. The factor decreases along the line, which was not examined.

Four further cases, each as the run at one wavelength per slice and 2.989 periods a step divided by the run at one period a step, at the ends of the undulators tracked:

| case | 3.99 m | 8.74 m | 13.49 m | 18.24 m |
|---|---|---|---|---|
| quiet load, `beam.shot_noise=false field.seed_power=1e5 field.seed_waist_size=30e-6`, one run each | 1.00 | 1.01 | 1.01 | 1.01 |
| `field.propagator=spectral`, four random seeds | $1.00 \pm 0.10$ | $0.99 \pm 0.13$ | $0.99 \pm 0.12$ | $0.99 \pm 0.14$ |
| unaveraged undulators, a window of 96 wavelengths, `run.track_end=UND##2`, four random seeds | $2.86 \pm 0.03$ | $2.86 \pm 0.02$ | | |
| no `ds_step` in the lattice, eight random seeds | $4.01 \pm 0.24$ | $3.76 \pm 0.25$ | $3.22 \pm 0.26$ | $2.62 \pm 0.33$ |

The quiet load with a seed field is not affected, so that it is accepted. Under the spectral propagator the plane of the field is 15 wavelengths in these runs, the step slips it by 0.2 of a plane, and the energy is not affected. The case of a plane of one wavelength under that propagator was not run. The unaveraged mode is affected as the averaged mode is. In the last row the step derived from the gain alone was 0.0596 m, 3.97 periods, which the bound now reduces to one period. The unaveraged runs set `window.window_length=9.6e-9`, `beam.z_min=-4.8e-9`, `beam.z_max=4.8e-9` and `beam.bunch_charge=9.606645941707e-14`.

(val-derived-numerics)=
## The spacing, the step and the window that are derived from the gain

A run whose input file states no spacing of the slices, no integration step or no length of the window receives each from the beam and the gain ([](#sec-window), [](#sec-element)). The measurements of this section were made before the manual separated its measurements from its explanations. They are kept as they were recorded, each with its day and with the commit of the program at which it was recorded. A field that a record does not state, such as the build, the computer or the values of the [random seeds](glossary.md#gl-seed-random), was not recorded with it.

(val-derived-spacing)=
### The spacing

Recorded on 2026-09-06, with the program at commit `607a1df`. The derived spacing is the whole number of wavelengths in a quarter of the cooperation length. For the beam of the example `flash1` the rule gives 10 wavelengths, where the input file of the example states 12. Over four random seeds the two spacings gave pulse energies of $50.0 \pm 4.2$ µJ and $50.8 \pm 6.8$ µJ. The two differ by 1.4 percent, and the spread over the random seeds is 8 to 14 percent. The record does not state which of the two energies was obtained at which spacing.

The README of the example `flash1` records the measurement on which the quarter was chosen ([](generated/examples/flash1.md)). The spacing of 12 wavelengths is 3.4 slices in a cooperation length of 40 wavelengths, and a spacing of 6 wavelengths gave a pulse energy within the spread over the random seeds.

(val-derived-step)=
### The step

Recorded on 2026-09-06, with the program at commit `607a1df`. The derived step is a twentieth of the one-dimensional gain length, in whole periods. The value of a twentieth rests on the sweep of the step in [](#val-the-coarsestep-measurement), in which the power at saturation is within about 3 percent of its value at one period for steps of up to six periods. For the example `lcls` the rule gives three periods, which is the step that the lattice of the example states, and on the four lines for which it was evaluated it gives between one and four periods. At half the derived step, with the same random seeds, the pulse energy differed by 1.8 and by 2.1 percent in the two runs that were compared. The configurations of those two runs were not recorded.

The READMEs of two examples record runs at a step of one period in place of the three periods that their lattices state. On the example `flash1` the pulse energy was within the spread over the random seeds ([](generated/examples/flash1.md)). On the example `lcls` the gain length was the same to two decimal places, and the power at the exit was within the spread over the random seeds ([](generated/examples/lcls.md)).

The derived step replaces the step that Bmad assigns to an undulator whose lattice states none, a twentieth of a period. The lattice `tests/bmad/flash.bmad`, which states no step, had been integrated with 3300 steps in each segment of 165 periods, where the example `flash1` takes 55 steps in a segment at its stated step of three periods. At the derived step of one period, 165 steps in a segment, the two runs of the start-up measurements on that lattice ([](startup-noise.md)) took 8 and 9 s, where they had taken 67 and 85 s. The computer and the number of threads of those times were not recorded.

(val-derived-window)=
### The headroom of the window

Recorded on 2026-10-26, with the program at commit `0c706c8`. Before that commit the headroom of a derived window was one wavelength for each undulator period of the line. The schedule of the walk slips the field also over each run of interludes, at the end of the lattice and over each chicane, and it slips the field over an undulator by $L\,(1 + a_w^2)/(2\gamma_0^2\lambda_s)$ wavelengths, which is the number of periods only at resonance ([](#sec-window)). The table gives the slippage of the periods alone and the slippage of the schedule, in wavelengths, on three lines. The record names the lines, whose configurations in the program are the examples `sase`, `flash1` and `lcls`.

| line | periods alone | schedule |
|---|---|---|
| [Benchmark1-SASE line](glossary.md#gl-aramis) | 3192 | 3552 |
| FLASH1 | 990 | 1098 |
| LCLS | 3762 | 3879 |

On the Benchmark1-SASE line the periods are 10.1% less than the schedule. A run from noise through one segment of that line, in a window derived from the periods alone, lost $4.2\times10^{-15}$ J of radiation at the head of its window. Since that commit `fel_setup_slippage` is the one sum from which both the schedule and the headroom are taken.

(val-guide-kept)=
## Statements kept from the user guide

Five magnitudes stood in the user guide and in no section of a record. They are kept here as they were stated, with the day of the changelog entry that holds each.

- The Release build of Lucifer against the `bmad` package of conda-forge, version 20261023.0 in its nompi variant, with hdf5 2.2.0 and gfortran 15.3, took 29 s on an Apple M3 Max. The changelog entry is that of 2026-10-23. The number of build jobs was not recorded.
- Before release 20261023-0 of Bmad, a `z_long` wake table that sets `smoothing_sigma` took 13 to 16 percent too much energy from the beam. The changelog entry is that of 2026-10-23, on the correction of `parser_read_sr_wake` in pull request 2225 of `bmad-sim/bmad-ecosystem`. The lattices and the computer of the measurement were not recorded.
- `lucifer --fft-wisdom` with no grid named, which measures the plans of the seven grids of 32 to 2048 points on a side, took of the order of a minute. The statement entered the manual with the option on 2026-11-15. Its computer was not recorded.
- The wisdom file that `lucifer --fft-wisdom` writes is a few kilobytes. The statement entered the manual with the option on 2026-11-15.
- A set of the Genesis4 references in the directory `genesis-refs` of the cache was stated as about 0.3 GB, on 2026-11-15. On 2026-12-18 the directory of an Apple M3 Max held thirteen sets, of which twelve were 359 to 364 MB each and one was 279 MB.

(val-the-saturation-demo)=
## The saturation demo

*No keystone runs the demo, which needs Genesis4 and a clock of its own. Its numbers were written from 2026-08-18 to 2026-08-30 and are kept as measured.*

The practical end-to-end case is Genesis4's own Benchmark1-SASE configuration run to saturation over the full 57 m of its line, dark start, 96 slices, tracked three ways from identical dumps against one external clock. Its inputs, its run script and its measured result live with the demo itself, in [`../examples/saturation_demo/README.md`](../examples/saturation_demo/README.md). The averaged mode matches Genesis4 at 3.3e-4 through saturation, and the unaveraged mode rides +0.6 ln on the shot-noise radiation channel it physically resolves. On that configuration and computer (M3 Max, 12 performance cores, production builds on both sides) Genesis4 took 22 s and the averaged mode 34 s at equal cores. That is one case on one computer and *not* a general claim about either code.

Properties of Genesis4 that this transcription had to establish by reading its source are recorded in [](genesis4.md), which is the one page that tracks Genesis4 as it changes.
