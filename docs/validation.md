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
| The page checks, `tests/scripts/check_*.py` | the pages against themselves: every relative link resolves, every reference to a label names a label that the manual defines once (`check_labels.py`, which also reads the sections that the comments of the source cite, and which fails on a link with no text to a label that stands on a paragraph, since the site has no title or number to write for it), a glossary word is linked at its first use, no retired word stands, every page of the contents declares its kind in the `tags` of its front matter (`check_page_kinds.py`), an explanation names an example, a tier or a section of the suite only in a worked example, and a facility only there or in a sentence that links a reference (`check_explanations.py`), and every image a page shows is named in `docs/figures/sources.tsv` with the script that draws it (`check_figure_sources.py`) | none | the examples job of the keystone and the docs job of CI | that no page fails a check. An image drawn by a hand-run script fails where the hash of its script and of the files it reads differs from the recorded one |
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

The levels here were measured against the Genesis4 4.6.16 release. The validation suite refuses a reference reporting any other version rather than running against it, printing the one it found and the one it wants. The failure it prevents is silent: a different reference moves the recorded digits while every tolerance still passes. Three properties of 4.6.16 are load-bearing. It carries the CODATA electron rest energy, which is also Bmad's `m_electron`. Releases to v4.6.14 carried a value 2.14e-7 above it ([](#val-genesis4-releases)). And it seeds each stochastic stream from the global slice index, which this project contributed upstream, so noise realizations differ from every earlier release. And it propagates the transverse field on the wavenumbers the transform carries at either grid parity, the correction of [](#val-the-transverse-grid), which this project contributed as well, so the reference inputs run the power-of-two grids the rest of the tree runs. The digits below were re-recorded on each of those migrations, and which of them moved is stated in the changelog with the reason. The regeneration check refuses to absorb a reference change either way: it shows up as a non-empty diff on the generated table rather than as quietly different digits. Only environments this project created are used. An unrelated `devel` environment on PATH once caused an HDF5 mismatch, and the same class of mistake is why the reference's own variant is chosen to match the HDF5 its environment already runs.

Debug and production binaries are never bit-comparable to each other, and only like builds are compared.

(val-genesis4-releases)=
### Earlier releases of Genesis4

*No keystone measures a number of this section again. The two numbers stood in the page on Genesis4 and are kept here as they were stated.*

The levels of this record were measured against release 4.6.16. The differences of the earlier releases are described in [](#g4-releases), and the effect of the transverse wavenumbers on an even grid is recorded in [](#val-the-transverse-grid).

- Against a release before 4.6.15, whose rest energy of the electron exceeds that of Bmad by the fraction $2.14\times10^{-7}$, the levels of the transcription tiers increased by several percent of their own value, and every tier passed. The changelog holds the statement under 2026-08-31. The entry does not name the release and gives no levels.
- In a release before 4.6.15 the bunching of a slice could differ by 90 percent between two runs with one seed on different numbers of MPI processes. The statement entered the manual on 2026-09-03. No source of the number is recorded.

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

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-diagnostics-grid-parity) and [](#val-levels-device-refusals)), except those of the paragraph on the earlier releases of Genesis4, which are kept as measured.*

The input files of the validation suite have transverse grids whose number of points is a power of two, with the two exceptions that are named below, and a derived number of points is rounded up to a power of two ([`field.grid_n_pts`](input-reference.md#param-wavefront-grid)). One input file therefore runs on the CPU and on a device without change.

The propagator of the field solver formed its transverse wavenumbers from an index displaced by half a unit until 2026-09-09, as Genesis4 did before its release 4.6.16 ([](#sec-field)). Those wavenumbers are the ones of the transform for an odd number of points alone, so that the two programs agreed on an even grid while both were in error, and the comparisons with Genesis4 through a long field solve were made on odd grids until that release. The changelog records the correction of the kernel under 2026-09-09, and under 2026-11-08 the levels of the comparisons on both parities with the releases 4.6.15 and 4.6.16.

The displaced wavenumbers have the following effect on a comparison with a release before 4.6.16 on an even grid. With the corrected kernel in Lucifer, the power of a short planar segment on 64 points, which the validation of the device compares with Genesis4, differed by $6.4\times10^{-5}$, and by $8.4\times10^{-7}$ with release 4.6.16. The power of the fundamental in the comparison of the harmonics differed from that of release 4.6.15 by $1.4\times10^{-3}$ on 256 points and by $5.3\times10^{-8}$ on 255 points, and it differs from that of release 4.6.16 by $1.2\times10^{-7}$ on 256 points. The first level was measured between 2026-09-09 and 2026-11-08, and the others were recorded on 2026-11-08.

Two grids with an odd number of points remain. `lucifer_smoke_test` and the input file that corresponds to it have 63 points ([](#val-levels-program-structure-library)), so that a run on an odd grid is tested, since an input file may state an odd number and an imported field of Genesis4 may have one. The probes of the coupling factor of the unaveraged model have 129 points ([](#val-levels-unaveraged-coupling)), because of the effect of parity that the next paragraph describes. A device refuses an odd grid and names the nearest size that it supports, which a check of the device asserts ([](#val-levels-device-refusals)).

For an even number of points the axis lies between four points of the grid, and a beam on the axis is coupled to a field centred there by a factor that is smaller than for an odd number ([](#sec-field)). `tests/scripts/check_diagnostics.py` bounds that effect on the exit power of the example `steady_state`, between its 256 points and 255 points with the same cell ([](#val-levels-diagnostics-grid-parity)). The bound has no derivation, and the check does not compare the difference with the closed form. The checks whose reference is an analytic value of a field that the beam samples on the grid were each run once on both parities, and the changelog records their differences under 2026-10-23. No check repeats that comparison. No check compares the two tables of wavenumbers on an even grid, since the source contains the corrected table alone, and the evidence for that table is the agreement of the tiers with Genesis4 4.6.16 on even grids ([](#val-validation-from-one-command)).

(val-validation-from-one-command)=
## The measured levels of the tiers and of the checks

*Every keystone writes the tables of levels again, on both builds, and they are a page of their own ([](generated/validation-measured.md)).*

The levels of the tiers and of the checks are recorded in [](generated/validation-measured.md). The table of the tiers ([](#val-levels-tiers)) gives the level of each tier on the two builds, its tolerance, and a note on what the tier runs, on the origin of its level and on the reason for its tolerance. The paragraphs over that table state how the two programs are started, where they record, and of which differences a level is the largest. The text is that of `tests/scripts/compare_fel.py`, which makes the comparison.

The validation suite runs Genesis4 eight times, in four chains. Seven of the runs are the references of the tiers, and the eighth is that of the section `source-filter` ([](#val-source-filter)). The first run of a chain writes the particles and the field with which the runs of the chain begin. The requirements of the suite are given in [](#dev-validation-env), and the settings that a run of Genesis4 needs for a comparison in [](genesis4.md).

Together the tiers establish the following. With the models that are transcribed from Genesis4, the averaged step, the slippage of the field, the step through the elements between two segments, the space charge and the wakes of the chamber reproduce Genesis4 along the whole line, from a seed and from noise, to within the difference of the constants of the two programs. The [interlude](glossary.md#gl-interlude) model of Bmad and the unaveraged model each differ from Genesis4 by a difference of models, and the size of each difference is held as a recorded level. A beam of unequal weights gives the result of the same beam with equal weights to rounding.

The tiers do not cover the following. Both programs start from the files of Genesis4, so that no tier compares a [loader](glossary.md#gl-load). Every tier is run on one line, with a helical undulator, at one wavelength, on one grid and on one [window](glossary.md#gl-window), with the FFT field solver of Genesis4 and on one thread. The equality of a run on one thread and on eight is a check of its own ([](#val-parallelism-openmp-over-slices)). No tier contains a harmonic, a planar undulator or the [source filter](glossary.md#gl-source-filter), which the sections `harmonics` ([](#val-levels-harmonics-tier)) and `source-filter` ([](#val-levels-source-filter-genesis4)) compare with Genesis4. No tolerance is derived. A tier whose level is attributed to the constants cannot detect an error that is smaller than that level, and the phases of the particles are printed and enter no level.

(val-tiers-drawn)=
### Figures of the tiers

*Every keystone draws the figures of this section again and writes their captions.*

Each figure shows the run of Lucifer of a tier drawn over the run of Genesis4, with the difference beneath each curve, and the figure of `weight_split` shows its two runs of Lucifer. `tests/scripts/report_tier_figures.py` draws the figures through `lucifer.plot.compare` ([](python.md#python-compare)) from the work directory of the pass on the release build, and writes the numbers of each caption from the arrays that the figure draws. The keystone regenerates the captions and requires that they equal the committed ones, so that a curve that moves fails the keystone through its caption. The figures themselves are not compared, since an upgrade of the plotting library rewrites them while no result changes. A caption gives the largest difference of each block to two significant figures, divided as the label of its axis states, the level of the tier, its tolerance and the quantity that sets the level. The differences of the power and of the bunching are formed as `compare_fel.py` forms them, so that where the level is that of the power or of the bunching, the number of the caption is the level.

```{include} generated/validation-figures.md
```

Every output of the validation suite is written in its work directory, and [](#dev-tier-figure) gives the two commands that draw a tier from a kept work directory. The second figure of `tests/scripts/plot_fel_compare.py` overlays the fields of the two programs at the exit. For a tier whose level is that of the field, such as `tier1_unavg`, it shows how the level divides between the amplitude and the phase, and the changelog records under 2026-12-26 what it showed for that tier on 2026-08-18. The purpose of `weight_split` is stated in its note ([](#val-levels-tiers)), and the level at which the tier failed when the weights were dropped is recorded in [](#val-mutations).

(val-tier2-bmad)=
### The difference of the tier `tier2_bmad`

*Every keystone measures the level of the tier again ([](#val-levels-tiers)).*

The level of `tier2_bmad` is a difference between two models of an element between two segments. The note of the tier states the difference, and [](#sec-interlude) describes the two models: Genesis4 evaluates the term of the path length in a quadrupole once, at the middle of the element, and Bmad integrates it through the map of the quadrupole. The transverse momentum of a particle changes across a quadrupole, so that the two evaluations differ by a step of the bunching phase at each quadrupole, which the gain amplifies. Where the two models differ, that of Bmad is the exact integral of the term. The validation suite measures the difference from Genesis4 and does not take the result of Genesis4 as the correct one.

The attribution rests on the tier `tier2_genesis`. Its run differs from that of `tier2_bmad` in `run.interlude_model` alone, and its level is lower by several orders of magnitude ([](#val-levels-tiers)), so that no other difference contributes at the level of `tier2_bmad`. The changelog records under 2026-12-26 the step of the bunching phase that was measured after the first quadrupole on 2026-07-31, with the estimate of its size and the power difference at saturation of that day. The rounding of the rate of the phase in the interlude step, and its effect on the level of `tier2_genesis`, are recorded in [](#val-phase-rate).

(val-transport-maps)=
### The two transverse maps of the averaged model

Recorded on 2026-08-12, before the manual separated its measurements from its explanations, and kept as it was recorded. The averaged model was run with the transverse map of Bmad and with the map that was transcribed from Genesis4 ([](#sec-undbmad)), over the full time-dependent line with 32 slices and 90 records. The largest relative difference of the power along the line was $5.0\times10^{-5}$, and the total power at the exit differed by $3.0\times10^{-7}$. The on-axis intensity differed by $7.3\times10^{-4}$, the spot sizes by $6.7\times10^{-6}$ and the wrapped bunching phase by at most $1.3\times10^{-2}$ rad. The run with the map of Bmad took 3.8% longer. The routine of that map was rewritten on 2026-11-16 ([](performance.md#perf-flash1-cell)), so that this time is that of a routine that has been replaced. The computer, the compiler and the number of threads were not recorded.

### The phase theta in the comparison

*Every keystone prints the differences of the phase again and judges none of them.*

`compare_fel.py` prints the largest difference of the phases $\theta$ of the particles at the exit, its rms value and its median, and no level contains them. The paragraphs over the table of the tiers give the reason ([](#val-levels-tiers)). The changelog records under 2026-12-26 the median and the maximum that `tier2_genesis` printed on 2026-07-31.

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

The tables of `load` are in thirteen parts. The keep mode is held to the bunch that it retains, to the charge of the bunch and to the placement of its copies within their slices ([](#val-levels-load-keep)). Loads that already have noise, and a dump in slices that is named as a bunch, must be refused ([](#val-levels-load-refusals)). The power at start-up of a Gaussian bunch inside a cone of angles is compared with that of a flat [window](glossary.md#gl-window) ([](#val-levels-load-in-cone)). A steady state that is stated by its current, [`beam.current`](input-reference.md#param-beam-current), must have that current, and a charge with no length must be refused ([](#val-levels-load-steady-state)). The [transverse grid](input-reference.md#param-wavefront-grid) that setup derives from the beam must have 128 points for each of forty beam sizes, both where the input file states no grid and where it states the half width to the digits of the [header](glossary.md#gl-header) ([](#val-levels-load-derived-grid)). A flat bunch that the input file describes must have the charge that the file states, for lengths that are not a whole number of slices as for those that are, and a [`beam.sig_z`](input-reference.md#param-beam-sig-z) beside it must change neither the Pierce parameter nor the derived spacing ([](#val-levels-load-flat-bunch)). For a bunch that is read from a file, setup must derive the spacing, the integration step and the grid that it derives for the description of the same bunch, within the error of the peak current of the file ([](#val-levels-load-bunch-file)). Where the input file states no [`field.lambda0`](input-reference.md#param-wavefront-lambda0), the wavelength must be the resonance of the first FEL element at the energy of the beam, or that of the field file for a run from a dump, and a stated wavelength must be kept ([](#val-levels-load-wavelength)). Where the input file states no [`beam.shot_noise`](input-reference.md#param-beam-shot-noise), a time-dependent load must be that of a run that states `true`, and a load on which no noise can be imposed that of a run that states `false` ([](#val-levels-load-noise-default)). Where the input file of a bunch file in the sample mode states no [`beam.resample.slice_width`](input-reference.md#param-beam-resample-slice-width), the slices must have the energy spread of the bunch although a tail and a chirp lengthen the file, and a stated width must be kept ([](#val-levels-load-sampling-window)). A short bunch that the input file describes must have the [slice spacing](glossary.md#gl-slice-spacing) that the file of the same bunch gives, and a stated [`window.n_wavelength`](input-reference.md#param-window-n-wavelength) must be kept ([](#val-levels-load-short-bunch)). Where the input file states a seed and no [`field.seed_waist_size`](input-reference.md#param-wavefront-seed), the waist must be that of the rule of [](#sec-seed), the derived grid must hold the power of the seed, and a stated waist must be kept ([](#val-levels-load-seed-waist)). The particles of a bunch file that arrive first must be loaded at the head of the window in each of the modes, and must lose the least energy to the chamber wake ([](#val-levels-load-time-axis)). The part on the power at start-up is one draw of the shot noise at one [random seed](glossary.md#gl-seed-random) or the mean of four, and its bound is wide accordingly. The other parts are exact. The mean over twelve seeds is recorded in [](shot-noise.md#shot-min-measured).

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

The resampler, which loads a bunch from a file into the slices of the sample mode, is described in [](#sec-import). The section `import` of the validation suite, `tests/scripts/check_import.py`, compares it with the `importdistribution` of Genesis4 on one bunch that both programs import. A second bunch has no symmetry in time, and openPMD-beamphysics writes it in the format of each program, so that no file of Lucifer enters that comparison. Its table on the page of levels, [](#val-levels-import), states what each of its checks compares and gives its level.

The random numbers of the resampler are those of Bmad and not those of Genesis4, and the checks are divided accordingly. Where no random number enters, a check is held to rounding: the current of each slice against that of Genesis4, for both bunches, the arrival times of the distribution file against those of the openPMD file, the invariance of the import when every particle is divided into two coincident copies of unequal weight, the agreement of the two routes by which a bunch reaches the resampler, and the identity of a tracked run at 1 thread and at 8. Where a random number enters, a check is statistical: the Twiss parameters and the emittance of the central slices against those of the description, and the power at start-up against that of Genesis4, where each program resamples the file with its own random numbers. Two further rows compare the current of the loader of a described bunch, and of the import of the same bunch, with the Gaussian of the description.

The checks do not cover the keep mode and the electrons mode, which do not pass through the resampler ([](#val-the-load-path), [](#val-electron-load)). No check compares the particles that the deletion and the interpolation give with those of Genesis4, since the random numbers of the two programs differ. The assignment of the phase over one spacing of a beamlet was replaced by an assignment over the whole wavelength, and every check passed. The two are equivalent, since the copies of a beamlet make a phase that is uniform over the wavelength uniform over one spacing as well. Three other mutations of the source each failed the check that was written for it, and the changelog entry of 2026-12-21 records their levels ([](changelog.md)). The example `import` runs the resampler on a bunch that Bmad generates and tracks the beam from a dark start through the whole line.

(val-slice-migration-under-weights)=
## Slice migration under weights

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-migration)).*

[Slice migration](glossary.md#gl-migration), `run.migrate`, is described in [](#sec-migration). The section `migration` of the validation suite, `tests/scripts/check_migration.py`, checks the pass on beams of weighted [macroparticles](glossary.md#gl-macroparticle). Its table on the page of levels, [](#val-levels-migration), states what each of its checks compares and gives its level.

Genesis4 migrates only under its `one4one` load, so that no check of the section compares with Genesis4, and each is an identity of the pass. Together the checks establish five properties. The charge in the window and the charge dropped at its ends sum to the initial charge at every record. The weighted phasor of the whole beam is continuous through every pass. After the last pass the phase of every particle lies within the window of its slice. A pass over a beam whose phases do not move changes no bit of the output. A pass at the end of an undulator that is displaced by its `z_offset` reads the phase that the undulator has restored ([](#val-phasing-between-segments-measured)). A pass that does not adjust the position of a moved particle has the first two properties and not the third.

The first run of the section sets `run.migrate_check`, under which the pass in threads and the serial pass are compared bit for bit at every pass. The same comparison on a beam of independent electrons, and the identity of a run with migration at 1 thread and at 8, are checks of [](#val-electron-load). The checks of the pass on the device are in [](#val-device).

The checks do not determine the radiation that migration adds to a load of beamlets, which is measured in [](migration.md#mig-measured). Three mutations of the source each failed the check that was written for it, and the changelog entry of 2026-12-21 records their levels ([](changelog.md)).

(val-wakes-and-space-charge)=
## Wakes and space charge: kernels, convolution and the solvers

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-collective) and [](#val-levels-tiers)).*

The wake of the chamber and the space charge are described in [](#sec-wakes) and [](#sec-spacecharge). Both are transcribed from Genesis4, and they are compared with Genesis4 by the tiers `tdwk` and `tdsc` ([](#val-levels-tiers)). The checks of `tests/scripts/check_collective.py` involve no run of Genesis4. They compare runs of Lucifer with one another or with a closed form, and they are in eight parts:

- the energy of a cold beam, which changes by the work of the wake alone ([](#val-levels-collective-energy)),
- the evaluation of the convolution again after the [slice migration](glossary.md#gl-migration) has changed the current, by a move between slices ([](#val-levels-collective-stale-wake)) and by a loss of charge from the window alone ([](#val-levels-collective-drop-only)),
- the independence of the fields from the division of a particle into coincident copies ([](#val-levels-collective-charge)),
- the long-range field of a slice of one particle, which is the field of a point charge ([](#val-levels-collective-long-range)),
- the refusal of a short-range solve that has no radial scale and of a grid outside its domain ([](#val-levels-collective-refusals)),
- the short-range solve on a slice whose charge is at one transverse point ([](#val-levels-collective-collapsed)),
- the description of the chamber, which turns the wake on where it states a contribution and is refused where it lacks a length ([](#val-levels-collective-description)).

Together the parts establish that the rate of energy loss is applied as the run records it, that it follows the current of the window, and that the two solvers act on the charge of a slice and not on the number of its macroparticles. They include the states of a slice that the migration produces: no charge, one particle, and charge at one transverse point.

The parts do not compare a wake function or the short-range field with a closed form. The accuracy of the three wake functions and of the two fields rests on the tiers, and the resistive-wall wake function is compared in addition with the wake routines of Bmad ([](#val-bmad-element-wakes-across)). The agreement of a tier with Genesis4 is limited by the constants of Genesis4, whose collective routines contain constants of fewer digits than its FEL routines. The bound of each tier allows for the term that the tier enables:

| Term | Constant of Genesis4 | Relative difference from the constant of Bmad | Tier |
|---|---|---|---|
| resistive-wall and geometric wake functions | `vacimp = 376.73` | 8.3e-7 | `tdwk` |
| roughness wake function | `e = 1.6e-19`, `eps0 = 8.854e-12` | 1.4e-3 of that function | `tdwk` |
| long-range space charge | `eps0 = 8.85e-12` | 4.7e-4 | `tdsc` |

(val-bmad-element-wakes-across)=
## Bmad element wakes across the whole bunch

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-seam-wake), [](#val-levels-collective), [](#val-levels-diagnostics-zero-length-wake), [](#val-levels-diagnostics-thin-kicker) and [](#val-levels-diagnostics-interlude)).*

The method and the conventions of Bmad are described in [](#sec-seamwake). An element with a short-range wake of Bmad acts on the whole window: the slices are concatenated into one bunch, and the wake routines of Bmad are applied to that bunch without change. The checks of `tests/scripts/check_seam_wake.py` therefore test what Lucifer supplies, which is the position and the charge of every particle in the coordinate of the window and the place at which the kick is applied. They are stated in [](#val-levels-seam-wake). Each kick is the difference between a run with the wake and the same run without it.

Together the checks establish four properties:

- The direction of the window is that of Bmad. The kick of a constant wake follows its closed form in the charge ahead of each slice, no particle ahead of all charge is kicked, and the chamber wake of `wake.on` acts on the same slices.
- The amplitude is that of the wake function, for a table as for a pseudomode. The resistive-wall wake function of [](#sec-wakes), given to Bmad as a `z_long` table, produces the kick of a convolution of the same table with the particles. On a beam that the slices resolve, that kick agrees with the rate of energy loss of `wake.on` within the deficit of half a slice at the head of the window that [](#sec-wakes) derives.
- The kick is linear in the charge and does not depend on the division of a particle into copies, and a run does not depend on the number of threads.
- The wake of an element that a superposition divides is applied once.

A slice is filled over its whole length ([](#sec-quiet)), so that neighboring slices touch. Four of the checks are stated for slices that touch, and the notes of the table give the form of each.

Two identities of the energy under the chamber wake are checked with the collective terms ([](#val-levels-collective-energy)). `tests/scripts/check_diagnostics.py` checks the rule for an element of zero length ([](#sec-seam)), on a line with pipes of zero length that have a wake ([](#val-levels-diagnostics-zero-length-wake)) and on a line with a kicker of zero length ([](#val-levels-diagnostics-thin-kicker)). With the checks of `run.interlude_ds_step` it checks that an element with a wake is tracked whole while `bmad.sr_wakes_on` is set and is divided otherwise ([](#val-levels-diagnostics-interlude)).

The checks are of a longitudinal wake on an undulator of one step and on a pipe that follows it. They include no transverse wake and no wake in an interlude under the interlude model of Genesis4. The kick of the pipe is compared with that of the same pipe undivided and not with a closed form.

(val-the-unaveraged-mode-fc)=
## The unaveraged mode

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-unaveraged) and [](#val-levels-diagnostics-frames)).*

The unaveraged model, its [substep](glossary.md#gl-substep), the ends of a segment and the energy [ledger](glossary.md#gl-ledger) are described in [](#sec-unaveraged). Its checks are self-referenced or are compared with closed forms, and Genesis4 is not run. The checks of `tests/scripts/check_unaveraged.py` are in nine parts:

- the energy ledger in a steady state, at two waists and two powers of the seed and with radiation damping ([](#val-levels-unaveraged-ledger)),
- the order of the splitting of a substep, by a refinement on a fixed grid ([](#val-levels-unaveraged-order)),
- a run without a seed, and the orbit and the momentum at the ends of a segment ([](#val-levels-unaveraged-ends)),
- the coupling factor of the planar and the helical fundamental and of the planar third harmonic compared with the closed forms, and its convergence with the number of substeps ([](#val-levels-unaveraged-coupling)),
- a whole segment, and a line of averaged and unaveraged segments, compared with the averaged model ([](#val-levels-unaveraged-mixed)),
- the number of threads and the ledger in a time-dependent window ([](#val-levels-unaveraged-window)),
- the single-precision [twin](glossary.md#gl-twin) of the step ([](#val-levels-unaveraged-twin)), which [](#val-unaveraged-fp32) describes,
- the mixed line under the spectral propagator, whose kernel acts on the window and its [pad](glossary.md#gl-pad) ([](spectral-field.md#spectral-unaveraged), [](#val-levels-unaveraged-spectral)),
- the response of the exit power to the current, in both models ([](#val-levels-unaveraged-response)).

Together the parts establish the statements of [](#sec-unaveraged). The sum of every term of the ledger is conserved to rounding in a steady state, for a seed that diffracts within a substep as for one that does not, and the sum of the energy of the beam and of the field alone is conserved to first order in the substep ([](#val-energy-change)). The splitting of a substep is of second order in the field. The magnetic push alone changes neither the energy nor the emittance of the probe, and the ramps return the beam at the ends of a segment to the orbit of the averaged model. The coupling factors that the averaged model takes as inputs result from the integrated motion. The model calls no routine of the averaged coupling, and the validation suite verifies this before it runs the script, by a search of `src/fel_unaveraged_mod.f90` for the names `fel_und_coupling` and `faw` that records no row. The beam and the field pass between the two models at boundaries inside a line, the ledger has rows in the unaveraged segment alone, and a frame that is written inside that segment leaves the run unchanged in every bit. The response of the exit power to a change of the current of one part in $10^{12}$ is proportional to the change, so that the rounding errors of the push are proportional to its quantities ([](#val-phase-rate)). A run in the unaveraged model writes the series of frames, and each of its frames after the first names the method ([](#val-levels-diagnostics-frames)). The comparison of a frame with the record of the stats file at its position is made in the averaged model alone ([](#val-levels-diagnostics-frame-row)).

Twenty of the bounds have no derivation, and their notes give the comparison alone. The criterion of the two rows on the order, that 1.7 divided by the observed order not exceed one, is also satisfied by a negative order, and the name of the row on the energies of the particles states an expected order of two, where the push is of fourth order ([](#sec-unavg-step)). The errors at 80 substeps in a period are printed and are not compared. The probe of the row on the mean transverse momentum has a whole number of periods, so that the row on the centroid alone detects a segment without ramps. The rows on the number of threads compare the diagnostic file and the ledger file and no dump.

The exit power of a segment is held to the averaged model within a wide bound. The ramps shorten the length over which the field of the undulator is coupled to the beam, the jump of the phase does not compensate that reduction, and no check holds its magnitude. The changelog records the one measurement of it under 2026-12-22, with the measurements of the jump of the phase. The row on the emittance is of a probe of 20 periods, and the header of the module [`fel_unaveraged_mod`](generated/api.md#api-fel-unaveraged-mod) gives the change of the emittance over a segment of the Benchmark1-SASE line. Three mutations of the source were made by hand, and no check repeats them: the sign of the kick reversed, an entry without a ramp, and the flag of the exit omitted. The changelog records them under 2026-12-22.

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

The checks contain no comparison with another code and none with a closed form of the radiated power. The power of the component $\hat E_y$ of the crossed undulator is required to be present, and the two models are compared in it within a wide bound. A planar undulator at a `tilt` other than a quarter turn is not checked. Harmonics with two components are refused ([](#val-levels-harmonics-refusals)), so that no check of a harmonic has a second component. The crossed undulator on the [device](glossary.md#gl-device) is recorded in [](#val-levels-device-two-polarization) and [](#val-levels-device-two-polarization-window).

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

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-undulator-spectrum) and [](#val-levels-device-undulator-spectrum)).*

The spontaneous radiation of one undulator is compared with the closed forms of undulator radiation, and [](undulator-spectrum.md) contains the formulas, the runs and the measurements. The references are formulas alone, which `tests/scripts/undulator_radiation.py` evaluates, and neither Genesis4 nor the tracking of Bmad enters. The checks of `tests/scripts/check_undulator_spectrum.py` are in six parts:

- one slice of negligible size and energy spread in a planar and in a helical undulator: the planes of the pulse, the fundamental peak of the on-axis spectrum and its intensity, and the displacement and the intensity of the peak at each transverse wavenumber ([](#val-levels-undulator-spectrum-one-slice)),
- the emittance and the energy spread of a beam, a window shorter than the slippage, and slices of three wavelengths ([](#val-levels-undulator-spectrum-beam)),
- the source filter ([](#val-levels-undulator-spectrum-source-filter)),
- the spectral propagator ([](#val-levels-undulator-spectrum-spectral)),
- the unaveraged model ([](#val-levels-undulator-spectrum-unaveraged)),
- a bunch of many slices at several seeds ([](#val-levels-undulator-spectrum-bunch)).

The first part establishes that each period deposits a source proportional to the bunching of the slice, that the field advances by one plane in each period, and that the source contains the coupling factor of each type of undulator, the wavelength and the energy in the combination of the closed form. It establishes as well what the model does not contain. The default propagator gives the red shift with angle to first order, and neither model applies the angular factor of undulator radiation ([](#und-scope)). The rows that record these two differences have ranges about the values of the formulas, so that a change of the model in either respect fails them. The part on the spectral propagator establishes that it places the peak on the resonance. The last part establishes that the radiation of a bunch is the sum of that of its slices, and that its energy on the axis is that of one electron multiplied by the number of electrons, within the scatter of the seeds.

The runs of a beam with emittance or energy spread are each one realization of a random spectrum, and their bounds are correspondingly wide. In those runs the rows on the frequency of the maximum cannot fail, because the maximum is sought within an interval narrower than the bound. With the source filter on, the on-axis spectrum is compared with the bounds of the run without the filter and not with that run. The harmonics above the fundamental and the polarization away from the axis are not examined ([](#und-not-examined)). On the [device](glossary.md#gl-device) the undulator of 55 periods is run in the averaged model alone, by `tests/scripts/check_device.py` ([](#und-device), [](#val-levels-device-undulator-spectrum)).

(val-element-offsets)=
## An element's offsets, kx and kicks, against Bmad's own tracking

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-element-offsets) and [](#val-levels-device-element-offsets)).*

The attributes `x_offset`, `y_offset`, `kx`, `hkick` and `vkick` of an FEL element are described in [](#sec-element). Each acts as it does in the tracking of Bmad, and the checks compare both models with that tracking, without Genesis4. The checks of `tests/scripts/check_element_offsets.py` are in four parts:

- the offsets and the `kx`, each model compared with `bmad_standard` and with `runge_kutta` of Bmad ([](#val-levels-element-offsets-focusing)),
- the kicks, each model compared with the attribute itself ([](#val-levels-element-offsets-kicks)),
- all the attributes together, compared with the sum of their separate effects ([](#val-levels-element-offsets-composition)),
- the refusals of a `kx` on a helical element and of a pitched element ([](#val-levels-element-offsets-refusals)).

Every comparison is of the change that an attribute produces at the exit of the element, particle by particle, and not of the orbit itself. The first part establishes that the averaged model focuses about the offsets and divides the focusing by `kx` as the map of `track_a_wiggler` does, and that both models agree with the integration of the planar field. The unaveraged model is compared with that integration through the factor $1 - \tfrac54\,l_{\mathrm{ramp}}/L$ of its ramps ([](#sec-unaveraged)). The second part establishes that a kick changes the momentum by the attribute in both models.

The kicks are compared with their definition and not with a tracker of Bmad. The script prints the corresponding ratios of `bmad_standard` and of `runge_kutta` and does not check them, because the treatment of a kick on a wiggler in Bmad has changed between releases. The two refusals match the message and do not examine the exit status. The value of the composition weights the two pairs of coordinates by a ratio of maxima over all four, so that it is not the relative difference that its name states. The checks are of one planar undulator. The probe with all the attributes on the [device](glossary.md#gl-device) is recorded in [](#val-levels-device-element-offsets).

(val-the-coherent-source-simplex)=
## The coherent source (SIMPLEX hybrid)

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-coherent-source)). The other numbers of the text were written from 2026-08-18 to 2026-08-22 and are kept as measured.*

The coherent source, `run.source_model = "coherent"`, is described in [](#sec-coherent-source). The section `coherent-source` of the validation suite, `tests/scripts/check_coherent.py`, compares it with the deposit of the particles. Its table on the page of levels, [](#val-levels-coherent-source), states what each of its checks compares and gives its level.

Two numbers were measured once, and no check records them. On a dark start the power of the coherent model is about 175 times too low, because the spontaneous emission that starts a SASE process is spatially incoherent and the model omits it, and the program therefore refuses the combination. The coarse step of SIMPLEX, 12 periods in a step, changes the logarithm of the power by 2.6e-3 on the configuration of the section. A taper and harmonics were not tested at coarse steps.

(val-the-programs-own-identities)=
## The program's own identities

*Every keystone makes the checks of this section again, on both builds ([](#val-levels-program-structure) and [](#val-levels-diagnostics-stats-moments)). The table of [](#val-levels-program-structure) records no number, since each of its checks is an assertion.*

The checks of this section are of properties of the program that do not depend on the physics of a run: the library and the return of its errors ([](#dev-structure)), the reader of the input file and the command line ([](#ug-command-line)), the Python package ([](python.md)), the records of a stats file, and the continuation of a run from a checkpoint ([reading the output](reading-output.md)). The checks of `tests/scripts/check_program.py` are in fifteen parts:

- the tracker called as a library, twice in one process and on a lattice that it must refuse ([](#val-levels-program-structure-library)),
- the refusals of the reader of the input file ([](#val-levels-program-structure-input-refusals)),
- one input with its tables, its keys and its overrides in several orders ([](#val-levels-program-structure-input-order)),
- the refusals of setup for one cut of the source filter without the other, and for the migration with the radiation fluctuations that a lattice turns on ([](#val-levels-program-structure-setup-refusals)),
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

Together the parts establish three statements. The program is the library preceded by the reader of the input file: a run with no input file reproduces the run of the program, the tracker keeps no state from one call to the next, and an error of the library returns to its caller. An input that the program cannot apply is refused with a message that names the fault, in the input file and on the command line alike, the order in which an input is written has no effect, and the Python package gives the results and the messages of the program without change. A run that is stopped at the end of an element and continued from its checkpoint reproduces the run that was not stopped. The last statement is established in a steady state, across a residual of the slippage, across the migration with and without the chamber wake, across an element wake that the continuation must apply once and not twice, and across the entrance and the exit of an unaveraged segment. The same checkpoint read without `run.continuation` is an initialization, so that the declaration, and not the contents of the files, selects the mode.

A continuation is compared with the whole run to $10^{-10}$ of each quantity, the bound that the rounding of the dump format requires. Identity is required of the ids, of the populations of the slices, of the slice of every particle, and of the positions and the numbers of moves of the migration events. The two rows on the escaped energy across the residual hold it to $10^{-5}$ of the escaped energy of the whole run, where the rows across the migration hold the same quantity to $10^{-10}$. The row on the sensitivity to a shift of the phase shows that the recorded margin is the shift at which a decision of the migration changes, and it shows nothing about the agreement of a continuation with the whole run. A row on a refusal matches a part of the message with a nonzero exit status ([](#dev-refusals)). Every run of the script is made at four threads. A long-range wake is refused at setup, and no continuation across one is checked.

The validation suite makes seven further checks of a refusal in `tests/run_fel_validation.sh`, which print a line and record no row. Six lattices, each the one segment of a Benchmark1-SASE line with one defect, must each be refused with the message of that defect ([](#sec-element)). A lattice from which the attribute `fel_method` of the one segment is removed has no [FEL segment](glossary.md#gl-fel-segment), and the run must be refused with a message that names the attribute and its two values.

The row of the whole window at the end of an element is assembled from the moments of the slices, each transformed to the coordinate of the window by the shear of $(z, p_z)$ that [](#sec-pool) describes. `tests/scripts/check_diagnostics.py` compares the stored row with the same assembly made in the script, and shows that the comparison detects the omission of the term between the slices ([](#val-levels-diagnostics-stats-moments)). No check runs the program without the shear. The effect of its omission was measured once: the terms cov$(v, z)$ of the sigma matrix of the whole window are biased, and the decomposition of the window into normal modes is reported as invalid. The changelog records the two errors under 2026-12-25.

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

[](performance.md#perf-thread-scaling) measures the same curve at 96 slices in a production build and gets 6.54x at 8 threads and 8.62x at 12, which holds that claim. It also measures what the serial fraction is made of: the slippage phase with the bank's writes is the largest serial phase, 1.2 percent of the one-thread [walk](glossary.md#gl-walk) and 10.2 percent of the twelve-thread walk.

### Run time against Genesis4 at 12 workers

*No keystone measures a run time. The table was written on 2026-08-11: Apple M3 Max, 12 performance cores, production builds, gfortran 13.3 from conda-forge, 12 threads against 12 ranks. Kept as measured.*

One command reproduces this measurement on any computer:

```
./tests/run_perf_benchmark.sh
```

It detects the performance-core count (`--workers N` to override) and sizes the window to 4 slices per worker so Genesis4 does not pad. It finds the MPI launcher that matches the Genesis4 binary's own linkage, since an OpenMPI `mpirun` aborts an MPICH-linked genesis4 on sight. It times all four runs with one external clock, and refuses to print a table unless the two codes' answers agree at the documented [seam](glossary.md#gl-seam) level first.

The measurement is a 48-slice run, full line, 2048 particles per slice, identical starting dumps, production/release builds on both sides, on an M3 Max with 12 performance cores. The slice count is divisible by the worker count, so Genesis4 does not pad its window. The answers agree at the documented seam level (4.0e-2) before any timing is quoted:

| | Serial | 12 workers | Parallel speedup |
|---|---|---|---|
| Genesis4 (MPI) | 152.7 s | 35.8 s (12 ranks) | 4.3x |
| `lucifer` (OpenMP) | 123.6 s | 19.4 s (12 threads) | 6.4x |

This table was measured on a 255-point grid, before the input files moved to power-of-two grids. On a 256-point grid Genesis4's measured plan of the transform is faster than the estimated plan Lucifer made until 2026-11-14, and the comparison there, with the recorded plan, is [](performance.md#perf-flash1-cell).

Lucifer is 1.2x faster serial and 1.85x faster at 12 workers. The parallel gap is the time of communication. Genesis4's 12-rank run spent 68 s of system time on the per-step MPI slippage ring exchange and diagnostics gather, where Lucifer's slippage is an index rotation in shared memory, with nothing to communicate.

(val-bank-blocks)=
## The escaped-field bank in blocks

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-diagnostics-bank-blocks)).*

The planes that leave the [window](glossary.md#gl-window) are held in a block of as many planes as the run has threads, and [](performance.md#perf-the-bank) describes the blocks with the time that they take. The header of [`fel_bank_block`](generated/api.md#api-fel-bank-block) names the environment variable that sets the number of planes of a block for a measurement, and states that no result depends on that number. `tests/scripts/check_diagnostics.py` makes seven checks of the statement on one segment of the Benchmark1-SASE line in the unaveraged model ([](#val-levels-diagnostics-bank-blocks)).

The checks establish three statements. The stats file, the escaped file and the pulse file do not depend on the number of planes of a block, for a block of one plane, for a block that leaves a part of a block at each end of the count, and for a block that holds every plane until the walk has ended, in a run at 8 threads whose number of banked planes is odd. Each banked plane of the pulse file is the plane of the escaped file propagated to the exit, by a propagator that the script forms with the transform of numpy, so that the place of each plane in the mesh, its position of transmission and its propagation are verified plane by plane. In a run whose bunch fills the tail half of the window without a seed, the planes that leave the window first are zero in both files, and the files are again independent of the block.

The order of the banked planes by their power is verified with the origins of the two files ([](#val-levels-diagnostics-refposition)), and the independence of the number of threads with the block of the run alone ([](#val-levels-diagnostics-threads)). The checks require the number of banked planes to be odd and do not assert the number, which the changelog records under 2026-12-25. They are of the unaveraged model with one polarization under the slice propagator. Runs with harmonics, with two polarizations, under the spectral propagator and ended by `run.track_end` were compared once ([](performance.md#perf-the-bank)), and no check repeats them.

(val-fft-plan)=
## The plan of the transverse transform

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-fft-plan)).*

The plans that FFTW can make for the transverse transform, and the key that chooses among them, are described under [`run.fft_plan`](input-reference.md#param-global-fft-plan). `tests/scripts/check_fft_plan.py` runs one time-dependent probe under each value of the key, and [](#val-levels-fft-plan) states each check with its level.

Together the checks establish three statements. A run under the recorded plan or under the estimated plan is reproduced in every byte of its arrays, at one thread and at eight. The plan that a run made is the plan that its stats file and its resolved input file name, on a grid that the recorded text contains and on one that it does not. A wisdom file is written once by `lucifer --fft-wisdom`, is read by the runs that follow, and is not read where [`run.fft_wisdom_file`](input-reference.md#param-global-fft-wisdom-file) is empty. A wisdom file of another build of FFTW does not stop the command. On a Mac with Apple silicon the plan in use is required to be a recorded one, so that a build of FFTW without a text in `src/wavefront_wisdom_mod.f90` is found by the suite. On another platform, where the FFTW of the build accepts no recorded text, the script requires the run under `wisdom` to give the arrays of the run under `estimate`, in place of the check that the two differ.

The checks are of grids of 127, 128 and 256 points alone. A run under `measure`, and a run that plans from the wisdom file, is compared with the estimated plan in the energy of the window and in no other quantity, since the plan of either can differ from one run of the script to the next. The script prints the time of the field solve on the 256-point grid under each value of the key, and no check judges it.

The validation suite and `examples/run_examples.sh` set `LUCIFER_FFT_WISDOM_FILE` to an empty value where the environment does not define it, so that no wisdom file of the computer that records the digits reaches one of them. The Linux CI job runs `lucifer --fft-wisdom 32 64 128 256 512` before the suite and names the file that the command wrote in that variable. Its sections therefore plan from a file measured on the runner, and the job asserts the same tolerances.

(val-solve-rounding)=
## The rounding of the field solve

*No check of the validation suite belongs to this section alone. The levels of every section were recorded with the rounding that it describes.*

The averaged field solve multiplies a plane by the propagator of the step, divides it by the number of points of the transform and adds the source. The module [`fel_field_solve_mod`](generated/api.md#api-fel-field-solve-mod) contains these passes, and its header states how the source determines the rounding of each of their operations ([](diagnostics.md#sec-numerics)). The digits of the averaged solve therefore do not depend on the choice of the compiler between a fused operation and two separate ones.

No check examines the instructions of the compiled file. The checks of [](#val-levels-fft-plan) establish that two runs of one build give the same bytes, and the keystone establishes that an edit which leaves the arithmetic unchanged reproduces the recorded digits. The absence of a fused operation from the compiled passes was established once, by a disassembly. The changelog records it under 2026-12-22, with the changes of the last bit that an edit caused before the passes were written in this form, and it records the change of the passes under 2026-11-15.

(val-rounding-kept)=
### Statements of rounding kept from the physics manual

Three magnitudes of amplified rounding stood in the physics manual. They were measured before the manual separated its measurements from its explanations, and they are kept here as they were stated. Their days, their builds and their computers were not recorded.

- The transformation of the stored momentum to $\gamma$ and back at each step changes $\gamma$ by about one unit in the last place a step. With the constants of Genesis4 transcribed, the difference of `tier1` from Genesis4 was 2.5e-12 before the transformation was introduced and 2.8e-11 after it. The second number was the level of `tier1` at that time.
- The evaluation of $a_w$ from the lattice attribute `b_max` and back changes $a_w$ by one unit in the last place, which grows to 3.4e-12 over the line.
- The Fawley noise kick was moved from one source file to another, with its statements and the order of its random draws unchanged. The phases of the kicked particles changed by one to two units in the last place. Through 57 m of gain on the SASE example the difference grew to 1.2e-4 in the phase of the bunching and to 1.1e-9 in the power, and every recorded number held at the precision at which it was stated.

(val-particle-path)=
## The run time of the particle path

*No keystone measures a run time. The numbers of this section were written on 2026-08-22, from builds of gfortran 13.3 from conda-forge on the Apple M3 Max, and are kept as measured.*

A real 42 m case (131 slices) at 2048 particles/slice ran at parity with Genesis4 (96 vs 94 s, 12 threads vs 12 MPI ranks, same computer back-to-back). At 8192/slice it did not (164 vs 99 s). The per-element time stamps and an in-wiggler profile put the gap in one place: the FEL step's particle path (the RK4 + gather), whose time quadrupled with the particles while the per-slice field FFTs (~68 s) stayed constant. [](performance.md#perf-particles-and-grid) measures that crossover as a table, and [](performance.md#perf-the-phase-profile) is the standing phase profile every run records in `timing/` of its stats file and prints in the `timing` part of its closing block.

`programs/lucifer_advance_bench.f90` (built as `lucifer_advance_bench`) times the path serially at fixed state -- measured (min-of-5, this computer): full fel_advance 152 ns/particle-step, the RK4+ODE alone 87.5, the four sin/cos pairs the ODE evaluates 48. A clang -O3 twin of the same verbatim RK loop runs 68 ns, and its sincos loop 13.7 ns. The gap is codegen and libm rather than physics (macOS gfortran has no vectorized libm and emits scalar calls).

Two changes were adopted as one value change, since each gains nothing alone and together full fel_advance drops to ~108-125 ns and the real case 164 -> 143 s:

- per-file `-O3` on `fel_track_mod` (CMakeLists `set_source_files_properties`), and
- the paired-sincos shim (`code/fel_sincos.c`): one libm call for the (sin, cos) pair at the ODE's three call sites.

The change is at the 1-ulp level. gfortran's sin/cos intrinsics differ from libm's sincos by one ulp on ~2e-6 of arguments (measured: 73 mismatches in a 44M-point sweep of the theta domain. The C-side test of __sincos against libm sin/cos was clean, so the divergence is gfortran's intrinsic lowering), and -O3 re-contracts floating arithmetic. Per the tier contract, the full validation suite re-ran and every tier holds its Genesis4 tolerance. Four recorded values moved at the ulp-amplified level (tier1_unavg 6.934012e-02 -> 6.933979e-02, tier2_genesis 1.772017e-05 -> 1.771895e-05, tdsase 2.292890e-06 -> 2.292906e-06, weight_split 7.917158e-13 -> 3.508953e-13). The other seven are unchanged.

The interludes (the seam) track slice-parallel where they can. The per-slice track1_bunch loop runs one slice per thread (coarse granularity instead of per-particle inner threading), bit for bit at any thread count against the serial baseline (checked at 1 and 8 threads on tier2 and td2). Two boundaries remain, both deliberate. Radiation fluctuations keep the serial loop, since they draw from the one shared RNG stream inside track1, whose order must stay fixed. Wake-carrying elements were always whole-window concatenations (manual [](#sec-seamwake)), so lattices whose interludes all carry wakes see no change. Note: the scratch bunch is block-local inside the loop body and *not* an OMP `private` variable. gfortran left a `private` copy of the allocatable-component derived type improperly initialized (a deterministic 2x bunching shift, present even at one thread), while a block-local declaration gets Fortran's own default initialization.

The production (-O2) and debug (-O0) trees were never bit-identical to each other (FP contraction). The bit-for-bit keystone is a within-tree contract, and the validation suite runs the debug tree. The remaining gap to Genesis4 on the 8192 case (143 vs 99 s) sits in the per-slice field FFTs and the wake-path interludes. The clang-twin numbers bound what further particle-path codegen work could still gain (~68 ns vs ~125 per particle-step).

(val-source-filter)=
## The source filter, against Genesis4's own

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-source-filter) and [](#val-levels-device-source-filter)).*

The filter of the source is described in [](#sec-source-filter). It is transcribed from Genesis4 and is checked as every transcribed path is: both programs run the same input from the same particles and the same field, so that the difference that remains is the fidelity of the transcription. The checks of `tests/scripts/check_source_filter.py` are in five parts:

- the run against Genesis4, with an unfiltered run and two altered filters that must each differ from the reference ([](#val-levels-source-filter-genesis4)),
- the settings that are refused ([](#val-levels-source-filter-refusals)),
- the edge that `run.source_filter_tolerance` places ([](#val-levels-source-filter-tolerance)),
- the containment of a seed within the default edge ([](#val-levels-source-filter-containment)),
- the segments on which the filter acts ([](#val-levels-source-filter-scope)).

The first part establishes that the filter is transcribed to the accuracy of the path in which it acts. The filtered run agrees with Genesis4 at the level at which the tier `tdsase` agrees with the same input without the filter ([](#val-levels-tiers)). The three runs that must differ establish that the comparison depends on the filter, on the quantity that the sigmoid multiplies and on the position of its edge. The other four parts check the rules of Lucifer for the edge and for the extent of the filter, which have no original in Genesis4.

The comparison with Genesis4 is made at the defaults of Genesis4, for which the edge of the sigmoid is outside the grid. It therefore tests the gradual decrease of the sigmoid and not an edge within the grid. The checks do not establish that the derived edge is the right one for a given beam. The measurements on which the factor of the protected angle was chosen are in [](startup-noise.md#sn-method).

On the device the filter takes a different route to the same quantity. The CPU multiplies the sigmoid onto the source inside the field's own transform pair, which it has to spare. The device's fused solve adds the source in real space in its last pass, so the source is filtered in place first by four passes of its own and the solve is left exactly as it was. The two are compared on a time-dependent 256-point input file of eight slices. Genesis4's reference chain is a 255-point grid and the Metal solver takes powers of two, so the device cannot join the Genesis4 comparison, and a 64-point grid carries almost no emission beyond the edge for a filter to remove. The window power agrees and the filter removes wide-angle power, at the levels in [](#val-levels-device-source-filter). The mutation hook is the CPU check's own and the device refuses it, since it carries no second solve to make wrong. The check is `tests/scripts/check_device.py`, section `device`.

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

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-device)).*

[`run.device = "metal"`](input-reference.md#param-global-device) executes the FEL step on an Apple Silicon GPU in single precision. The representation of the state on the device, its two roles, the fixed-point deposit and the treatment of the [field set](glossary.md#gl-field-set) are described in the header of the module [`fel_device_mod`](generated/api.md#api-fel-device-mod). The headers of its routines describe the choice of the scale of the deposit with its refusals (`fel_device_dep_scale`), the rows of the device in the role of the twin (`fel_device_twin_rows`), and the release of the device and the growth of its buffers for slice migration (`fel_device_release`, `fel_device_ensure_capacity`). The entry of `run.device` lists the configurations that are refused and the builds that contain the backend, and the run times are given in [](performance.md#perf-device). The checks of `tests/scripts/check_device.py` on the averaged step under the slice propagator are in eighteen parts:

- the step of the device in a steady state, as the twin, with an error introduced into the kernels, in the freerun mode and as the run ([](#val-levels-device-steady)),
- the same on the time-dependent window ([](#val-levels-device-window)),
- the configurations that are refused, and the bank at its default ([](#val-levels-device-refusals)),
- a third harmonic on a bunched beam ([](#val-levels-device-harmonics)), on a window ([](#val-levels-device-harmonics-window)) and against Genesis4 ([](#val-levels-device-genesis-harmonics)),
- the offsets and kicks of an undulator element ([](#val-levels-device-element-offsets)),
- the fundamental beside a third harmonic without shot noise ([](#val-levels-device-harmonic-floor)),
- two polarizations in a steady state ([](#val-levels-device-two-polarization)) and on a window ([](#val-levels-device-two-polarization-window)),
- slice migration ([](#val-levels-device-migration)),
- two runs of one input file ([](#val-levels-device-two-runs)),
- the accuracy of the fixed-point deposit ([](#val-levels-device-deposit-accuracy)) and its quantum ([](#val-levels-device-deposit-quantum)),
- the refusal of harmonics with two polarizations ([](#val-levels-device-harmonics-two-planes)),
- the source filter ([](#val-levels-device-source-filter)),
- the spontaneous radiation of one undulator ([](#val-levels-device-undulator-spectrum)),
- the moments of a record of the stats file ([](#val-levels-device-record-moments)), of which two cases are under the spectral propagator.

The parts of the unaveraged mode, of the spectral propagator and of the chamber wake belong to [](#val-device-unaveraged), [](#val-device-spectral) and [](#val-device-wake). The validation suite runs the section `device` where `lucifer --version` reports a device, and a build without the backend omits it with a stated reason.

Together the parts establish the following. With the device in the role of the twin, the step of the device reproduces the double-precision step, over one step, within the ceilings of nine quantities, for the fundamental, for a third harmonic, for two polarizations and on a window in which slices migrate. The integer phase is shifted by a whole number of periods and returned exactly. The device in the role of the twin does not change the run that it observes, and an error introduced into the kernels raises the levels of the phase and of the source. A run that the device executes agrees with the same run on the CPU in the power at the exit within the end-to-end bound, in the power of each harmonic member and of each component of the polarization, in the energy that leaves the window in each member, in the orbit of an element with offsets and kicks, and in the spectrum of the spontaneous radiation of one undulator. Slice migration conserves the charge and the phases on the device as on the CPU, and a beam of which no particle leaves its slice is unchanged by the pass. Two runs of one input file are identical in every array of the stats file. A record whose moments the device reduces ([`run.device_stats`](input-reference.md#param-global-device-stats)) agrees with the record of the host to single precision, and the run is identical, bit for bit, under both. The fixed-point deposit is as accurate as the single-precision deposit that it replaced, and a quantum coarser by 20 bits does not change the level of the source. A lockstep level is the error of one step, since the state of the device is formed again from the double-precision state before every step.

The design is that of earlier work of this project, the backends for Genesis 1.3 version 4 on the branch `gpu/metal-engine` (commit 4919b01, not merged upstream). The transform kernels, the atomic additions of the device, the single command buffer of a step and the rule for the synchronization of buffers are transcribed from `MetalEngine.mm` of that branch. The kernels of the physics are transcribed from the single-precision twin of `fel_fp32_mod` and from the transverse map of Bmad. The comments of `src/device/lucifer_metal.mm` and `src/device/lucifer_device.h` state this provenance, and they hold the following facts of the method, which no header states.

The accumulator of the deposit has 64 bits in two words of 32 bits, since the device has no atomic operation on 64 bits. Every addition to the low word is unsigned, so that the number of carries belongs to the sum and not to the order of the additions. An accumulator of 32 bits, with a scale that holds the bound, has a quantum whose error exceeds that of the single-precision sum. The bound on the sum of one cell is that of every macroparticle of the run in one cell with one phase, at one eighth of the lowest $\gamma$ of the loaded beam. The charge of the run gives the bound at setup, and the source scale of the element and the roll-off of the undulator field complete it at the first step, where the program prints the scale, its origin and the margin in bits. The roll-off of the bound is that of the kernel, which takes the offset of a particle from the axis of the undulator and rotates it where the segment is tilted. The bound therefore takes the half width of the grid with the offset of the axis added, against the larger of the two curvatures. None of the input files of the checks approaches either of the two limits of the scale that the header of `fel_device_dep_scale` gives.

The lower limit of $\gamma$ of the bound is tested in the kernel of the deposit on every particle, before the contribution of the particle is converted. A particle that fails the test, or whose $\gamma$ is not a number, is omitted and sets a flag, and the host ends the run at the next position of the [comb](glossary.md#gl-comb) or at the end of the element, before a row of the stats file, a dump or a line of the printout is written from the step. The flag is read both before a readback and before a record that the device reduces. A test on the state that is read back would not cover the interval between two readbacks, and the test in the kernel also covers the device in the role of the twin, whose state is not read back.

For a field set of several members the kernel of the push gathers the field of every member at $h\theta$ in every stage of its integration, the kernel of the deposit forms the source of every member with $e^{-ih\theta}$, and each plane is transformed with the propagator of its member. The phase error of the device enters the phasor of the member $h$ multiplied by $h$. A bunching of a harmonic that is smaller than this error is not resolved, and the power of the harmonic on the device is then that of the error. The program has no refusal for such a run, since the same configuration with a stronger seed bunches the beam above the error within the segment. The comparison with Genesis4 is made on a time-dependent window with shot noise, since a steady state of Genesis4 has no shot noise.

The other pages, the source and the script refer to this section for six facts whose numbers are held elsewhere. Two runs of one input file differed with the single-precision deposit, by the amount that the header of `fel_device_mod` states, and the changelog records under 2026-09-09 the number of arrays that differed and the levels of that deposit with which the part of the accuracy compares. The contribution of the quantization to the level of the source was measured by shifting the scale with `run.device_dep_mutate`, and the changelog records the series of that measurement under 2026-12-15 and under 2026-12-25. The source and the field of a harmonic member are divided by the norm of the field of the fundamental, and the changelog records under 2026-12-25 the reading that the norm of the member itself gave. A slice whose field is at the level of rounding provides no scale for the rows of the source and of the field, which the changelog records under 2026-09-04 with the reading on a window without shot noise. The escaped energy of a harmonic member was once formed with the light time of the wavelength of the member, which the changelog records under 2026-09-12. The difference of the power between a run on the device and the same run on the CPU is bounded by the end-to-end rows of the first part.

The ceilings from $p_z$ to the field are three times the levels that the twin on the CPU gave when the check was written, and the levels of that twin are now well below them ([](#val-levels-fp32-lockstep-steady)), so that the ceilings are not derived from a present level. The ceilings of a harmonic member and the bounds of the power of a harmonic, of the second component of the polarization, of the deposit of one step and of the isolation of the components are three times their first measurements. The transverse ceilings, the floors of the guard, the factors of the mutation and the bounds of the migration, of the element offsets and of the source filter have no reason in the script. A row of the mutation compares a level with that of the run without the mutation, and a mutated level is not required to exceed its ceiling. The two rows of the comparison with Genesis4 use the bounds of the comparison with the CPU.

No row records the power of a harmonic whose bunching is below the single-precision error, which the script prints. No input file reaches the refusal of the margin of the scale, which the part of the quantum reaches through `run.device_dep_mutate` alone. The refusal of a scale outside the range of single precision and the fault of the lower limit of $\gamma$ in the kernel have no row. Each was produced once by hand, and the changelog records both under 2026-12-25. The refusal of the program for a guard below 32 units has no row, and the lockstep rows of the migrating window have no row of the guard. Of the configurations that `run.device` lists as refused, no part runs the coherent source, the wake of a Bmad element on an FEL element, space charge or the transcribed transport model. The refusal of the key by a build without the backend has no row, and the changelog records under 2026-09-03 the one comparison of such a build with a build that contains it. The freerun mode is checked on one segment in the regime of exponential gain. The run with `load_mode = "electrons"` compares two runs on the device ([](#val-levels-device-record-moments)), and no part compares that load on the device with the CPU. The runs that are compared with Genesis4 and with the closed form of the undulator spectrum have `run.device_stats = "host"`, since they read a power or the bunching from the stats file. The levels are those of one computer, an M3 Max, and no row is from a second device.

(val-device-wake)=
## The chamber wake on the device

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-device-wake)).*

The application of the chamber wake on the device, and the accuracy with which the decrement of $\gamma$ of a step is added to a single-precision energy offset, are described in [](#sec-wakes) and in the header of `fel_device_set_wake` of the module [`fel_device_mod`](generated/api.md#api-fel-device-mod). The checks are those of the function `wake` of `tests/scripts/check_device.py`, in the section `device` of the validation suite, and they form one part of the page of levels ([](#val-levels-device-wake)).

Together the rows establish that the step of the device with the wake remains within the ceilings of the window without it, that the device in the role of the twin does not change the run that it observes, and that a run on the device agrees with the same run on the CPU in the power of the window and in the energy that the wake removes, under the slice propagator and under the spectral propagator. A decrement that is enlarged through `run.device_wake_mutate` changes the energy removed by the amount of the enlargement, so that a wrong decrement would fail the comparison. Two runs on the device are identical in every array of the stats file. On the window of heavy migration the loss rates of the device are refreshed at the positions of the run on the CPU.

The size of the decrement of one step, in units of the spacing of single-precision numbers at the energy offset, was evaluated once for two configurations: the window of these checks and the example `sase_wake`. The changelog records the sizes under 2026-11-13 and under 2026-12-25, together with the agreement of the energy removed over the line of the example between the device and the CPU. That comparison was made by hand, and no row repeats it. The twin on the CPU does not apply a wake, so that the lockstep rows compare the device with the double-precision step alone. The bounds of the part are those of the same windows without the wake, and that of the energy removed is three times its first measurement.

(val-device-spectral)=
## The spectral propagator on the device

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-device)).*

With `field.propagator = "spectral"` the device applies the kernel along $\tau$ to the window and its pad, applies the slippage as the ramp, copies the planes that cross to the host for the bank, and carries a field that is coarser than the slices ([](spectral-field.md)). The transform along $\tau$ on the device is described in [](performance.md#perf-device-tau), and the routines of the passes in the headers of `fel_device_set_tau_kernel`, `fel_device_slip_pass` and `fel_device_bank_plane` of the module [`fel_device_mod`](generated/api.md#api-fel-device-mod) and of `fel_spectral_device_slip` of [`fel_spectral_mod`](generated/api.md#api-fel-spectral-mod). The checks are seven parts of `tests/scripts/check_device.py`:

- one segment in a steady state, with the device in the role of the twin, with an error introduced into the kernels, and as the run ([](#val-levels-device-spectral-steady)),
- the time-dependent window, on which the transforms along $\tau$ and the ramp act ([](#val-levels-device-spectral-window)),
- the energy and the planes of the bank on a window without charge ([](#val-levels-device-spectral-bank)),
- a field coarser than the slices, at the spacing that the program derives ([](#val-levels-device-spectral-coarse)),
- two runs of one input file ([](#val-levels-device-spectral-two-runs)),
- a third harmonic in a steady state ([](#val-levels-device-spectral-harmonics)),
- two polarizations in a steady state ([](#val-levels-device-spectral-two-planes)).

Together the parts establish that the step of the device under the propagator reproduces the double-precision step, over one step, within ceilings that are three times the levels of the twin on the CPU under the propagator ([](#val-levels-fp32-lockstep-spectral-steady), [](#val-levels-fp32-lockstep-spectral-window)), and within the ceilings of the device itself for the transverse coordinates, which that twin does not advance. They establish that the device in the role of the twin does not change the run that it observes, that an error introduced into the kernels raises the levels, and that a run on the device agrees with the same run on the CPU in its power, in the energy and the number of the planes of its bank, and slice by slice with a coarse field. Two runs on the device are identical in every array of the stats file. The rows of the twin are evaluated before the record of either step is slipped, since after the slip the slices at the tail of the window hold the remainder of a displaced field alone. The changelog records under 2026-12-25 the reading that the rows gave when they were evaluated after the slip.

The following facts of the implementation are read from `src/device/lucifer_metal.mm` and `src/device/lucifer_device.h`, and no header or page states them. In the command buffer of a step the push, the deposit and the filter are followed by the forward transverse transform of every plane of the window and of the pad, by the pass along $\tau$ with the kernel, and by the inverse transverse transform, whose last pass adds the source. The stages of the transform along $\tau$ are of radix 4 first, then of radix 2, 3, 5 and 7, and then of the odd primes that remain, and a stage of a prime above 7 is a direct sum. In the pass along $\tau$ no angle other than that of the ramp is formed in single precision, since the factors of the stages and of the kernel are entries of tables that the host forms in double precision, and the angle of the ramp does not exceed $\pi$. The pass contains no atomic addition, so that its result does not depend on the order of the threads. The longest window with its pad that the device transforms is one sixteenth of the threadgroup memory in bytes, which is 2048 planes on an M3 Max, and a longer one is refused.

The ceilings have no derivation. The bounds of the bank and of the coarse field have no reason in the script. No part runs the two refusals of the device under the propagator, that of a window with its pad longer than the threadgroup memory admits and that of a record larger than the working set of the device. The freerun mode under the propagator is refused without the device, which a row of the twin on the CPU records ([](#val-levels-fp32-lockstep-spectral-refusals)). No check reads the rows of the `storage` part of the header, which state the bytes of the record on the device and of the pulse file. The coarse field is checked at the derived spacing on one window. The parts of the third harmonic and of the two polarizations are steady states, and the window of the chamber wake ([](#val-device-wake)) and the mixed line of the unaveraged mode ([](#val-device-unaveraged)) are the other runs under the propagator.

(val-device-unaveraged)=
## The unaveraged mode on the device

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-device)).*

On the device a record step of the unaveraged mode ([](#sec-unaveraged)) is one command buffer that contains all of its substeps. Three kernels belong to the mode, those of the push, of the kick with its deposit and of the spontaneous term of the ledger, and the field solve is that of the averaged step ([`run.device`](input-reference.md#param-global-device)). The representation of the state in this mode, the quantities that the host forms in double precision for each substep, the two terms of the ledger, the rows of the device in the role of the twin and the passes under the spectral propagator are described in the header of the module [`fel_device_mod`](generated/api.md#api-fel-device-mod) and in the headers of its routines `fel_device_unavg_step`, `fel_device_unavg_ledger`, `fel_device_unavg_twin_rows`, `fel_device_set_tau_remainder`, `fel_device_unavg_remainder` and `fel_device_field_energy`. The time of each kernel is given in [](performance.md#perf-device-unaveraged) and in [](performance.md#perf-device-unaveraged-spectral). The checks are seven parts of `tests/scripts/check_device.py`:

- one segment in a steady state, with the device in the role of the twin, with an error introduced into the kernels, and as the run ([](#val-levels-device-unaveraged-steady)),
- the frames of a run on the device ([](#val-levels-device-unaveraged-frames)),
- the time-dependent window, and two runs of one input file at 4 and at 8 threads ([](#val-levels-device-unaveraged-window)),
- the energy that a pair of single-precision transforms removes from the field, and the estimate of it that the program makes at setup ([](#val-levels-device-pair-loss)),
- two polarizations on the crossed line ([](#val-levels-device-unaveraged-two-planes)),
- a line of averaged and unaveraged segments under the spectral propagator ([](#val-levels-device-unaveraged-spectral)),
- the circular polarization to which a helical undulator couples ([](#val-levels-device-handedness)).

Together the parts establish five statements. The kernels of the mode reproduce the double-precision record step, over one record step, within the ceilings of nine quantities, in a steady state, on a window, with two polarizations and on the line under the spectral propagator. The device in the role of the twin does not change the diagnostic file or the ledger of the run that it observes. An error introduced into the kernels raises the levels of the phase, of the phasor and of the field. A run that the device executes agrees with the same run on the CPU in its power, in its frames and in the polarization to which it couples, and two such runs of one input file are identical at 4 and at 8 threads. The loss of energy of a pair of transforms is within a factor of two of the estimate made at setup. A lockstep level is the error of one record step, since the state of the device is formed again from the double-precision state before every record step.

The header of `fel_device_mod` refers to this section for the kernels of the mode. The following properties of them are stated in comments of `src/device/lucifer_metal.mm` and of `src/fel_unaveraged_mod.f90`, and in no header. The rate of the lag depends on $\gamma$, $u_x$ and $u_y$ alone, and no other equation of the push contains the lag. The kernel of the push therefore integrates the lag from zero over a substep and adds the increment to the 64-bit integer that holds it, so that no difference is formed between the increment and a lag that has grown. The kernel of the kick reads the lag as an angle in $[-\pi, \pi)$. The propagator of a substep is that of `fel_field_diffract` for the length of the substep. The bound of the fixed-point deposit ([](#val-device)) is the whole charge of the run multiplied by the largest ratio $|j|/u_s$ that the kernel admits, in which $|j|$ is taken as $\sqrt{2}\,a_w$ with one rest momentum added and $u_s$ as the lower limit of $\gamma$ that the device takes at setup. The kernel compares the ratio of every particle with this largest ratio, and a particle beyond it ends the run by the fault that the lower limit of $\gamma$ raises in the averaged deposit. The host writes the factors of the stages and the rotators of the carrier into buffers that the device reads, so that the command buffer is completed once in a record step before they are written, and the two terms of the ledger are read at that point. The spontaneous term is summed on the device without an atomic addition: one threadgroup owns one part of one slice and one element of the accumulator, sums its part in a fixed order of pairs and adds the result as a compensated pair, so that the sum does not depend on the order of the threads. With two polarizations the kernel of the kick gathers both components of the field with the same four weights and deposits a source for each.

The header refers to this section also for the measurement behind its estimate of the loss of a pair. The rate of the estimate is a fit to the losses that one computer gave on grids of 64, 128, 256 and 512 points with a negligible charge. The check repeats the measurement on the grid of 64 points alone. The changelog records the four losses under 2026-12-25, with the other numbers that this section held alone: the scale and the bound of the deposit on the input files of the check, the energies for which the ledger of one segment resolves no exchange, the agreement of the kicks with the change of the energy of the beam, and the levels of the mixed line under the slice propagator. It records the measurements that were made when the mode was written for the device under 2026-09-10, 2026-09-11 and 2026-09-12.

The energy ledger of a run on the device does not close to the level of the CPU ([](#val-levels-unaveraged)), since every pair of transforms removes energy from the field and the ledger has no term for that loss. The one closure of a run on the device that a row records is that of the mixed line. On one segment the agreement of the column of the kicks with the change of the energy of the beam holds on the device as on the CPU, since both are formed from the same single-precision energy offsets, and no row records it. Two defects of the kernels are recorded. `run.fp32_mutate` once changed nothing in the kernel of the deposit, which the changelog records under 2026-09-10, and the three rows of the mutation now require a response. The second component of the field of a run with two polarizations was once returned as zero while the first component and the total power were correct, which the changelog records under 2026-12-25, and each component is now compared with its own power on the CPU.

The ceilings of the nine quantities are three times their first measurements and have no derivation, and the ceilings of the mixed line are three times the levels of the twin on the CPU on the same line. On that line each level is the largest over the three undulators, of which two are of the averaged model. The rows of the mutation examine the phase, the phasor and the field, and no row requires that the transverse columns be unchanged. The two rows of the circular polarization compare runs on the device with one another, and the same runs on the CPU are in [](#val-levels-two-polarization-helical). No part runs a refusal of the mode. Harmonic members, the chamber wake, space charge and the coherent source are refused for an unaveraged element on the CPU and on the device alike, and of these the validation suite checks the refusal of the harmonic members, on the CPU ([](#val-levels-harmonics-refusals)). The freerun mode is refused for the unaveraged twin, which a row records without the device ([](#val-levels-unaveraged-twin)). No row reaches the fault of the kernel of the kick, and no row reads the scale of the deposit in this mode. The losses of a pair on the grids above 64 points, the ledger of one segment on the device and the mixed line under the slice propagator have no row.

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

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-diagnostics-interlude) and [](#val-levels-diagnostics-frame-position)). The measurement of 2026-11-23 at the end of the text is a record of that day and is kept as measured.*

[`run.interlude_ds_step`](input-reference.md#param-global-interlude-ds-step) divides an element between two FEL segments into pieces, so that records of the stats file and frames lie inside the element. The entry of the key describes what one piece does, and the header of [`fel_interlude_pieces`](generated/api.md#api-fel-interlude-pieces) states that the number of the pieces is the expression of Tao, from the loop of `tao_lattice_calc_mod` that tracks a beam. `tests/scripts/check_diagnostics.py` makes its checks on a line of an undulator, a quadrupole, a pipe and a second undulator, in two parts:

- the value zero of the key, a divided pipe and a divided quadrupole compared with their references, the numbers of the rows and of the frames inside the divided elements, the record of the pieces at setup, and the cases in which an element is not divided or the key is refused ([](#val-levels-diagnostics-interlude)),
- the position and the time that the particle records of a frame inside a divided element state ([](#val-levels-diagnostics-frame-position)).

The parts establish the following. A run that states the key at zero writes the diagnostic text file of a run that does not state it. A pipe in pieces reproduces the pipe tracked whole in the exit power and in the exit rms size, and a line whose quadrupole and pipe are both in pieces reproduces a lattice that is divided by hand into the same pieces. The rows and the frames lie at the ends of the pieces, in the numbers that the lengths of the elements and the step give, and setup records the number of the pieces before the run tracks. A frame is thereby written inside an element, where the comb of Tao gives the statistics along an element and writes its dumps of the beam at the ends of the elements alone. An element with a short-range wake of Bmad is tracked whole while `bmad.sr_wakes_on` is set and is divided otherwise. The key is refused with `run.interlude_model = "genesis"`, and space charge on an element between segments is refused.

The quadrupole in pieces is not compared with the quadrupole tracked whole, since the `bmad_standard` map of a quadrupole in Bmad 20261122-0 does not compose exactly. The record below measured the difference of the two, and the changelog describes the map under 2026-11-23.

Every run of these parts is a steady state, so that no check tests the part of the slippage of an element that one piece adds ([](#sec-slippage)), nor a rotation of the field record inside a divided element. The line has no bend, so that the correction of a chicane, which is applied at the last piece of its last element, is not tested. At the value zero the diagnostic text file alone is compared, and the stats file is not. The two rows that compare the exit power of a run with a wake of zero take as their reference the run in which the quadrupole and the pipe are divided, and not a run that tracks the elements whole. No check runs the wake of the vacuum chamber on a divided element.

*Measured 2026-11-23: Lucifer at commit aadcf97, release build against the conda-forge package of Bmad 20261122-0, Apple M3 Max. The line is that of the check, with the quadrupole of 0.2 m at `k1 = 8`.* Just after the pipe, the particle coordinates of the whole-element run differ from those of a run with the quadrupole in 80 pieces by 4.5e-17 m rms in x and by 2.5e-20 m rms in z. With the quadrupole in two pieces the differences are smaller by factors of 17 and 14, and in three pieces by factors of 89 and 67, which is the fourth power of the length of a piece. With the pipe in ten pieces and the quadrupole whole, the exit power and the exit `sigma_x` are those of the whole-element run to 1e-13. At `interlude_ds_step = 0.04` the exit `sigma_x` of the cut run differs from that of the whole-element run by 2.2e-11. The power of the two runs agrees to 1e-15 as far as the end of the pipe and differs along the second wiggler by between 1.7e-11 and 6.9e-9, with 1.0e-9 at the exit. Over quadrupole strengths from `k1 = 2` to `k1 = 80` the difference of the coordinates rises steeply and without exception, and the difference of the exit power does not: it is 1.8e-13 at `k1 = 4`, 1.0e-9 at `k1 = 8`, 5.0e-10 at `k1 = 16` and 8.3e-10 at `k1 = 80`. The exit power of the whole-element run is therefore not held to that of the cut run by a tolerance.

(val-mode-peak)=
## The mode peak on a plateau

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-diagnostics-mode-peak)). The measurement of 2026-11-24 that follows the text is a record of that day and is kept as measured.*

A run reports the division of its power between the mode and the emission at wide angles at one record, the first whose power inside the split angle is within $10^{-12}$ of the largest. [](#ug-output) gives the rule with its reason: after the last undulator of a line the records at the ends of the elements hold the same power to rounding, and the last bit of the field would decide the strict maximum among them. `tests/scripts/check_diagnostics.py` makes two checks of the rule ([](#val-levels-diagnostics-mode-peak)).

The checks establish that, on a line of one undulator followed by a drift, a quadrupole and a drift, in a run from noise, at least three records have a power inside the split angle within $10^{-12}$ of the largest, and that `run/z_mode_peak` is the position of the first of them.

The position is not compared with the end of the undulator, and `run/bunching_peak` is not compared with the bunching of that record. The run has one value of `run.ran_seed`, where the record below shows that the strict maximum depended on the seed. `tests/scripts/example_record.py` takes the column `peak_power_s` of `examples/measured.tsv` by the same rule. No check of this section examines that column, and the keystone requires the regenerated `examples/measured.tsv` to equal the committed one.

*Measured 2026-11-24: Lucifer at commit 03919e7 and the same source with the rule, release builds against Bmad 20261122-0, gfortran 15.3.0.* On the line of the check the three records differ by at most $3\times10^{-16}$ of the power. With the strict maximum `run/z_mode_peak` was 4.51 m at the values 999, 1001 and 1004 of `run.ran_seed` and 4.43 m at 1000, 1002 and 1003. With the rule it is 3.99 m at all six.

Of the 30 runs of `examples/run_examples.sh`, 22 have two or more records within $10^{-12}$ of the largest mode power, three to five records each, with a spread of at most $9\times10^{-16}$. The strict maximum had chosen a record other than the first in 20 of them. The nearest record below a plateau is $3\times10^{-11}$ under it, in `flash1`, and $4\times10^{-3}$ or more in every other run, so that the distance $10^{-12}$ lies a factor of a thousand above the one and a factor of thirty below the other. The window power has such a plateau in ten runs, and its strict maximum was a record other than the first in nine. With the rule 49 values of `examples/measured.tsv` moved: `mode_peak_s` and `bunching_peak` in the 20 runs and `peak_power_s` in the nine. The bunching at the peak changed by between 0.03% and 7.8%, the largest in `taper`, where the peak moved from 56.76 m to 56.24 m. No other value moved.

The examples were also run with the rule against the conda-forge packages of Bmad 20261023.0, 20261120.0 and 20261122.0. The first two give the same table to every digit. Between the second and the third, `mode_peak_s` and `peak_power_s` agree in 28 of the 30 runs, where the strict maximum had moved `mode_peak_s` in ten runs and `peak_power_s` in two. The two runs that differ are `lucifer_off.toml` and `lucifer_switch_off.toml` of `space_charge`, a quiet load without shot noise whose power, $10^{-15}$ W, is amplified rounding. Their mode power itself differs between the two releases, by 0.8% at its peak, and its largest record is at the end of a different undulator.

(val-step-slip)=
## The step against the spacing of the slices

*Every keystone measures the levels of this section again, on both builds ([](#val-levels-diagnostics-step-slip)). The measurement of 2026-11-24 that follows the text is a record of that day and is kept as measured.*

[](#sec-element) describes the coupling of a plane of the field to the slices during one integration step, and the bound that [`run.step_slip_max`](input-reference.md#param-global-step-slip-max) places on the slippage of a step. `tests/scripts/check_diagnostics.py` makes ten checks of the bound on one segment of the Benchmark1-SASE line (five of them in a window of slices of one wavelength, and five on segments of other lengths and in windows of other spacings) ([](#val-levels-diagnostics-step-slip)).

The checks establish six statements. A step that the lattice states and that slips the field by three planes is refused for a beam with noise, and the message gives the slippage and the largest `ds_step` that is accepted. The same input is accepted at a step of one period. A step that the lattice does not state is derived within the bound, and the stats file records that the slice set it. A load without noise is accepted at the refused step, with a warning. On segments of 4 to 266 periods the element takes the fewest steps that satisfy the bound on the slippage and the bound of a twentieth of the gain length, also where a whole number of periods meets the bound on the slippage exactly. The largest `ds_step` and the smallest `window.n_wavelength` that the message of the refusal names are accepted, and one step or one wavelength fewer is refused.

The accepted runs end after their setup, so that no check tracks a beam at a derived step. No check measures the statement on which the bound rests, that the power of a start from noise is too large by the slippage of a step in planes. The record below measured it once, over eight seeds. The checks are of the averaged model under the slice propagator.

The runs of the validation suite that test an identity at a step of three periods, in a window of one wavelength for each slice, set `run.step_slip_max = 0`, which accepts any step. The changelog gives their number under 2026-11-24 and their division among the check scripts under 2026-12-25.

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
## The wavelength, the spacing, the step and the window that are derived

A run whose input file states no wavelength, no spacing of the slices, no integration step or no length of the window receives each from the beam, the undulator and the gain ([](#sec-window), [](#sec-element)). The measurements of this section were made before the manual separated its measurements from its explanations. They are kept as they were recorded, each with its day and with the commit of the program at which it was recorded. A field that a record does not state, such as the build, the computer or the values of the [random seeds](glossary.md#gl-seed-random), was not recorded with it.

(val-derived-spacing)=
### The spacing

Recorded on 2026-09-06, with the program at commit `607a1df`. The derived spacing is the whole number of wavelengths in a quarter of the cooperation length. For the beam of the example `flash1` the rule gives 10 wavelengths, where the input file of the example states 12. Over four random seeds the two spacings gave pulse energies of $50.0 \pm 4.2$ µJ and $50.8 \pm 6.8$ µJ. The two differ by 1.4 percent, and the spread over the random seeds is 8 to 14 percent. The record does not state which of the two energies was obtained at which spacing.

The README of the example `flash1` records the measurement on which the quarter was chosen ([](generated/examples/flash1.md)). The spacing of 12 wavelengths is 3.4 slices in a cooperation length of 40 wavelengths, and a spacing of 6 wavelengths gave a pulse energy within the spread over the random seeds.

(val-derived-step)=
### The step

Recorded on 2026-09-06, with the program at commit `607a1df`. The derived step is a twentieth of the one-dimensional gain length, in whole periods. The value of a twentieth rests on the sweep of the step in [](#val-the-coarsestep-measurement), in which the power at saturation is within about 3 percent of its value at one period for steps of up to six periods. For the example `lcls` the rule gives three periods, which is the step that the lattice of the example states, and on the four lines for which it was evaluated it gives between one and four periods. At half the derived step, with the same random seeds, the pulse energy differed by 1.8 and by 2.1 percent in the two runs that were compared. The configurations of those two runs were not recorded.

The READMEs of two examples record runs at a step of one period in place of the three periods that their lattices state. On the example `flash1` the pulse energy was within the spread over the random seeds ([](generated/examples/flash1.md)). On the example `lcls` the gain length was the same to two decimal places, and the power at the exit was within the spread over the random seeds ([](generated/examples/lcls.md)).

The derived step replaces the step that Bmad assigns to an undulator whose lattice states none, a twentieth of a period. The lattice `tests/bmad/flash.bmad`, which states no step, had been integrated with 3300 steps in each segment of 165 periods, where the example `flash1` takes 55 steps in a segment at its stated step of three periods. At the derived step of one period, 165 steps in a segment, the two runs of the start-up measurements on that lattice ([](startup-noise.md)) took 8 and 9 s, where they had taken 67 and 85 s. The computer and the number of threads of those times were not recorded.

*Measured 2026-12-30: Apple M3 Max, release build against Bmad 20261122-0, gfortran 15.3.0, one value of `run.ran_seed`.* Until that day an element took the number of steps nearest to its length divided by the largest admitted step, and it now takes the fewest that are no longer than that step. The line of the example `sase`, with no `ds_step`, a charge of 0.144 pC in place of 0.288 pC and 5 wavelengths a slice, has a largest admitted step of five periods. Its segments of 266 periods took 53 steps, of 5.02 periods and 1.004 planes of slippage, and take 54, of 4.93 periods and 0.985 planes. At the exit the energy of the field in the window is larger by 3.0 percent and the power by 1.5 percent. At the charge of the example the largest admitted step is four periods, the segments take 67 steps under either rule, and every array of the stats file is the same.

(val-file-beam)=
### The spacing and the step of a bunch from a file

*Measured 2026-12-31: Apple M3 Max, release build against Bmad 20261122-0, gfortran 15.3.0.* The spacing, the step and the grid of a run whose beam is read from `beam.position_file` are derived from the particles of the file ([](#sec-window)). Until that day the spacing of such a run was one wavelength where the input file stated none, and the step was that of Bmad, a twentieth of a period, where the lattice stated none. The bunch of the first table on the line of the example `sase`, read from its file, was integrated in 63,840 steps at one wavelength a slice. It now takes 804 steps at 37 wavelengths a slice, and its description takes 804 steps at 38.

The first table gives the energy of the pulse at the exit at the derived values, and its difference from the energy at half the derived step and at half the derived spacing. The bunches are Gaussian. On the line of the example `sase` the bunch has a peak current of 3 kA and an rms length of 30 nm, twice the cooperation length, and on the line of the example `flash1` it has 2.5 kA and 1.2 µm, which is 2.2 cooperation lengths. Each file has 400,000 particles, and each description is of the bunch in the file. The `ds_step` of the lattices was removed. The derived spacing is 37 wavelengths for the file and 38 for the description on the first line, and 9 and 10 on the second. The derived step is four periods on the first line and one period on the second. The seeded runs have a seed of 100 MW, and the others start from shot noise. Three values of `run.ran_seed` were used. The energy and the difference in the spacing of the last two rows are of eleven values. The two runs of a difference in the step have the same random numbers, and those of a difference in the spacing do not. The errors are standard errors of the mean.

| line | beam | start | energy | against half the step | against half the spacing |
|---|---|---|---|---|---|
| `sase` | file | seed | 0.838 µJ | $-1.1 \pm 0.1$ % | $0.8 \pm 1.4$ % |
| `sase` | description | seed | 0.833 µJ | $-1.2 \pm 0.1$ % | $3.2 \pm 1.0$ % |
| `sase` | file | noise | 0.146 µJ | $-1.4 \pm 0.1$ % | $-7 \pm 30$ % |
| `sase` | description | noise | 0.144 µJ | $-1.9 \pm 0.2$ % | $1 \pm 12$ % |
| `flash1` | file | seed | 20.4 µJ | $-0.8 \pm 0.1$ % | $-2.6 \pm 4.0$ % |
| `flash1` | description | seed | 19.9 µJ | $-0.7 \pm 0.1$ % | $-1.1 \pm 1.3$ % |
| `flash1` | file | noise | 5.12 µJ | $-1.5 \pm 0.3$ % | $-5.6 \pm 4.1$ % |
| `flash1` | description | noise | 5.55 µJ | $-1.1 \pm 0.3$ % | $-2.4 \pm 5.5$ % |

The effect of the step is the same for a file as for its description within 0.5 percent. No difference between the two spacings of a file exceeds twice its error.

The second table gives the energy at the exit for bunches of about a cooperation length, 15.1 nm, against the number of slices to the rms length $\sigma_z$ of the bunch. It is relative to the energy at the finest spacing of its row. The line is that of the example `sase`, with a peak current of 3 kA, a seed of 1 MW, 8192 macroparticles in a slice and a grid of 64 points over a half width of 0.1 mm. Every run has the step of four periods, and one value of `run.ran_seed` was used. The last column is the spacing that a quarter of the cooperation length gives, 38 wavelengths.

| $\sigma_z$ | beam | finest spacing | 8 slices | 4 slices | 38 wavelengths |
|---|---|---|---|---|---|
| 7.5 nm | file | 5 wavelengths | 0.985 | 0.994 | 1.233 |
| 7.5 nm | description | 5 wavelengths | 0.996 | 0.881 | 1.211 |
| 15.1 nm | file | 9 wavelengths | 1.001 | 1.042 | 1.042 |
| 15.1 nm | description | 9 wavelengths | 1.033 | 0.956 | 0.956 |
| 30.2 nm | file | 13 wavelengths | 0.946 | | 0.946 |
| 30.2 nm | description | 13 wavelengths | 0.989 | | 0.989 |

At two slices to the rms length the energy is 21 to 23 percent too large, and at four it is within the scatter of the runs. The spacing of a bunch from a file is therefore at most a quarter of its rms length as well. The spacing of a described bunch did not have this bound on that day. It has had it since the measurements of [](#val-short-bunch), which also remove the energy of the seed from the comparison.

(val-short-bunch)=
### The spacing of a short bunch

*Measured 2026-12-31: Apple M3 Max, release build against Bmad 20261122-0, gfortran 15.3.0, the program of commit `809c50d`.* The derived spacing of a bunch that the input file describes is at most a quarter of its length $\sigma_I = Qc/(\sqrt{2\pi}\,I)$, as that of a bunch from a file is ([](#sec-window)). Until that day it was a quarter of the cooperation length for a bunch of any length. The bunches have a peak current of 3 kA, 8192 macroparticles in a slice, and the derived step and grid, on the lines of the examples `sase`, with the `ds_step` of its lattice removed, and `lcls`. The cooperation length $\ell_c$ is 15.5 nm on the first line and 20.2 nm on the second, for which a quarter is 38 and 34 wavelengths.

The first table is of bunches with a seed of 1 MW and a waist of 30 µm and without shot noise, so that the scatter between two values of `run.ran_seed` is that of the macroparticles alone. Each energy is that of the pulse at the exit less that of the first record, which is the energy of the seed, as the mean over three values of `run.ran_seed` with its standard error. The length is $\sigma_z$ for a Gaussian bunch and the full length for a flat one. The number in parentheses is the spacing in wavelengths. The last column is the finest spacing that was run, and the ratios of the other two columns are to its energy.

| line, form, length | $\sigma_I/\ell_c$ | a quarter of $\ell_c$ | the derived spacing | the finest spacing |
|---|---|---|---|---|
| `sase`, Gaussian, 1.0 nm | 0.06 | $8.5 \pm 0.4$ pJ (38), 16.4 | $0.590 \pm 0.005$ pJ (2), 1.14 | $0.518 \pm 0.008$ pJ (1) |
| `sase`, Gaussian, 3.0 nm | 0.19 | $122 \pm 9$ pJ (38), 2.07 | $75.5 \pm 1.4$ pJ (7), 1.28 | $58.9 \pm 2.1$ pJ (3) |
| `sase`, Gaussian, 7.5 nm | 0.48 | $5.8 \pm 0.3$ nJ (38), 1.19 | $5.5 \pm 0.2$ nJ (18), 1.13 | $4.84 \pm 0.13$ nJ (9) |
| `sase`, Gaussian, 12.0 nm | 0.77 | $36.7 \pm 1.2$ nJ (38), 1.10 | $36.0 \pm 0.4$ nJ (30), 1.08 | $33.4 \pm 0.2$ nJ (15) |
| `lcls`, Gaussian, 3.0 nm | 0.15 | $311 \pm 25$ pJ (34), 2.09 | $190 \pm 17$ pJ (5), 1.28 | $149 \pm 2$ pJ (2) |
| `lcls`, Gaussian, 5.0 nm | 0.25 | $7.9 \pm 0.4$ nJ (34), 1.86 | $5.5 \pm 0.6$ nJ (8), 1.30 | $4.22 \pm 0.13$ nJ (2) |
| `lcls`, Gaussian, 10.0 nm | 0.49 | $192 \pm 3$ nJ (34), 1.15 | $178 \pm 5$ nJ (16), 1.07 | $166.9 \pm 0.7$ nJ (4) |
| `lcls`, Gaussian, 15.1 nm | 0.75 | $528 \pm 2$ nJ (34), 1.01 | $538 \pm 7$ nJ (25), 1.03 | $523 \pm 4$ nJ (12) |
| `sase`, flat, 7.2 nm | 0.19 | $14.1 \pm 0.8$ pJ (38), 3.62 | $5.7 \pm 0.2$ pJ (7), 1.45 | $3.89 \pm 0.08$ pJ (3) |
| `sase`, flat, 18.8 nm | 0.48 | $782 \pm 57$ pJ (38), 1.59 | $587 \pm 88$ pJ (18), 1.20 | $491 \pm 50$ pJ (9) |
| `sase`, flat, 28.8 nm | 0.74 | $7.6 \pm 1.0$ nJ (38), 1.31 | $6.8 \pm 0.8$ nJ (28), 1.17 | $5.8 \pm 0.5$ nJ (14) |
| `lcls`, flat, 10.9 nm | 0.21 | $472 \pm 51$ pJ (34), 6.25 | $102 \pm 2$ pJ (7), 1.36 | $76 \pm 6$ pJ (3) |
| `lcls`, flat, 21.1 nm | 0.42 | $30.0 \pm 2.4$ nJ (34), 2.10 | $16.7 \pm 0.3$ nJ (13), 1.17 | $14.3 \pm 1.2$ nJ (7) |
| `lcls`, flat, 40.8 nm | 0.81 | $384 \pm 4$ nJ (34), 1.13 | $377 \pm 3$ nJ (26), 1.11 | $340 \pm 2$ nJ (13) |

The bound reduces the excess of every bunch with $\sigma_I$ less than half a cooperation length. It does not remove it: at the derived spacing the energy of the shortest bunches is still 14 to 45 percent larger than at the finest spacing. The residual excess of a flat bunch is similar to that of a Gaussian bunch of the same $\sigma_I/\ell_c$, for which reason one rule holds for both. For bunches longer than a cooperation length the cooperation length determines the spacing, and the excess over half that spacing is 6 and 2 percent for Gaussian bunches of one cooperation length on the two lines and 6 and 4 percent for flat bunches of 57.6 nm and 81.5 nm. Four or eight times as many macroparticles in a slice did not change the energy of the Gaussian bunch of 5.0 nm on the second line beyond its error.

A flat bunch whose length is a whole number of slices at each of its spacings was compared with one whose end slices are covered in part, over eight values of `run.ran_seed` and with shot noise. On the line of `lcls` a length of one cooperation length gave 2.2 times the energy of the finest spacing at 32 wavelengths with whole slices, and 1.8 times at 34 wavelengths with partly covered ones. The excess is therefore that of the spacing and not of the end slices.

The second table is of bunches from shot noise, as means over eight values of `run.ran_seed`. The first two columns of energies are those of the spacings above, and the last is that of about half the derived spacing. The energy has no trend with the spacing.

| line, Gaussian, length | a quarter of $\ell_c$ | the derived spacing | half the derived spacing |
|---|---|---|---|
| `sase`, 3.0 nm | $45.5 \pm 2.5$ pJ (38) | $41.7 \pm 1.6$ pJ (7) | $43.5 \pm 3.0$ pJ (4) |
| `sase`, 7.5 nm | $0.30 \pm 0.08$ nJ (38) | $0.35 \pm 0.04$ nJ (18) | $0.44 \pm 0.12$ nJ (9) |
| `sase`, 12.0 nm | $1.7 \pm 0.3$ nJ (38) | $3.5 \pm 0.3$ nJ (30) | $2.2 \pm 0.8$ nJ (15) |
| `lcls`, 5.0 nm | $0.73 \pm 0.11$ nJ (34) | $0.71 \pm 0.12$ nJ (8) | |
| `lcls`, 10.0 nm | $54 \pm 8$ nJ (34) | $45 \pm 10$ nJ (16) | $43 \pm 10$ nJ (8) |

The run time increases with the number of slices. On the line of `sase` the Gaussian bunch of 3.0 nm took 3.6 s at 38 wavelengths and 15 s at the derived 7, with twelve threads on the same computer and the window derived. The step is the same 59.6 mm in both. A bunch of 0.3 nm, three wavelengths, has the least spacing of one wavelength, at which [`run.step_slip_max`](input-reference.md#param-global-step-slip-max) shortens the step to one period. That run took 261 s in place of 3.4 s.

The rule holds for the sample, the keep and the electrons mode, which derive 7 wavelengths for the bunch of 3.0 nm. Where `beam.current` is stated, beside a `beam.sig_z` or with a stated window, every slice has the stated current and the spacing is 38 wavelengths as before.

(val-seed-waist)=
### The waist of a seed

*Measured 2027-01-01: Apple M3 Max, release build against Bmad 20261122-0, gfortran 15.3.0, the program of commit `2d8b386`.* Where the input file states a seed and not its waist, the waist is derived as $w_0^2 = (\sigma/\pi)\sqrt{\lambda_s\lambda_u/\rho}$ ([](#sec-seed)). Until that day such a run was refused. The factor by which this expression exceeds the limit of a wide beam was chosen on the five lines of this section.

Three of the lines are those of the examples `sase`, `flash1` and `lcls`, as steady states of their peak currents, 3.0, 2.5 and 3.0 kA. The other two were constructed in order to extend the range of the diffraction parameter $\eta_d = L_{1D}\lambda_s/(4\pi\sigma^2)$ ([Xie 2000](references.md#ref-sase-theory)) in both directions. Each is a helical undulator without breaks or quadrupoles, in which a beam that is matched to the natural focusing has a constant size. `wide` has the undulator of Aramis, with a period of 15 mm and $a_w = 0.8485$, at 5.80 GeV, a current of 10 kA, normalized emittances of 1 µm, a relative energy spread of $8.8\times 10^{-5}$ and $\beta = 45$ m, and radiates at 0.1 nm. `narrow` has a period of 27.3 mm, $a_w = 0.85$, an energy of 150 MeV, a current of 500 A, normalized emittances of 1.5 µm, a relative energy spread of $10^{-3}$ and $\beta = 2.1$ m, and radiates at 273 nm. Each run has a seed of 5 kW, 65536 macroparticles and a grid of 256 points, whose half width is $16\sigma$ for `narrow` and $12\sigma$ for the others.

:::{figure} figures/seed-waist.svg
:label: fig-seed-waist
:width: 85%
:alt: Five curves of the power over its maximum, from 0 to 1, as a function of the waist over the beam size on a logarithmic axis from 0.25 to 4. Every curve has one broad maximum. The maximum is at 0.54 for the line wide, between 0.9 and 1.15 for sase, flash1 and lcls, and at 1.9 for narrow. An open diamond for the derived waist is at the maximum of each curve.
The power in the exponential gain as a function of the waist of the seed, for five lines. The derived waist, the open diamond, is at the maximum of each curve within 0.5 percent of the power, and the maximum moves from half the rms size of the beam to twice that size as the diffraction parameter increases. The points are the runs, and the curves are splines through them. `docs/figures/seed_waist_figure.py` draws the figure and prints the tables from `docs/figures/seed-waist.tsv`.
:::

The first table gives the power at the position $s$ at which that of the best waist is 1000 times the power of the seed, over the largest of the nine waists, which the heading states in units of $\sigma$. Each value is the mean over four values of `run.ran_seed`, whose standard deviation is at most 0.05 for `wide`, 0.03 for `sase` and 0.01 for the other lines. At the position at which the power is $10^4$ times that of the seed, the values differ by at most 0.04.

| line | $s$ | 0.25 | 0.35 | 0.50 | 0.71 | 1.00 | 1.41 | 2.00 | 2.83 | 4.00 |
|---|---|---|---|---|---|---|---|---|---|---|
| wide | 22.2 m | 0.627 | 0.869 | 1.000 | 0.952 | 0.756 | 0.514 | 0.309 | 0.172 | 0.091 |
| sase | 21.2 m | 0.235 | 0.419 | 0.677 | 0.926 | 1.000 | 0.833 | 0.561 | 0.329 | 0.179 |
| flash1 | 8.2 m | 0.204 | 0.367 | 0.603 | 0.858 | 1.000 | 0.928 | 0.695 | 0.442 | 0.253 |
| lcls | 31.2 m | 0.184 | 0.335 | 0.562 | 0.825 | 1.000 | 0.967 | 0.750 | 0.487 | 0.282 |
| narrow | 3.0 m | 0.080 | 0.151 | 0.277 | 0.472 | 0.719 | 0.933 | 1.000 | 0.874 | 0.631 |

The second table compares the derived waist with other choices. The powers are those of the splines over the maximum of the spline. The limit is the waist of Eq. [](#eq-waist-limit), which contains no number that was chosen by measurement and is smaller than the derived waist by the factor $2^{-1/4} = 0.84$.

| line | $\eta_d$ | $\sigma$ | best waist | derived waist | power at the derived waist | at the limit | at $\sigma$ | at $2\sigma$ |
|---|---|---|---|---|---|---|---|---|
| wide | 0.0037 | 62.9 µm | 0.54 $\sigma$ | 0.57 $\sigma$, 35.6 µm | 0.999 | 0.986 | 0.752 | 0.308 |
| sase | 0.0234 | 21.4 µm | 0.93 $\sigma$ | 0.90 $\sigma$, 19.2 µm | 0.998 | 0.953 | 0.994 | 0.558 |
| flash1 | 0.0609 | 106.9 µm | 1.06 $\sigma$ | 1.14 $\sigma$, 121.8 µm | 0.995 | 0.990 | 0.997 | 0.693 |
| lcls | 0.0626 | 21.3 µm | 1.13 $\sigma$ | 1.15 $\sigma$, 24.4 µm | 1.000 | 0.976 | 0.986 | 0.739 |
| narrow | 0.4460 | 103.6 µm | 1.89 $\sigma$ | 1.88 $\sigma$, 194.2 µm | 1.000 | 0.972 | 0.717 | 0.997 |

The derived waist has at least 0.995 of the largest power on each line, and the limit at least 0.95. The rms size of the beam, which is nearly the best waist on `sase`, `flash1` and `lcls`, has 0.75 and 0.72 on the other two. The best waist varies as $\eta_d^{1/4}$ over the range of a factor of 120 in $\eta_d$: the quotient $w_0^4/(\sigma^4\eta_d)$ is between 21 and 32, and that of the rule is $16\sqrt3 = 27.7$.

The choice was confirmed by time-dependent runs on the same lines, on the GPU with the derived spacing, step, grid and window. The bunch is flat and 12 cooperation lengths long, with shot noise, the seed has 1 MW, and each run has one value of `run.ran_seed`, the same in all. The table gives the energy of the pulse less that of the seed, over the value at the derived waist, at the position at which the largest power of a slice is 100 MW.

| line | $s$ | half the derived waist | the derived waist | twice the derived waist |
|---|---|---|---|---|
| wide | 15.5 m | 0.747 | 1 | 0.735 |
| sase | 14.9 m | 0.601 | 1 | 0.646 |
| flash1 | 6.2 m | 0.719 | 1 | 0.607 |
| lcls | 22.4 m | 0.694 | 1 | 0.597 |
| narrow | 2.3 m | 0.733 | 1 | 0.722 |

The derived grid holds the derived seed on every line: the power of the field that the run writes after the load differs from the stated power by less than $10^{-9}$. With a stated waist the same grid holds $4\sigma$ to $1.1\times 10^{-5}$, and it loses 0.5 percent of the power at $6\sigma$, 8.6 percent at $9\sigma$, which is its half width, and 40 percent at $15\sigma$.

A run with the derived waist and a run that states this waist are identical in every dataset of the stats file, apart from the echo of the input file and the record of the derivation. This was compared on one segment of Aramis for a steady state and a Gaussian bunch, in the unaveraged mode, with the spectral propagator, with the third harmonic, with a seed polarized in $y$, with the coherent source, in the keep and the electrons mode, and on the GPU in the averaged and the unaveraged mode.

(val-derived-wavelength)=
### The wavelength

*Measured 2026-12-31: Apple M3 Max, release build against Bmad 20261122-0, gfortran 15.3.0.* The wavelength of a run whose input file states no `field.lambda0` is the resonance of the first FEL element ([](#sec-window)). The runs below compare it with wavelengths on either side of it, whose distance from the resonance is given in units of $\rho$. The lines are those of the examples `sase` and `flash1` with the `ds_step` of the lattices removed, so that the step, the spacing and the grid are derived. The resonance is 0.10000013 nm on the first line and 13.699999 nm on the second, and $\rho$ is $5.13\times10^{-4}$ and $1.97\times10^{-3}$.

The first table is of runs from shot noise. The bunches are Gaussian, of 3 kA and an rms length of 30 nm on the line of `sase` and of 2.5 kA and 1.2 µm on that of `flash1`, with 2048 macroparticles in a slice. The energy of the pulse at the exit is a mean over eight values of `run.ran_seed`, with its standard error.

| line | at the resonance | $1.5\rho$ longer | difference in units of its error |
|---|---|---|---|
| `sase` | $0.125 \pm 0.014$ µJ | $0.129 \pm 0.012$ µJ | 0.2 |
| `flash1` | $6.01 \pm 0.16$ µJ | $5.58 \pm 0.31$ µJ | $-1.2$ |

Neither line shows a dependence of the energy on the wavelength that exceeds twice its error.

The second table is of steady states, `beam.current` of 3 kA and of 2.5 kA, with a seed of 1 kW whose waist is 30 µm on the first line and 200 µm on the second, and 65,536 macroparticles. The power is that at the record in the middle of the line, at 32.5 m of 57 m and at 20.4 m of 31.8 m. It is the geometric mean of four values of `run.ran_seed`, whose standard error is at most 11 percent on the first line and 4 percent on the second.

| wavelength less the resonance, in $\rho$ | -2 | -1 | 0 | 1 | 1.5 | 2 | 3 |
|---|---|---|---|---|---|---|---|
| power on the line of `sase`, MW | 0.81 | 9.8 | 86 | 324 | 416 | 394 | 129 |
| power on the line of `flash1`, GW | 0.24 | 0.72 | 1.40 | 2.24 | 2.84 | 3.50 | 4.04 |

On the first line the power at the resonance is 4.8 times lower than the largest, which is at $1.5\rho$. On the second it is 2.9 times lower than the power at $3\rho$, the longest wavelength of the scan. That line is near saturation at this record. One value of `run.ran_seed` at 8192 macroparticles gave powers from 43 to 113 MW at the resonance on the first line, so that a comparison of steady states requires several.

A run that began from a dump at the end of the first of two segments was made with the key left unset and with the value that the dump was written with, for five wavelengths about 0.1 nm. For one of the five the wavelength of the field file was the stated value to the last bit, and the two runs were identical. For the other four it differed in the last digit, and the power differed by at most 2 parts in $10^{12}$, relative.

(val-noise-default)=
### The shot noise of a seeded run

*Measured 2026-12-31: Apple M3 Max, release build against Bmad 20261122-0, gfortran 15.3.0.* A time-dependent run whose input file does not state `beam.shot_noise` has the shot noise of its beam, with a seed field and without one ([](#sec-noise)). The runs below give the energy of a seeded pulse with the noise and without it, for three bunches.

- The first is the flat bunch of the example `sase`, of 3 kA and 28.8 nm, with the step of its lattice, 128 points of the grid on a side and 1024 macroparticles in a slice.
- The second is a Gaussian bunch of 3 kA and an rms length of 30 nm on the same line.
- The third is a Gaussian bunch of 2.5 kA and an rms length of 1.2 µm on the line of the example `flash1`.

The step, the spacing, the grid and the wavelength of the last two are derived, with the `ds_step` of the lattices removed and 2048 macroparticles in a slice. The waist of the seed is 30 µm on the line of `sase` and 200 µm on that of `flash1`. Each energy is that of the pulse at the exit, a mean over the values 1 to 8 of `run.ran_seed` with its standard error.

| bunch | seed | with noise | without noise | ratio |
|---|---|---|---|---|
| `sase`, 28.8 nm flat | 1 kW | $2.71 \pm 0.56$ nJ | $8.62 \pm 0.74$ pJ | 314 |
| | 1 MW | $7.34 \pm 0.73$ nJ | $5.17 \pm 0.25$ nJ | 1.42 |
| | 100 MW | $73.9 \pm 0.6$ nJ | $70.8 \pm 0.9$ nJ | 1.04 |
| `sase`, 30 nm rms | 1 kW | $0.126 \pm 0.012$ µJ | $0.063 \pm 0.005$ µJ | 1.99 |
| | 1 MW | $0.303 \pm 0.007$ µJ | $0.298 \pm 0.011$ µJ | 1.02 |
| | 100 MW | $0.935 \pm 0.007$ µJ | $0.925 \pm 0.012$ µJ | 1.01 |
| `flash1`, 1.2 µm rms | 1 kW | $6.89 \pm 0.15$ µJ | $6.83 \pm 0.12$ µJ | 1.01 |
| | 1 MW | $11.13 \pm 0.16$ µJ | $11.41 \pm 0.13$ µJ | 0.98 |
| | 100 MW | $25.3 \pm 0.2$ µJ | $25.0 \pm 0.2$ µJ | 1.01 |

At a seed of 1 kW the pulse without noise is weaker by a factor of 314 for the flat bunch and by a factor of 2.0 for the Gaussian bunch on the same line. At 1 MW and at 100 MW the two energies of the flat bunch differ by 42 and 4 percent, which is 2.8 and 2.9 times the error of the difference. Those of the Gaussian bunch differ by less than the error. On the line of `flash1` the two energies differ by at most 1.4 times the error at each of the three seeds. The noise alone gives $6.01 \pm 0.16$ µJ on that line ([](#val-derived-wavelength)), and the seed of 1 kW raises it by 15 percent.

For smaller seeds the noise determines the energy. One run of the Gaussian bunch on the line of `sase` without noise gave 94 pJ for a seed of 1 W and 2.7 nJ for one of 30 W. The noise alone gave $0.125 \pm 0.014$ µJ on that bunch.

(val-sampling-window)=
### The sampling window of a bunch file

*Measured 2026-12-31: Apple M3 Max, release build against Bmad 20261122-0, gfortran 15.3.0.* The sampling window of the resampler is derived from the density of the bunch where the input file does not state it ([](#pl-window)). The measurements compare three lengths. The first is 1 percent of the length of the file, which is the default of Genesis4 and was that of Lucifer. The second is the rule of the electrons mode, the shortest length that contains 1000 particles of the file, at most a cooperation length and at least one slice ([](#eq-el-window)). The third is the rule that was adopted. The program was that of commit `1ebe5f1`, and each length was stated in `beam.resample.slice_width`. The fourth rule that was considered, the shorter of the first two lengths, gives the second length on the second line.

The lines are those of the examples `sase`, with the `ds_step` of its lattice removed, and `lcls`. The bunches have a core of 3 kA that is Gaussian, of 30 nm rms on the first line and of 1 µm rms on the second. The form with a tail has one particle in five at ten times its arrival time, which leaves 2.5 kA at the center, and its energy rises by ten energy spreads in one rms length of the core. The form with a spike has a maximum of 3 kA and one cooperation length, as its full width at half maximum, on a Gaussian of 600 A. The form with a stray particle is the Gaussian with one particle at 60 rms lengths. Every slice has 2048 macroparticles in beamlets of 4, and the spacing and the grid are derived.

The first table is of loads without noise, each value a mean over four files. The slices are those within 1.5 rms lengths of the center, or within half a cooperation length for the spike. The spread of the currents is the rms of their relative difference from the described profile. The energy spread is relative to that of the bunch over the length of a slice, which includes the chirp within the slice. The emittance is the horizontal one, relative to that of the description. Each entry gives the values for the three lengths in the order above.

| line, form, particles | window, nm | spread of the currents | energy spread | emittance |
|---|---|---|---|---|
| `sase`, Gaussian, 100,000 | 2.7, 3.7, 3.7 | 0.017, 0.015, 0.015 | 1.00, 1.00, 1.00 | 0.99, 0.99, 0.99 |
| `sase`, Gaussian, 10,000 | 2.3, 7.3, 3.7 | 0.062, 0.039, 0.053 | 0.97, 0.99, 0.98 | 0.95, 0.99, 0.97 |
| `sase`, tail and chirp, 100,000 | 23.5, 3.7, 3.7 | 0.019, 0.022, 0.022 | 2.26, 0.98, 0.98 | 0.99, 1.00, 1.00 |
| `sase`, tail and chirp, 10,000 | 19.8, 8.9, 3.7 | 0.029, 0.040, 0.058 | 1.98, 1.22, 0.97 | 1.00, 0.99, 0.96 |
| `sase`, stray particle, 10,000 | 19.2, 7.3, 3.7 | 0.022, 0.033, 0.048 | 0.99, 0.99, 0.98 | 1.00, 0.99, 0.98 |
| `lcls`, Gaussian, 100,000 | 88.4, 20.2, 85.4 | 0.019, 0.041, 0.019 | 1.00, 1.00, 1.00 | 0.99, 0.99, 0.99 |
| `lcls`, Gaussian, 10,000 | 78.1, 20.2, 77.2 | 0.068, 0.137, 0.069 | 0.97, 0.94, 0.96 | 0.95, 0.93, 0.95 |
| `lcls`, tail and chirp, 100,000 | 783, 20.2, 104 | 0.019, 0.050, 0.023 | 2.43, 0.99, 1.05 | 1.00, 0.99, 1.00 |
| `lcls`, tail and chirp, 10,000 | 661, 20.2, 96.0 | 0.029, 0.152, 0.070 | 2.13, 0.94, 1.01 | 0.99, 0.94, 0.96 |

The window of 1 percent gives two times the energy spread of the bunch, or more, where the tail and the chirp are present. The rule of the electrons mode has about twice the spread of the currents of the other two on a Gaussian bunch of the second line, which is why it was not adopted. At the spike of the second line, with 100,000 particles, the current is 0.48, 1.00 and 0.89 of the described current. At one million particles, over two or three files, the adopted window gives the same results on the Gaussian bunch, and 0.99 of the energy spread on the first line with the tail and the chirp, where 1 percent gives 2.53.

The adopted window has a larger statistical error than the former one wherever a tail or a stray particle lengthens the file, since the former window is then longer and contains more of the particles. This is a loss where the bunch has no chirp. With the stray particle at 10,000 particles the spread of the currents is 0.048 in place of 0.022 and the emittance 0.98 in place of 1.00, which are close to the values of the Gaussian bunch of that number of particles. For the form with a tail and without a chirp the two values are 0.058 in place of 0.029 and 0.96 in place of 1.00.

The second table gives the energy of the pulse at the exit from noise, with its standard error. The core on the line of `lcls` has an rms length of 0.2 µm here. Each run has a file of its own and a value of `run.ran_seed` of its own, in the number that the table states, and the runs were made on the GPU, `run.device = "metal"`. The reference for a Gaussian bunch is the described bunch. That for the form with a tail is a file of one million particles with a window of one slice, over eight files on the first line and four on the second. The form with a tail has 1024 macroparticles in a slice. The files have 100,000 particles where no number is given.

| line, form | runs | 1 percent | adopted window | reference |
|---|---|---|---|---|
| `sase`, Gaussian | 48 | $0.136 \pm 0.005$ µJ | $0.139 \pm 0.005$ µJ | $0.126 \pm 0.006$ µJ |
| `sase`, Gaussian, 10,000 particles | 48 | $0.164 \pm 0.007$ µJ | $0.159 \pm 0.005$ µJ | $0.126 \pm 0.006$ µJ |
| `sase`, tail and chirp | 8 | $1.75 \pm 0.09$ nJ | $2.56 \pm 0.23$ nJ | $2.30 \pm 0.12$ nJ |
| `lcls`, Gaussian | 8 | $31.6 \pm 0.9$ µJ | $32.3 \pm 0.9$ µJ | $32.1 \pm 0.6$ µJ |
| `lcls`, tail and chirp | 8 | $2.2 \pm 0.2$ µJ | $23.9 \pm 1.2$ µJ | $23.9 \pm 0.8$ µJ |
| `lcls`, spike | 8 | $2.03 \pm 0.19$ µJ | $2.12 \pm 0.08$ µJ | |

With the window of 1 percent the bunch with the tail and the chirp radiates less by a factor of 1.5 on the first line and of 11 on the second. On the Gaussian bunch the two windows agree within the error of their difference. One file on each line, with 16 and 8 values of `run.ran_seed`, gave $0.122 \pm 0.006$ and $0.138 \pm 0.010$ µJ on the first and $31.8 \pm 0.5$ and $31.8 \pm 0.7$ µJ on the second. With a seed of 100 MW and a waist of 30 µm on the first line, 16 files gave $0.791 \pm 0.008$ and $0.802 \pm 0.010$ µJ at 100,000 particles and $0.804 \pm 0.015$ and $0.785 \pm 0.010$ µJ at 10,000. On that line a file of 10,000 particles gives more energy from noise than the description with either window, by 26 percent and more.

(val-time-axis)=
### The direction of a bunch in the window

*Measured 2027-01-01: Apple M3 Max, release build against Bmad 20261122-0, gfortran 15.3.0.* Until that day the loaders took the position of a particle in the window as $+c\,(t - t_{\mathrm{ref}})$, which places the particle that arrives first in slice 1, the tail. The axis of the tracker, of the dumps and of the stats file increases toward the head, so that every bunch that was loaded from its particles was reversed in time. The position is now $-c\,(t - t_{\mathrm{ref}})$ ([](#sec-loading)). The distribution file for Genesis4 held the negative of the arrival time. Genesis4 therefore imported the same reversed bunch, and the comparison of the two programs did not show the error.

The table gives the fraction of the charge in each quarter of the length of a bunch, from the particles that arrive first to those that arrive last, in the file and in the dump of the loaded beam. The bunch is 40 nm long, and its current rises linearly from zero at the head to 3 kA at the tail. The first two rows after that of the file are the program before the correction and after it, in the sample mode. The quarters are those of the extent of the particles that are compared. The keep mode and the electrons mode are within 0.007 of the sample mode in both rows, and are as close to the file. The last column is the energy that the slices of the particles of the first 5 nm lose to the resistive-wall wake over one undulator segment of Aramis, in a round copper chamber of 1 mm radius and in the keep mode.

| | first quarter | second | third | fourth | loss of the first 5 nm |
|---|---|---|---|---|---|
| file | 0.065 | 0.185 | 0.315 | 0.435 | |
| reversed load | 0.437 | 0.315 | 0.185 | 0.063 | 28.5 keV |
| corrected load | 0.066 | 0.187 | 0.318 | 0.429 | 0.13 keV |

The largest loss of a slice is 28.7 keV in the reversed load and 28.2 keV in the corrected one.

For a bunch that is symmetric in time the distribution is the same in both directions, and the two programs differ by one draw of the particles. The Gaussian bunch of the section `import` was tracked over one segment from 24 values of `run.ran_seed`, each of which generates a bunch of its own. The mean power of its slices was $(1.88 \pm 0.05)\times10^{5}$ W before the correction and $(1.91 \pm 0.07)\times10^{5}$ W after it. The rms difference of the current from the Gaussian was 0.052 of the peak in both.

One dated measurement of this manual tracked a bunch whose result depends on the direction, and it was not repeated. The runs of [](#val-sampling-window) with a tail and a chirp had the chirp of the opposite sign, in the file of one million particles that is their reference as in the others. Its table of loads does not depend on the direction. The modulated bunch of [](electrons-mode.md#el-forms) is reversed by a displacement of its modulation by one half of a period, for the files and for the reference alike.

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

Properties of Genesis4 that this transcription had to establish by reading its source are recorded in [](#g4-facts).
