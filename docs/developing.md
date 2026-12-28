---
tags: [how-to]
---

# Changing the program

This page is a guide for a reader who changes Lucifer. It describes the structure of the source, the [FEL segment](glossary.md#gl-fel-segment) in the source, the files of the repository and the printed texts that the checks read. It then describes the build in detail, with the build against a Bmad distribution and the environment of the [validation suite](glossary.md#gl-validation-suite). It gives the commands of the [keystone](glossary.md#gl-keystone), and it states how a build obtains its version and how a change is merged. Building and running the program are the subjects of [](user-guide.md), and the tests that every change passes are recorded in [](validation.md), with the commands that run them in [](#dev-keystone).

(dev-structure)=
## The structure of the program

Lucifer is laid out as Tao is. The structures of the input are in `fel_struct`, with the defaults in their declarations. The reader of the input is confined to `fel_input_mod`, and it reads through the schema of `fel_schema_mod`, one table of every key with its type, its unit, its bounds and the component that it fills: `[run]`, `[window]`, `[beam]` with `[beam.resample]`, `[field]`, `[wake]`, `[space_charge]` and `[bmad]`, and the lattice at the top. The work is in the modules of the library, `fel_setup_mod`, `fel_init_mod`, `fel_track_line_mod` and `fel_io_mod`, over one explicit `fel_run_struct`.

An error of the library returns to its caller, and the program `lucifer` decides. Two sets of refusals stop within the library: those of `fel_assert_wiggler_sane` in `fel_track_mod` ([](#dev-segment)) and those of `fel_fp32_mod`. `track_fel_line` is re-entrant: two calls in one process are bit-identical to two processes, and `programs/lucifer_smoke_test.f90` drives the library with no input file ([](validation.md#val-the-programs-own-identities)).

The averaged step of a segment is `fel_track_und_step` of `fel_track_mod`, and the unaveraged step is `fel_unavg_step` of `fel_unaveraged_mod`. The packed arrays of a [slice](glossary.md#gl-slice) hold the coordinates of Bmad, `(x, px/p0, y, py/p0, z, pz)`, and a weight for each particle, which is the charge of the [macroparticle](glossary.md#gl-macroparticle) in coulombs and corresponds to `coord_struct%charge` ([](#sec-chart)). The particles are in the packed arrays at all times except inside `track1_bunch` and in the writing of a beam file, for each of which `fel_slice_to_bunch` copies a slice to a bunch. `coord_struct` does not enter the loop of the FEL step. Between the segments, in the [seam](glossary.md#gl-seam), the slice is converted by plain copies, `track1_bunch` tracks it, and the field passes through `wavefront_drift`. Every routine that reads the field record in the order of time takes the index of a plane from `fel_field_index` ([](#sec-slippage)).

(dev-segment)=
## The FEL segment in the source

The refusals of an [FEL segment](glossary.md#gl-fel-segment) guard silent failures where Lucifer claims the element, in the setup pass that reads `fel_method` ([](#ug-segment)). Any later is too late, since the missing-`b_max` lattice otherwise dies downstream on an unrelated generation message. The refusals live in one routine, `fel_assert_wiggler_sane`, since a second copy would mask the removal of either under mutation testing. The refusal of a tilt on a helical element is the exception, and it stands in `setup_fel_elements` as well. The refusals are permanent checks of the [validation suite](glossary.md#gl-validation-suite).

Outside the [walk](glossary.md#gl-walk) a segment is tracked by Bmad's standard kernel, because its `tracking_method` is `bmad_standard`. Lucifer supplies `track1_custom_ptr` and `make_mat6_custom_ptr`, both delegating to `track_a_wiggler`, for an element whose `tracking_method` is `custom` and so names some other program's tracking. Both are needed when that happens. `mat6_calc_method` resolves to custom alongside the tracking method, and Bmad calls through a null `make_mat6_custom_ptr`, a jump to address zero, if a program sets only the tracking hook.

(dev-files)=
## The files of the repository

Each module of `src` and each program of `programs` has a section in [](generated/api.md), which is generated from the headers of the source. Each check script of `tests/scripts` is described in the section of [](validation.md) that records its levels, and [](validation.md#val-what-is-tested) tabulates the tests. The physics is in the pages that [](fel-physics.md) outlines, and the examples are in [](generated/examples/examples.md).

| Path | Described in |
|---|---|
| `src/fel_beam_mod.f90` | [](generated/api.md#api-fel-beam-mod) |
| `src/fel_track_mod.f90` | [](generated/api.md#api-fel-track-mod) |
| `src/fel_import_mod.f90` | [](generated/api.md#api-fel-import-mod), with the checks of the [resampler](glossary.md#gl-resampler) in [](validation.md#val-distribution-import-a-bunchstruct) |
| `src/fel_collective_mod.f90` | [](generated/api.md#api-fel-collective-mod) |
| `src/fel_unaveraged_mod.f90` | [](generated/api.md#api-fel-unaveraged-mod) |
| `programs/lucifer.f90` | [](generated/api.md#api-lucifer) |
| `tests/run_fel_validation.sh` | [](validation.md#val-validation-from-one-command) |
| `tests/scripts/compare_fel.py`, `tests/scripts/plot_fel_compare.py` | [](validation.md#val-validation-from-one-command), [](validation.md#val-tiers-drawn) |
| `tests/scripts/check_shot_noise.py`, `tests/scripts/check_sase_startup.py` | [](validation.md#val-shot-noise-under-weights) |
| `tests/scripts/check_load.py` | [](validation.md#val-the-load-path) |
| `tests/scripts/check_import.py` | [](validation.md#val-distribution-import-a-bunchstruct) |
| `tests/scripts/check_migration.py` | [](validation.md#val-slice-migration-under-weights) |
| `tests/scripts/check_collective.py` | [](validation.md#val-wakes-and-space-charge) |
| `tests/scripts/check_seam_wake.py` | [](validation.md#val-bmad-element-wakes-across) |
| `tests/scripts/check_unaveraged.py` | [](validation.md#val-the-unaveraged-mode-fc) |
| `tests/run_perf_benchmark.sh` | [](performance.md), [](validation.md#val-parallelism-openmp-over-slices) |

The following files are described on no other page.

| Path | Contents |
|---|---|
| `tests/scripts/bunchfile.py` | Reads and writes the openPMD-beamphysics bunch files `beam.position_file` reads, for the checks that build a bunch outside the [loader](glossary.md#gl-load) |
| `tests/genesis4/steady_state/Aramis-ss.in`, `tests/genesis4/Aramis.lat` | Genesis4 input file: Benchmark1-SASE steady state, modified as documented in the input file header |
| `tests/genesis4/steady_state/Aramis-1seg.in`, `tests/genesis4/Aramis-1seg.lat` | Genesis4 input file: one undulator segment, importing the same dumps |
| `tests/genesis4/time_dependent/Aramis-td.in`, `Aramis-td-1seg.in` | Genesis4 input files: the time-dependent pair, 32 slices with shot noise |
| `tests/genesis4/time_dependent/Aramis-td-sase.in` | Genesis4 input file: pure SASE, the time-dependent [window](glossary.md#gl-window) with the seed removed (`power = 0`), writing its own shared dumps |
| `tests/genesis4/collective/` | Genesis4 input files: the collective [tiers](glossary.md#gl-tier), importing the shared time-dependent dumps |
| `tests/genesis4/sweep/Aramis-td-s12.in`, `tests/run_delz_sweep.sh` | The coarse-step measurement: one shared dump at `sample = 12`, Lucifer runs at several `ds_step` values (wrapper lattices overriding that attribute). Its record is [](validation.md#val-the-coarsestep-measurement) |
| `tests/bmad/aramis.bmad`, `aramis_1seg.bmad` | The Bmad lattices: real wiggler elements, `b_max` encoding aw = 0.84853 exactly in Bmad's constants |
| `tests/bmad/unavg_probe_*.bmad` | The paired coupling probes (12/20 periods, planar and helical) |

(dev-refusals)=
## The printed texts that the checks read

No program should read the printout of a run ([](#ug-output)), with one exception. A check must recognize a refusal, and the checks of the validation suite therefore match the text of a refusal together with a nonzero exit status, in `run_assert_refusal` of `tests/run_fel_validation.sh` and in `tests/scripts/check_program.py`. The words of a refusal are printed in capitals, and the name of a key within it is printed as the input file writes it.

Four other printed texts are matched by a check: the warning of the header on a transform for which the wisdom file holds no plan, in `tests/scripts/check_fft_plan.py`, the warning of the loader, in `tests/scripts/check_shot_noise.py`, the line `Device backend:` of `lucifer --version`, in `tests/run_fel_validation.sh`, and the output of `lucifer --help` and of `lucifer` without an argument, in `tests/scripts/check_program.py`.

A change to one of these texts is made in one commit with the check that reads it. No other printed text is held by a check.

(dev-build)=
## The build

The commands of a build against the `bmad` package of conda-forge are given in [](#building). This section describes the build for a reader who changes it, or who builds against another Bmad.

Lucifer is a user program of Bmad. It is built by its own CMake project against a Bmad that is already installed, and it is not built as a part of Bmad. One variable, `LUCIFER_BMAD_ROOT`, names the Bmad. It is set on the configure line or in the environment, and the configure step is refused without it. Its value is one of three: an installed Bmad such as the `bmad` package of conda-forge, a prefix with the modules under `include/bmad/`, or the `production/` or `debug/` root of a distribution build, which holds `lib/`, `modules/` and `include/`.

`environment.yml` at the root of the repository names five packages of conda-forge. Four have a minimum version: `bmad` in its nompi variant, toml-f, with which Lucifer reads the input file, the compilers and cmake. The fifth is `hdf5` in its nompi variant, with no version, since the `bmad` package accepts an HDF5 built with MPI and Lucifer's build does not. The build writes the programs to `build-release/bin`, the modules to `build-release/modules` and the library to `build-release/lib`. Four choices are made on the configure line.

1. The build type is `Release`, which is the default, or `Debug`, and any other value is refused. The two types carry the flags under which the recorded levels were measured. Release is compiled at `-O2`, and Debug with `-g -O0 -fbounds-check -Wuninitialized`. Both add `-cpp -fno-range-check -fdollar-ok -fbacktrace -ffree-line-length-none -fPIC` and OpenMP. In both types `src/fel_track_mod.f90` is compiled at `-O3`, and `src/fel_field_solve_mod.f90` at `-O3 -ffp-contract=off`.
2. The library is shared by default, `liblucifer.dylib` or `liblucifer.so`, and it is linked against the shared libraries of Bmad. Its version is the numeric part of the version of Lucifer, and its soversion is the major part. With `-DBUILD_SHARED_LIBS=OFF` the build writes the archive `liblucifer.a` against the archives of Bmad. The program then contains Bmad and runs without the tree against which it was built.
3. HDF5 is found by the `FindHDF5` module of CMake. `-DHDF5_ROOT=$CONDA_PREFIX` restricts the search to the HDF5 against which the `bmad` package was built.
4. The compiler packages of conda-forge export no variable when the environment is activated. Where another gfortran precedes that of the environment on `PATH`, `FC=$CONDA_PREFIX/bin/gfortran` before the configure line names the compiler of the environment.

The configure step examines the Bmad and prints what it found. `cmake/FindBmad.cmake` finds `bmad.mod` and the three libraries of Bmad, `libbmad`, `libsim_utils` and `libforest`, as shared libraries or as archives according to the second choice. It also finds the libraries that these call: xraylib, FGSL and GSL, LAPACK95 with LAPACK and BLAS, and FFTW with its OpenMP threads. Each is searched for in the `lib/` of the tree, in the `packages/` beside a distribution build and in the `lib/` of the active conda environment, and nowhere else. Where one is not found, the configure step is refused with a message that names it. The release of the Bmad is read through gzip from `bmad_version_mod.mod`, which stands beside `bmad.mod`, and is printed. A release below the minimum is refused with both values in the message.

Two parts of the program are optional, and the configure step prints which the build contains. The single-precision library of FFTW is the first: without it the key `run.fp32_check` is refused. The second is the [device](glossary.md#gl-device) backend. On macOS with a clang toolchain the Metal backend is built. On any other system a stub takes its place, and the key `run.device` is refused.

`cmake --install build-release --prefix <dir>` installs four things: `lucifer` in `<dir>/bin`, the library in `<dir>/lib`, the modules in `<dir>/include/lucifer`, and `LuciferConfig.cmake` with its version file in `<dir>/lib/cmake/lucifer`. The installed program finds the library beside its own `bin`, and it finds the libraries against which it was linked through its rpath. Another program is built against the prefix with `find_package (Lucifer)` and the target `Lucifer::lucifer_lib`. The target supplies the modules, the modules and libraries of Bmad, OpenMP, and the extension `-fdollar-ok` that the names of Bmad require. The three test programs are not installed.

(ug-bmad-release)=
### The release of Bmad

The file `BMAD_RELEASE` names the oldest release of `bmad-sim/bmad-ecosystem` against which Lucifer is built, which is `20261122-0`. Five changes of Bmad, in three releases, set that minimum.

- `20261018-0` introduced the element attribute `fel_method` and the openPMD particle patches of the beam files. An older Bmad refuses the lattices, and it reads a beam file of several slices as one bunch.
- `20261023-0` corrected the smoothing of a `z_long` wake table that sets `smoothing_sigma`. Lucifer applies such a table through the element wakes of Bmad, and before the correction the table removed too much energy from the beam, by more than a tenth ([the record](#val-guide-kept)).
- `20261122-0` tracks a bunch with a `lat_param_struct` that belongs to the call, which the tracking of an [interlude](glossary.md#gl-interlude) on several threads requires ([](performance.md)). Its `bmad_standard` map of a quadrupole includes the exact kinematic terms, with which the recorded digits of the validation were measured ([](#val-interlude-steps)).

`util/bmad_release_check <bmad root>` compares a Bmad with the minimum, by the date and the revision of the release as numbers. For a checkout it reads `bmad_version_date`, and for an installed prefix the module file `include/bmad/bmad_version_mod.mod`. The build script of the second route runs it before it builds anything, and an older checkout is refused. Lucifer prints the release of the Bmad against which it was built in the header of every run, and records it in the [stats file](glossary.md#gl-statistics-file).

(dev-distribution)=
### A distribution build of Bmad

The second route builds the Bmad distribution from a checkout and then builds Lucifer against it. The recorded levels of [](validation.md) are those of this route. Its debug tree contains Bmad compiled with bounds checking, and it contains the regression suite of Bmad, neither of which the package has. The repository of Lucifer contains Lucifer alone. A checkout of Bmad stands beside it and is named by `BMAD_DIR`:

```
git clone https://github.com/ChristopherMayes/lucifer.git
git clone https://github.com/bmad-sim/bmad-ecosystem.git bmad
git -C bmad checkout "$(cat lucifer/BMAD_RELEASE)"
cd lucifer
conda env create -n bmad-build -f ../bmad/.github/bmad-build-env.yaml   # once
conda install -n bmad-build -c conda-forge "toml-f>=0.5"                 # once
conda activate bmad-build
BMAD_DIR=../bmad BUILD_PRODUCTION=N util/conda_compile   # debug: Bmad, then Lucifer
BMAD_DIR=../bmad util/conda_compile                      # production
BMAD_DIR=../bmad BUILD_BMAD=N util/conda_compile         # Lucifer alone, Bmad already built
```

`util/conda_compile` builds the Bmad distribution from the checkout with the scripts of the distribution, under the conda preferences with which the levels were measured. It then configures and builds Lucifer with the two cmake lines of the first route against the `debug/` or the `production/` of that build, into `build-debug/` or `build-release/` at the root of the repository. Four properties of the script bear on its use.

- The compilers are those of the environment `bmad-build`, named by their paths, and a `gfortran` that is found anywhere else is refused.
- The environment file is that of Bmad, which does not name toml-f, so toml-f is installed into the environment once.
- The compiler entry of the environment file resolves to the current compilers of conda-forge on the day on which the environment is created, gfortran 15.3 at the time of writing. The recorded levels belong to the compiler that the file resolved when they were recorded, and the build log names the compiler that CMake selected.
- The script `util/dist_source_me` of the distribution uses the name `BMAD_DIR` as a loop variable and leaves it at the `util/` of the checkout. `util/conda_compile` therefore keeps the root of Bmad under a name of its own, and it passes over, with a note, a `BMAD_DIR` that names a directory with no `util/dist_source_me`. The CMake project of Lucifer does not source that script.

(dev-validation-env)=
### The environment of the validation suite

The [validation suite](glossary.md#gl-validation-suite) requires, beyond the programs, the conda environment that `tests/environment-validate.yml` describes, under the name `bmad-fel-validate`. The environment holds Python with numpy, scipy, h5py, matplotlib and pytest, openPMD-beamphysics 0.16.3 or later, the notebook packages nbformat, nbclient and ipykernel, and the reference program Genesis4. The Python package of Lucifer is installed into it with `pip install -e python --no-deps`. The scripts use the version of each Python package that the environment holds, and print it. Genesis4 is the exception: the suite compares with version 4.6.16 and refuses any other.

The suite takes four locations, each of which has a default in the layout of the second route: the source of Lucifer, which is the tree of the scripts, the source of Bmad with its regression suite (`BMAD_DIR`), and the two directories of the programs (`LUCIFER_DEBUG_BIN` and `LUCIFER_PRODUCTION_BIN`), which default to `build-debug/bin` and `build-release/bin`. A relative value is taken from the directory in which a script was started. The suite records the build that its option `--build` states, debug or production, and does not infer the build from the name of a directory. The commands of the suite are given in [](#dev-keystone).

(dev-keystone)=
## Running the keystone

The keystone is the run that every commit passes before it is merged. The rule, the table of the tests and what each test compares are recorded in [](validation.md#val-the-keystone-rule). This section gives the commands. They are typed at the root of the repository, with `BMAD_DIR` naming the checkout of Bmad and with the interpreter of the environment `bmad-fel-validate`.

Both trees are built first, with the script of the second route ([](#dev-distribution)):

```
BUILD_PRODUCTION=N util/conda_compile      # debug: Bmad, then Lucifer
util/conda_compile                         # production
```

The keystone is then run as its pytest suite:

```
python3 -m pytest tests/test_keystone.py -v
```

The suite launches five jobs at once, each into a log of its own under a new artifact directory that it names. It then regenerates the generated pages and requires that none differs from the committed one. All six tests must pass. The selection of one test still runs all five jobs, and no option shortens the run.

A commit that means to change a generated page regenerates the page first, and the page is reviewed and committed with the change. The next keystone must reproduce it. An edit of the README of an example, of the schema or of a header of the source requires its generator before the keystone ([](#dev-regeneration)).

(dev-keystone-jobs)=
### One job by hand

The five jobs of the keystone are the commands below. One of them is run by hand to repeat a failure, and a run by hand is not a keystone. `<art>` is a directory of the reader's choice.

```
./tests/run_fel_validation.sh --exe $PWD/build-debug/bin/lucifer --build debug \
        --results <art>/fel-debug.txt --work-dir <art>/wd-dbg
./tests/run_fel_validation.sh --exe $PWD/build-release/bin/lucifer --build production \
        --results <art>/fel-prod.txt --work-dir <art>/wd-prd
(cd $BMAD_DIR/regression_tests && pytest test_fortran.py --bmad-bin=$BMAD_DIR/debug/bin)
./tests/wavefront/run_validation.sh
./examples/run_examples.sh --no-figures
```

The two validation passes take the executable and the name of its build, and write their results file and their work directory. Without `--work-dir` the suite uses a temporary directory, which it removes on success and keeps on failure. Inside a keystone the suite adds three things to these commands: the number of cores of each pass in `--cpus`, the two options `--tiers-marker` and `--wait-tiers` that order the tier blocks of the two passes, and two workers for the examples in `--jobs 2`. The regression suite of Bmad reports 54 passed and 3 skipped.

(dev-regeneration)=
### The regeneration by hand

The sixth test of the keystone runs the generators below in this order and then the comparison. `<art>` is the artifact directory of the keystone whose two passes wrote the results files and the work directory `wd-prd`.

```
python3 tests/scripts/report_validation.py \
        --debug <art>/fel-debug.txt --production <art>/fel-prod.txt \
        --out docs/generated/validation-measured.md
python3 tests/scripts/report_api.py \
        --code src --code programs --out docs/generated/api.md
python3 tests/scripts/report_python_api.py --out docs/generated/python-api.md
build-release/bin/lucifer --schema python/lucifer/schema.json
python3 -m lucifer.generate
python3 tests/scripts/report_input_keys.py \
        --schema python/lucifer/schema.json --out docs/generated/input-keys.md
python3 tests/scripts/report_examples.py \
        --examples examples --out docs/generated/examples
python3 tests/scripts/report_startup_noise.py \
        --json docs/generated/startup-noise --out docs/generated/startup-noise-measured.md
python3 tests/scripts/report_spectral.py \
        --json docs/generated/spectral/measured.json --out docs/generated/spectral \
        --page docs/generated/spectral-measured.md
python3 tests/scripts/report_shot_noise.py --out docs/generated/shot-noise.md
python3 tests/scripts/shot_noise_figures.py \
        --levels docs/generated/validation-measured.md --out docs/generated/shot-noise
python3 tests/scripts/report_layouts.py \
        --exe build-release/bin/lucifer --out docs/generated/layouts.md --log <art>/layouts.log
python3 tests/scripts/report_tier_figures.py \
        --work-dir <art>/wd-prd --results <art>/fel-prod.txt \
        --out docs/generated/validation --page docs/generated/validation-figures.md
python3 tests/scripts/report_undulator_spectrum.py \
        --work-dir <art>/wd-prd --out docs/generated/undulator-spectrum \
        --page docs/generated/undulator-spectrum.md
python3 docs/figures/migration_radiation_figure.py --no-figure \
        --page docs/generated/migration-radiation.md
git diff --exit-code -- 'docs/generated/*.md' 'python/lucifer/schema.json' \
        'python/lucifer/models.py' 'docs/generated/examples/*.md' 'examples/measured.tsv'
```

What each generator writes, and from which record, is described in [](validation.md#val-the-keystone-rule). The comparison names the Markdown, the schema, the models and the table of the examples. The figures are not compared.

(dev-tier-figure)=
### A tier drawn from a work directory

A tier is drawn from a kept work directory of the validation suite. Two commands draw it, the second being `tests/scripts/plot_fel_compare.py`:

```
python -m lucifer.plot compare <tier>.stats.h5 <GenesisRoot>.out.h5 \
        --fields <tier>-final.wf.h5 <GenesisRoot>-final.fld.h5
plot_fel_compare.py <tier>.diag.txt <GenesisRoot>.out.h5 \
        [--fld <tier>-final.wf.h5 <GenesisRoot>-final.fld.h5]
```

The first draws the figures of [](validation.md#val-tiers-drawn) for any tier. The second overlays the power and the bunching of the two codes, and plots the relative difference of the power that the tier checks along the line and the power of each slice at the exit. For the tier `tdsase` it is `plot_fel_compare.py tdsase.diag.txt AramisTDSASE.out.h5`. With `--fld` it draws a second figure that overlays the final field: the amplitude on the axis, the unwrapped phase, and the transverse map of the complex difference. The number of slices is read from the file of Genesis4, so that both the steady-state and the time-dependent tiers are drawn.

(dev-version)=
## The version of a build

`lucifer --version` prints the version of Lucifer with the release of Bmad. The header of every run prints the two on one line, and the stats file records the version as `meta/lucifer_version`. A build from a release has the version of its tag, `v<version>`. A build from a checkout that is ahead of a tag has that version followed by the number of commits since the tag and the hash of the commit.

Releases are tags of the form `v<version>` on GitHub, the first `v0.1.0`. The build takes its version from the first of four sources, in `cmake/LuciferVersion.cmake`. The first is `-DLUCIFER_VERSION=<version>` on the configure line. The second is `git describe --tags --dirty` in a checkout, which gives `v0.1.0` on the tag and `v0.1.0-3-g<hash>` three commits after it, `0.0.0-g<hash>` in a checkout with no tag, and adds `-dirty` when the tree has uncommitted changes. The third is the `describe-name` line of `.git_archival.txt`, which `git archive` fills in a release archive, so a build from GitHub's archive of a tag carries the tag. The last is `0.0.0-unknown`, with a note at configure time. The version is read again at every build, so a new commit or tag needs no reconfigure. The version and the soversion of the shared library are the exception: they are set when the build is configured. The version shows in three places: `lucifer --version` prints it with the Bmad version, the header of every run prints it on one line with the Bmad version, and the [stats file](glossary.md#gl-statistics-file) records it as `meta/lucifer_version`. The Python package takes its version from the same tag through setuptools-scm, in Python's own form, `0.1.0` on the tag and `0.1.1.dev3+g<hash>` three commits after it.

(dev-merge)=
## Merging a change

A change is merged into `main` as one pull request, from a branch, with the [keystone](glossary.md#gl-keystone) passed on every commit before the branch is pushed. The pull request's title is the change's subject in the form of a commit subject, its description is the content of the entry `docs/changelog.md` carries for the change, set in paragraphs and bullets rather than pasted as one block, and its label is `added`, `changed` or `fixed`. The Linux job runs on the pull request, so a defect the other platform carries fails there before the merge. On a pull request its debug build runs the refusals and the [tiers](glossary.md#gl-tier), and the [check sections](glossary.md#gl-validation-suite) run on that build on the push to `main` ([the Linux CI job](validation.md#val-linux-ci)). The merge is a rebase, never a squash, so each commit is merged as it was validated and its message stays the record a reader finds at `git log`. A release's notes are generated by GitHub from the pull requests merged since the last tag, grouped by those labels as `.github/release.yml` says, and open with a link to the changelog's section for the release, which stays the detailed record.
