---
tags: [how-to]
---

# User guide: building, describing a run, and running it

This page is a guide to three tasks: building Lucifer, describing a run in a lattice and an input file, and running it. A first run is the subject of the [quickstart notebook](notebooks/quickstart.ipynb). The keys of the input file are listed in [](input-reference.md), the files that a run writes are described in [](reading-output.md), the measured [levels](glossary.md#gl-level) and the commands that reproduce them are in [](validation.md), and the physics is explained in [](fel-physics.md). The tasks of a reader who changes the program are the subject of [](developing.md).

(building)=
## Building

Lucifer is a user program of Bmad. It is built by its own CMake project against a Bmad that is already installed, and it is not built as a part of Bmad. The Bmad is a release of `bmad-sim/bmad-ecosystem` at or after the one that the file `BMAD_RELEASE` names ([](#ug-bmad-release)).

One variable, `LUCIFER_BMAD_ROOT`, names the Bmad. It is set on the configure line or in the environment, and the configure step is refused without it. Its value is one of three: an installed Bmad such as the `bmad` package of conda-forge, a prefix with the modules under `include/bmad/`, or the `production/` or `debug/` root of a distribution build, which holds `lib/`, `modules/` and `include/`. The first of the two routes below is the one for a user of the program. The second builds Bmad as well, and it is the route of the recorded [levels](glossary.md#gl-level) of [](validation.md).

### The conda-forge package

`environment.yml` at the root of the repository names four packages of conda-forge, each with a minimum version: `bmad` in its nompi variant, toml-f, with which Lucifer reads the input file, the compilers and cmake. Two cmake lines build against the environment:

```
conda env create -n lucifer-build -f environment.yml   # once
conda activate lucifer-build
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DLUCIFER_BMAD_ROOT=$CONDA_PREFIX
cmake --build build-release --parallel
```

The build writes the programs to `build-release/bin`, the modules to `build-release/modules` and the library to `build-release/lib`. On a laptop it takes less than a minute ([](#val-guide-kept)). Four choices are made on the configure line.

1. The build type is `Release`, which is the default, or `Debug`, and any other value is refused. The two types carry the flags under which the recorded levels were measured. Release is compiled at `-O2`, and Debug with `-g -O0 -fbounds-check -Wuninitialized`. Both add `-cpp -fno-range-check -fdollar-ok -fbacktrace -ffree-line-length-none -fPIC` and OpenMP. In both types `src/fel_track_mod.f90` is compiled at `-O3`, and `src/fel_field_solve_mod.f90` at `-O3 -ffp-contract=off`.
2. The library is shared by default, `liblucifer.dylib` or `liblucifer.so`, and it is linked against the shared libraries of Bmad. Its version is the numeric part of the version of Lucifer, and its soversion is the major part. With `-DBUILD_SHARED_LIBS=OFF` the build writes the archive `liblucifer.a` against the archives of Bmad. The program then contains Bmad and runs without the tree against which it was built.
3. HDF5 is found by the `FindHDF5` module of CMake. `-DHDF5_ROOT=$CONDA_PREFIX` restricts the search to the HDF5 against which the `bmad` package was built.
4. The compiler packages of conda-forge export no variable when the environment is activated. Where another gfortran precedes that of the environment on `PATH`, `FC=$CONDA_PREFIX/bin/gfortran` before the configure line names the compiler of the environment.

The configure step examines the Bmad and prints what it found. `cmake/FindBmad.cmake` finds `bmad.mod` and the three libraries of Bmad, `libbmad`, `libsim_utils` and `libforest`, as shared libraries or as archives according to the second choice. It also finds the libraries that these call: xraylib, FGSL and GSL, LAPACK95 with LAPACK and BLAS, and FFTW with its OpenMP threads. Each is searched for in the `lib/` of the tree, in the `packages/` beside a distribution build and in the `lib/` of the active conda environment, and nowhere else. Where one is not found, the configure step is refused with a message that names it. The release of the Bmad is read through gzip from `bmad_version_mod.mod`, which stands beside `bmad.mod`, and is printed. A release below the minimum is refused with both values in the message.

Two parts of the program are optional, and the configure step prints which the build contains. The single-precision library of FFTW is the first: without it the key `run.fp32_check` is refused. The second is the [device](glossary.md#gl-device) backend. On macOS with a clang toolchain the Metal backend is built. On any other system a stub takes its place, and the key `run.device` is refused.

### A Cray system

On a Cray system the compiler wrappers `ftn` and `cc` precede the compilers of the environment, and CMake selects the wrappers unless both compilers are named on the configure line. The `bmad` package is built with the gfortran of conda-forge. A gfortran reads only module files of its own format, which changes from one major release to the next, so the build must use the two compilers of the environment. An environment that is active by name does not always contain its packages. The packages and the two compilers are therefore confirmed before the configure line:

```
conda list | grep -E '^(bmad|compilers|gfortran|cmake|toml-f) '
FC=$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-gfortran
CC=$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-cc
test -x $FC && test -x $CC && echo both exist
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DLUCIFER_BMAD_ROOT=$CONDA_PREFIX \
      -DHDF5_ROOT=$CONDA_PREFIX -DCMAKE_Fortran_COMPILER=$FC -DCMAKE_C_COMPILER=$CC
cmake --build build-release --parallel 16
```

The first line prints one row for each of the five packages. The build is made on a login node, which is shared among its users, and a run is made on a compute node.

### The plan of the transverse transform

The transverse transform of the field is that of FFTW, which finds the fastest plan of a transform by timing. The source contains the plans of the grids whose number of points is a power of two, for the FFTW of conda-forge on macOS with Apple silicon. On any other platform, and for any other grid, the plans are measured once after the first build, and again after an update of FFTW:

```
build-release/bin/lucifer --fft-wisdom
```

The command measures the plans of the square grids of 32 to 2048 points on a side, the powers of two, in a time of the order of a minute ([](#val-guide-kept)). It writes them to a file of the cache directory ([](#ug-cache)), from which every later run takes its plans. Numbers of points that follow the option are measured in place of those seven. A run that finds no plan for its grid uses the plan that FFTW estimates without timing, and prints a warning line. With the estimated plan a transform of 256 points on a side is slower by a factor of two to three ([](performance.md#perf-the-transform-length)). The key that names the file is described in [](input-reference.md#param-global-fft-wisdom-file).

(ug-bmad-release)=
### The release of Bmad

The file `BMAD_RELEASE` names the oldest release of `bmad-sim/bmad-ecosystem` against which Lucifer is built, which is `20261122-0`. Five changes of Bmad, in three releases, set that minimum.

- `20261018-0` introduced the element attribute `fel_method` and the openPMD particle patches of the beam files. An older Bmad refuses the lattices, and it reads a beam file of several slices as one bunch.
- `20261023-0` corrected the smoothing of a `z_long` wake table that sets `smoothing_sigma`. Lucifer applies such a table through the element wakes of Bmad, and before the correction the table removed too much energy from the beam, by more than a tenth ([](#val-guide-kept)).
- `20261122-0` tracks a bunch with a `lat_param_struct` that belongs to the call, which the tracking of an [interlude](glossary.md#gl-interlude) on several threads requires ([](performance.md)). Its `bmad_standard` map of a quadrupole includes the exact kinematic terms, with which the recorded digits of the validation were measured ([](#val-interlude-steps)).

`util/bmad_release_check <bmad root>` compares a Bmad with the minimum, by the date and the revision of the release as numbers. For a checkout it reads `bmad_version_date`, and for an installed prefix the module file `include/bmad/bmad_version_mod.mod`. The build script of the second route runs it before it builds anything, and an older checkout is refused. Lucifer prints the release of the Bmad against which it was built in the header of every run, and records it in the [stats file](glossary.md#gl-statistics-file).

### The version and the installation

`lucifer --version` prints the version of Lucifer with the release of Bmad. The header of every run prints the two on one line, and the stats file records the version as `meta/lucifer_version`. A build from a release has the version of its tag, `v<version>`. A build from a checkout that is ahead of a tag has that version followed by the number of commits since the tag and the hash of the commit. The sources from which the build takes the version are listed in [](#dev-version).

`cmake --install build-release --prefix <dir>` installs four things: `lucifer` in `<dir>/bin`, the library in `<dir>/lib`, the modules in `<dir>/include/lucifer`, and `LuciferConfig.cmake` with its version file in `<dir>/lib/cmake/lucifer`. The installed program finds the library beside its own `bin`, and it finds the libraries against which it was linked through its rpath. Another program is built against the prefix with `find_package (Lucifer)` and the target `Lucifer::lucifer_lib`. The target supplies the modules, the modules and libraries of Bmad, OpenMP, and the extension `-fdollar-ok` that the names of Bmad require. The three test programs are not installed.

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

### The environment of the validation suite

The [validation suite](glossary.md#gl-validation-suite) requires, beyond the programs, the conda environment that `tests/environment-validate.yml` describes, under the name `bmad-fel-validate`. The environment holds Python with numpy, scipy, h5py, matplotlib and pytest, openPMD-beamphysics 0.16.3 or later, the notebook packages nbformat, nbclient and ipykernel, and the reference program Genesis4. The Python package of Lucifer is installed into it with `pip install -e python --no-deps`. The scripts use the version of each Python package that the environment holds, and print it. Genesis4 is the exception: the suite compares with version 4.6.16 and refuses any other.

The suite takes four locations, each of which has a default in the layout of the second route: the source of Lucifer, which is the tree of the scripts, the source of Bmad with its regression suite (`BMAD_DIR`), and the two directories of the programs (`LUCIFER_DEBUG_BIN` and `LUCIFER_PRODUCTION_BIN`), which default to `build-debug/bin` and `build-release/bin`. A relative value is taken from the directory in which a script was started. The suite records the build that its option `--build` states, debug or production, and does not infer the build from the name of a directory. The commands of the suite are given in [](validation.md).

(ug-related)=
## The other pages

The physics of the program is the subject of the pages that [](fel-physics.md) outlines, among them the equations of the averaged model ([](#sec-core)), the coordinates ([](#sec-chart)), the field ([](#sec-field)) and the slippage ([](#sec-slippage)). Each key of the input file is defined in [](input-reference.md), and the files of a run are described for a reader in [](reading-output.md). The levels to which the program is held are recorded in [](validation.md), and its run times in [](performance.md). A reader who changes the program is served by [](developing.md), which describes the structure of the source, the files of the repository, the version of a build and the merging of a change.
