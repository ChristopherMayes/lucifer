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

(ug-methods)=
## The two FEL methods

The FEL method of an undulator is the element attribute `fel_method` of Bmad. A lattice states it on an element as it states any attribute, and elements of the two methods may stand in one line. An element whose `fel_method` is `off`, which is the default, is not tracked as an FEL.

| `fel_method` | the model | when it is chosen |
|---|---|---|
| `averaged` | The equations of motion averaged over an undulator period, with the transverse maps of the `bmad_standard` tracking of Bmad ([](averaged-model.md)). | It is the method of a production run. |
| `unaveraged` | The integration of each particle through the field of the undulator by the fourth-order Runge-Kutta method, with no average over a period and no resonance approximation ([](unaveraged-mode.md)). The coupling factor is not among its inputs. | It is chosen where the motion within a period matters: for a current with harmonic content, for a coupling that assumes no polarization, and for the [ledger](glossary.md#gl-ledger) of the energy that the beam and the field exchange. It is also an independent test of the averaged method, since the two methods share no approximation. A step takes more than an order of magnitude more run time than a step of the averaged method ([](#val-unaveraged-kept)). |

The attribute is written on one element, `fel_method = unaveraged`, or on a class of elements, `undulator::*[FEL_METHOD] = unaveraged`. A class statement selects elements by their key, so that `undulator::*` does not select a segment that is written as a `wiggler`. Bmad gives no message when a class statement selects no element. The attribute is described with the other attributes of a segment in [](input-reference.md#lattice-attributes).

The transverse maps of the averaged method have one further choice, the key `run.transport_model` ([](input-reference.md#param-global-transport-model)). Its value `"genesis"` selects the maps of Genesis4, which the comparisons with Genesis4 require, and a production run does not set it.

(ug-loads)=
## The three loads

The key `beam.load_mode` selects how the bunch is represented by the particles of the [slices](glossary.md#gl-slice). The three modes are explained in [](particle-load.md), and the key is described in [](input-reference.md#param-beam-load-mode).

| `load_mode` | the particles of a slice | what determines their number |
|---|---|---|
| `"sample"`, the default | [Macroparticles](glossary.md#gl-macroparticle) generated from the distribution of the bunch, arranged in [beamlets](glossary.md#gl-beamlet) of evenly spaced phases. The shot noise is imposed on them under `shot_noise = true` by `beam.shot_noise_method` ([](shot-noise.md)). | `beam.n_particle`, which is 512 beamlets when it is not set. It does not depend on the charge of the bunch, with one exception: under `shot_noise = true` a slice of few electrons receives fewer beamlets ([](#pl-fewer)). |
| `"keep"` | The particles of a bunch, each retained at its own coordinates as a beamlet of copies ([](#sec-keep)). Every moment of the bunch is preserved slice by slice. | The bunch. It is read from the file that `beam.position_file` names, or it is generated by Bmad from `beam_init` with `beam.n_particle` particles. |
| `"electrons"` | One particle for every electron, each with its own coordinates and phase ([](electrons-mode.md)). There are no beamlets, and the shot noise is a property of the load. | The charge of the [window](glossary.md#gl-window): $6.24\times10^{6}$ particles per pC. |

Three considerations decide the choice.

- The sample mode is the default. It loads every slice anew from the distribution, so that the number of macroparticles in a slice does not follow the number of particles that a file has there. It is therefore also the load for a bunch from a file whose particles are divided unevenly among the slices ([](#ug-convergence)).
- The keep mode is chosen where the particles of a tracked bunch must enter the FEL as they are, with every correlation among their coordinates.
- The electrons mode is chosen where the electrons of the window can be held in memory. The memory of the particles is 68 bytes per electron ([](#el-size)), and the run time of the particle push is proportional to the number of electrons. The example [`lcls_electrons`](generated/examples/lcls_electrons.md) tracks the $1.9\times10^{8}$ electrons of a window of 30.8 pC, which occupy 13 GB, and compares the result with that of the sample mode. Its run time on twelve cores and on 128 is recorded in [](performance.md#perf-electrons).

In the electrons mode the keys of the beamlets and of the imposed noise are not used, and a value other than the default in any of them is refused.

(ug-migration)=
### A run with slice migration

The key `run.migrate = true` moves a particle to the slice into which its phase has drifted. It is off by default, and its effect on each load is explained in [](migration.md).

1. Select `beam.load_mode = "electrons"` where the electrons of the window can be held in memory ([](#el-size)). Its particles are independent, and migration adds no radiation to them.
2. With a load of beamlets, which is the sample mode or the keep mode under `quiet_start = true`, run the same input file a second time with `beam.shot_noise = false` and without a seed field. The power of the second run is the radiation that migration adds, and it is compared with the power of the first.
3. In the sample mode, raise `beam.n_particle` until that radiation is small beside the power of the first run at the positions of interest. It is inversely proportional to the number of macroparticles per slice ([](#mig-beamlets)).
4. In the keep mode under `quiet_start = true`, the number of macroparticles in a slice is the number of particles of the bunch in that slice multiplied by `beam.beamlet_size`. The radiation of the second run is then lowered by a bunch of more particles ([](#mig-keep)): a file of more particles, or a larger `beam.n_particle` where Bmad generates the bunch.
5. Set `run.migrate_check = true` to have the threaded pass compared with the serial one at every pass, and read the moved particles and the dropped charge in `<out_root>.migration.txt`.

(ug-convergence)=
## The load and the grid of an unseeded run

The power that an unseeded run reports depends on the cell of the transverse grid and on the number of [beamlets](glossary.md#gl-beamlet) in a slice, for the reason that [](#sec-convergence) explains. The measurements are in [](startup-noise.md). Five choices follow for an input file.

1. The [source filter](glossary.md#gl-source-filter) is left on, which is the default. It is turned off with `run.source_filter = false` in one case: a comparison with a program that has no such filter, or with a level that was recorded without it. The comparison [tiers](glossary.md#gl-tier) of the validation suite are that case, and their input files state the key.
2. The grid is left to the program. An input file that states neither `field.grid_n_pts` nor `field.grid_half_width` receives cells of a seventh of the beam size ([](input-reference.md#param-wavefront-grid)). A finer grid raises the emission at wide angles and does not change the power of the mode.
3. With the filter on, the load is 128 beamlets in a slice or more. At the beamlet size that the program derives for a run of the fundamental alone, which is four, that load is 512 macroparticles. The measurements on which the number rests were made at 1024 macroparticles and a beamlet size of eight, and at that load the power outside the mode is under a hundredth of the power inside it ([](startup-noise.md#sn-four-configurations)). The power of the mode in the exponential regime rises as the number of beamlets falls, by about a factor of two at 128 beamlets, and the filter does not remove that rise ([](startup-noise.md#emission-inside-the-mode)). An input file that states no `beam.n_particle` receives 512 beamlets.
4. The convergence of a run is tested in one of two ways. The result that the run prints states the power inside and the power outside the split angle, and a line that begins with `!` follows where the part outside exceeds a tenth of the part inside ([](#ug-output)). The other test is a second run with twice the macroparticles at the same beamlet size, in which the power of the mode agrees with the first within the fluctuation of SASE. With the filter off no estimate of the load holds from one line to another, and these two tests are the only ones.
5. A beam that is read from a file with very different numbers of particles from slice to slice is loaded with `beam.load_mode = "sample"`, which loads every slice anew ([](#ug-loads)). The filter is applied to every slice, for the reasons given in [](#sec-convergence).

With `run.load_only = true` the run ends after the header, so that the load and the estimated run time of an input file are known before any tracking ([](input-reference.md#param-global-load-only)).

(ug-segment)=
## An FEL segment in the lattice

An [FEL segment](glossary.md#gl-fel-segment) is an `undulator` or a `wiggler` element of the Bmad lattice whose attribute `fel_method` is `averaged` or `unaveraged`. The input file has no key for an undulator. Every parameter of a segment is an attribute of its element, and the program derives the FEL parameters from the attributes ([](#sec-element)). A segment is recognized by its key and its `fel_method`, and its name is free. The element of the lattice of the examples is

```
UND: undulator, l = 3.99, l_period = 0.015, field_calc = helical_model, &
     b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light, &
     fel_method = averaged, ds_step = 0.045
```

The attributes that a segment states are the following.

- `l` and `l_period` are the length of the segment and the period of the undulator.
- `field_calc` is `helical_model` or `planar_model`, and it states whether the undulator is helical or planar.
- `b_max` is the peak field, in tesla. The undulator parameter $K$ follows from it and from the period by Eq. [](#eq-awmap), and it does not depend on the reference energy. The rms undulator parameter $a_w$ is $K$ for a helical element and $K/\sqrt2$ for a planar one. A lattice that is to have a stated $a_w$ writes `b_max` as an expression in the constants of Bmad, as the element above does for $a_w = 0.84853$. The expression for a planar element has the additional factor `sqrt(2)`. The value of $a_w$ that the program evaluates from the attribute differs from the stated one by one unit in the last place ([](validation.md#val-rounding-kept)).
- `ds_step` or `num_steps` states the integration step. Where a segment states neither, the step is derived from the gain ([](#sec-element)).
- `fel_method` selects the method ([](#ug-methods)).

Four further attributes are read, and each acts as it does in the tracking of Bmad ([](#sec-element)): the `tilt` of a planar element, which rotates its polarization, the offsets `x_offset` and `y_offset`, the transverse wavenumber `kx` of a planar element, and the kicks `hkick` and `vkick`. The header of a run has a part `segments` with a row for each element that has an offset, a `kx` or a kick.

The attributes of every segment are examined once, when the run is set up, and the run is refused with a message that names the element in each of the following cases.

- The segment has no `b_max`. Bmad tracks such an element as one without a field and gives no message, so that without the refusal the run would proceed with no FEL interaction.
- The segment has no `l_period`. Bmad refuses that lattice itself when it reads it.
- Its `field_calc` is neither `planar_model` nor `helical_model`.
- A helical segment has a `kx` or a `tilt`. The helical model has no transverse wavenumber, and the rotation of a field of circular symmetry changes nothing.
- A segment has a `tilt` in a run with `run.transport_model = "genesis"`, because Genesis4 has no tilt.
- A segment has an `x_pitch` or a `y_pitch` that is not zero. An element is displaced with `x_offset` and `y_offset`.
- A superimposed element divides the segment, so that its field is referred to a lord. The superimposed element is placed between segments.
- Its `ds_step` is equal to `bmad.default_ds_step`, the value that Bmad assigns to an element for which it has no other step. A segment that is to have that step states it through `num_steps`.

An `undulator` or a `wiggler` whose `fel_method` is `off`, which is the default, is not an FEL segment, and Bmad tracks it with the elements between the segments ([](#sec-seam)). The attribute `fel_method` belongs to Bmad, and the `tracking_method` of a segment remains `bmad_standard`. Every other program of Bmad therefore reads the lattice, and tracks a segment as a periodic undulator ([](#sec-element)).

Two of the examples show a line whose segments differ. In [`taper`](generated/examples/taper.md) the undulators of the last two cells have a second definition with a `b_max` that is lower by 0.4%, and the page of the example records the power at the exit beside that of the line without the taper. In [`mixed_line`](generated/examples/mixed_line.md) segments of the two methods stand in one line.

Three choices are made for a run and not for a segment, and each is a key of the input file. `run.transport_model` selects the transverse maps of the averaged method ([](input-reference.md#param-global-transport-model)): the maps of Bmad, which are explained in [](#sec-undbmad), or those of Genesis4 ([](#sec-natfocus)). The two were compared over a time-dependent line, and the differences are recorded in [](validation.md#val-transport-maps). `run.unaveraged_steps_per_period` and `run.unaveraged_ramp_periods` set the [substeps](glossary.md#gl-substep) and the entrance ramp of the unaveraged method ([](input-reference.md#param-global-unaveraged-steps-per-period), [](input-reference.md#param-global-unaveraged-ramp-periods)).

(ug-running)=
## Running

A run is described by one input file, a TOML file that names the lattice ([](input-reference.md)), and the program is given that file as its argument:

```
lucifer lucifer.toml
```

The file may have any name. The examples name it `lucifer.toml`, and the program reads no input file that it is not given. The first run of a new reader is the subject of the [quickstart notebook](notebooks/quickstart.ipynb), which loads an input file, runs it and shows its output step by step.

### The examples

Each example is a directory that holds an input file, a lattice and a README, and it needs no other file. The examples are the directory `examples` of the repository. For a reader without a clone, {download}`lucifer-examples.zip <downloads/lucifer-examples.zip>` holds them as the directory `lucifer-examples`, and [the page of each example](generated/examples/examples.md) offers its own files. An example is run in its own directory:

```
cd lucifer-examples/steady_state && lucifer lucifer.toml
```

One example has a script of its own, since it also runs Genesis4, which must be installed. It is the comparison of three computations of one saturated line:

```
cd examples/saturation_demo && ./run.sh
```

`examples/run_examples.sh` runs every example in turn. The [validation suite](glossary.md#gl-validation-suite) is a separate set of runs, and [](validation.md) gives its commands.

### The command line

The command line has six forms.

| Form | What the program does |
|---|---|
| `lucifer [options] <input.toml> [<table>.<key>=<value> ...]` | Runs the input file, with the keys named after it set to the values given |
| `lucifer` | Prints a summary of its use: the version, the form of the command, three examples and the address of this manual |
| `lucifer -h`, `lucifer --help` | Prints every argument and option, and the files that every run writes |
| `lucifer -V`, `lucifer --version` | Prints the version of Lucifer, the version of Bmad it was built against and the device backend of the build |
| `lucifer --schema <file>` | Writes the schema of the input file to the file named, as JSON Schema ([](input-reference.md)) |
| `lucifer --fft-wisdom [<points> ...]` | Measures the plans of the transverse transform for the grids named and adds them to the wisdom file ([](#ug-cache)) |

A run takes four options.

| Option | Effect |
|---|---|
| `--progress <mode>`, `--progress=<mode>` | The report of the tracking: `bar`, one line that is rewritten in place, `table`, one row at each element end, or `none`. The default is `bar` on a terminal and `table` elsewhere |
| `--ascii`, `--unicode` | The characters in which the boxes of the printout are drawn. The default is Unicode where the locale is UTF-8 and ASCII elsewhere |
| `--verbose` | The messages of the setup and of the lattice parser of Bmad are printed as well, and after the run the time of every phase |

The input file is the first argument that is not an option, and each later argument that is not an option sets a key. An option of a run may stand anywhere among them. `--help`, `--version`, `--schema` and `--fft-wisdom` are recognized as the first argument alone.

The exit status is 0 for a run that finished, and for a run that `run.load_only` stopped after the header. It is 1 where the run is refused, by the reader of the input file, by the parser of the lattice, by the setup or during the tracking, and where no input file is named among the arguments. It is 2 for an error of use: no argument at all, an option that the program does not know, a mode that `--progress` does not take, or a grid of `--fft-wisdom` that is not a number of points.

### A key set on the command line

A key of the input file is set on the command line, after the input file, as `table.key=value`:

```
lucifer lucifer.toml beam.n_particle=4096 run.out_root=s7
```

The value is written as in TOML: a number, `true` or `false`, a quoted string or a list in brackets. A value of a key that holds a string may be written without quotes, since the shell removes them, and the program restores them. The lattice, the one key outside a table, is set as `lattice=<file>`.

The keys of the command line are read after the input file and through the same schema. An unknown key, a key in the wrong table, a value of the wrong type and a value outside its bounds are therefore refused as they are in the input file ([](input-reference.md)). In the header of the printout a row whose value was set on the command line carries the mark `~`, and the file `<out_root>.resolved.toml` states the same in a comment ([](#ug-output)). The echo of the input in `meta/input_echo` of the statistics file and the record under `params/` hold the values as the run used them. A scan over one key is therefore a loop of the shell over one input file.

### The threads

The program is parallel over the slices by OpenMP, and the number of threads is that of the OpenMP runtime, which the environment variable `OMP_NUM_THREADS` sets:

```
OMP_NUM_THREADS=8 lucifer lucifer.toml
```

Where the variable is not set, the runtime chooses the number, which is ordinarily that of the cores of the computer. The result of a run does not depend on the number of threads, bit for bit, which the validation suite verifies ([](validation.md#val-parallelism-openmp-over-slices)). The `work` part of the header states the number of threads, and the scaling of the run time with it is recorded in [](performance.md#perf-thread-scaling).

(ug-load-only)=
### The header without the tracking

With `run.load_only = true` the run stops after the header. The header states every setting, every quantity derived from the settings, the storage that the run would write and an estimate of its time, and each warning of a ratio outside the range of the defaults ([](#ug-output)). The run writes the initial beam and field and a statistics file that holds the settings and the derived quantities and no record ([](input-reference.md#param-global-load-only)). The key may be set on the command line, so that an input file is examined before it is run:

```
lucifer lucifer.toml run.load_only=true
```

(ug-files)=
### The files of a run

A run reads two files that the user writes: the input file, and the Bmad lattice that the key `lattice` of the input file names. A lattice may call another and change it, as the variants of the examples do. A beam or a field may also be read from a file ([](input-reference.md#param-beam-beam-file)).

Every file that a run writes is named from `run.out_root`. The files ending in `.h5` are HDF5: the statistics file is a `bmad-stats` file, and the files of the beam and of the field are openPMD. The files ending in `.txt` are tables of text, one for each subject. The `output` part of the closing block of the printout lists the files that the run wrote, with their sizes.

| File | Written | Contents |
|---|---|---|
| `<out_root>.stats.h5` | By every run | The [statistics file](glossary.md#gl-statistics-file): the record of the run along the line, with the settings, the derived quantities and the result ([](reading-output.md)) |
| `<out_root>.resolved.toml` | By every run, before the header is printed | The input file with every key filled ([](#ug-output)) |
| `<out_root>-final.wf.h5` | By every run that tracks | The field at the exit |
| `<out_root>-final.beam.h5` | Under `run.write_final_beam`, which is on unless `beam.load_mode = "electrons"` | The beam at the exit, with the weight of each particle |
| `<out_root>-initial.beam.h5`, `-initial.wf.h5` | Under `run.write_initial` or `run.load_only` | The beam and the field before the tracking |
| `<out_root>-at<n>-<element>.beam.h5`, `.wf.h5` | For each element that `run.dump_beam_at` or `run.dump_field_at` names, `n` being its index in the lattice | The beam or the field at that element ([](input-reference.md#param-global-dump-beam-at)) |
| `<out_root>-<record>.beam.h5`, `.wf.h5` | Under `run.dump_at_comb`, the record written in six digits | The [frames](glossary.md#gl-frame): the beam and the field at each record of the [comb](glossary.md#gl-comb) ([](input-reference.md#param-global-dump-at-comb)) |
| `<out_root>-pulse.wf.h5` | Under `run.keep_escaped_field`, which is on by default, where light has left the [window](glossary.md#gl-window) | The whole pulse at the exit ([](input-reference.md#param-global-keep-escaped-field)) |
| `<out_root>-escaped.wf.h5` | Under `run.write_escaped`, where light has left the window | Each slice of the field as it left the window ([](input-reference.md#param-global-write-escaped)) |
| `<out_root>.diag.txt` | Under `run.write_diag` | One row for each slice at each record, in the quantities that Genesis4 writes, for the comparison of the two programs |
| `<out_root>.ledger.txt` | Where a segment has the unaveraged method | The balance of energy of the unaveraged method, one row at each record ([](#sec-ledger)) |
| `<out_root>.import.txt` | By the [resampler](glossary.md#gl-resampler), by the keep mode and by the load of electrons from a bunch file | The record of the load: the current of each slice, with the moments of the bunch from the resampler, or the count and the first moments of each slice from the keep mode. It is written when the beam is loaded, and therefore also under `run.load_only` |
| `<out_root>.migration.txt` | Under `run.migrate` | One row for each event of [slice migration](glossary.md#gl-migration): the position, the particles moved, the charge dropped, the residual of the continuity of the phase and the smallest distance in phase of any particle examined from a slice boundary. A summary of the run follows the rows |
| `<out_root>.wake.txt` | Under `wake.on` | The rate of energy loss of each slice from the chamber wake, one block at each position where the wake is evaluated |
| `<out_root>.fp32.txt` | Under `run.fp32_check` | The differences between the single-precision copy of the FEL step and the step itself, quantity by quantity ([](input-reference.md#param-global-fp32-check)) |

A field file of a harmonic $h$ above the fundamental carries `-h<h>` before `.wf.h5`, as in `<out_root>-final-h3.wf.h5`. At a position from which a run can be continued, the files of the beam and of the field hold in addition the group `lucifer/checkpoint`, which a continuation reads ([](input-reference.md#param-global-continuation), [](reading-output.md)). `tests/scripts/convert_genesis.py` converts a beam file or a field file to the conventions of Genesis4 and back.

Four files are written where the input file or the environment names them, and not beside `run.out_root`: the bunch as a distribution file of Genesis4 under `beam.write_genesis_dist`, the bunch as an openPMD file under `beam.write_openpmd_file`, the kernels of the chamber wake under `wake.write_kernels`, and the times of the threads where the environment variable `LUCIFER_THREAD_TIMES` names a file ([](performance.md#perf-reproducing)). The files that are shared among runs are the subject of [](#ug-cache).

(ug-python)=
## Running from Python

The package in the directory `python` holds the input file as a typed object of Python, a function that runs the program, and the readers of the files of a run. [](python.md) describes it, and every example on that page is a part of a test.

(ug-output)=
## The printout

A run prints a header, which states the settings and the quantities that follow from them, then the progress of the tracking, and then a closing block, which states the result, the time and the files written. The printout is written for a reader. Its units, its columns and its wording may change from one version to the next, and no program should read it. Each number that a program requires is in a file, at full precision ([](#ug-files)). The division is that of Tao, in which `show ele` is written for a reader and `show value` and pytao for a program, and the validation suite accordingly reads the files of a run and never its printout.

The boxes below are those of the steady-state example, written from its log by `examples/run_examples.sh`. The version, the date and the host beside the logo, the estimate of the time, the progress, and the parts `timing` and `output` of the closing block are omitted, since they belong to the computer and the day:

```{include} generated/sample-output.md
```

The boxes are drawn in Unicode where the locale is UTF-8 and in ASCII elsewhere, and `--ascii` and `--unicode` select one. The columns are the same in both.

### The settings

The parts of the header stand in a fixed order: `files`, `lattice` beside `window`, `segments`, `beam` beside `field`, `run` beside `bmad`, `wake` beside `space_charge`, `derived`, `storage` and `work`. A line that explains the marks follows the box, and the warnings follow that line.

The `files` part names the input file, the lattice and the resolved input file. The `lattice` part states what the lattice file gave: its length, its elements, the elements that are FEL segments, and the reference energy `e_tot`. The `segments` part is printed where an FEL segment has an offset, a wavenumber `kx` or a kick ([](#ug-segment)), and it states those attributes for each such segment.

The parts `window`, `beam`, `field`, `run`, `bmad`, `wake` and `space_charge` are the tables of the input file. Each row is a key of that table under its own name, with its value and unit as the run uses it. A part shows the keys that the input file or the command line set, the keys that the program derived, and a short list of others that are always shown. The keys of `[beam.resample]` are in the `beam` part as `resample.<key>`. The parts `wake` and `space_charge` are printed where a key of either is shown or the chamber wake is on. In a run of more than one slice in which a slice holds more than one plane of the field, the `window` part has a row `field planes`, which is a count and not a key.

A mark at the right of a row states the origin of the value: `*` for a value that the program derived, `~` for one set on the command line, and no mark for one from the input file or a default.

The `noise` part under `field` holds the four keys of `[beam]` that set the start-up noise, `quiet_start`, `shot_noise`, `shot_noise_method` and `beamlet_min_electrons`, of which the first three are always shown. The part is not printed in the electrons mode, which reads none of them ([](electrons-mode.md#el-keys)).

The complete list of the settings is the file `<out_root>.resolved.toml`, which the run writes before it prints the header. It is an input file with every key filled, the defaults and the derived values included, and a comment after a value states that the value was derived or was set on the command line. The program run on that file repeats the run.

### The derived quantities

The `derived` part holds what follows from the settings. On the left are lengths and counts: the energy of a photon of the wavelength `lambda0`, the Pierce parameter of the one-dimensional theory, the peak current, the rms size of the beam, the window, the [slice spacing](glossary.md#gl-slice-spacing), the cell of the grid, the edge of the [source filter](glossary.md#gl-source-filter), and the electrons, the macroparticles and the beamlets of a slice. On the right are the Lorentz factor `gamma0` of the reference energy, the gain length and the cooperation length of the one-dimensional theory, and the ratios that state whether a setting is in proportion: $4\pi$ times the emittance over the wavelength, the slippage over the window, the cooperation length over the slice, the slippage of a step over a plane of the field, the beam size over the grid cell, the half width of the grid over the beam size, the electrons in a beamlet, and the gain length over the integration step. A load of electrons from a bunch file adds two rows, the particles of the file in the window and the width of the kernel over the rms length ([](electrons-mode.md#el-file)). A row that has no meaning for the run, such as the window of a steady state, is not printed.

### The storage and the work

The `storage` part states, before any tracking, the size of what the run will write beyond its final files: the pulse file, with the number of slices that leave the window, the frames of `run.dump_at_comb`, the reductions of the field, and the memory that is resident on a device. Under `run.write_escaped` the first row is that of the pulse and escaped files together. A comb of zero is a frame at every integration step, so that the size of the frames is to be read before the run is made ([](input-reference.md#param-global-dump-at-comb), [](reading-output.md)). The part is omitted where the run writes none of these.

The `work` part states the number of threads, the integration steps, and the product of the macroparticles and the steps. It also states an estimate of the time of the [walk](glossary.md#gl-walk), at rates that were measured on the computer that the row names ([](performance.md#perf-estimate)).

### The warnings

A line that begins with `!` follows the header where a ratio is outside the range for which the defaults are derived, and follows the closing block where the run measured one. The command `grep '^ !'` finds these lines in a log. No such line stops the run.

Before the tracking, the conditions are the following.

- The slippage exceeds half the window, or the cooperation length is less than two slices. Both are tested in a run of more than one slice.
- The beam size is less than 3.5 grid cells, or the half width of the grid is less than 4.5 beam sizes.
- The gain length is less than five integration steps.
- The slippage of a step exceeds `run.step_slip_max` planes of the field ([](input-reference.md#param-global-step-slip-max)).
- The slice of the most charge has fewer than 128 beamlets, or, with `beam.shot_noise` on, less than one electron in a beamlet. Both are tested for a [quiet load](glossary.md#gl-quiet-start) that the program generates, and not in the electrons mode.
- A harmonic is carried with `beam.shot_noise` off, in a quiet load.
- The wisdom file holds no plan for the transform of the grid, and the plan that FFTW estimates is used. The line gives the command that measures the plan ([](#ug-cache)).

After the tracking, a line reports a power outside the split angle that exceeds a tenth of the power inside it, at the record where the mode had its peak or at the last record. Further lines name the thin slices at the peak of the mode, by index and position, each with its count of beamlets and its ratio of the two powers. At most eight are named, and one more line counts the rest. The dataset `run/n_thin_slice` of the statistics file is their number.

A slice is thin where it carries charge and either holds fewer than 128 beamlets while it holds the electrons for 128, or has a power outside the split angle of more than a tenth of the power inside it. A slice of fewer electrons is not thin by its count, since the sample mode loads such a slice with fewer beamlets by design ([](shot-noise.md#shot-fewer)). A ratio of the window is a mean over the window, and a thin tail does not show in it. A beam that is read from a file with very different numbers of particles from slice to slice is the case in which the lines appear. The remedy is `beam.load_mode = "sample"`, which loads a slice from `beam.n_particle` and not from the numbers of the file ([](input-reference.md#param-beam-load-mode)).

### The progress

In a log the progress is a table with one row at the end of each element, and one row every two seconds inside a long element: the percent of the line, `s`, the element, the step within it, the power, the energy, the bunching and the time elapsed. Each value has an SI prefix of its own, so that one column holds the kilowatts of the start-up and the gigawatts of saturation with the same number of digits. The distance `s` is that of Bmad, the arc length along the reference orbit. In a chicane the arc exceeds the chord that the light takes ([](#sec-phasing)).

On a terminal the table is replaced by one line that is rewritten in place: a bar with the percent, `s`, the element, the power, the energy, the bunching and the time. `--progress table` prints the table on a terminal as well, `--progress bar` the line in a log, and `--progress none` neither.

The columns of power, energy and bunching are filled at every setting of the comb `run.comb_ds_save`. Where the statistics file has a row at every record, the values are those of the current record. With `run.comb_ds_save < 0` they are those of the last element end, which are repeated in the rows inside the next element.

### The result

The `result` part states the light at the exit, the position at which the tracking ended, and the report of the run on its own convergence.

The first rows are the peak power in the window at the last record, the energy of the pulse, which is the energy in the window with that of the light that has left it, the energy in the window, and the bunching. The bunching is the mean over the slices of the window at the last record, without a weight.

The following rows separate the power of the field at the split angle. The split angle is the angle that the source filter protects, Eq. [](#eq-filter-edge) of [](#sec-source-filter), or `run.source_filter_angle` where the input file sets it, and it is reported whether the filter is on or off. The power inside the angle is that which couples to the mode. The power outside it is the emission of beamlets that each occupy one point of the grid, which no physical beam produces ([](#sec-convergence)). The rows `outside / inside` state the ratio of the two at the record where the mode had its peak and at the last record. The record of the peak is the first whose power inside the angle is within $10^{-12}$ of the largest along the line. After the last undulator that power is the same at the end of every element, to rounding, and the record is then the end of the undulator ([](validation.md#val-mode-peak)). In the steady-state example, with the filter on, the power outside the angle is a few thousandths of the power at the exit and about a thousandth of the power at saturation, and the page of the example records both ([](generated/examples/steady_state.md)).

Three groups of rows are printed where they apply: the energy of each harmonic that the slippage carried out of the window, with the number of slices that left, the particles that migrated, with the charge that was dropped, under `run.migrate`, and the largest differences of the single-precision copy under `run.fp32_check`.

The `timing` part gives the wall-clock time of the walk by phase, each with its share. A phase of less than 0.5% of the walk is counted in the row `other`. The part then gives the time of the walk with its ratio to the estimate of the header, and the time of the run, with the time of the completion of the pulse file where that is 0.5% of the run or more. A part `threads at work` follows where a key, the environment or the trial of the program set the threads of the loops over the planes of the field ([](input-reference.md#param-global-loop-threads)).

The `output` part lists the files that the run wrote, each with its size, and a series of frames as one row. The wake file, the file of `wake.write_kernels` and the file of the times of the threads are not in the list ([](#ug-files)).

### The same numbers in the statistics file

The numbers of the boxes are in the statistics file, at full precision and with their units ([](reading-output.md)). The settings are in `params/`, each key with an attribute `origin`. The derived quantities, the sizes of the pulse file and of the frames, and the counts are in `setup/`. The result is in `run/`, whose attributes `files` and `file_bytes` list the output, with the positions and the powers of the split under `run/z_mode_peak`, `run/power_inside_angle_peak`, `run/power_outside_angle_peak`, `run/wide_angle_ratio` and `run/wide_angle_ratio_last`. The arrays over the records and the slices are `field/total/power_inside_angle` beside `field/total/power`, and the angle is `field/total/split_angle`. The times and the number of threads are in `timing/`.

Four kinds of printed number are not in the statistics file: the size of the reductions of the field and the memory resident on a device, of the `storage` part, the particles migrated and the charge dropped, which the migration file holds, and the differences of the single-precision copy, which the file `<out_root>.fp32.txt` holds.

`--verbose` adds to the printout the messages of the setup and of the lattice parser of Bmad, which state how each derived value was obtained, and the table of the time of every phase.

A few texts of the printout are read by checks, above all the texts of the refusals. [](developing.md#dev-refusals) lists them and states the rule for a change to one.

(ug-cache)=
## The cache directory

Three files are kept outside any run, since more than one run uses each of them. The files of one run are listed in [](#ug-files). The three are in one directory, `lucifer`, of the cache directory of the user. The cache directory is `XDG_CACHE_HOME` where that environment variable is set, and `.cache` of the home directory otherwise, on Linux and on macOS alike. By default the directory is therefore `~/.cache/lucifer`. Each file has a variable or a key that places it elsewhere.

| File in `~/.cache/lucifer` | Written by | Read by | Placed elsewhere by |
|---|---|---|---|
| `fft-wisdom-<FFTW version>-<system>-<processor>.txt` | `lucifer --fft-wisdom`, and nothing else | every run, once at its start, under `run.fft_plan = "wisdom"` | `run.fft_wisdom_file`, or the environment variable `LUCIFER_FFT_WISDOM_FILE` |
| `genesis-refs/` | the validation suite, `tests/run_fel_validation.sh` | the validation suite | the environment variable `LUCIFER_GENESIS_CACHE` |
| `device.lock` | the validation suite | the validation suite | the environment variable `LUCIFER_DEVICE_LOCK` |

`tests/scripts/check_cache_page.py` holds this table to the code: each file that a script or the program places in the directory has a row, and the file and the variable of each row are in the code.

### The wisdom file

The wisdom file holds the plans of the transverse transform that `lucifer --fft-wisdom` measured on the computer, in the text format of FFTW ([](input-reference.md#param-global-fft-wisdom-file)). Its name carries the version of FFTW and the system and the processor of the build, as in `fft-wisdom-fftw-3.3.11-Linux-x86_64.txt`, and the command prints the complete path when it has written the file. It is the one file of the directory that the program itself reads, and its size is a few kilobytes ([](validation.md#val-guide-kept)).

The file can be removed without harm to a later run. A run then takes the plan that FFTW estimates for each transform that the file served, and states so in a warning ([](#ug-output)), and the command writes the file again. The plans measured the second time are not necessarily those measured the first, and two plans of one transform differ in the last bit of every output. A user who requires old runs to repeat to the last bit therefore keeps the file, in the cache directory or under a path that `run.fft_wisdom_file` names, and does not remove it with the rest of a cache.

Of the three files, a program that is run by hand uses the wisdom file alone. Neither the validation suite nor `examples/run_examples.sh` reads a wisdom file unless `LUCIFER_FFT_WISDOM_FILE` names one, so that the recorded levels do not depend on a file of the computer that recorded them.

### The files of the validation suite

`genesis-refs/` holds the runs of Genesis4 with which the validation suite compares, one directory for each set. The name of a set is a key of the reference program, of its version and of its input files. A set is a few tenths of a gigabyte ([](validation.md#val-guide-kept)), and the sets of earlier versions and input files remain until they are removed. The directory can always be removed, and one run of the suite fills it again.

`device.lock` is an empty file that the two passes of the suite lock in turn, so that one device section runs at a time ([](validation.md#val-the-keystone-rule)).

## Files

| Path | Contents |
|---|---|
| `docs/fel-physics.md` | **The physics manual**: equations, conventions, Genesis4 provenance and validation pointers, one section per subsystem |
| `src/fel_beam_mod.f90` | Packed particle slices in Bmad coordinates plus per-particle weight, openPMD `.beam.h5` dump read/write through Bmad's own beam I/O, copy-only `coord_struct` conversion, weighted beam diagnostics with `N_eff` |
| `src/fel_track_mod.f90` | The FEL step: transverse push with natural focusing, RK4 ponderomotive advance, source deposition, FFT field solve; the rotating-record slippage machinery (`fel_slip_struct`, `fel_apply_slippage`, `fel_field_index`); plus the transcribed Genesis4 interlude model |
| `programs/lucifer.f90` | The program: walks a Bmad lattice, FEL steps inside undulator or wiggler elements tracked by an FEL method (parameters from the lattice attributes, described in the FEL element section), [seam](glossary.md#gl-seam) everywhere else, with the slippage schedule; loads the beam from a `beam_init` bunch and generates the seed field when no dumps are named |
| `examples/` | Self-contained single-command examples, one directory per feature, each with its own README and measured numbers. Its index says which example shows which feature |
| `tests/scripts/check_shot_noise.py` | Statistical check: `<\|b(h)\|^2> N_lambda` against the closed form of the [kick](glossary.md#gl-kick-noise) ([](shot-noise.md)) over many seeds and five electron counts a [beamlet](glossary.md#gl-beamlet), uniform and nonuniform weights, in keep mode, and on copies and deposit cells grouped by the [loader](glossary.md#gl-load), plus the stats file's mode split against a field dump |
| `tests/scripts/check_load.py` | Load-path checks: keep mode exact against the bunch, split-weight invariance, the in-cone startup power of a Gaussian bunch, the refusals of noise on unquiet loads |
| `tests/scripts/bunchfile.py` | Reads and writes the openPMD-beamphysics bunch files `beam.position_file` reads, for the checks that build a bunch outside the loader |
| `tests/scripts/check_sase_startup.py` | Cross-code check: SASE startup power, Lucifer's shot-noise load against Genesis4's, independent RNGs |
| `tests/scripts/check_migration.py` | Migration checks: charge conservation under heavy migration, exact phase continuity, [window](glossary.md#gl-window) residency, no-op bit identity, and migration under a full carrier turn of `z_offset` |
| `src/fel_import_mod.f90` | The [resampler](glossary.md#gl-resampler): a bunch_struct resampled into FEL slices, the sample mode from a file, plus the Genesis4-distribution-file writer. Also see the resampler in [`validation.md`](validation.md) |
| `tests/scripts/check_seam_wake.py` | Seam-wake checks: closed-form pseudomode, lord resolution on a split pipe, exact causality cross-checked against the transcribed wake model, the z_long kernel against a numpy convolution, split-weight invariance, thread determinism |
| `tests/scripts/check_import.py` | Resampler checks, exact: the current profile against Genesis4 on the same file, the generated moments, split-weight invariance, the openPMD round trip, the zero-charge refusal, thread determinism and the quiet-loaded current. Statistical: Twiss recovery, startup power and the imported current against the analytic Gaussian |
| `src/fel_collective_mod.f90` | Wakes and space charge, per [slice](glossary.md#gl-slice): the numerical resistive-wall impedance (Bane-Stupakov, a separable future Bmad port), geometric and roughness kernels, the causal convolution, the per-slice eloss application, and the short/long-range space-charge solvers behind a swappable interface |
| `tests/genesis4/collective/` | Genesis4 input files: the collective tiers, importing the shared time-dependent dumps |
| `tests/scripts/check_collective.py` | Collective checks: exact wake energy bookkeeping with sigma_energy invariance, stale-wake structure under migration, a stride that only drops, the charge representation under splitting, the long-range kernel at zero width, the short-range solve on a collapsed slice |
| `src/fel_unaveraged_mod.f90` | The unaveraged mode: full Newton-Lorentz quiver through the analytic undulator field with sin² end ramps, radiation kick + coupling-free source, energy ledger; fc and faw appear nowhere in it |
| `tests/scripts/check_unaveraged.py` | Unaveraged checks: energy ledger, ballistic/handoff, fc measured vs closed form (planar, helical, h=3), step-size convergence, measured gain-curve comparison, the mixed line, thread determinism, the time-dependent ledger and the single-precision [twin](glossary.md#gl-twin) |
| `tests/bmad/unavg_probe_*.bmad` | The paired coupling probes (12/20 periods, planar and helical) |
| `tests/run_fel_validation.sh` | The whole validation, one command |
| `tests/run_perf_benchmark.sh` | Performance head-to-head vs Genesis4, serial and at the machine's performance-core count. Also see the parallelism record in [`validation.md`](validation.md) |
| `tests/scripts/compare_fel.py` | Comparison: four steady-state tiers and six time-dependent tiers against Genesis4, plus the split-weight invariance check |
| `tests/scripts/plot_fel_compare.py` | Visual companion to `compare_fel.py`: overlays one tier's Bmad and Genesis4 curves (power, checked relative difference, per-slice exit power, bunching) from the diag file and the `.out.h5` |
| `tests/genesis4/time_dependent/Aramis-td-sase.in` | Genesis4 input file: pure SASE, the time-dependent window with the seed removed (`power = 0`), writing its own shared dumps |
| `tests/genesis4/steady_state/Aramis-ss.in`, `genesis4/Aramis.lat` | Genesis4 input file: Benchmark1-SASE steady state, modified as documented in the input file header |
| `tests/genesis4/steady_state/Aramis-1seg.in`, `genesis4/Aramis-1seg.lat` | Genesis4 input file: one undulator segment, importing the same dumps |
| `tests/genesis4/time_dependent/Aramis-td.in`, `Aramis-td-1seg.in` | Genesis4 input files: the time-dependent pair, 32 slices with shot noise |
| `tests/bmad/aramis.bmad`, `aramis_1seg.bmad` | The Bmad lattices: real wiggler elements, `b_max` encoding aw = 0.84853 exactly in Bmad's constants |
| `tests/genesis4/sweep/Aramis-td-s12.in`, `run_delz_sweep.sh` | The coarse-step measurement: one shared dump at `sample = 12`, Lucifer runs at several `ds_step` values (wrapper lattices overriding that attribute) |

## Architecture

The physics is in the manual: [](#sec-core), [](#sec-chart), [](#sec-field) and [](#sec-slippage).

Inside FEL elements (undulators tracked by an FEL method, described in the FEL element section), `fel_track_und_step` advances the coupled system in steps of the element's `ds_step`. That is Bmad's standard step attribute, on the lattice like every other parameter, and the bookkeeper's `num_steps = round(l/ds_step)` gives the step count. Within a step the order is: transverse half step, RK4 advance of (theta, gamma) with the field gathered once per step, transverse half step, then source deposition and the `exp(K2 dz)` field solve. Bmad tracking is never used inside, since `symp_lie_bmad` resolves the wiggle motion the period-averaged map assumes away.

Everywhere else (the seam) the packed slice converts to `coord_struct`s by plain copies, `track1_bunch` tracks them, and the field goes through `wavefront_drift`.

**Coordinates.** The packed arrays store Bmad's `(x, px/p0, y, py/p0, z, pz)` plus a per-particle weight ([macroparticle](glossary.md#gl-macroparticle) charge in Coulombs, mapping to `coord_struct%charge`). The ponderomotive phase is derived and not stored. Genesis4's per-particle theta splits into a common reference advance (one scalar per beam, `phi0`, advanced once per step) and the particle-specific lag carried by Bmad's z:

```
theta_j = phi0 - ks*tau_j,    tau_j = -z_j/beta_j = c*(t_j - t_ref)
```

This reference-offset formulation is the FP32-safe one, and it removes the wrap hazard outright: z does not wrap, so [slice migration](glossary.md#gl-migration) has no theta-wrap-plus-index update to get wrong. The longitudinal RK4 still runs in the (theta, gamma) chart as per-step working variables. theta <-> z is an affine map, under which RK4 is exactly invariant. The per-step gamma <-> pz round trip loses about 1 ulp of gamma per step. With Genesis4's constants transcribed, that loss puts tier1 at 2.8e-11 where the Genesis4-coordinate representation sat at 2.5e-12. The particles live in the packed arrays at all times except inside `track1_bunch`. `coord_struct` never enters the FEL step loop.

**Weights.** Every reduction is weighted: the source deposition scales per particle as `c*w_j/slice_spacing` (Genesis4's `current/N` for uniform weights), bunching is `|sum w e^(i theta)|/sum w`, and `N_eff = (sum w)^2/sum w^2` is a per-slice diagnostic. The Genesis4 dump format carries no weights, so imports are uniform and a Genesis4 comparison can only exercise the uniform case. The split-weight check below covers the rest.

**Units and constants.** The field is in V/m throughout (the `wavefront_struct` convention) and all constants are Bmad's (`m_electron`, `mu_0_vac*c_light`). In those units power is `sum|E|^2*dA/(2*Z0)` and the coupling is `fc*conj(E)/(sqrt(2)*m_electron)`. Genesis4's impedance constant is truncated, 376.73 against the exact 376.7303..., so the two codes differ by 8.3e-7 relative before any physics runs. That difference is the floor of every Genesis4 comparison, and the checks are sized to it rather than to round-off.

**Time dependence and slippage.** A multi-slice starting dump makes a time-dependent run, a single-slice dump the steady state. There is no separate switch. Beam slice `is` couples to field slice `1 + mod(is-1+first, nslice)`. The field record is a circular buffer over the [wavefront](glossary.md#gl-wavefront)'s slice index, rotated by slippage rather than moved. Slippage accumulates at `dz*(1+aw^2)/(2*gamma0^2*lambda)` wavelengths per undulator step and rotates the record one slice whenever the accumulation exceeds `0.8*sample`. The slice rotating out at the head of the time window is discarded and re-enters zeroed at the tail. Drifts autophase `floor(Lz/(2*gamma0^2*lambda)) + 1` wavelengths onto the last interlude element before each undulator. The end of the lattice takes the same `+1`, even with no trailing drift at all. Genesis4 does this, and a schedule without it loses one final rotation against Genesis4, a difference of 0.84 in the final field ([](genesis4.md)). Everything reading the record in time order (the per-slice diagnostics, the final field dump) unrotates through `fel_field_index`. Beam slices never rotate.

## Program structure

Lucifer is laid out the way Tao is laid out. The input structs are in `fel_struct`, with defaults in the declarations. The input reader is quarantined in `fel_input_mod` and reads through the schema in `fel_schema_mod`, one table of every key with its type, default, bounds and the component it fills: `[run]`, `[window]`, `[beam]` with `[beam.resample]`, `[field]`, `[wake]`, `[space_charge]` and `[bmad]`, and the lattice at the top. The work is in library modules (`fel_setup_mod` / `fel_init_mod` / `fel_track_line_mod` / `fel_io_mod`) over one explicit `fel_run_struct`. Nothing in the library stops. Errors return and the program `lucifer` decides, and `track_fel_line` is re-entrant: twice in one process is bit-identical to two processes, and `tests/lucifer_smoke_test.f90` drives the library with no input file anywhere. A key the schema does not name is refused with the keys of its table, and a key in the wrong table with the table it belongs in. `run.comb_ds_save` is the stats [comb](glossary.md#gl-comb), with Bmad's `ds_save` semantics and one deliberate difference. An element end is always a record, whatever the comb, which is what lets the file carry one record axis and a mask instead of a second axis. The default, 0, is a row at every record. `run.track_start`/`track_end` bound the [walk](glossary.md#gl-walk) over a schedule always built on the full lattice, so windowed runs compose exactly. `run.continuation = true` declares that `beam.file` and `field.file` are the two frames of one [checkpoint](glossary.md#gl-checkpoint) and the run continues from it, `track_start` opening at the element after the one the checkpoint completed. Off, the same files initialize a fresh run from their standard records ([reading-output](reading-output.md)). `stats.h5` carries `meta/` provenance (the resolved input echo, which lattice, a timestamp and the Bmad version) as datasets. `run.record_environment` adds the user name and working directory for a lab notebook, off by default because a stats file travels.
