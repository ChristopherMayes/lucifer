---
tags: [how-to]
---

(building)=
# Install Lucifer

Lucifer is built from its source against a Bmad that is already installed. The `bmad` package of conda-forge supplies the Bmad, and the file `environment.yml` of the repository names it with the compilers and cmake. On a laptop the build takes less than a minute ([](#val-guide-kept)).

1. Obtain the source.

   ```
   git clone https://github.com/ChristopherMayes/lucifer.git
   cd lucifer
   ```

2. Create the environment, once, and activate it.

   ```
   conda env create -n lucifer-build -f environment.yml
   conda activate lucifer-build
   ```

3. Configure and build.

   ```
   cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DLUCIFER_BMAD_ROOT=$CONDA_PREFIX
   cmake --build build-release --parallel
   ```

4. Confirm the program, which is `build-release/bin/lucifer`.

   ```
   build-release/bin/lucifer --version
   ```

   The command prints the version of Lucifer, the release of the Bmad and the [device](glossary.md#gl-device) backend of the build.

5. Measure the plans of the transverse transform, once, and again after an update of FFTW.

   ```
   build-release/bin/lucifer --fft-wisdom
   ```

   The command takes of the order of a minute ([](#val-guide-kept)) and writes the plans to a file of the cache directory, from which every later run takes them ([](#ug-cache)). On a Mac with Apple silicon the step is not required for a grid whose number of points is a power of two, since the source contains those plans. A run that finds no plan for its grid prints a warning and uses the plan that FFTW estimates, with which a transform of 256 points on a side is slower by a factor of two to three ([](performance.md#perf-the-transform-length)).

The examples and the other pages write the program as `lucifer`. Either the directory `build-release/bin` is added to `PATH`, or the program is installed under a prefix with `cmake --install build-release --prefix <dir>`, which places it in `<dir>/bin`.

The first run is the subject of the [quickstart notebook](notebooks/quickstart.ipynb).

## Where the configure step fails

- The configure step is refused without `LUCIFER_BMAD_ROOT`, and with a Bmad older than the release that the file `BMAD_RELEASE` names ([](#ug-bmad-release)).
- Where another gfortran precedes that of the environment on `PATH`, the compiler of the environment is named before the configure line with `FC=$CONDA_PREFIX/bin/gfortran`.
- Where CMake finds an HDF5 other than that of the environment, `-DHDF5_ROOT=$CONDA_PREFIX` on the configure line restricts the search.

## On a Cray system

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

## Other builds

A Debug build, a static library, a build against a Bmad distribution that is itself built from a checkout, and the environment of the [validation suite](glossary.md#gl-validation-suite) are described for a reader who changes the program, in [](#dev-build).
