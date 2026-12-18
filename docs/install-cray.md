---
tags: [how-to]
---

(ug-cray)=
# Install Lucifer on a Cray system

This page gives the configure line of [](install.md) for a Cray system, on which the compilers must be named. The other steps of that page are unchanged.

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
