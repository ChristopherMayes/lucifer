# Lucifer

Lucifer (*lux ferre*, light-bringer) is a Bmad-based program for the time-dependent, three-dimensional simulation of free-electron lasers. Its averaged FEL physics began as a transcription of Genesis 1.3 Version 4 (Genesis4) and is validated against Genesis4 over its `benchmark/Benchmark1-SASE` configuration from bitwise-identical starting states. The lattice, the beam and the transport outside the FEL step are Bmad's. The unaveraged method, the spectral field propagator, the [device](docs/glossary.md#gl-device) step and the numerics derived from the beam are Lucifer's own. The documentation is published at <https://christophermayes.github.io/lucifer/>.

[FEL segments](docs/glossary.md#gl-fel-segment) are Bmad undulator elements tracked by a Bmad FEL method, so a Lucifer lattice is a Bmad lattice: quadrupoles, chicanes, phase shifters, wakes and apertures are Bmad's, and the FEL parameters are read from lattice attributes rather than a parallel namelist. Every other element tracks each [slice](docs/glossary.md#gl-slice)'s bunch with Bmad's own `track1_bunch`.

Releases are tags of the form `v<version>` on GitHub, the first `v0.1.0`. The program prints the version it was built from, `lucifer --version`, and records it in every [statistics file](docs/glossary.md#gl-statistics-file). Lucifer is under development, and its inputs, outputs and interfaces may change between releases.

## Layout

| directory | what it holds |
|---|---|
| [`src/`](src) | The library: the FEL modules, the [wavefront](docs/glossary.md#gl-wavefront) propagator and, under `src/device/`, the Metal backend and its stub |
| [`programs/`](programs) | The main programs: `lucifer`, the smoke test, the advance benchmark and the wavefront drift test |
| [`docs/`](docs) | The documentation, a MyST site that also reads as Markdown |
| [`examples/`](examples) | Runnable cases, each a directory of real input files with its own README |
| [`tests/`](tests) | The [keystone](docs/glossary.md#gl-keystone) suite, the [validation suite](docs/glossary.md#gl-validation-suite), its check scripts and, under `tests/wavefront/`, the wavefront validation |
| [`util/`](util) | The build script, the release check and the locations rule the scripts share |
| [`cmake/`](cmake) | `FindBmad.cmake`, which finds the Bmad tree to build against |

`BMAD_RELEASE` names the Bmad release Lucifer needs, a minimum.

## Building

Lucifer is a Bmad user program and builds with its own CMake against an installed Bmad, named by `LUCIFER_BMAD_ROOT`. The first route is conda-forge's `bmad` package, which `environment.yml` at the root names with the compilers and cmake:

```
conda env create -n lucifer-build -f environment.yml
conda activate lucifer-build
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DLUCIFER_BMAD_ROOT=$CONDA_PREFIX
cmake --build build-release --parallel
```

The binaries land in `build-release/bin`. `LUCIFER_BMAD_ROOT` can as well name a distribution build's `production/` or `debug/` root, and `util/conda_compile` builds that distribution from a checkout `BMAD_DIR` names and then Lucifer against it, the route the [recorded digits](docs/glossary.md#gl-level) come from. The Bmad is a release at or after the one in [`BMAD_RELEASE`](BMAD_RELEASE), and the configure refuses an older one. The steps are in [`docs/install.md`](docs/install.md), and the build in detail is in [`docs/developing.md`](docs/developing.md#dev-build).

## Documentation

| document | what it answers |
|---|---|
| [`docs/install.md`](docs/install.md) | How do I install it? |
| [`docs/user-guide.md`](docs/user-guide.md) | How do I describe a run and run it? The guides, task by task |
| [`docs/command-line.md`](docs/command-line.md) | What are the options of the command, and which files does a run write? |
| [`docs/input-reference.md`](docs/input-reference.md) | What does this input key do, and what refuses it? |
| [`docs/reading-output.md`](docs/reading-output.md) | I have an output file. What is in it and how do I read it? |
| [`docs/validation.md`](docs/validation.md) | What is checked, how, and at what measured level? |
| [`docs/performance.md`](docs/performance.md) | Where does a run spend its time, on what machine? |
| [`docs/fel-physics.md`](docs/fel-physics.md) | What does it compute, and why is that right? |
| [`docs/BMAD-STATS-SPEC.md`](docs/BMAD-STATS-SPEC.md) | The statistics file format, normatively, with [`docs/BMAD-STATS-EXT-FEL.md`](docs/BMAD-STATS-EXT-FEL.md) |
| [`docs/shot-noise.md`](docs/shot-noise.md) | What the shot-noise [load](docs/glossary.md#gl-load) imposes on a [beamlet](docs/glossary.md#gl-beamlet) of N electrons, derived in closed form |
| [`docs/startup-noise.md`](docs/startup-noise.md) | How much of an unseeded run's power is the FEL, measured on four machines |
| [`docs/developing.md`](docs/developing.md) | How is the source laid out, and how is a change merged? |
| [`docs/changelog.md`](docs/changelog.md) | What changed, newest first |

The documents render as one site. With `mystmd` available, `myst build --html` in `docs/` produces it and `myst start` serves it locally.

## The two FEL methods

The FEL method is Bmad's own `fel_method` attribute, set on the element as any attribute is, and averaged and unaveraged elements mix freely in one line.

| `fel_method` | what it is for |
|---|---|
| `averaged` | The wiggle-averaged (KMR) model on Bmad's own kernel maps: the production workhorse. |
| `unaveraged` | Direct integration through the analytic undulator field, with no averaging and no resonance approximation. A production method whose ~30x cost buys full quiver dynamics, energy accounting the beam actually pays, polarization-agnostic coupling, and arbitrary harmonic content. Also an independent check on the averaged path, since the two share no approximation. |

The averaged method's transverse maps have one more option behind them, the transcribed Genesis4 maps, selected for a whole run by `run.transport_model`. It is validation-internal and no production run sets it.

## Running

A run is one input file naming a lattice:

```
lucifer lucifer.toml
```

`lucifer.toml` is the name the examples use by convention. It is an argument rather than a default, and any name works.

A first run is the subject of the quickstart notebook, [`docs/notebooks/quickstart.ipynb`](docs/notebooks/quickstart.ipynb), which loads an input file, runs it and shows its output step by step. The examples are for a reader who has a task. Each is a directory of real inputs with its own README, which states the task and the choices in its input file, and the numbers measured on it:

```
cd examples/steady_state && ../../build-release/bin/lucifer lucifer.toml
```

See [`docs/fel-segment.md`](docs/fel-segment.md) for the lattice attributes of an undulator, [`docs/command-line.md`](docs/command-line.md) for what each output file is, and [`docs/input-reference.md`](docs/input-reference.md) for the input file's tables.

## Where it stands

Validated against Genesis4 on eleven [tiers](docs/glossary.md#gl-tier) plus the [check sections](docs/glossary.md#gl-validation-suite) that [`docs/validation.md`](docs/validation.md) lists, on both debug and production builds, before every commit. A moved digit is treated as a bug rather than a new baseline.

The keystone is the run every commit passes before it is merged: five jobs at their tolerances, then the generated pages regenerated and required to equal the committed ones. The validation suite, `tests/run_fel_validation.sh`, compares against Genesis4 and runs the check sections, and the Linux CI job runs it on the debug and the release build at its tolerances. Neither judges a wall clock. Performance is measured separately, on an idle machine, in [`docs/performance.md`](docs/performance.md). The table of every test, what it compares against, which build it uses and where it runs opens [`docs/validation.md`](docs/validation.md).

Nine of the eleven tiers are transcription checks and agree with Genesis4 at the floor set by its truncated impedance constants. The other two are measured model differences, not defects: the Bmad [seam](docs/glossary.md#gl-seam)'s [interlude](docs/glossary.md#gl-interlude) transport, and the unaveraged mode against Genesis4's averaged one. Every level, every attribution and the full tier table live in [`docs/validation.md`](docs/validation.md), which is their one home, so the numbers here are a click away rather than a copy that can drift.

What the program does, and what it does not do yet, are the two lists in [`docs/index.md`](docs/index.md). They are kept in one place because the examples are checked against them: every declared feature names the example that shows it, and the validation suite refuses a feature that has lost its example.

## License

Copyright 2026 the Lucifer authors.

Lucifer is licensed under the GNU General Public License version 3 only (SPDX: `GPL-3.0-only`). The license text is in [`LICENSE`](LICENSE).

The routines transcribed from Genesis 1.3 Version 4 are derivative works of it, modified from 2026-07-31 on, and are distributed under the same license. Genesis 1.3 Version 4 carries the notice

```
Copyright 2010, 2011 Paul Scherrer Institut. All rights reserved.
```

and is licensed under the GNU General Public License version 3. Every transcribed routine cites the Genesis4 file and lines it came from, and those citations are kept.
