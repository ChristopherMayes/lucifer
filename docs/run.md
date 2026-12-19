---
tags: [how-to]
---

(ug-running)=
# Run Lucifer

A run is described by one input file, a TOML file that names the lattice, and the program is given that file as its argument:

```
lucifer lucifer.toml
```

`lucifer` is the program of the build, `build-release/bin/lucifer` ([](#building)). The file may have any name, and the program reads no input file that it is not given. The run prints a header, its progress and a closing block ([](#ug-output)), and it writes its files under the name that `run.out_root` gives ([](#ug-files)). A reader who has not yet run the program begins with the [quickstart notebook](notebooks/quickstart.ipynb), which loads an input file, runs it and shows its output step by step. This page gives the steps of seven further tasks.

## Run an example

Each example is a directory that holds an input file, a lattice and a README, and it needs no other file. The examples are the directory `examples` of the repository. For a reader without a clone, {download}`lucifer-examples.zip <downloads/lucifer-examples.zip>` holds them as the directory `lucifer-examples`, and [the page of each example](generated/examples/examples.md) offers its own files. An example is run in its own directory:

```
cd lucifer-examples/steady_state && lucifer lucifer.toml
```

One example has a script of its own, since it also runs Genesis4, which must be installed. It is the comparison of three computations of one saturated line:

```
cd examples/saturation_demo && ./run.sh
```

`examples/run_examples.sh` runs every example in turn.

## Change a key without editing the input file

A key of the input file is set on the command line, after the input file, as `table.key=value`:

```
lucifer lucifer.toml beam.n_particle=4096 run.out_root=s7
```

The value is checked as it is in the input file, and the header marks the row of the key with `~` ([](#ug-override)). A scan over one key is a loop of the shell over one input file:

```
for n in 1024 2048 4096; do
    lucifer lucifer.toml beam.n_particle=$n run.out_root=n$n
done
```

## Set the number of threads

The program is parallel over the [slices](glossary.md#gl-slice) by OpenMP, and the environment variable `OMP_NUM_THREADS` sets the number of threads:

```
OMP_NUM_THREADS=8 lucifer lucifer.toml
```

Where the variable is not set, the OpenMP runtime chooses the number, which is ordinarily that of the cores of the computer. The result of a run does not depend on the number of threads, bit for bit, which the [validation suite](glossary.md#gl-validation-suite) verifies ([](validation.md#val-parallelism-openmp-over-slices)). The `work` part of the header states the number of threads, and the scaling of the run time with it is recorded in [](performance.md#perf-thread-scaling).

(spectral-when)=
## Reduce the run time of a long window

In a run of many [slices](glossary.md#gl-slice) the transforms of the field are a large part of the run time. The [spectral propagator](glossary.md#gl-propagator) permits a field that is sampled along the [window](glossary.md#gl-window) more coarsely than the beam, so that those transforms are taken over fewer planes ([](#spectral-coarse)). It is selected by one key:

```
lucifer lucifer.toml field.propagator=spectral
```

With `field.n_wavelength` left unset, the program derives the spacing of the planes as a tenth of the cooperation length, in whole slices. The `field` part of the header then shows `field.n_wavelength` with the mark `*`, and the `window` part shows the row `field planes` where a plane spans more than one slice ([](#ug-output)). `run.load_only = true` shows both, and the estimate of the run time, before any tracking ([](#ug-load-only)).

Three considerations decide the choice.

1. The ratio of the cooperation length to the slice, which the `derived` part of the header states. The derived plane spans more than one slice only where that ratio is at least 15. Below it the field keeps one plane for each slice, and the propagator then adds its passes along the window to every step and removes no transform ([](#spectral-operations)). A window whose slice the program derived is in that case, since the derived slice is a quarter of the cooperation length.
2. The length of the window. In the measurement of a window of 1280 slices the derived sampling changed the pulse energy by about one percent and shortened the [walk](glossary.md#gl-walk) by a factor of about three ([](#spectral-sweep)). A window of a few cooperation lengths contains too few spikes for such a comparison, and the propagator adds 16 planes to the transforms of any window.
3. The bandwidth of a seed. The slice propagator diffracts every frequency of the field at one wavenumber, which is in error at first order in the relative bandwidth for a pulse in vacuum ([](#spectral-vacuum)). In the measurements of a chirped seed with gain that error did not reach the output at any bandwidth ([](#spectral-seeded)), so that this consideration is the least of the three.

The configurations that the propagator refuses are listed in [](#spectral-limits). The slice propagator remains the default.

(ug-load-only)=
## Examine a run before it is made

With `run.load_only = true` the run stops after the header:

```
lucifer lucifer.toml run.load_only=true
```

The header states every setting, every quantity derived from the settings, the storage that the run would write and an estimate of its time, and each warning of a ratio outside the range of the defaults ([](#ug-output)). The run writes the initial beam and field and a [statistics file](glossary.md#gl-statistics-file) that holds the settings and the derived quantities and no record ([the input reference](input-reference.md#param-global-load-only)).

(ug-part)=
## Track a part of the line, or continue a run

`run.track_start` and `run.track_end` limit the tracking to a part of the lattice, each by a locator of an element in the syntax of Bmad ([the input reference](input-reference.md#param-global-track-start)). A run of the first part of a line followed by a run of the second, which starts from the final files of the first, repeats the run of the whole line to rounding ([](validation.md#val-the-programs-own-identities)).

With `run.continuation = true` the files named in `beam.file` and `field.file` are read as the two files of one [checkpoint](glossary.md#gl-checkpoint), and the run continues from it. `run.track_start` then names the element after the one that the checkpoint completed. With the key off, the same files begin a new run ([the input reference](input-reference.md#param-global-continuation), [](reading-output.md)).

(ug-python)=
## Run from Python

The package in the directory `python` holds the input file as a typed object of Python, a function that runs the program, and the readers of the files of a run. [](python.md) describes it, and every example on that page is a part of a test.
