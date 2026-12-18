---
title: "Lucifer: a Bmad-based program for simulating free-electron lasers"
short_title: Introduction
tags: [reference]
---

Lucifer (*lux ferre*, light-bringer) is a Bmad-based program for the time-dependent, three-dimensional simulation of free-electron lasers. Its averaged FEL physics began as a transcription of Genesis 1.3 Version 4 (Genesis4) and is validated against Genesis4 from bitwise-identical starting states. The lattice, the beam and the transport outside the FEL step are Bmad's. The unaveraged method, the spectral field propagator, the [device](glossary.md#gl-device) step and the numerics derived from the beam are Lucifer's own.

An [FEL segment](glossary.md#gl-fel-segment) is a Bmad undulator element carrying a Bmad attribute, so a Lucifer lattice is a Bmad lattice. Quadrupoles, chicanes, phase shifters, wakes and apertures are Bmad's own. The FEL parameters are lattice attributes and not a parallel namelist, and every non-FEL element tracks each [slice](glossary.md#gl-slice)'s bunch through Bmad's `track1_bunch`. A run is one input file naming a lattice.

## Features

Lucifer has:

- **The FEL element.** An FEL segment is a Bmad undulator, so its parameters are lattice attributes and one lattice serves tracking, optics and layout.
- **Two FEL methods**, averaged and unaveraged, set per element through Bmad's `fel_method` attribute and mixing freely in one line. The [next section](#intro-two-methods) says what each is for.
- **Per-particle weights** throughout: physical [shot noise](glossary.md#gl-shot-noise), collective effects and diagnostics are all weight-correct.
- **Time dependence** with an exact integer slippage shift, and [slice migration](glossary.md#gl-migration) when a particle's ponderomotive phase leaves its slice.
- **Collective effects**: resistive-wall, geometric and roughness wakes, short-range and long-range space charge, and Bmad element wakes applied across the whole time [window](glossary.md#gl-window).
- **Two polarizations** and harmonic [field sets](glossary.md#gl-field-set), with tilt honored on planar and helical undulators.
- **Undulator tapering**, as a line whose segments are different elements rather than a per-segment input.
- **Phasing between segments**, following the real geometry in absolute time tracking and autophased in the default relative mode.
- **Spontaneous emission** turned on by Bmad's own `radiation_damping` and `radiation_fluctuations` switches.
- **Shared-memory parallelism** over slices, bit-identical at any thread count.
- **A GPU backend** on Apple Silicon (`run.device = "metal"`), for the averaged and the unaveraged method. The beam and the field stay resident on the device through each FEL element, with harmonic field sets, both polarizations, slice migration, the chamber wake in the averaged method and the [spectral propagator](glossary.md#gl-propagator). On a 256-point grid the device is 4.7 to 7.2 times as fast as twelve CPU threads, and on a single slice of 1024 particles on a 64-point grid it is slower than the CPU ([](performance.md#perf-device)). The device is checked per step against the FP64 path ([](validation.md#val-device)). A configuration its kernels do not cover is refused, and none runs quietly on the CPU instead.
- **openPMD** particle and field dumps in both directions, and a self-describing [statistics file](glossary.md#gl-statistics-file) described by [](BMAD-STATS-SPEC.md).
- **One load path**: a `beam_init` bunch, generated or read from openPMD, sliced by sampling, kept particle by particle or loaded as one particle for every electron, quietened if asked, with the physical noise imposed on whatever [load](glossary.md#gl-load) there is.
- **A coherent source model**, Tanaka's retrieval, for transversely coherent beams.

(intro-two-methods)=
## The two FEL methods

The method is Bmad's own `fel_method` attribute, set on the element as any attribute is.

| `fel_method` | what it is for |
|---|---|
| `averaged` | The wiggle-averaged (KMR) model on Bmad's own `bmad_standard` kernel maps. The production method. |
| `unaveraged` | Direct integration through the analytic undulator field, with no period averaging and no resonance approximation. Its cost per step buys the full quiver dynamics, the energy accounting the beam actually pays, polarization-agnostic coupling and arbitrary harmonic content. It is also an independent check on the averaged method, since the two share no approximation. |

The averaged method's transverse maps have a third option behind them, the transcribed Genesis4 maps, which the comparison [tiers](glossary.md#gl-tier) select through [](input-reference.md)'s `run.transport_model`. It is validation-internal and no production run sets it.

## Where to start

| If you want to | Read |
|---|---|
| install it | [](install.md) |
| run it for the first time | [The quickstart notebook](notebooks/quickstart.ipynb) |
| describe a run and run it, task by task | [](user-guide.md) |
| know what an input key does | [](input-reference.md) |
| know the options of the command and the files a run writes | [](command-line.md) |
| read a printout or a log | [](printout.md) |
| read an output file you were handed | [](reading-output.md) |
| know what a slice, a record, a frame or a [slab](glossary.md#gl-slab) is | [](glossary.md) |
| know the physics and the conventions | [](fel-physics.md) |
| know what is checked and at what [level](glossary.md#gl-level) | [](validation.md) |
| know where a run spends its time | [](performance.md) |
| know how a bunch becomes the particles of a run: the three load modes, the [quiet start](glossary.md#gl-quiet-start), the imposed noise and the [resampler](glossary.md#gl-resampler) | [](particle-load.md) |
| know what moving a particle between slices does to each load, and what was measured | [](migration.md) |
| know what noise the load imposes when a [beamlet](glossary.md#gl-beamlet) holds few electrons | [](shot-noise.md) |
| track every electron of a bunch as a particle of its own | [](electrons-mode.md) |
| see the radiation of one undulator beside the formulas of undulator radiation | [](undulator-spectrum.md) |
| choose the grid, the window and the particle count for a SASE run | [](#ug-convergence), with the explanation in [](#sec-convergence) and the measurements in [](startup-noise.md) |
| run something and see a figure | [](generated/examples/examples.md) |
| write or read the statistics format | [](BMAD-STATS-SPEC.md) |
| change the program: the structure of the source, the version of a build and the merging of a change | [](developing.md) |
| see what changed | [](changelog.md) |
| find a paper this code implements | [](references.md) |

Runnable cases live in `examples/`, each a directory of real input files with its own README and the numbers measured on it. Every one of them has a page here, with its figure and its input files. [](generated/examples/examples.md) carries the table of which example shows which feature.

## Known missing features

Lucifer does not have:

- Simultaneous harmonic fields in the unaveraged mode.
- Elliptical polarization beyond the tilt-honored planar and helical limits.
- One-to-one particle tracking, and the particle sorting it implies.
- Migration of a beamlet as a whole. `run.migrate` moves each [macroparticle](glossary.md#gl-macroparticle) singly, which separates the members of a beamlet ([](#mig-beamlets)).
- Undulator field errors.
- On the GPU: space charge, spontaneous radiation, the coherent source and Bmad element wakes on an FEL element, each refused. A CUDA backend, which the device interface is shaped for.
- MPI. The shared-memory design is a design decision rather than a gap, and a case for adding MPI would rest on a measurement.

Validation runs on eleven comparison tiers and the [check sections](glossary.md#gl-validation-suite) that [](validation.md) lists, on both debug and production builds, before every commit. Seven of the eleven tiers are transcription checks that agree with Genesis4 at the floor set by its truncated impedance constants. Three are measured model differences rather than defects, and one shows nonuniform weights invisible against the uniform run. The levels, the attributions and the tier table are in [](validation.md).
