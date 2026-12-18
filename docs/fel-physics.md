---
title: "Lucifer, the Bmad FEL Tracker: Physics Manual"
short_title: Physics manual
tags: [explanation]
---

(sec-intro)=
## Introduction

This manual describes the physics that Lucifer integrates and the numerical methods by which it does so. It is an explanation. Each statement follows from the method, from the source of Lucifer or of Genesis 1.3 Version 4 (Genesis4), or from the published literature, and a measured number is stated here only in a worked example. The measurements that support the page are recorded in [](validation.md), [](performance.md) and [](startup-noise.md), and the text states their conclusions in words. Each section ends with a link to the record of its subject, in which the [validation suite](glossary.md#gl-validation-suite) compares the statements of the section with Genesis4, with closed forms or with independent implementations, and in which the measured [levels](glossary.md#gl-level) are stated. The comments of the source cite the sections of this manual by their labels.

The averaged model was transcribed from Genesis4, which the GNU General Public License permits. It was validated at the level of the transcription and was then expressed in the units and the conventions of Bmad. A section whose routines were transcribed ends with a collapsed block, Genesis4 source, which names each routine and its original, links the original at release 4.6.16 and states what differs. [The entry of Genesis4 in the references](references.md#ref-genesis4) lists what was transcribed and what was not.

The following symbols have one meaning throughout. The rest energy of the electron, $m_e c^2$, is `m_electron` of Bmad, in eV. The speed of light $c$ is `c_light`, the impedance of free space is $Z_0 = \mu_0 c$ (`mu_0_vac*c_light`), the elementary charge $e$ is `e_charge`, and the permittivity of free space $\varepsilon_0$ is `eps_0_vac`. Genesis4 holds constants of its own, which are truncated to fewer digits: its $Z_0$ is 376.73 $\Omega$, where the value of Bmad is 376.7303 $\Omega$. The relative difference, $8.3\times10^{-7}$, is the limit of the agreement of the comparisons with Genesis4 ([](#sec-numerics)).

(sec-outline)=
## A run in outline

A run follows a bunch of electrons and the radiation that it emits along a line of undulators. [](#fig-fp-walk) shows the [walk](glossary.md#gl-walk) of such a line, whose parts the sections below describe.

:::{figure} figures/walk-of-a-line.svg
:label: fig-fp-walk
:width: 95%
:alt: A line of elements under an arrow that leads from the start of the tracking to its end. Two boxes are FEL segments, the first labeled with the averaged method and divided into eight steps, the second labeled with the unaveraged method and divided into forty substeps. After each segment a stretch of the line with one small box is labeled interlude. Under the segments the text says that the beam and the field are advanced together, and under the interludes that the beam is tracked by Bmad and the field is propagated in free space. A row of triangles above the line marks the records.
The walk of a line. A run advances the beam and the field from `run.track_start` to `run.track_end`, element by element. In an [FEL segment](glossary.md#gl-fel-segment) the beam and the field are advanced together, in integration steps under the averaged model ([](averaged-model.md)) and in [substeps](glossary.md#gl-substep) under the unaveraged model ([](unaveraged-mode.md)). In an [interlude](glossary.md#gl-interlude) the beam is tracked by Bmad and the field is propagated in free space ([](between-segments.md)). The triangles are the positions of the [comb](glossary.md#gl-comb), at which a row of the [statistics file](glossary.md#gl-statistics-file) is written and of which the end of each element is one ([](diagnostics.md)). The numbers of elements, of steps and of records drawn are for the picture, and `docs/figures/fel_physics_figures.py` draws it.
:::

In an undulator the radiation changes the energy of each electron according to the phase of the electron in the wave. The dispersion of the undulator converts this modulation of the energy into a modulation of the density at the wavelength of the radiation, which is the bunching, and the bunched beam radiates coherently. The power therefore grows exponentially with the distance, over the gain length $L_{1D}$ of the one-dimensional theory ([](#sec-element)), until the electrons are trapped in the wave, where the growth saturates. The radiation advances relative to the electrons by one wavelength in each period of the undulator. The field at a position in the bunch was therefore emitted by the electrons behind that position, and the radiation of a bunch that starts from noise is coherent over a few cooperation lengths $\ell_c$ ([](#sec-window)).

The three figures that follow show these processes in a solution of the one-dimensional equations of the FEL for a bunch that starts from noise: [](#fig-fp-growth) the energy of the pulse and the bunching along the line, [](#fig-fp-pulse) the power along the [window](glossary.md#gl-window) at three positions, and [](#fig-fp-phase) the electrons of one [slice](glossary.md#gl-slice) at the same positions. The script that draws the figures integrates the equations, in the variables scaled by the Pierce parameter $\rho$. The solution is an illustration and *not* a run of Lucifer. It has no transverse dimension, and its line, its bunch and the amplitude of its noise are set for the picture.

:::{figure} figures/fel-growth.svg
:label: fig-fp-growth
:width: 85%
:alt: Two panels over the distance along a line of four undulators, which are shaded, from zero to 28 gain lengths, both on logarithmic scales. In the upper panel the energy of the pulse rises along a straight line through the first three undulators, over six orders of magnitude, is constant in each break, and levels off in the fourth undulator. In the lower panel the bunching rises from 0.002 to about 0.6 and levels off at the same place. Three dashed lines mark the positions a, b and c at 6.2, 19.4 and 24.9 gain lengths.
The energy $U$ of the pulse and the bunching, as the mean of $|b|$ over the bunch, along a line of four undulators, which are shaded, in a solution of the one-dimensional equations for a bunch that starts from noise. Both grow exponentially in the undulators, the energy by a factor $e$ in about 1.1 gain lengths $L_{1D}$, and the energy is constant in the breaks. The growth ends in the fourth undulator, where the bunching has reached 0.6. The dashed lines mark the positions a, b and c of [](#fig-fp-pulse) and [](#fig-fp-phase). The energy is in units of $\rho P_b\,\ell_c/c$, where $P_b$ is the peak power of the beam. `docs/figures/fel_physics_figures.py` integrates the equations and draws the figure.
:::

:::{figure} figures/fel-pulse.svg
:label: fig-fp-pulse
:width: 85%
:alt: Three panels of the power against the position in the window, from the tail at zero to 48 cooperation lengths, with the current of the bunch as a shaded flat profile from 3 to 30 cooperation lengths. In panel a the power is an irregular profile of many narrow peaks, of the order of two parts in a hundred thousand. In panel b it consists of four smooth peaks of up to 0.6. In panel c the peaks reach 4, and one peak stands ahead of the head of the bunch.
The power along the window at the positions a, b and c of [](#fig-fp-growth), in units of $\rho P_b$, with the current of the bunch as the shaded profile on the scale of each panel. The bunch occupies the lower part of the window, and the part ahead of it receives the radiation that the slippage carries beyond the head of the bunch. At a the power has the irregular profile of the noise from which it started. At b and c it consists of spikes a few cooperation lengths $\ell_c$ wide, and at c one spike has left the bunch at its head. `docs/figures/fel_physics_figures.py` draws the figure from the solution of [](#fig-fp-growth).
:::

:::{figure} figures/fel-phase-space.svg
:label: fig-fp-phase
:width: 95%
:alt: Three panels of the electrons of one slice as points in the plane of the phase, from zero to two pi, and the energy deviation in units of rho, each with the two curves of a separatrix. In panel a the points lie on a sinusoid of amplitude 0.004, far inside a separatrix of half height 0.1. In panel b they lie on a steepened curve of amplitude 0.8 inside a separatrix of half height 1.5. In panel c most of the points are gathered below the separatrix, at an energy deviation near minus 4, and the others are spread along a spiral.
The electrons of one slice in the plane of the phase $\theta$ and the energy at the positions a, b and c of [](#fig-fp-growth). The curves are the separatrix of the motion in the field of the slice at each position. At a the field has modulated the energy by less than a hundredth of $\rho\gamma_0$. At b the modulation is of the order of $\rho\gamma_0$, and the electrons gather in phase. At c the electrons have rotated in the wave, and their mean energy is lower by $3\rho\gamma_0$, which the field has gained. The slice is that of the largest power within the bunch at c. `docs/figures/fel_physics_figures.py` draws the figure from the solution of [](#fig-fp-growth).
:::

As a worked example, [](#fig-fp-lcls) shows the growth in a run of Lucifer, that of the [LCLS example](generated/examples/lcls.md). The pulse energy passes through the stages of [](#fig-fp-growth): the start from noise in the first segment, the exponential growth, which the breaks between the segments interrupt, and saturation, beyond which the energy rises slowly.

:::{figure} generated/examples/lcls-growth.svg
:label: fig-fp-lcls
:width: 85%
:alt: The pulse energy on a logarithmic axis over the length of the line, above the layout of its undulator segments and quadrupoles. The energy rises steeply in the first segment, then along a straight line over five orders of magnitude to a dotted line near the middle of the line, and rises slowly beyond the dotted line.
The pulse energy of the LCLS example as a function of $s$ on a logarithmic axis, above the layout of its lattice. The broken line is the exponential fit that gives the e-folding length, and the dotted line stands at the largest mean bunching of the slices. The figure is that of the example's page ([](#fig-growth-lcls)), which states the marked values, and `python -m lucifer.plot growth` draws it from the stats file of the run.
:::

## Coordinates and conventions

The coordinates of a particle, the time [window](glossary.md#gl-window) and the units are described in [](#sec-coords), on the page [](window-and-step.md).

## The FEL element

The [FEL segment](glossary.md#gl-fel-segment) of a Bmad lattice and its integration step are described in [](#sec-element), on the page [](window-and-step.md).

## The FEL core

The integration step of the averaged model, the coupling factor and the longitudinal equations of motion are described in [](#sec-core), on the page [](averaged-model.md).

## Transverse motion

The transverse maps inside an undulator and between undulators are described in [](#sec-transverse), on the page [](averaged-model.md).

## The field solver

The advance of a plane of the field by diffraction and its source are described in [](#sec-field), on the page [](radiation-field.md).

## Convergence of an unseeded run

The dependence of an unseeded run on the cell and on the load is described in [](#sec-convergence), on the page [](source-filter.md).

## The source filter

The filter of the source at wide angles is described in [](#sec-source-filter), on the page [](source-filter.md).

## Time dependence and slippage

The slippage of the field along the slices is described in [](#sec-slippage), on the page [](radiation-field.md).

## Loading

The load of the beam is the subject of [](particle-load.md), which was a part of this manual. The sequence of operations that generates a load is described in [](#sec-loading).

### The sample mode

The mode in which the [macroparticles](glossary.md#gl-macroparticle) of each [slice](glossary.md#gl-slice) are generated from the distribution of the bunch is described in [](#sec-loading).

### The keep mode

The mode in which every particle of a bunch is retained is described in [](#sec-keep).

### The electrons mode

The mode in which every electron is a particle is summarized in [](#sec-electrons) and described in [](electrons-mode.md).

### Quiet start

The [beamlets](glossary.md#gl-beamlet) of the [quiet start](glossary.md#gl-quiet-start), the number of beamlets in a slice and the size of a beamlet are described in [](#sec-quiet).

### Weighted shot noise

The two methods by which the shot noise is imposed on a load, the groups and the [quiet floor](glossary.md#gl-quiet-floor) are described in [](#sec-noise).

## The resampler

The resampling of a bunch from a file into the slices is described in [](#sec-import).

## Particle dumps

The files in which a beam of slices is written and read are described in [](#sec-pardump), on the page [](diagnostics.md).

## Slice migration

The transfer of a particle from one slice to another during a run, and its effect on a load of beamlets, are described in [](#sec-migration).

## Collective effects

The wakes and the space charge are described in [](#sec-collective), on the page [](collective-effects.md).

## The seam

The tracking of the beam by Bmad between undulator segments is described in [](#sec-seam), on the page [](between-segments.md).

## The unaveraged mode

The integration through the field of the undulator without averaging is described in [](#sec-unaveraged), on the page [](unaveraged-mode.md).

### Two polarizations

The field of two polarizations is described in [](#sec-vector), on the page [](radiation-field.md).

### The field set and harmonic radiation

The [field set](glossary.md#gl-field-set) and the radiation at harmonics are described in [](#sec-field-set), on the page [](radiation-field.md).

### The openPMD wavefront

The format in which a field is written is described in [](#sec-openpmd), on the page [](radiation-field.md).

### Phasing between segments

The phase of the beam relative to the field between undulator segments is described in [](#sec-phasing), on the page [](between-segments.md).

## Diagnostic output

The quantities that a run records are described in [](#sec-stats), on the page [](diagnostics.md).

## Numerical practices

The numerical practices of the evaluation and of the comparisons with Genesis4 are described in [](#sec-numerics), on the page [](diagnostics.md).

## The coherent source (SIMPLEX hybrid)

The coherent source is described in [](#sec-coherent-source), on the page [](source-filter.md).
