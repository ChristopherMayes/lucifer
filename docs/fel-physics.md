---
title: "Lucifer, the Bmad FEL Tracker: Physics Manual"
short_title: Physics manual
tags: [explanation]
---

(sec-intro)=
## Introduction

This manual describes the physics that Lucifer integrates and the numerical methods by which it does so. It is an explanation. Each statement follows from the method, from the source of Lucifer or of Genesis 1.3 Version 4 (Genesis4), or from the published literature, and a measured number is stated here only in a worked example. The measurements that support the page are recorded in [](validation.md), [](performance.md) and [](startup-noise.md), and the text states their conclusions in words. Each section ends with a link to the record of its subject, in which the [validation suite](glossary.md#gl-validation-suite) compares the statements of the section with Genesis4, with closed forms or with independent implementations, and in which the measured [levels](glossary.md#gl-level) are stated. The comments of the source cite the sections of this manual by their labels.

The averaged model was transcribed from Genesis4, which the GNU General Public License permits. It was validated at the level of the transcription and was then expressed in the units and the conventions of Bmad. A section whose routines were transcribed ends with a collapsed block, Genesis4 source, which names each routine and its original, links the original at release 4.6.16 and states what differs. [](references.md#ref-genesis4) lists what was transcribed and what was not.

The following symbols have one meaning throughout. The rest energy of the electron, $m_e c^2$, is `m_electron` of Bmad, in eV. The speed of light $c$ is `c_light`, the impedance of free space is $Z_0 = \mu_0 c$ (`mu_0_vac*c_light`), the elementary charge $e$ is `e_charge`, and the permittivity of free space $\varepsilon_0$ is `eps_0_vac`. Genesis4 holds constants of its own, which are truncated to fewer digits: its $Z_0$ is 376.73 $\Omega$, where the value of Bmad is 376.7303 $\Omega$. The relative difference, $8.3\times10^{-7}$, is the limit of the agreement of the comparisons with Genesis4 ([](#sec-numerics)).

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
