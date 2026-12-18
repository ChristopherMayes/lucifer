---
tags: [how-to]
---

(ug-convergence)=
# Set up a run that starts from noise

This page gives the choices of the load and of the grid for an unseeded run, in which the shot noise of the beam starts the radiation. The power that such a run reports depends on the cell of the transverse grid and on the number of [beamlets](glossary.md#gl-beamlet) in a [slice](glossary.md#gl-slice), for the reason that [](#sec-convergence) explains. The measurements are in [](startup-noise.md). Five choices follow for an input file.

1. The [source filter](glossary.md#gl-source-filter) is left on, which is the default. It is turned off with `run.source_filter = false` in one case: a comparison with a program that has no such filter, or with a level that was recorded without it. The comparison [tiers](glossary.md#gl-tier) of the [validation suite](glossary.md#gl-validation-suite) are that case, and their input files state the key.
2. The grid is left to the program. An input file that states neither `field.grid_n_pts` nor `field.grid_half_width` receives cells of a seventh of the beam size ([the input reference](input-reference.md#param-wavefront-grid)). A finer grid raises the emission at wide angles and does not change the power of the mode.
3. With the filter on, the load is 128 beamlets in a slice or more. At the beamlet size that the program derives for a run of the fundamental alone, which is four, that load is 512 [macroparticles](glossary.md#gl-macroparticle). The measurements on which the number rests were made at 1024 macroparticles and a beamlet size of eight, and at that load the power outside the mode is under a hundredth of the power inside it ([](startup-noise.md#sn-four-configurations)). The power of the mode in the exponential regime rises as the number of beamlets falls, by about a factor of two at 128 beamlets, and the filter does not remove that rise ([](startup-noise.md#emission-inside-the-mode)). An input file that states no `beam.n_particle` receives 512 beamlets.
4. The convergence of a run is tested in one of two ways. The result that the run prints states the power inside and the power outside the split angle, and a line that begins with `!` follows where the part outside exceeds a tenth of the part inside ([](#ug-output)). The other test is a second run with twice the macroparticles at the same beamlet size, in which the power of the mode agrees with the first within the fluctuation of SASE. With the filter off no estimate of the load holds from one line to another, and these two tests are the only ones.
5. A beam that is read from a file with very different numbers of particles from slice to slice is loaded with `beam.load_mode = "sample"`, which loads every slice anew ([](#ug-loads)). The filter is applied to every slice, for the reasons given in [](#sec-convergence).

With `run.load_only = true` the run ends after the header, so that the load and the estimated run time of an input file are known before any tracking ([](#ug-load-only)).
