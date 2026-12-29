# FLASH1 at 13.7 nm: the FEL at its published parameters

This example runs the undulator line of FLASH1 at DESY from noise, with the lattice and the beam at their published parameters, so that the gain length, the pulse energy and the peak power of the run can be compared with the published measurements. It requires Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot flash1.stats.h5

FLASH at DESY lased at 13.7 nm in 2006, the first free-electron laser to reach saturation at that wavelength, and reported its undulator, its beam and its performance. The line of `flash1.bmad` has six planar undulator segments of 4.5045 m with a period of 2.73 cm and a quadrupole doublet in each intersection, which is 27 m of undulator. The beam has an energy of 668.5 MeV, normalized emittances of 1.5 µm and an rms relative energy spread of 6e-4, in a Gaussian bunch of 79.8 pC with a peak current of 2.5 kA. FLASH1 is the third of the four lines on which the numerical defaults of the program were measured ([the record](../../docs/startup-noise.md#sn-filter-third)).

The first source is Ackermann et al., *Operation of a free-electron laser from the extreme ultraviolet to the water window*, Nature Photonics **1**, 336 (2007), [doi:10.1038/nphoton.2007.76](https://doi.org/10.1038/nphoton.2007.76). The second is Schreiber and Faatz, *The free-electron laser FLASH*, High Power Laser Science and Engineering **3**, e20 (2015), [doi:10.1017/hpl.2015.16](https://doi.org/10.1017/hpl.2015.16).

## The published parameters and the values of this example

| quantity | published | source | this file | note |
|---|---|---|---|---|
| undulator period | 2.73 cm | Ackermann, results | 0.0273 m | |
| peak field | 0.47 T | Ackermann, results | `b_max = 0.47` | |
| undulator parameter | K = 1.23, K_rms = 0.9 | Schreiber 3.4 | K = 1.19807, aw = 0.847162 | derived from the field, 2.7 percent under the published K |
| gap | 12 mm fixed | both | not modelled | a Bmad undulator is described by its field |
| segments | six, 4.5 m each | Ackermann, results | six, 4.5045 m | 165 whole periods, since 4.5 m is 164.84 of them |
| intersection | doublet, monitors, wire scanners | Schreiber 3.4 | 0.8 m, `QF` and `QD` at k1 = 1.3 and -0.8 | length and strengths chosen here |
| beta function | about 10 m | Schreiber 3.4 | 10.0 m mean, 9.3 to 10.6 m | what the chosen doublet gives |
| beam energy | 700 MeV, spike near 680 MeV | Ackermann, results and Fig. 2 | 668.494 MeV | the resonance at 13.7 nm for K = 1.19807 |
| peak current | 2 to 2.5 kA | Ackermann, saturated output | 2.5 kA | the upper end |
| spike length | about 30 fs FWHM | Ackermann, saturated output | `sig_z = 3.8193e-6` m | a Gaussian of that width, 79.8 pC |
| normalized emittance | 1 to 1.5 mm mrad | Ackermann, saturated output | 1.5 µm both planes | the upper end |
| energy spread | below 0.1 percent | Schreiber 2 | `sig_pz = 6e-4` | argued below |
| Pierce parameter | 2.5 to 3 x 10^-3 | Ackermann, saturated output | 1.97 x 10^-3 | this beam, with the planar coupling |

Three values are choices of this example, and the header of the lattice file marks them. The segment has a whole number of periods, since the integration step is a whole number of periods ([the step](../../docs/window-and-step.md#sec-element)). The intersection has a length of 0.8 m, since the papers name what it contains and give no length. The strengths of the doublet are chosen so that the mean beta function is the published 10 m in both planes. A planar undulator focuses in the vertical plane only. The focusing of this undulator alone gives a vertical beta function of 6.71 m, so that the doublet provides the horizontal focusing and raises the vertical beta function.

The published K and the published field differ by 2.7 percent, since K = 1.23 requires 0.4825 T at this period. The lattice takes the field. The difference appears again in the energy. The resonance at 13.7 nm requires 668.5 MeV at K = 1.19807 and 676 MeV at K = 1.23, and the published K_rms = 0.9 requires 686 MeV. The papers state a beam energy of 700 MeV, with the lasing spike near 680 MeV.

The slice energy spread is derived, since the papers give a bound for the beam and no value for a slice. Figure 2 of Ackermann shows a chirp of about 0.1 MeV per fs across the lasing spike. The FEL interaction averages over one coherence time, measured there as 4.2 fs, so that the chirp contributes 0.42 MeV to the spread within a coherence time, which is 6e-4 of the energy. That value is below the published bound of 0.1 percent. The gain length of this input file is longer by more than half at a spread of 1e-3 than at a spread of 1e-4.

## The choices of the input file

The input file states the window, the bunch, the wavelength, the grid and the number of macroparticles in a slice, and it leaves the size of a beamlet and the source filter to the program. The header of the run marks each value that setup derived with `*` ([the printout](../../docs/printout.md#ug-output)).

- `window.n_wavelength = 12` gives 3.4 slices in a cooperation length of 40 wavelengths ([the window](../../docs/window-and-step.md#sec-window)). The program derives 10 wavelengths for this beam ([the record](../../docs/validation.md#val-derived-spacing)). At a spacing of 6 wavelengths with twice the slices the pulse energy was within the spread over the random seeds, and the run time doubled.
- `window.n_slice = 351` gives a window of 57.7 µm, which contains four standard deviations of the bunch on either side of its centre and 990 wavelengths beyond them at each end, one wavelength for each undulator period of the line. The headroom at the head contains the radiation of the bunch, which advances relative to the beam by 1098 wavelengths along the line with its intersections ([the record](../../docs/validation.md#val-derived-window)). About a quarter of the slices therefore contain no electron.
- `beam.bunch_charge` and `beam.sig_z` describe a Gaussian bunch, which is the default of `beam.z_distribution`, with the published length of 30 fs FWHM and the published peak current of 2.5 kA. The input file states no current, and the header prints the peak current that follows from the charge and the length.
- `beam.shot_noise = true` and `field.seed_power = 0` start the radiation from the shot noise of the beam ([shot noise](../../docs/particle-load.md#sec-noise)).
- `field.grid_n_pts = 128` and `field.grid_half_width = 1.0e-3` give a cell of the rms beam size divided by 6.8 and a half width of 9.4 beam sizes, which the header prints as `beam size / grid cell` and `grid half width / beam size`. A cell of a seventh of the beam size is the criterion that was measured on [the Aramis line](../README.md#the-aramis-line), whose beam is five times smaller ([the record](../../docs/startup-noise.md#sn-recommendations)). A grid of half the points gave a lower pulse energy, and a grid of twice the points gave several times the fraction of the exit power outside the mode. At the same cell, half widths of 0.7 mm and 1.5 mm gave pulse energies that agree to a tenth of a percent.
- `beam.n_particle = 4096` is 1024 beamlets in a slice, twice the 512 beamlets that setup takes where the key is not stated ([the default](../../docs/particle-load.md#sec-quiet)). With the filter off, the fraction of the exit power outside the mode decreased as the load increased, from a quarter at 1024 macroparticles to under a tenth at 4096 and lower again at 16384. A tenth is the criterion of convergence, and the estimate of the fraction that was fitted on the Aramis line is low by more than an order of magnitude on this line ([the record](../../docs/startup-noise.md#sn-recommendations)).
- In the tails of the bunch a slice contains fewer electrons than the beamlets of `beam.n_particle`, and the load omits a beamlet to which the draw assigns no electron ([fewer beamlets in a slice](../../docs/particle-load.md#pl-fewer)). In the run of the default random seed 177 of the 351 slices are loaded with fewer than `beam.n_particle` macroparticles, which the statistics file gives as `setup/n_slice_fewer_beamlets`, and 79 of them contain no particle. Those slices contain under a thousandth of the charge of the bunch, and the pulse energy does not depend on the rule by which they are loaded ([the record](../../docs/shot-noise.md#shot-min-measured)).
- `beam.beamlet_size` is not stated, and setup derives a beamlet of four for a run of the fundamental alone ([the size of a beamlet](../../docs/shot-noise.md#shot-size)). At 4096 macroparticles with the filter off, a beamlet of 4 left a smaller fraction of the power outside the mode than a beamlet of 8, and a beamlet of 16 a larger one.
- `run.source_filter` is `true`, the default, and the edge of the filter is the row `filter edge` of the card `run`. At 4096 macroparticles the filter removed most of the wide-angle power and changed the pulse energy by under a percent. At 1024 macroparticles it removed a larger fraction of the power, and the pulse energy agreed with that at 4096 at two thirds of the run time ([the filter on this line](../../docs/startup-noise.md#sn-filter-third)).
- `ds_step` of the undulator in the lattice is 0.0819 m, which is three periods and 55 steps in a segment, where the program derives a step of one period for a lattice that states none. At a step of one period the pulse energy was within the spread over the random seeds, and the run time was nearly three times as long ([the record](../../docs/validation.md#val-derived-step)).
- The `beginning` statement of the lattice states the Twiss parameters of the periodic solution of the cell, and the beam is generated matched to them ([the generated load](../../docs/particle-load.md#pl-described)). The input file has no key for the Twiss parameters or for the energy, which is `parameter[e_tot]` of the lattice.

The statements of this section on a changed setting were recorded on 2026-09-06, and those on the filter on 2026-09-07. They were measured over four random seeds on a grid of 129 points, with beamlets of eight.

## The published results and what the run measures

The plot shows the power, the pulse energy, the bunching and the energy change as functions of $s$. The page of this example in the manual gives what the run measured, in cards that the run writes. The published values with which they are compared are these:

| quantity | published | source |
|---|---|---|
| field gain length in the exponential regime | 2.5 +- 0.3 m | Ackermann Fig. 4a |
| end of the exponential regime | inside the 27 m line | Ackermann Fig. 4a |
| pulse energy | 40 µJ characterized, 70 µJ demonstrated | Ackermann, results |
| peak power | 10 GW | Ackermann, abstract |

- The field gain length is twice the row `gain length` of the card `mode and wide angle`, which is the shortest e-folding length of the power of the mode over five consecutive records. Ackermann fitted the exponential part of Fig. 4a.
- The end of the exponential regime has no row. In the plot and in the printout the growth of the pulse energy departs from the exponential in the fourth segment, which ends at 20.4 m.
- The pulse energy is the row `at the exit` of the card `pulse energy`, and the power summed over the window is the row `at the exit` of the card `power`.
- The peak power is the row `largest slice at the exit` of the card `power`.

Four random seeds were run on 2026-09-06 with the filter off and beamlets of eight. The field gain length, read from the 4 m of fastest growth of the pulse energy, was shorter than the published one by about a fifth, with the two ranges of uncertainty adjacent, and the exponential regime ended at about three quarters of the undulator length ([the changelog](../../docs/changelog.md), under that day). The pulse energy at that point was 26.6 +- 5.7 µJ, and the largest power of a slice at the exit was 2.8 to 5.0 GW. Over the whole rise from the start to saturation the same curves gave a field gain length of 2.9 m, since the growth is not one exponential.

The gain length of the run is the shorter of the two, as is expected of a beam without imperfections. The input file has no energy chirp along the bunch, no wakefield of the 12 mm gap, and no error of the trajectory or of the matching, and each of those lengthens a measured gain curve. The chirp is the largest of them. Ackermann reports a radiation pulse of 10 fs from a spike of 30 fs, since the chirp takes the rest of the spike off resonance. The bunch of this input file radiates over the whole spike, so that its pulse is longer than the measured one.

## Run without the source filter

    lucifer lucifer.toml run.source_filter=false run.out_root=flash1-nofilter

With the filter on, the power outside the split angle is under a thousandth of the power inside it (the rows `outside / inside, mode peak` and `outside / inside, exit` of the card `mode and wide angle`), so that the total power of the field is the power of the mode. With the filter off the same input file reports about a hundred times that fraction ([the convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)). The power inside the split angle differs by less than a percent between the two runs, and the pulse energy is higher without the filter by about a twentieth, which is the power outside the angle. The printout closes with a line that begins with `!` for each thin slice, which is a slice whose power outside the split angle exceeds a tenth of the power inside it, or which contains fewer than 128 beamlets and the electrons for 128 ([the printout](../../docs/printout.md#ug-output)). The run with the filter prints four such lines, and in the run without it about half of the slices are thin.

Four seeds were run with the filter on and with it off, and the two sets were analysed in the same way, which was recorded on 2026-09-07. The pulse energy at the exit and the peak bunching agreed within the spread over the seeds, and the fitted field gain length was shorter by a few percent with the filter on. The wide-angle emission is large at the start and grows more slowly than the mode, so that the fit gives a longer gain length than the mode has. That fit is neither the fit of the row `gain length` nor that of the preceding section, and the three are not compared with each other.

## Run with the derived grid

    lucifer lucifer.toml field.grid_n_pts=0 field.grid_half_width=0 run.out_root=flash1-grid

A value of 0 is the default of either key, with which setup derives the grid from the beam ([the input reference](../../docs/input-reference.md#param-wavefront-grid)). The derived grid has the 128 points of the stated one, since the derivation rounds the number of points up to a power of two, and a half width of nine beam sizes, so that its cell is smaller than the stated one by a few percent. The pulse energy at the exit agrees with that of the stated grid to about a part in a thousand, and the power outside the split angle remains under a thousandth of the power inside it.

The run takes about fifteen seconds.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/flash1.md).
