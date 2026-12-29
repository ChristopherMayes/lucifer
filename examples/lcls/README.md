# LCLS at 1.5 Angstrom: the hard X-ray FEL at its published parameters

This example runs the undulator line of LCLS at SLAC from noise, with the lattice and the beam at their published parameters, so that the gain length, the saturation point and the peak power of the run can be compared with the published measurements. It requires Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot lcls.stats.h5

LCLS lased at 1.5 Angstrom in April 2009 as the first hard X-ray free-electron laser, and reached saturation within its 132 m undulator line. The line of `lcls.bmad` has thirty-three planar undulator segments of 3.42 m with a period of 3.0 cm and one quadrupole in each break. The beam has an energy of 13.6 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 1.3e-4, with a uniform current of 3.0 kA over a window 3.08 µm long. LCLS is one of the four lines on which the numerical defaults of the program were measured ([the record](../../docs/startup-noise.md#sn-range)).

The first source is P. Emma, *First lasing of the LCLS X-ray FEL at 1.5 Å*, PAC09, TH3PBI01, [proceedings](https://proceedings.jacow.org/pac2009/papers/th3pbi01.pdf), whose Tables 1, 2 and 4 give the parameters. The second is Emma et al., *First lasing and operation of an ångstrom-wavelength free-electron laser*, Nature Photonics **4**, 641 (2010), [doi:10.1038/nphoton.2010.176](https://doi.org/10.1038/nphoton.2010.176).

## The published parameters and the values of this example

| quantity | published | source | this file | note |
|---|---|---|---|---|
| undulator period | 3.0 cm | Table 4 | 0.03 m | |
| peak field | 1.25 T | Table 4 | `b_max = 1.25` | |
| undulator parameter | K = 3.5 | Table 4 | K = 3.50148, aw = 2.475918 | derived from the field, 0.04 percent over |
| pole gap | 6.8 mm fixed | Table 4 | not modelled | a Bmad undulator is described by its field |
| segments | 33, 3.4 m each | Table 4 | 33, 3.42 m | 114 whole periods, since 3.4 m is 113.3 of them |
| active length | 112 m | Table 4 | 112.86 m | |
| line length | 132 m | text | 132.20 m | |
| breaks | 47 cm, every third 90 cm | text | as published | |
| quadrupole | integrated gradient up to 3.0 T | Table 4 | 2.88 T over 0.20 m | the strength chosen, at 96 percent of the published maximum |
| beta function | 30 m mean | Table 4 | 30.1 m mean, 26.1 to 34.3 m | what the chosen strengths give |
| beam energy | 13.6 GeV | Table 1 | 13.6 GeV | resonance at 1.5099 Angstrom, where 1.5 is published |
| bunch charge | 0.25 nC | Table 1 | 30.8 pC in the window | the charge of a flat slab at 3.0 kA |
| peak current | 3.0 kA measured, 3.4 design | Table 1 | 3.0 kA | |
| slice emittance | 0.3 to 0.4 mm mrad at the injector | Table 1 | 0.4 µm both planes | the upper end |
| projected emittance at 14 GeV | 0.5 to 1.6 mm mrad | Table 1 | | the slice value is what the FEL sees |
| slice energy spread | 20 keV at 135 MeV, compression 90 | Tables 1, 2 | `sig_pz = 1.3e-4` | argued below |

Two values are choices of this example, and the header of the lattice file marks them. The segment has a whole number of periods, since the integration step is a whole number of periods ([the step](../../docs/window-and-step.md#sec-element)). The strengths of the quadrupoles are chosen so that the mean beta function is the published 30 m, since the paper gives the largest integrated gradient and not the gradient of operation.

The slice energy spread is derived, since the papers give no value at the undulator. The laser heater is set to a nominal 20 keV rms at 135 MeV (Table 2), and the total compression factor is 90 (Table 1). The slice spread at the undulator is therefore 1.8 MeV, which is 1.3e-4 of 13.6 GeV. That spread is about a quarter of the FEL parameter of this beam, which the header of the run prints as `rho (1D)`. A laser heater is set so that the spread remains a fraction of that parameter.

Runs at the two ends of the published range of the slice emittance, 0.3 and 0.4 µm, differ in gain length and in saturation point by about a tenth. They were made with 1024 macroparticles in a slice, in beamlets of eight.

## The choices of the input file

The input file states the window, the beam and the wavelength, and it leaves the grid, the load and the source filter to the program. The header of the run marks each value that setup derived with `*` ([the printout](../../docs/printout.md#ug-output)).

- `window.n_wavelength = 68` and `window.n_slice = 300` give a window of 150 cooperation lengths, which is 5.3 times the slippage of the whole line ([the window](../../docs/window-and-step.md#sec-window)). The spacing is two slices in a cooperation length. At half the spacing and twice the slices the gain length and the saturation point changed by about a percent, and the run time doubled.
- `beam.z_distribution = "GRID"` with `z_min` and `z_max` describes a slab of uniform current over the window, and `beam.bunch_charge` is the charge of 3.0 kA over that length. The published bunch of 0.25 nC is 10 µm long, which is 66000 wavelengths and 500 cooperation lengths. The window is shorter, since the interior of a window of many cooperation lengths represents a long bunch ([the choices of an unseeded run](../../docs/unseeded-run.md#ug-convergence)).
- `beam.shot_noise = true` and `field.seed_power = 0` start the radiation from the shot noise of the beam ([shot noise](../../docs/particle-load.md#sec-noise)).
- `field.grid_n_pts` and `field.grid_half_width` are not stated, and setup derives the grid from the size of the beam ([the input reference](../../docs/input-reference.md#param-wavefront-grid)).
- `beam.n_particle` is not stated, and setup takes 512 beamlets in a slice ([the default](../../docs/particle-load.md#sec-quiet)). With the filter off that load leaves under a tenth of the exit power outside the mode, which is the criterion of convergence ([the record](../../docs/startup-noise.md#sn-recommendations)). A quarter of the load leaves about four times that fraction outside.
- `beam.beamlet_size` is not stated, and setup derives it from the harmonics of the field ([the size of a beamlet](../../docs/shot-noise.md#shot-size)).
- `run.source_filter` is `true`, the default. At a converged load the filter removes about a hundred times the wide-angle power and changes the power of the mode by a few percent ([the record](../../docs/startup-noise.md#sn-range)).
- `ds_step` of the undulator in the lattice is 0.09 m, which is three periods and 38 steps in a segment, the step that the program would derive ([the record](../../docs/validation.md#val-derived-step)). At a step of one period the gain length was the same to two decimal places and the exit power was within the spread over the random seeds, and the run time was more than twice as long.
- The `beginning` statement of the lattice states the Twiss parameters of the periodic solution, and the beam is generated matched to them ([the generated load](../../docs/particle-load.md#pl-described)). The input file has no key for the Twiss parameters or for the energy, which is `parameter[e_tot]` of the lattice.

The statements of this section on a changed setting were recorded on 2026-09-06, when the input file stated 4096 macroparticles in a slice in beamlets of eight and the source filter was off by default.

## The published results and what the run measures

The plot shows the power, the pulse energy, the bunching and the energy change as functions of $s$. The page of this example in the manual gives what the run measured, in cards that the run writes. The published values with which they are compared are these:

| quantity | published | source |
|---|---|---|
| power gain length in the exponential regime | 3.3 m measured, 4.5 m design | Table 1 |
| saturation, where the bunching peaks | about 60 m | text |
| peak power in one slice | 15 GW | text |
| pulse energy at the published 75 fs duration | 1.1 mJ | text |
| mean energy loss per electron at the exit | 4.6 MeV over the whole bunch | text |

- The gain length is the row `gain length` of the card `mode and wide angle`.
- The saturation point is the row `largest at s` of the card `bunching`, the position at which the mean bunching of the slices is largest.
- The peak power is the row `slice power there` of the same card, the largest power of a slice at that point. It does not depend on how much of the real bunch has a current of 3 kA. Multiplied by the published duration of 75 fs it gives the pulse energy that is compared with the published one, which is never a sum over this window.
- The energy loss is the row `mean, exit minus start` of the card `beam energy`, and it does not compare directly. The published 4.6 MeV is the loss averaged over the whole 0.25 nC of a bunch with a current spike, and it was measured with 25 of the 33 segments installed, which is the first 100 m. The window has 3 kA in every slice. At 100 m the loss of this run, in the panel of the energy change of the plot, is between one and a half and two times the published value, so that somewhat more than half of the charge of the real bunch radiates at the rate of this window.

## Run without the source filter

    lucifer lucifer.toml run.source_filter=false run.out_root=lcls-nofilter

With the filter on, the power outside the split angle is a small fraction of the power inside it (the rows `outside / inside` of the card `mode and wide angle`), so that the total power of the field is the power of the mode. With the filter off the same input file reports about a hundred times that fraction ([the convergence of an unseeded run](../../docs/source-filter.md#sec-convergence)).

Four seeds were run with the filter on and with it off, and the two sets were analysed in the same way, which was recorded on 2026-09-07. The saturation point, the peak bunching, the pulse energy and the energy loss differ by a few percent. The gain length that is fitted over the exponential decade of the total power differs by about an eighth, which is several times its fluctuation from seed to seed. The wide-angle emission is large at the start and grows more slowly than the mode, so that the fit gives a longer gain length than the mode has. The row `gain length` of the card is a different fit, the shortest e-folding length of the power of the mode over five consecutive records, and the two fits are not compared with each other.

The run takes about two minutes, the longest of the examples that `examples/run_examples.sh` runs.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/lcls.md).
