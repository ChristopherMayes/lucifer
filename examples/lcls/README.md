# LCLS at 1.5 Angstrom: the hard X-ray machine at its published parameters

The example runs in one command, with Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot lcls.stats.h5

LCLS at SLAC lased at 1.5 Angstrom in April 2009, the first hard X-ray free-electron laser, and reached saturation within its 132 m undulator. This example is that line at its published numbers: thirty-three planar segments, a coasting slab of the published beam, and SASE from the quiet start. It is the fourth machine the numerical settings are measured on, beside the 0.1 nm Benchmark1-SASE line the other examples use and the 13.7 nm FLASH1 line of `../flash1` ([SASE convergence](../../docs/startup-noise.md)).

The first source is P. Emma, *First lasing of the LCLS X-ray FEL at 1.5 Å*, PAC09, TH3PBI01, [proceedings](https://proceedings.jacow.org/pac2009/papers/th3pbi01.pdf), whose Tables 1, 2 and 4 carry the parameters. The second is Emma et al., *First lasing and operation of an ångstrom-wavelength free-electron laser*, Nature Photonics **4**, 641 (2010), [doi:10.1038/nphoton.2010.176](https://doi.org/10.1038/nphoton.2010.176).

## What is published and what this file chose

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
| beam energy | 13.6 GeV | Table 1 | 13.6 GeV | resonance 1.5099 Angstrom against 1.5 |
| bunch charge | 0.25 nC | Table 1 | not stated, the window is flat | |
| peak current | 3.0 kA measured, 3.4 design | Table 1 | 3.0 kA | |
| slice emittance | 0.3 to 0.4 mm mrad at the injector | Table 1 | 0.4 µm both planes | the upper end |
| projected emittance at 14 GeV | 0.5 to 1.6 mm mrad | Table 1 | | the slice value is what the FEL sees |
| slice energy spread | 20 keV at 135 MeV, compression 90 | Tables 1, 2 | `sig_pz = 1.3e-4` | argued below |

Two numbers are this file's and are marked in the lattice header. The segment is a whole number of periods because the FEL step wants one. The quadrupole strengths are chosen so the mean beta function is the published 30 m, since the paper gives the maximum integrated gradient and not the operating one. That the chosen strengths land at 96 percent of that maximum is a check on the design rather than an input: the machine runs its quadrupoles nearly hard to hold 30 m over a 132 m line.

The field and K agree here to 0.04 percent, where the FLASH1 line's two published numbers are 2.7 percent apart. The resonance that follows at 13.6 GeV is 1.5099 Angstrom against the published 1.5.

The slice energy spread is derived rather than published. The papers give no value at the undulator, and two numbers that fix one. The laser heater is set to a nominal 20 keV rms at 135 MeV (Table 2), and the total compression factor is 90 (Table 1). The slice spread arriving at the undulator is therefore 1.8 MeV, which is 1.3e-4 of 13.6 GeV. That is 0.23 of the Pierce parameter this beam gives, 5.85e-4, which is where a laser heater is meant to leave it. The published emittance range is wider than the gain it buys. Runs at its two ends, 0.3 and 0.4 µm, differ in gain length and in saturation point by about a tenth, at a quarter of this input file's macroparticles.

## What the run measures

The measured quantities are in the table below, written by the run that measured them. The published values they compare with are these:

| quantity | published | source |
|---|---|---|
| power gain length in the exponential regime | 3.3 m measured, 4.5 m design | Table 1 |
| saturation, where the bunching peaks | about 60 m | text |
| peak power in one slice | 15 GW | text |
| pulse energy at the published 75 fs duration | 1.1 mJ | text |
| mean energy loss per electron at the exit | 4.6 MeV over the whole bunch | text |

The largest slice's power at the saturation point is the direct comparison with the published peak, since it does not depend on how much of the real bunch carries 3 kA. Multiplied by the published 75 fs pulse duration it gives the pulse energy to set against the paper's. The gain length compares with the measured 3.3 m and the design 4.5 m. The saturation point is where the mean bunching peaks along the line, and the table below carries that position with the bunching there.

The energy loss is the one number that does not compare directly. This window carries 3 kA everywhere and lases everywhere, while the real bunch has a current spike, so the whole 0.25 nC does not radiate at this rate. The paper's 4.6 MeV is the loss spread over the whole charge, and it was measured with 25 of the 33 segments installed, which is the first 100 m. The table below carries this window's loss at the exit as the energy change. Its loss at 100 m, read from the plot's energy panel, is about twice the paper's, so about half of the real bunch's charge radiates at the rate of this window.

## The window, and why it is a slab

At 1.5 Angstrom the published 0.25 nC bunch is 10 µm long, which is 66000 wavelengths and 500 cooperation lengths, and the whole line slips the light forward by 3762 wavelengths, 0.57 µm. A time-dependent run over the whole bunch would need tens of thousands of slices. It would learn nothing the interior of a shorter window does not say, since each cooperation length lases independently of the others. The input file therefore carries a flat 3 kA slab 3.08 µm long, which is 150 cooperation lengths and 5.4 times the slippage, as the slice count and slice spacing in the table below. The pulse energy to set against the paper's is the peak power per slice times the machine's own pulse duration, and never a sum over this window.

## The numerical settings, and how each was chosen

Every value is measured on this machine. The grid, the slice count, the macroparticle count and the filter's edge are in the table below, as the run printed them.

- `grid_n_pts` and `grid_half_width`: the input file states neither. Setup derives cells of the beam size over 7, the criterion of the convergence page, rounds the point count up to a power of two, and prints both with their origin.
- `window.n_wavelength` is 68, two slices per cooperation length. Half the spacing over twice the slices, the same window at twice the sampling, moves the gain length and the saturation point by about a percent, at twice the wall clock.
- `window.n_slice` holds 5.4 times the whole line's slippage.
- `ds_step` in the lattice is 0.09 m, three periods and 38 steps per segment. One period gives the same gain length and an exit power inside the seed spread, at over twice the wall clock.
- `beam.n_particle`: the input file states none. Setup takes 512 beamlets of the beamlet size, 2048 macroparticles, and prints it. 512 beamlets is the count that leaves under a tenth of the exit power outside the mode with the filter off, which is what the convergence page asks for. A quarter of the count leaves about four times that fraction outside.
- `beamlet_size`: the input file states none. Setup takes 4, twice the highest harmonic carried plus 2.
- `run.source_filter` is T, the default. At its derived edge it removes about a hundred times the wide-angle power and moves the mode power a few percent, since the macroparticle count has already converged.

The run's own convergence report puts the power outside the split angle at a small fraction of the power inside it, so the total field power is the mode. With the filter off the same input file reports about a hundred times that fraction outside the mode.

Four seeds were run with the filter on and with it off and analysed the same way, so the two sets differ only in the filter. The saturation point, the peak bunching, the pulse energy and the energy loss move by a few percent. The fitted gain length moves by about an eighth, several times the seed-to-seed fluctuation.

The gain length is the one number the artifact biases, and it biases it upward. The wide-angle emission is large at startup and grows more slowly than the mode, so it flattens the early part of the power curve. A fit over the exponential decade then reads a longer gain length than the mode has. Removing it shortens the fitted value. The table below carries a different fit, the shortest e-folding length of the mode power over five consecutive records, so the two compare only with themselves.

The lattice carries the optics, so the beam is generated matched to the periodic solution in the `beginning` statement, which the run holds between 26.1 and 34.3 m over the line. There is no `gamma0` and no match transform.

The run takes about two minutes, the longest of the examples that do not need Genesis4. A hard X-ray line is 132 m of undulator, and every integration step is taken over every slice of the window.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/lcls.md).
