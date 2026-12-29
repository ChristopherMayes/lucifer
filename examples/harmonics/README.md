# Harmonic lasing: the field set

This example is a strongly seeded run in the steady state with two radiation fields, the fundamental at 1 Angstrom and its third harmonic at 1/3 Angstrom. Its input file is a model for a run that carries a harmonic. The example runs in one command, with Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot harmonics.stats.h5

The line is `harmonics.bmad`, one planar undulator segment of 3.96 m with the period of 15 mm and the rms undulator parameter of 0.849 of the Aramis line ([`../aramis.bmad`](../README.md#the-aramis-line)), and the line has no quadrupole. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and the run is steady state: one slice with a current of 3.0 kA.

## The choices of the input file

- `field.harmonics = [1, 3]` states the field set: the fundamental and the third harmonic ([the field set and harmonic radiation](../../docs/radiation-field.md#sec-field-set)). The harmonic has no seed and begins at zero.
- `field.seed_power = 2e8` and `field.seed_waist_size = 30e-6` state the seed of the fundamental, 200 MW with a $1/e^2$ intensity radius of 30 µm.
- In the lattice, `field_calc = planar_model` makes the segment planar. The coupling factor of a helical undulator vanishes for every harmonic above the fundamental, so a helical segment would radiate no third harmonic ([the coupling factor](../../docs/averaged-model.md#sec-coupling)).
- `run.source_filter = false` turns the source filter off, as does the run of the validation suite that is compared with Genesis 1.3 Version 4 (Genesis4).
- The input file does not state `beam.beamlet_size`. The program derives it from the highest harmonic of the field set, and it is 8 here ([the size of a beamlet](../../docs/shot-noise.md#shot-size)).
- `beam.current = 3000` with no window states the steady state. `field.grid_n_pts = 128` and `field.grid_half_width = 2e-4` state the transverse grid, and `run.ran_seed = 12345` is the default seed.

## What the run shows

The plot command writes the summary figure `harmonics.png`. Its harmonic panel shows the power of the fundamental and of the harmonic on one logarithmic scale. Over the segment the fundamental loses several percent of its seed power to the beam, and the third harmonic grows from zero. The harmonic is radiated by the bunching at the third harmonic that the fundamental produces in the beam, which is nonlinear harmonic generation: the bunching $b_3$ grows as $b_1^3$, and the power of the harmonic as $|b_3|^2$.

On the page of the example, the row `at the exit` of the card `power` is the power of the fundamental, and the row `at the exit, harm3` is that of the harmonic. The statistics file holds the harmonic under `field/harm3/`, with the dataset names of the fundamental. The field of the harmonic at the exit is written as `harmonics-final-h3.wf.h5`, an openPMD wavefront file whose attribute `photonEnergy` is three times that of `harmonics-final.wf.h5`.

The section `harmonics` of the validation suite compares a run on this undulator with Genesis4, in the power of the fundamental and of the harmonic, and compares the deposit into the two fields with the sum over the particles. The levels are in [the record of the validation suite](../../docs/generated/validation-measured.md#val-levels-harmonics).

The run takes about a second.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/harmonics.md).
