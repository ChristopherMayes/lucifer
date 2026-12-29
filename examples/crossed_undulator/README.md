# Crossed undulator: the two-polarization afterburner

This example is a seeded run in the steady state through two planar undulators, of which the second is rotated by a quarter turn about the axis of the beam. The seed bunches the beam in the first undulator, and the second radiates from that bunching in the orthogonal polarization, since the bunching is longitudinal and does not depend on the polarization. The example runs in one command, with Bmad only:

    lucifer lucifer.toml
    python -m lucifer.plot crossed.stats.h5

The line is the line `CROSSED` of `crossed.bmad`: two planar undulators of 0.6 m with a pipe of 0.2 m between them. Both have the period of 15 mm and the rms undulator parameter of 0.849 of the Aramis line ([`../aramis.bmad`](../README.md#the-aramis-line)) and are resonant at 0.1 nm, and the line has no quadrupole. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and the run is steady state: one slice with a current of 3.0 kA.

## The choices of the input file

- `lattice = "run_lattice.bmad"` names a file of two statements: it calls `crossed.bmad` and selects the line `CROSSED` of that file with a `use` statement.
- In the lattice, `UNDY: UNDX, tilt = pi / 2` defines the second undulator as the first with a tilt. The `tilt` is the attribute of Bmad, and it states the polarization of the segment: the input file has no key for it ([two polarizations](../../docs/radiation-field.md#sec-vector)).
- `field.seed_power = 1e6` and `field.seed_waist_size = 30e-6` state the seed, 1 MW with a $1/e^2$ intensity radius of 30 µm. Its polarization is the default, `field.seed_polarization = "x"`, which is that of the first undulator.
- `beam.current = 3000` with no window states the steady state, and `beam.n_particle = 2048` with `beam.beamlet_size = 8` states the quiet load of the slice.
- `field.grid_n_pts = 128` and `field.grid_half_width = 2e-4` state the transverse grid.

## What the run shows

The plot command writes the summary figure `crossed.png`. Its polarization panel, which is drawn only when a run has two components, shows the power of each. The power of the x component is constant through the second undulator to rounding, since the tilted undulator does not couple to that component, which is diffracted and not amplified. The power of the y component is zero up to the second undulator and grows in it.

On the page of the example, the card `power` gives the total power at the exit and, in the row `at the exit, y`, the power of the y component, and the card `mode and wide angle` gives the power inside the split angle. The validation suite checks that the x component gains no power in the tilted undulator, at the level in [the record of the validation suite](../../docs/generated/validation-measured.md#val-levels-two-polarization-crossed).

The run writes `crossed-final.wf.h5`, an openPMD wavefront file that holds the two polarizations as the components `x` and `y` of one mesh record. In the statistics file `crossed.stats.h5` the group `field/total/` holds the sum of the two, and `field/x/` and `field/y/` hold the components.

The run takes about a second.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/crossed_undulator.md).
