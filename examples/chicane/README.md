# A chicane between segments: phasing from real geometry

This example runs two undulator segments with a chicane of four bends in the break between them, at two bend angles whose delays differ by half a wavelength. The example runs in two commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_detuned.toml

The line is two helical undulator segments of 0.99 m with the period of 15 mm and the rms undulator parameter of 0.849 of the Aramis line ([`../aramis.bmad`](../README.md#the-aramis-line)), resonant at 0.1 nm. The break between them holds a closed bump of four sector bends of 50 mm, and the line has no quadrupole. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and each run is steady state: one slice with a current of 3.0 kA.

## The choices of the input files

- `lattice = "chicane.bmad"` names a file that sets the bend angle `ANG = 1e-3` and calls `chicane_base.bmad`, which holds the line. Its bends `B1` to `B4`, with pipes of 25 mm between them, form a closed bump, which is the one geometry of a break with bends that the program accepts ([phasing between segments](../../docs/between-segments.md#sec-phasing)).
- `bmad_com[absolute_time_tracking] = T` in `chicane_base.bmad` selects the absolute mode of time tracking of Bmad, which has no key in the input file. The phase of the beam relative to the field at the second segment then follows the delay of the chicane, which is the arc of the reference orbit less the chord between the faces of the two undulators and is obtained from the floor coordinates of the lattice. The delay is 583 wavelengths at the bend angle of 1 mrad.
- `beam.current = 3000` with no `[window]` table states the steady state of one slice ([`beam.current`](../../docs/input-reference.md#param-beam-current)), and `field.seed_power = 2e8` with `field.seed_waist_size = 30e-6` states a seed of 200 MW with a waist of 30 µm.
- `lucifer_detuned.toml` differs from `lucifer.toml` in two keys. `lattice = "detuned.bmad"` names the file that sets `ANG = 1e-3 + 4.29e-7`, which lengthens the delay by half a wavelength, and `run.out_root = "detuned"` names the files of the second run.

## What the runs show

Each run prints the power and the bunching at the end of every element. The two lattices are the same up to the first bend, so the two runs leave the first segment with the same power. In the second segment the field is amplified in the run of `lucifer.toml`. In the run of `lucifer_detuned.toml`, with half a wavelength more delay, the beam absorbs power there, and the exit power is below the power of the seed. At a facility that half wavelength of path length is set by the bend angle of the chicane.

On the page of the example the rows `after the first element` and `at the exit` of the card `power` give the two powers of each input file. The validation suite checks the phase between two segments in both modes of time tracking, the delay of a chicane compared with an independent trace of the orbit, and the lattices that are refused ([phasing between segments, as measured](../../docs/validation.md#val-phasing-between-segments-measured)).

## Run the two lattices in the relative mode

With `T` replaced by `F` in the line `bmad_com[absolute_time_tracking] = T` of `chicane_base.bmad`, the same two commands run the relative mode, which is the default of Bmad:

    lucifer lucifer.toml
    lucifer lucifer_detuned.toml

In the relative mode the fraction of a wavelength of the delay is omitted, as in Genesis 1.3 Version 4 (Genesis4), and each segment begins at the phase of resonance ([phasing between segments](../../docs/between-segments.md#sec-phasing)). The two lattices then give the same exit power to four figures, and the power does not grow in the second segment in either run. In that mode the phase of a segment is changed by the `z_offset` of its undulator.

Each run takes about a second.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/chicane.md).
