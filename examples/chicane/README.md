# A chicane between segments: phasing from real geometry

The example runs in two commands, with Bmad only:

    lucifer lucifer.toml
    lucifer lucifer_detuned.toml

The line is two undulator segments with a four-bend closed-bump chicane in the break, in absolute time tracking mode (`bmad_com[absolute_time_tracking] = T` in the lattice). The inter-segment phase then follows the real geometry. The beam detours the bump while the radiation drifts the chord between the undulator faces, which is computed from `ele%floor` and never entered by hand. The arc-minus-chord delay (583 wavelengths at the reference angle) re-injects the light onto the bunched beam at whatever carrier phase the bend angle dictates.

The two segments are helical undulators of 0.99 m with the period of 15 mm and the rms undulator parameter of 0.849 of the Aramis line ([`../aramis.bmad`](../README.md#the-aramis-line)), resonant at 0.1 nm, and the line has no quadrupole. The beam has an energy of 5.80 GeV, normalized emittances of 0.4 µm and an rms relative energy spread of 8.8e-5, and each run is steady state: one slice with a current of 3.0 kA.

The two lattices differ by 0.43 microradians of bend angle: half a wavelength of delay. With a 200 MW seed and two 0.99 m helical segments, the two lattices leave the first segment with the same power and part in the second. `chicane.bmad`, in phase, amplifies in the second segment. `detuned.bmad`, with half a wavelength more delay, absorbs there, and its exit power ends below the seed. The power after the first segment and the exit power of each input file are in the table below on the example's page.

The second segment amplifies or absorbs on a half-wavelength of geometry. A real machine turns that knob by trimming its chicane. In the default relative mode the same two lattices produce identical output, since the geometric fraction is autophased away, which is the chicane semantics of Genesis 1.3 Version 4 (Genesis4). The deliberate off-phase knob in that mode is the undulator's own `z_offset` (the manual's phasing section).

The validation suite's phasing section checks the same physics. The re-anchor baseline is flat, and the z_offset knob sits on the analytic slope. The knob curve equals Genesis4's own PHASESHIFTER scan. The absolute-mode chicane ramp sits on the independent geometric prediction, and the unaveraged ledger closes across the chicane. The levels are in [](../../docs/generated/validation-measured.md#val-levels-phasing). Four refusals are asserted.

Each run takes about a second.

The lattice, the beam and the measurements of this example are on [its page of the manual](../../docs/generated/examples/chicane.md).
