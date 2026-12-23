---
title: "Between undulator segments"
short_title: Between segments
tags: [explanation]
---

This page explains what happens to the beam and to the field between two undulator segments. The beam is tracked by Bmad through the elements of the lattice, the field is propagated in free space over the same length, and the phase of the beam relative to the field at the next segment follows from the mode of time tracking of Bmad and from the geometry of the line. [](#fig-bs-paths) shows the two paths through a straight break and through a chicane.

:::{figure} figures/break-paths.svg
:label: fig-bs-paths
:width: 95%
:alt: Two rows, each with two undulators and a break between them. In the row of the straight break the path of the light and the path of the beam run side by side along the axis, and the length of the break is marked as L. In the row of the chicane the light runs straight along the axis, labeled as the chord, and the beam leaves the axis at a first bend, runs parallel to it between a second and a third bend and returns to it at a fourth bend, labeled as the arc of the reference orbit.
The path of the beam and that of the light between two undulator segments. In a straight break of length $L$ the two paths coincide, and they are drawn apart. In a chicane the beam follows the arc of the reference orbit through the bends, and the light follows the chord between the faces of the two undulators. The arc less the chord is the delay of the chicane ([](#sec-phasing)). The lengths and the number of bends drawn are for the picture, and `docs/figures/between_segments_figures.py` draws it.
:::

(sec-seam)=
## The seam

Outside the FEL elements the beam is tracked by Bmad, which is the default of [`run.interlude_model`](input-reference.md#param-global-interlude-model). Each [slice](glossary.md#gl-slice) is copied into a bunch of Bmad without a transformation, because the stored coordinates are those of Bmad, and the $p_0c$ of the element is compared with that of the beam. `track1_bunch` tracks the bunch. The field is propagated over the same length by `wavefront_drift`, or by `fel_spectral_drift` under the [spectral propagator](glossary.md#gl-propagator). The reference phase advances by Eq. [](#eq-phi0rate) of [](#sec-chart) with the reference wavenumber $k_s/(2\gamma_0^2)$ of a drift, once for each element, or once for each piece of an element that `run.interlude_ds_step` divides. An element of zero length is omitted from the [walk](glossary.md#gl-walk) only where Bmad tracks it as the identity: an element of a type without a field, such as a marker, a drift, a pipe, an instrument or a monitor, that has no kick, no multipole, no aperture and no wake that can act. A thin kicker, a multipole, a patch and a cavity of zero length are tracked. Under absolute time tracking the phase between the beam and the light is in addition retained across the element ([](#sec-phasing)).

The reference energy is that of the lattice, $\gamma_0 = E_{\mathrm{tot}}/m_ec^2$ at the beginning element, and the input file has no key for it. The parameters of each FEL element are likewise attributes of the lattice ([](#sec-element)). The input file states the quantities that belong to a run and not to an element, among them the wavelength `field.lambda0` and the harmonics of the [field set](glossary.md#gl-field-set).

The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command).

(sec-phasing)=
## Phasing between segments

The phase of the beam relative to the field between two undulator segments depends on the mode of time tracking of Bmad. In the relative mode, which is the default (`absolute_time_tracking` false), each segment begins at the phase of resonance. A change of the gap between two segments by a fraction of $2\gamma^2\lambda$, the length over which a drift slips the beam by one wavelength, does not change the bunching phase at the entrance of the next segment. Genesis4 behaves in the same way ([](validation.md#val-phasing-between-segments-measured)). The reason is that the reference phase moves with the beam: `fel_phi0_rate` follows the beam through a drift, and the rotations of the [window](glossary.md#gl-window) are whole wavelengths, which do not change the phase of the carrier. The fractional slip $k_s L/(2\gamma^2)$ of the beam relative to the light therefore does not enter the coupling. The routine [`calcSlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L174-L175) of Genesis4 contains statements, disabled as comments, that would apply that fraction to $\theta$.

:::{prf:example} The length of one wavelength of slip
:label: ex-phasing-turn
The [Benchmark1-SASE line](glossary.md#gl-aramis) has $\gamma_0 = 11357.82$ and $\lambda = 0.1$ nm. The length is $2\gamma^2\lambda = 25.8$ mm.
:::

A segment is displaced from the phase of resonance by the `z_offset` of its undulator, which is the misalignment attribute of Bmad and includes the offset of a girder. The phase of resonance is defined at the nominal position of the element. A displacement $\delta$ therefore adds the entry phase $\Delta\phi = -2\pi\,\delta/(2\gamma^2\lambda)$, which is removed again at the last step of the element. The break downstream is shorter by $\delta$, and the elements downstream remain at their nominal phase. The phase is removed before the [slice migration](glossary.md#gl-migration) of that step, because the migration compares the phase of each particle with the interval of its slice, and an assignment made with the displaced phase would be wrong once the nominal phase is restored. The sign is that of the phase shifter of Genesis4, $\theta \to \theta - \phi$. The dependence of the bunching phase and of the exit power on the displacement agrees with the analytic slope and with a scan of the `PHASESHIFTER` element of Genesis4 ([](validation.md#val-phasing-between-segments-measured)).

In the absolute mode, which `bmad_com[absolute_time_tracking] = T` in the lattice selects and which has no key in the input file, the [walk](glossary.md#gl-walk) retains the true phase of the carrier across each break: $\varphi_0$ decreases by $2\pi L/(2\gamma^2\lambda)$ over an [interlude](glossary.md#gl-interlude) element of length $L$. The phase between the segments then follows the true distances, as in a recirculating linac. A break of the wrong length detunes the next segment, and the displacement of an element changes its phase. A scan of the gap in the absolute mode reproduces the scan of `z_offset` in the relative mode.

A chicane is a break whose elements bend the reference orbit, which are sector bends and patches. The beam follows the bent orbit, and the radiation travels straight ([](#fig-bs-paths)). The path of the light is therefore the chord between the faces of the two adjacent undulators, which is obtained from the floor coordinates `ele%floor` of the lattice, whereas the coordinate $z$ of a particle is measured along the arc of the reference orbit. The delay, which is the arc less the chord, is applied as rotations of the window by whole wavelengths at the last element of the break, as Genesis4 treats a chicane, and in the absolute mode its phase of the carrier is applied as well. The drift of the light is shortened by the delay. In the relative mode the fraction of a wavelength of the delay is omitted. A chicane therefore sends $\lfloor \mathrm{delay}/\lambda \rfloor$ more slices to the [bank](glossary.md#gl-bank) than a straight break of the same arc.

Only a closed bump leaves the light on the axis of the next undulator. The orientations of the floor coordinates and the direction of the chord are tested, and every other geometry is refused. Bends and patches are refused under the interlude model of Genesis4, whose drifts and quadrupoles cannot represent them. A `z_offset` that exceeds the break upstream of its element is refused, as is a `z_offset` on the first FEL element, which has no break upstream.

The levels at which the statements of this section are checked are recorded in [](validation.md#val-phasing-between-segments-measured).
