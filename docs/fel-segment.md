---
tags: [how-to]
---

(ug-segment)=
# Write an undulator as an FEL segment

The input file has no key for an undulator. An [FEL segment](glossary.md#gl-fel-segment) is an `undulator` or a `wiggler` element of the Bmad lattice whose attribute `fel_method` is `averaged` or `unaveraged`, and every parameter of the segment is an attribute of that element. This page gives the element, the choice of the method, and the examples from which a lattice may be begun. The attributes are defined in [](input-reference.md#lattice-attributes), and what the program derives from them is explained in [](#sec-element).

## Write the element

The element of the lattice of the examples is

```
UND: undulator, l = 3.99, l_period = 0.015, field_calc = helical_model, &
     b_max = 0.84853 * (twopi / 0.015) * m_electron / c_light, &
     fel_method = averaged, ds_step = 0.045
```

- `l` and `l_period` are the length of the segment and the period of the undulator.
- `field_calc` is `helical_model` or `planar_model`.
- `b_max` is the peak field, in tesla. The rms undulator parameter $a_w$ follows from it and from the period by Eq. [](#eq-awmap). A lattice that is to have a stated $a_w$ writes `b_max` as an expression in the constants of Bmad, as the element above does for $a_w = 0.84853$. The expression for a planar element has the additional factor `sqrt(2)`. The $a_w$ that the program evaluates from the attribute differs from the stated one by one unit in the last place ([the record](validation.md#val-rounding-kept)).
- `ds_step` or `num_steps` states the integration step. Where a segment states neither, the step is derived from the gain.
- `fel_method` selects the method, which the next section describes.

The offsets `x_offset` and `y_offset`, the `tilt` and the transverse wavenumber `kx` of a planar element, and the kicks `hkick` and `vkick` are read as well, and each acts as it does in the tracking of Bmad.

The attributes are examined when the run is set up, and a segment that cannot be tracked as written is refused with a message that names the element ([](#sec-element) lists the cases). One case is a lattice that Bmad accepts without a message: a segment with no `b_max` is to Bmad an element without a field. A superimposed element is placed between segments, since one that divides a segment is refused.

(ug-methods)=
## Choose the method

| `fel_method` | the model | when it is chosen |
|---|---|---|
| `averaged` | The equations of motion averaged over an undulator period, with the transverse maps of the `bmad_standard` tracking of Bmad ([](averaged-model.md)). | It is the method of a production run. |
| `unaveraged` | The integration of each particle through the field of the undulator by the fourth-order Runge-Kutta method, with no average over a period and no resonance approximation ([](unaveraged-mode.md)). The coupling factor is not among its inputs. | It is chosen where the motion within a period matters: for a current with harmonic content, for a coupling that assumes no polarization, and for the [ledger](glossary.md#gl-ledger) of the energy that the beam and the field exchange. It is also an independent test of the averaged method, since the two methods share no approximation. A step takes more than an order of magnitude more run time than a step of the averaged method ([the record](#val-unaveraged-kept)). |

The attribute is written on one element, `fel_method = unaveraged`, or on a class of elements, `undulator::*[FEL_METHOD] = unaveraged`, and elements of the two methods may stand in one line. A class statement selects elements by their key, so that `undulator::*` does not select a segment that is written as a `wiggler`, and Bmad gives no message when a class statement selects no element. An element whose `fel_method` is `off`, which is the default, is not an FEL segment, and Bmad tracks it with the elements between the segments ([](#sec-seam)).

Three keys of the input file act on every segment of a method. `run.transport_model = "genesis"` selects the transverse maps of Genesis4 for the averaged method, which the comparisons with Genesis4 require and a production run does not set ([the input reference](input-reference.md#param-global-transport-model), [](validation.md#val-transport-maps)). [`run.unaveraged_steps_per_period`](input-reference.md#param-global-unaveraged-steps-per-period) and [`run.unaveraged_ramp_periods`](input-reference.md#param-global-unaveraged-ramp-periods) set the [substeps](glossary.md#gl-substep) and the entrance ramp of the unaveraged method.

## Begin from an example

The lattice `examples/aramis.bmad` is a line of twelve segments with the element above, and most of the examples call it ([](generated/examples/examples.md)). Two examples show a line whose segments differ. In [`taper`](generated/examples/taper.md) the undulators of the last two cells have a second definition with a `b_max` that is lower by 0.4%, and the page of the example records the power at the exit beside that of the line without the taper. In [`mixed_line`](generated/examples/mixed_line.md) segments of the two methods stand in one line.
