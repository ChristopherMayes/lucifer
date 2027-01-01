---
title: "The radiation field"
short_title: Radiation field
tags: [explanation]
---

This page explains how the radiation field is represented and advanced. The field is a set of transverse planes on a grid, and a run follows one such field for each harmonic of its [field set](glossary.md#gl-field-set), with one polarization or two. [](#fig-rf-grid) shows the grid of a plane. Each plane is advanced over a step by diffraction and receives the source of the beam. A seed is a Gaussian mode at the entrance, and the slippage moves the field forward along the slices of the [window](glossary.md#gl-window). The page ends with the format in which a field is written.

:::{figure} figures/field-grid.svg
:label: fig-rf-grid
:width: 90%
:alt: Two square grids of points between minus the half width and the half width in x and in y, with the axes drawn as dashed lines through the origin. The grid of seven points on a side has a point at the origin, which is circled. The grid of eight points on a side has no point at the origin, and the circled point is half a cell from the origin toward positive x and positive y.
The transverse grid of one plane of the field, for an odd and for an even number of points $N$ on a side. The points are spaced by the cell $\Delta x$ from $-x_g$ to $x_g$ in each direction, where $x_g$ is the half width of the grid. The circle marks the point of index $\lfloor N/2\rfloor + 1$ in each direction, at which the on-axis intensity is reported ([](#sec-field)). The point is on the axis for the odd $N$, and it is half a cell from the axis in each direction for the even $N$. The numbers of points drawn are for the picture, and `docs/figures/radiation_field_figures.py` draws it.
:::

(sec-field)=
## The field solver

Under the [slice propagator](glossary.md#gl-propagator) each plane of the field is advanced over a step by the split-step Fourier method, and the source of the beam is added to it (`fel_field_step`). The transverse grid has $N$ points on a side and cells of size $\Delta x$. The paraxial kernel is formed once for each grid and each step (`fel_field_kernel_init`), on the wavenumbers that a discrete transform of $N$ points contains, which are the whole multiples of $\Delta k = 2\pi/(N\,\Delta x)$:

$$
  K_2(k_x,k_y) = -\,i\,\frac{k_x^2 + k_y^2}{2 k_s}, \qquad
  \tilde E \mapsto \tilde E\, e^{K_2\,\delta z}.
$$ (eq-k2)

The inverse transform follows, and the source is added to the plane in real space with the factor 2. Particle $j$ deposits $(\sin\theta_j + i\cos\theta_j)\, p_j$ on the four points of its cell with bilinear weights, where

$$
  p_j = \sqrt{f_{aw,2}(x_j,y_j)}\;\frac{s_w\, w_j}{\gamma_j}, \qquad
  s_w = \frac{f_c(h)\, Z_0\, \sqrt2\, c\;\delta z}{4\,\Delta x^2\,\Delta s} ,
$$ (eq-source)

and $\Delta s$ is the [slice spacing](glossary.md#gl-slice-spacing). For the fundamental $h = 1$, and a harmonic is deposited with its own coupling factor and with the phase $h\theta$ ([](#sec-field-set)). Equation [](#eq-source) is the form of the source for weighted [macroparticles](glossary.md#gl-macroparticle) and a field in V/m, and neither the rest energy nor $k_s$ appears in it. The quantity $\mathit{current}/n_{\mathrm{part}}$ of Genesis4 is the special case of $c\,w_j/\Delta s$ for equal weights.

The power of a plane is $P = \sum_{\mathrm{cells}}|E|^2\, \Delta x^2/(2Z_0)$. The on-axis intensity is $|E|^2/(2Z_0)$ at the point of index $\lfloor N/2\rfloor + 1$ in each direction. That point is on the axis for an odd $N$, and for an even $N$ it is displaced from the axis by half a cell in each direction ([](#fig-rf-grid)). For an even $N$ the axis lies at the centre of the square of the four nearest points, and the bilinear interpolation of a field $E_0\,e^{-r^2/w^2}$ at the axis is the mean of its values at those points, where $r^2 = \Delta x^2/2$. The mean is smaller than $E_0$ by the fraction $\Delta x^2/(2w^2)$, to the lowest order in $\Delta x/w$. The source of a particle on the axis is deposited on the same four points with equal weights, so that its projection on such a field is smaller by the same fraction. The energy of the field in the window is $U = \sum_i P_i\,\Delta s/c$.

Where the input file states neither [`field.grid_n_pts`](input-reference.md#param-wavefront-grid) nor `field.grid_half_width`, the grid is derived from the beam. The rms size $\sigma$ of the beam is evaluated from the emittances that the input file states, or from those of a bunch that is read from a file ([](#sec-window)), and from the matched Twiss parameters that the lattice states. It is the quadratic mean of the two planes, averaged over the FEL elements with their lengths as weights. The half width of the grid is $x_g = 9\sigma$, and the number of points $N$ is determined by the condition that the cell $\Delta x = 2x_g/(N-1)$ be at most $\sigma/7$:

$$
  x_g = 9\sigma, \qquad \Delta x \le \sigma/7, \qquad
  N \ge \left\lceil \frac{2x_g}{\sigma/7} \right\rceil + 1 = 127 .
$$ (eq-gridrule)

The least number of points is 127 for every beam, because $\sigma$ cancels between the two rules, and it is rounded up to 128, the next power of two. The quotient is the whole number 126, and the program subtracts a tolerance of $10^{-9}$ from it before it is rounded up, so that the number of points does not depend on the rounding of the arithmetic. A cell of a seventh of the beam size resolves the beam and the mode. A smaller cell increases the emission at wide angles ([](#sec-source-filter)) and leaves the power of the mode unchanged. Nine beam sizes contain the mode, and a larger half width has no effect. The two constants were chosen by measurement ([](startup-noise.md#sn-recommendations)). The rounding to a power of two allows one derived grid to be used on the CPU and on the [device](glossary.md#gl-device). It can only decrease the cell, because the half width is held. Where the input file states one of the two quantities, the other is derived from it: a stated half width retains the rule of the cell, with the smallest power of two that satisfies it, and a stated number of points retains the rule of the half width. A run that begins from a dump has the grid of the field file that it reads.

:::{dropdown} Genesis4 source
`fel_field_step` is transcribed from [`FieldSolverFFT::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L9) and [`FFT`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L64). The kernel of `fel_field_kernel_init` is that of [`FieldSolverFFT::init`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L117) without the filter. `fel_field_kernel_init` forms the wavenumbers directly in the order of the transform. Before release 4.6.16 Genesis4 formed them from an index that is displaced by half a unit on a grid of an even number of points ([](validation.md#val-the-transverse-grid)). The diagnostics of `fel_field_diag` follow [`DiagField::getValues`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Diagnostic.cpp#L718), in physical units. The scale of the source in the internal units, $f_c\,\mathit{vacimp}\,I\,k_s\,\delta z/(4\,\mathit{eev}\,n\,\mathit{dgrid}^2)$, becomes that of Eq. [](#eq-source) by the identity of [](#sec-units). The spectral propagator of [](spectral-field.md) has no Genesis4 original.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command) and [](validation.md#val-the-transverse-grid).

(sec-seed)=
## The seed field

Where the input file states a [`field.seed_power`](input-reference.md#param-wavefront-seed) $P$, the field at the entrance is a Gaussian mode on the axis with its waist at the entrance, the same in every plane:

$$
  E(r) = E_0\, e^{-r^2/w_0^2}, \qquad E_0^2 = \frac{4 Z_0 P}{\pi w_0^2} .
$$ (eq-seed)

Its wavelength is `field.lambda0` and its phase is constant over the plane. The waist $w_0$ is `field.seed_waist_size`. Where the input file does not state it, the program derives the waist for which the greatest part of the power of the seed is amplified.

In the exponential regime the field has the transverse distribution of the guided mode, whose form is determined by the balance of the gain with diffraction. For a beam without energy spread or emittance, whose density is proportional to $e^{-r^2/2\sigma^2}$, and for radiation at the resonance, the mode $E_m(r)\,e^{\mu z}$ satisfies

$$
  \mu E_m - \frac{i}{2k_s}\nabla_\perp^2 E_m = \frac{i\,\Gamma^3}{\mu^2}\, e^{-r^2/2\sigma^2} E_m, \qquad \Gamma = 2 k_u \rho ,
$$ (eq-guided-mode)

which reduces to the cubic equation $\mu^3 = i\,\Gamma^3$ of the one-dimensional theory for a wide beam. Where the mode is narrow compared with the beam, the density can be replaced by its expansion $1 - r^2/2\sigma^2$, and $\mu$ has approximately its one-dimensional value, for which $|\mu| = \Gamma$. The solution is then $E_m = e^{-a r^2}$ with

$$
  a^2 = \frac{k_s \Gamma^3}{4\sigma^2\mu^2}, \qquad |a| = \frac{\sqrt{k_s\Gamma}}{2\sigma} .
$$ (eq-mode-width)

The coefficient $a$ is complex, since the phase front of the mode is curved. The amplitude with which a seed excites the mode is proportional to the integral of $E\,E_m$ over the plane, so that the excited fraction of the power is proportional to $w_0^{-2}/|a + w_0^{-2}|^2$. This fraction is largest for $w_0^2 = 1/|a|$, which with $k_s = 2\pi/\lambda_s$ and $k_u = 2\pi/\lambda_u$ is

$$
  w_0^2 = \frac{\sigma}{\pi}\sqrt{\frac{\lambda_s\lambda_u}{2\rho}} .
$$ (eq-waist-limit)

A beam for which this waist is not small compared with $\sigma$ has a mode that extends to radii at which the expansion is not valid. The density of a Gaussian beam is larger there than its expansion, and the mode is wider than that of Eq. [](#eq-mode-width). The program therefore uses twice the value of $w_0^4$ that Eq. [](#eq-waist-limit) gives:

$$
  w_0^2 = \frac{\sigma}{\pi}\sqrt{\frac{\lambda_s\lambda_u}{\rho}} .
$$ (eq-waist-rule)

The factor of two was chosen by measurement, on lines whose beams range from wider than the mode to narrower than it ([](validation.md#val-seed-waist)). The waist of Eq. [](#eq-waist-rule) excites the mode with nearly the largest power on each of them, and the rms size of the beam itself does not. The result depends weakly on the waist. In the limit of Eq. [](#eq-waist-limit) the phase of $a$ is $-\pi/6$, and a waist that is too large or too small by a factor of two excites the mode with 0.62 of the largest power. The derived waist therefore need not be exact, and an error in $\rho$ enters it only as the fourth root.

The rms size $\sigma$ is the one from which the grid is derived ([](#sec-field)), and $\rho$ is the one from which the [slice spacing](glossary.md#gl-slice-spacing) is derived ([](#sec-window)), for a beam that the input file describes as for a bunch that is read from `beam.position_file`. A run from a dump reads its field from `field.file` and has no generated seed. A line with no FEL element has no gain, and a run with a seed on such a line must state the waist. A Gaussian seed of waist $w_0$ on a grid of half width $x_g$ has the fraction $\mathrm{erf}^2(\sqrt2\,x_g/w_0)$ of its stated power, which differs from 1 by about $10^{-5}$ for $w_0 = 4\sigma$ on a derived grid and is 0.91 for $w_0 = x_g$. The program does not correct for this loss, so that a wider seed requires a wider grid, which must be stated.

:::{dropdown} Implementation
`derive_seed_waist` of `src/fel_setup_mod.f90` evaluates Eq. [](#eq-waist-rule), and `generate_seed_field` of `src/fel_init_mod.f90` evaluates Eq. [](#eq-seed). Genesis4 has no counterpart of the first: its `waist_size` is 100 µm where the input file does not state it.
:::

(sec-slippage)=
## Time dependence and slippage

Under the [slice propagator](glossary.md#gl-propagator) the field record is a circular buffer over the index of the planes of the field. The slippage rotates the index, and no plane is copied. [Slice](glossary.md#gl-slice) $i$ of the beam is coupled to the plane

$$
  \mathrm{ifld}(i) = 1 + \mathrm{mod}(i - 1 + \texttt{first},\, n_{\mathrm{slice}})
$$ (eq-fieldindex)

of the record, and every operation that reads the record in the order of time, such as a diagnostic or a dump, uses the same map. The slices of the beam are not rotated, and keep their order in the window. The slippage accumulates in a running total $S$, in units of $\lambda_s$. Each step in an undulator adds

$$
  \delta_{\mathrm{slip}} = \frac{\delta z\,(1 + a_w^2)}{2\gamma_0^2\,\lambda_s},
$$ (eq-slipstep)

and whenever $|S| > 0.8\cdot\texttt{n\_wavelength}$ the record is rotated by one slice and $S$ decreases by `n_wavelength`. The plane that was coupled to the head of the window is set to zero and becomes the plane of the tail. Radiation thus leaves the window at its head, and a field of zero enters behind the bunch, so that the window is not periodic. For slippage in the backward direction the operations are reversed. [](#fig-rf-rotation) shows one rotation.

:::{figure} figures/field-rotation.svg
:label: fig-rf-rotation
:width: 90%
:alt: Two rows of eight boxes over the slices, from the tail at slice 1 to the head at slice 8, each box holding the index of a plane of the record. Before the rotation the indices are 3, 4, 5, 6, 7, 8, 1 and 2, and an arrow leads from the box of the head to the word bank. After the rotation the indices are 2, 3, 4, 5, 6, 7, 8 and 1, and the box of the tail, with the index 2, is empty and is labeled with a field of zero.
One rotation of the field record by the slippage. Each box is a slice of the window, and its number is the index of the plane of the record that Eq. [](#eq-fieldindex) couples to the slice. The rotation decreases `first` from 2 to 1, so that every plane is coupled to the next slice toward the head. The plane of index 2, which was coupled to the head, is kept in the escaped-field [bank](glossary.md#gl-bank) ([](#sec-stats)), is set to zero and is then coupled to the tail. The number of slices drawn is for the picture, and `docs/figures/radiation_field_figures.py` draws it.
:::

An [interlude](glossary.md#gl-interlude) adds nothing to $S$ at its own steps, but the particles are tracked through it. The interlude model of Genesis4 evaluates the term of the path length of Eq. [](#eq-interludetheta) of [](#sec-interlude) once in each element, and the [seam](glossary.md#gl-seam) of Bmad tracks each slice through the map of the element. In the seam the dependence of the path length on the momentum, which is $R_{56}$ and the corresponding transverse terms, therefore enters the $z$ of each particle and, by Eq. [](#eq-theta) of [](#sec-chart), its $\theta$, while the reference phase advances by `fel_phi0_rate`. The contribution of the interludes to the slippage is their length $L_z$, which is accumulated until an undulator follows. The last element of the run of interludes then receives $\lfloor L_z/(2\gamma_0^2\lambda_s)\rfloor + 1$ wavelengths of slippage. Where [`run.interlude_ds_step`](input-reference.md#param-global-interlude-ds-step) divides that element into $n$ pieces, each piece adds the fraction $1/n$ of the slippage of the element to $S$, so that the sum over the pieces is the slippage of the element, and the record is rotated after the piece in which $S$ passes a whole slice. The last element of the lattice receives the same expression in every case, so that it receives one wavelength where no interlude follows the last undulator. Genesis4 does the same, and the schedule retains the addition, because a schedule without it has one rotation fewer than that of Genesis4 ([](validation.md#val-mutations)).

The total $S$ is part of the state of the field. A field dump is written in the order of time, so that the index `first` does not appear in the file. The dump contains $S$ as the attribute `slippageResidual` of its group `lucifer/field`, in wavelengths of the fundamental and with its sign, because $S$ is negative after a rotation as often as it is positive. A continuation of a run (`run.continuation`) restores $S$, and its rotations then occur at the steps at which those of the uninterrupted run occur. If $S$ began at zero, every later crossing of the threshold would be displaced by the value that was lost. The two schedules might later have the same number of rotations, but the field would in the meantime have been coupled to other slices. A continuation from a file without the attribute is refused. A run that is *not* a continuation does not use the attribute, prints a message, and begins its record at the boundary of a slice. A value whose magnitude is `n_wavelength` or more is refused in both cases ([`run.continuation`](input-reference.md#param-global-continuation)).

Under the spectral propagator, `field.propagator = "spectral"`, the window is transformed along the slices as well ([](spectral-field.md#spectral-what-changes)). Each frequency then diffracts at its own wavenumber $k_0 + \kappa$, and the slippage is the [phase ramp](glossary.md#gl-ramp-phase) $\exp(-i\kappa\delta)$, which is continuous and has neither a threshold nor a rotation. The field is then at no time a fraction of a slice behind the beam, whereas the rotation leaves it up to a slice behind between two crossings of the threshold. Because the transform is periodic, the window is followed along $\tau$ by a [pad](glossary.md#gl-pad) of 4 free planes and by an absorbing layer of 12 planes with a $\cos^2$ profile. The escaped-field [bank](glossary.md#gl-bank) takes its planes from the first plane of the pad, each time the accumulated slippage passes a whole plane of the field ([](spectral-field.md#spectral-bank)). A step slips the field by at most one slice in one pass, and the slippage of an interlude is applied in such passes. A field dump has a `slippageResidual` of 0 under this propagator. Backward slippage is refused under it, as it is with the bank.

:::{dropdown} Genesis4 source
`fel_apply_slippage` is [`Control::applySlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Control.cpp#L158) for one node with shared memory, on which the exchange between the MPI nodes is the identity. The schedule of `fel_setup_slippage` is from [`Lattice::calcSlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L153), with the addition at the end of the line ([lines 191 to 193](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L191-L193)). The running total $S$ is the `accuslip` of Genesis4. The escaped-field bank, the pulse file and the spectral propagator have no Genesis4 original.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command), and those of the spectral propagator in [](validation.md#val-spectral).

(sec-vector)=
## Two polarizations

The radiation has the pair of envelopes $(\hat E_x, \hat E_y)$ in three cases: where an FEL element has a tilt, where the seed is polarized in $y$, and where the field that is read from a file has both components. In every other case $\hat E_y$ is not allocated, and the arithmetic of the run is that of one component, so that each [tier](glossary.md#gl-tier) of the [validation suite](glossary.md#gl-validation-suite) is reproduced in every bit. The diffraction acts on each polarization separately. The power and the intensity are the sums $|\hat E_x|^2 + |\hat E_y|^2$.

Each averaged element has a polarization vector $\hat p$ of two components, which is $(\cos t, \sin t)$ for a planar element of tilt $t$ and $(1, +i)/\sqrt2$ for a helical element. Its kick is evaluated from $E_{\mathrm{eff}} = \hat p^\dagger\!\cdot\!(\hat E_x,\hat E_y)$, and its deposit is $\hat p\,S$, which reduces to the scalar convention where one polarization is present. The handedness of the helical vector is determined by the field of the undulator. The potential $a = a_0(\cos k_u s, \sin k_u s)$ rotates the velocity counterclockwise along $s$, as the `helical_model` field of Bmad does. The physical field of a component is $\mathrm{Re}[-i\hat E_c e^{i\Psi}]$, and the phase of the carrier decreases with time, so that the pair which rotates with the electron is $(1, +i)$.

The unaveraged model requires no polarization vector. Its kinetic momenta are real, and each component of the momentum does work on, and deposits into, its own component of the field. The field of an element with a tilt is the analytic potential without the tilt, evaluated in the rotated frame. The Lorentz force selects the handedness without a vector, and a seed of the opposite handedness leaves the beam without a modulation. The scalar envelope of a helical undulator is the combination $(\hat E_x - i\hat E_y)/\sqrt2$ that rotates with the electron, and the scalar and the vector representations agree to rounding in a run from noise ([](validation.md#val-two-polarizations-vector-radiation)).

The levels at which the statements of this section are checked are recorded in [](validation.md#val-two-polarizations-vector-radiation).

(sec-field-set)=
## The field set and harmonic radiation

The [walk](glossary.md#gl-walk) advances an ordered set of radiation fields (`fel_field_struct`), each with its harmonic number, its [wavefront](glossary.md#gl-wavefront), its state of slippage and its bank of escaped light. The first member is always the fundamental, with respect to which the ponderomotive phase, the advance of the reference phase and the schedule of the slippage are defined. The set is the list [`field.harmonics`](input-reference.md#param-wavefront-harmonics) of the input file.

The field of harmonic $h$ has the wavelength $\lambda_1/h$, and it enters the physics in three places. The first is its coupling factor $f_c(h)$ of [](#sec-coupling), which vanishes for every harmonic of a helical undulator. The second is the phase $h\theta$, which is evaluated at each stage of the Runge-Kutta method in the kick and which is the phase of the deposit. The third is its own diffraction kernel and its own account of the escaped light, at $\lambda_1/h$. With the field in V/m no further factor appears. The factors $k_{s,h}$ that Genesis4 applies to each field in the kick and in the deposit are the conversion of that field to its internal units ([](#sec-units)).

All the fields share the window. The states of slippage therefore advance in wavelengths of the fundamental, and the records are rotated together. A harmonic field begins at zero and grows from the bunching of the beam, or it is read from a file. A set of one member is the walk without harmonics, in every bit. Two combinations are refused: harmonic fields together with two polarizations, and harmonic fields together with an unaveraged element, whose model has the envelope of the fundamental alone.

:::{dropdown} Genesis4 source
The convention for the harmonics is that of Genesis4. The phase $h\theta$ enters the kick of `fel_ode_multi` at each stage of the Runge-Kutta method as in [`BeamSolver::ODE`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L144), in its sum $\sum_i r_i e^{-ih_i\theta}$, and it is the phase of the deposit as in [`FieldSolver.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolver.cpp#L30), in its $\theta_h = h\,\theta$. The record of every harmonic is rotated with the slippage of the fundamental, which is the one `sample` of [`Control.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Control.cpp#L183). The field set of `fel_field_struct` corresponds to the `vector<Field*>` of Genesis4.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-harmonic-fields-and-the).

(sec-openpmd)=
## The openPMD wavefront

A dump of the radiation has one format, the `Wavefront` extension of openPMD (`EXT_Wavefront.md`, on the branch `upcoming-2.0.0` of the standard). The file has the ending `.wf.h5`, and the file of harmonic $h$ has `-h<h>` in its name. The escaped-field bank and the pulse are written in the same format ([](#sec-stats)). The text of the standard is the authority, and the validation suite compares the attributes of a written file with that text independently of the routine that writes them. A `field.file` that is not openPMD is refused, and `tests/scripts/convert_genesis.py` converts a field dump of Genesis4 in either direction. A field that is read for a harmonic is assigned to the member of the field set whose photon energy it states, and a file that corresponds to no member is refused.

The text of the extension leaves six properties of the file open. The table states how each is written, and [](generated/layouts.md) gives the resulting layout. The openPMD-beamphysics package writes and reads the same choices.

| property | how it is written |
|---|---|
| the mesh record `electricField` | The components `x` and `y` are complex, as compounds $\{r,i\}$ in V/m, and both polarizations are in one file. The component `z` is not written, because the field is paraxial. |
| the required attributes | They are on the mesh record. The heading of the extension places them there and its body names the series: the record is chosen because `photonEnergy` belongs to a field. |
| `photonEnergy` | It is $h_{\rm Planck} c/\lambda$ in joules, and it identifies the harmonic. |
| `temporalDomain` and `spatialDomain` | They are `time`, for a field in V/m, and `r`. Every other value is refused. |
| the axis of the slices | It is an axis of the mesh, because the slices are simultaneous and an iteration is not a time. The stored order is $(z,y,x)$, which `axisLabels` declares, and which Fortran and numpy both read without a copy. A file has one iteration. |
| the harmonics | Each harmonic has its own file, because the extension fixes the name of the record. |

The levels at which the statements of this section are checked are recorded in [](validation.md#val-harmonic-fields-and-the).
