---
title: "Tracking without averaging"
short_title: Unaveraged mode
tags: [explanation]
---

This page explains the unaveraged mode, in which the particles are integrated through the field of the undulator itself, with no average over a period. It gives the [substep](glossary.md#gl-substep), the kick and the source, the energy of a record step and its [ledger](glossary.md#gl-ledger), the spontaneous emission that the model contains, and the measurement of the coupling factor that the model makes.

(sec-unaveraged)=
## The unaveraged mode

The unaveraged model (`fel_unaveraged_mod`), which `fel_method = unaveraged` selects for an element ([](#sec-element)), integrates the particles through the field of the undulator itself, and the radiation acts on them as a kick at each [substep](glossary.md#gl-substep). The model contains no average over a period and no resonance approximation. It retains the field on a grid and the Lorentz force, where the MINERVA code of Freund and van der Slot expands the field in modes. A step of the model requires more than an order of magnitude more run time than a step of the averaged model ([](validation.md#val-unaveraged-kept)). In return the model contains what the averaged map does not: the oscillation of the electron within a period, an account of the energy that the beam loses, a coupling that assumes no polarization, and a current with arbitrary harmonic content.

The model is also an independent test of the averaged model. Each quantity that the averaged map takes as an input, namely the coupling factor $f_c(h)$, the transverse factor $f_{aw}$ and the behavior at the ends of a segment, results from the unaveraged dynamics, so that in this model it is measured. The two models share no approximation. No routine of the averaged coupling is called from the unaveraged model, and the [validation suite](glossary.md#gl-validation-suite) searches the source for such a call. The model measures its agreement with Eq. [](#eq-fc) of [](#sec-coupling) and does *not* use that equation.

The kick and the deposit of the model resolve the whole current of the oscillation of each particle. A beam that has physical shot noise therefore radiates continuously into the band of the slowly varying envelope and loses the corresponding energy. The averaged model does not contain this spontaneous emission as a loss of the beam, because it imposes the shot noise once, when the beam is loaded. A load of [beamlets](glossary.md#gl-beamlet) without imposed noise does not show the effect, since the beamlets cancel the shot noise. The radiation of one undulator in this model is compared with the closed forms of undulator radiation in [](undulator-spectrum.md#und-unaveraged).

As in the averaged model, the slices are advanced in parallel, and the results are identical in every bit for every number of threads, because each [slice](glossary.md#gl-slice) has private state and the sum of the energies is taken in a fixed order.

(sec-unavg-step)=
### The substep

The substep $\delta$ is $\lambda_u/20$ by default, and fewer than 10 substeps in a period are refused ([`run.unaveraged_steps_per_period`](input-reference.md#param-global-unaveraged-steps-per-period)). The lower bound rests on the convergence of the measured coupling factor with the number of substeps ([](validation.md#val-the-unaveraged-mode-fc)), and it agrees with the range of 10 to 30 steps in a period that the publications on MINERVA report. Each substep is a symmetric (Strang) splitting: half of the magnetic push, the kick of the radiation and the deposit of the source at the midpoint, and the second half of the magnetic push. The source is added to the plane of the record from which the kick was evaluated, and the sum is then propagated by the diffraction of Eq. [](#eq-k2) of [](#sec-field), with the factor 2 of the source of [](#sec-field). [](#fig-um-substep) shows the substeps of a segment.

:::{figure} figures/substep-splitting.svg
:label: fig-um-substep
:width: 95%
:alt: Four vertical lines mark the planes from the entrance to the exit of a segment of three substeps. In the row of the beam each substep has an arrow for half a push, a point at the midpoint and an arrow for the second half of the push. In the row of the field a circle at each midpoint is a plane M, joined to the next by an arrow labeled D h. At each midpoint an arrow labeled kick rises from the plane to the beam and an arrow labeled 2 S descends from the beam to the plane. An arrow labeled D h over 2 leads from the field at the entrance to the first midpoint, and an arrow labeled D minus h over 2 leads from a fourth midpoint beyond the exit back to the field at the exit.
The substeps of an unaveraged segment. In each substep the particles receive half of the magnetic push, the kick of the radiation at the midpoint and the second half of the push. The record holds the field at the midpoints, $M_n$. The kick is evaluated from $M_n$, the source $2S_n$ is added to the same plane, and the sum is diffracted over a whole substep to the next midpoint ([](#sec-unavg-kick)). The field is transported by half a substep from the entrance plane to the first midpoint, and from the midpoint beyond the exit back to the exit plane. The number of substeps drawn is for the picture, and `docs/figures/unaveraged_mode_figures.py` draws it.
:::

The magnetic push is the classical fourth-order Runge-Kutta method, applied to the equations of motion in $z$ for the kinetic momenta $u = \gamma\beta$:

$$
  \frac{du_x}{ds} = b_y - \frac{u_y b_z}{u_s},\quad
  \frac{du_y}{ds} = -b_x + \frac{u_x b_z}{u_s},\quad
  \frac{d\tau}{ds} = \frac{\gamma}{u_s} - \frac{1}{\beta_0},\quad
  u_s = \sqrt{\gamma^2 - 1 - u_\perp^2}.
$$ (eq-unavgode)

Each term of the rate of $\tau$ exceeds one by a quantity of order $1/\gamma^2$. Their difference, formed as it is written, has a rounding error of $2^{-53}$ of one and not of the slippage. Over a stage of length $\delta$ this is an error of the phase of order $2^{-53}\,k_s\delta$, which differs from particle to particle. The routine `unavg_ode` therefore evaluates each term less one in closed form,

$$
  \frac{\gamma}{u_s} - 1 = \frac{1 + u_\perp^2}{u_s\,(\gamma + u_s)},\qquad
  \frac{1}{\beta_0} - 1 = \frac{1}{\hat P_0\,(\gamma_{0b} + \hat P_0)},
$$ (eq-unavgrate)

in the notation of Eq. [](#eq-phi0rate) of [](#sec-chart), and the rate is the difference of two quantities of the magnitude of the slippage. The energy $\gamma$ is constant in the push, because a magnetic field does no work, and it changes only in the kick.

The field of the undulator enters through $b = \nabla\times a$, where $a = eA/m_ec$. The potential of a planar undulator is $a_x = a_0\, g(s) \cos(k_u s)\cosh(k_u y)$ with $a_0 = \sqrt2\,a_w$, and that of a helical undulator is $(a_x, a_y) = a_0\, g(s)\,(\cos k_u s, \sin k_u s)\,(1 + k_u^2 r^2/4)$ with $a_0 = a_w$. Both are models for the neighborhood of the axis, and the focusing that results from their average over a period is that of [](#sec-natfocus). An element with an offset, with a `kx` or with a kick has the more general potential of [](#sec-element).

The envelope $g(s)$ rises as $\sin^2$ over $n_{\mathrm{ramp}}$ periods at the entrance of the element and falls in the same way at its exit ([`run.unaveraged_ramp_periods`](input-reference.md#param-global-unaveraged-ramp-periods)). It is continuous in value and in slope, and the terms in $g'$ are retained in $b$. The oscillation of the electron therefore grows adiabatically and vanishes at the ends of the segment, where the kinetic momentum of this model and the averaged momentum of the averaged model are the same quantity. Inside the segment they differ, and the beam has a flag (`quiver_in_px`) that is set there. The step of the averaged model, the conversion of a slice to a bunch of Bmad and the entry of the unaveraged model test the flag. An undulator without [ramps](glossary.md#gl-ramp-end) would leave a spurious transverse momentum of $K/\gamma$ in the beam at its exit. For this reason the absence of a stated ramp is not read as a hard edge, and a hard edge is obtained only by the explicit value that the key defines. [](#fig-um-ramp) shows the field of an entrance ramp and the motion of a particle through it.

:::{figure} figures/entrance-ramp.svg
:label: fig-um-ramp
:width: 85%
:alt: Three panels over the distance from zero to five undulator periods, of which the first two are shaded as the ramp. In the first panel the field oscillates between two dashed envelopes that rise smoothly from zero to one over the ramp. In the second panel the transverse momentum, and in the third the position, oscillate with an amplitude that grows from zero over the ramp, and beyond the ramp each oscillates about zero with a constant amplitude of one.
The entrance ramp of a planar undulator with $n_{\mathrm{ramp}} = 2$, for a particle that enters on the axis without transverse momentum. The panels show the field $b_y$ on the axis between the envelopes $\pm g(s)$, the kinetic momentum $u_x$ and the position $x$ of the particle, each in the unit of its amplitude in the full field. The momentum and the position grow with the envelope, and beyond the ramp both oscillate about zero. `docs/figures/unaveraged_mode_figures.py` evaluates the potential of the planar undulator on the axis and draws the curves, with $u_s$ held constant.
:::

The ramps have two effects on a segment. An electron in a ramp oscillates with a smaller amplitude and therefore slips less than it does in the full field. The model compensates this deficit by a displacement in $z$ at the entrance and at the exit of the segment (`unavg_ramp_phase_jump`), which for the $\sin^2$ envelope is $\tfrac58\, l_{\mathrm{ramp}}\, a_w^2/(2\hat P^2)$ at each end. The ramps also shorten the length over which the field of the undulator is coupled to the beam, which reduces the gain of a segment in proportion to the length of the ramps. This second effect is physical, because the field of the undulator is weaker in a ramp, and it is not compensated ([](validation.md#val-the-unaveraged-mode-fc)).

(sec-unavg-kick)=
### The kick and the source

The optical phase is $\Psi = (\varphi_0 - k_u s) - k_s\tau$, where $\varphi_0$ is the reference phase of [](#sec-chart). The reference phase advances at the rate of the averaged model, so that the diagnostics of the two models are comparable, and the term $k_u s$ is subtracted because the particles of this model follow $\cos k_u s$ explicitly. With the phasor $W = -i\hat E\, e^{i\Psi}$ and with the current in the basis of the polarization, which is $\hat\jmath = u_x$ for a planar undulator and $(u_x - iu_y)/\sqrt2$ for a helical one, the kick and the source are

$$
  \frac{d\gamma}{ds} = -\frac{\mathrm{Re}[W \bar{\hat\jmath}\,]}{u_s\, m_e},
  \qquad
  \mathrm{src} \mathrel{+}= i\,e^{-i\Psi}\,\hat\jmath\;
     \frac{Z_0\, c\,\delta}{2\,\Delta x^2\,\Delta s}\,\frac{w}{u_s}.
$$ (eq-unavgkick)

The source is the deposit of Eq. [](#eq-source) of [](#sec-field) without the coupling factor and with the actual current of the oscillation in its place. The factor $1/u_s$ stands where the averaged model has the $1/\gamma$ of Genesis4. With $1/u_s$ the kick and the source are dual terms of one wave equation. Both are formed from the same $u_s$, the same operands and the same bilinear weights, and the source is added to the plane from which the kick was evaluated before the unitary diffraction, $E' = D(E + 2S)$. The coherent exchange of energy then cancels identically in the sum of the energies of the beam and of the field, and only the spontaneous emission and the rounding remain in the [ledger](glossary.md#gl-ledger). The limit of the average over a period changes by a relative amount of order $1-\beta_\parallel$ in the exchange of $1/\gamma$ for $1/u_s$. The average of the pair over a period reproduces the coupling factor of [](#sec-coupling), in which the difference of the Bessel functions arises from the longitudinal oscillation of the electron in a planar undulator.

The order of the two operations is essential. If the source were added after the diffraction, $E' = DE + 2S$, the beam would lose the cross term with $E$ while the record would gain the cross term with $DE$. The difference, $4\,\mathrm{Re}\langle (D-I)E, 2S\rangle$, is of first order in the diffraction phase of a substep and is halved when the substep is halved.

The plane of the record that is stored is the field at the midpoint of the substep, $M_n = D_{h/2}E(z_n)$, which advances as $M_{n+1} = D_h(M_n + 2S_n)$, since two successive half diffractions of the symmetric splitting combine into a whole one. The scheme is of second order only if the record is transported to the midpoint at the entrance of the segment and back to the plane at its exit, by $D_{\pm h/2}$ once each ([](#fig-um-substep)). The field that a segment receives is defined on its entrance plane, and the field that it delivers is used on its exit plane. Without the two transports the particles would interact with a field half a substep from their position, and the exit plane would receive a field half a substep beyond it, which are errors of first order. With them a refinement of the substep at a fixed grid converges at second order in the field and at fourth order in the energies of the particles, the push being of fourth order ([](validation.md#val-the-unaveraged-mode-fc)). A frame that is written inside the segment is transported back by the same half substep for the output, so that it contains the field of the plane that it names.

(sec-unavg-energy)=
### The energy of a record step

The stored coordinate is the $p_z$ of Eq. [](#eq-kinematics) of [](#sec-chart), and the push is integrated in $\gamma$. A kick changes $\gamma$ by a quantity that is small compared with $\gamma$, so that a sum of kicks formed in $\gamma$ itself would be rounded at $2^{-53}\gamma$ at every kick, and the conversion $p_z = (\hat P - \hat P_0)/\hat P_0$ at the exit would return that rounding to the stored coordinate. The push requires $\gamma$ only to its own rounding, and $\gamma$ receives each kick. The routine `fel_unavg_step` holds in addition the energy at the entry of the record step, $\gamma_{\mathrm{in}}$, and the sum $\Delta\gamma$ of the kicks of the step, which is accumulated as a separate number. At the exit the stored coordinate gains

$$
  \Delta p_z = \frac{\hat P - \hat P_{\mathrm{in}}}{\hat P_0}
             = \frac{\Delta\gamma\,(\gamma + \gamma_{\mathrm{in}})}{(\hat P + \hat P_{\mathrm{in}})\,\hat P_0},
  \qquad \hat P = \sqrt{\gamma^2 - 1},\quad \hat P_0 = \frac{p_0}{m_e c},
$$ (eq-unavgenergy)

which follows from $\hat P^2 - \hat P_{\mathrm{in}}^2 = \gamma^2 - \gamma_{\mathrm{in}}^2$ and contains no difference of nearly equal numbers. The rounding of $\gamma$ enters only the ratio $(\gamma + \gamma_{\mathrm{in}})/(\hat P + \hat P_{\mathrm{in}})$. The change of the energy over a record step is then held to the rounding of $p_z$, which is smaller than the rounding of $\gamma$ by the ratio of $|p_z|$ to one. The loss of energy to radiation under the switches of `bmad_com` is added to $p_z$ in the same form. The averaged step converts $\gamma$ to $p_z$ directly ([](#sec-chart)), and its rounding is that of $\gamma$.

(sec-ledger)=
### The energy ledger

The ledger is the file `<out_root>.ledger.txt`, to which a row is written at each record of the run. It records the terms of the sum

$$
  E_{\mathrm{beam}} + U + U_{\mathrm{esc}} - U_{\mathrm{sp}} + E_{\mathrm{rad}},
$$ (eq-ledger)

$$
  E_{\mathrm{beam}} = \sum_j w_j\,(\gamma_j - \gamma_0)\, m_e, \qquad
  U = \sum_{\mathrm{slices}} P\,\Delta s/c,
$$

which is conserved, where $P$ is the power of [](#sec-field). The energy of the beam is stored relative to the reference energy, so that its change from one record to the next is not the difference of two large sums ([](#sec-numerics)). The term of a particle is formed from its stored coordinate as $\gamma_j - \gamma_0 = \hat P_0^2\, p_{z,j}\,(2 + p_{z,j})/(\gamma_j + \gamma_0)$, which follows from $\gamma_j^2 - \gamma_0^2 = \hat P_j^2 - \hat P_0^2$ and whose rounding error is that of $p_z$ and not that of $\gamma$. The ledger also contains the sum of the kicks, as a second evaluation of the change of the energy of the beam.

The [window](glossary.md#gl-window) is an open system, because light leaves it at its head. $U_{\mathrm{esc}}$ is the energy that the slippage has transported out of the window, which under the [slice propagator](glossary.md#gl-propagator) is added at each rotation of the record. Under the spectral propagator the energy in the [pad](glossary.md#gl-pad) is included in $U$, and $U_{\mathrm{esc}}$ is the energy that the absorbing layer has removed ([](#sec-slippage)). $U_{\mathrm{sp}}$ is the accumulated energy of the deposits, $\sum|\Delta E_{\mathrm{src}}|^2$. It is the one term of the energy of the field that the duality of the kick and the deposit does not take from the beam, and physically it is the spontaneous emission of a substep. $U_{\mathrm{esc}}$ vanishes in a steady state, and $U_{\mathrm{sp}}$ does not. A deposit is proportional to the substep $\delta$, so that the sum of $|\Delta E_{\mathrm{src}}|^2$ over the $L/\delta$ substeps of a length $L$ is proportional to $\delta$. The sum $E_{\mathrm{beam}} + U$ of the first two terms alone is therefore conserved to first order in the substep, and the sum of Eq. [](#eq-ledger) to rounding. $E_{\mathrm{rad}}$ is the energy that the beam has radiated under the radiation switches of `bmad_com`. It is the sum of the losses that were applied and not an expectation, and it is zero with the switches off, which is their default. The levels of both sums, and the seed power down to which the ledger is conserved, are recorded in [](validation.md#val-energy-change). [](#fig-um-ledger) shows the terms and the transfers of energy between them.

:::{figure} figures/ledger-terms.svg
:label: fig-um-ledger
:width: 90%
:alt: Five boxes joined by arrows. A double arrow labeled kick and deposit joins the box of the energy of the beam to the box of the energy of the field in the window, from which an arrow labeled slippage leads to the box of the escaped field. An arrow labeled damping leads from the beam down to the box of the radiated energy. An arrow labeled with the sum of the squares of the deposits leads from a dashed box of the energy of the deposits up to the field in the window.
The terms of the sum of Eq. [](#eq-ledger) and the transfers of energy between them. The kick and the deposit exchange energy between the beam and the field in the window, and the slippage carries the field out of the window at its head. The radiation damping of `bmad_com`, where it is on, takes energy from the beam. The deposits add the energy $U_{\mathrm{sp}}$ to the field without taking it from the beam, and the sum therefore contains that term with the negative sign. The figure holds no data, and `docs/figures/unaveraged_mode_figures.py` draws it.
:::

The conservation presupposes that radiation is the only channel by which the beam loses energy. A wake would transfer energy of the beam to the chamber, for which the ledger has no term, and this is one reason for which wakes and space charge are refused with this model ([](#sec-collective)).

The physical field of the scalar envelope is $E_x = \mathrm{Re}[-i\hat E e^{i\Psi}]$ for a planar undulator. For a helical undulator it is $(E_x, E_y) = (\mathrm{Re}[-i\hat E e^{i\Psi}], \mathrm{Re}[\hat E e^{i\Psi}])/\sqrt2$, which is the pair $(1, +i)$ that rotates with the electron. The intensity is $|\hat E|^2/2Z_0$ in both cases, so that the power of [](#sec-field) has the same definition in both models.

(sec-spontaneous)=
### Spontaneous emission

The classical rate of the loss of energy to spontaneous emission in an undulator is $d\gamma/ds = \tfrac23 r_e \gamma^2 k_u^2 a_w^2$, where $a_w$ is the rms value and both polarizations are included. Genesis4 uses the same coefficient, and the radiation damping of Bmad in the same undulator reproduces the rate ([](validation.md#val-spontaneous-emission-the-two)).

The two models are related to this rate in different ways. The averaged model emits the radiation and takes no energy from the beam for it. Its step adds $2S$ to the field, while the particles receive the kick of $E$ alone, so that the part $4|S|^2$ of the energy of the field is created. The optional module `&sponrad` of Genesis4, which is off by default, adds the corresponding loss. The unaveraged model conserves energy by the construction of [](#sec-unavg-kick), so that its beam loses the energy of that part of the emission which the grid represents, namely the angles up to $\theta_{\max} = \lambda/(2\,\Delta x)$. This part is a small fraction of the classical rate, and it is proportional to the solid angle that the grid represents, which identifies it as undulator radiation limited by the acceptance of the grid ([](validation.md#val-spontaneous-emission-the-two)).

Both models obey the switches `bmad.radiation_damping_on` and `bmad.radiation_fluctuations_on` of Bmad, which every tracking routine of Bmad obeys. The [interludes](glossary.md#gl-interlude) obey them through `track1`, and the step of the FEL applies them itself. With the damping on, each particle loses $d\gamma_j = -\tfrac23 r_e \gamma_j^2 k_u^2 a_w^2 \int g^2\,ds$ in a record step, with its own $\gamma_j$ and with the integral of the square of the envelope, so that a ramp of the unaveraged model radiates according to its actual field. For the $\sin^2$ ramps the integral reduces the loss by the factor $1 - \tfrac{5}{4}\,l_{\mathrm{ramp}}/L$, and the loss of the unaveraged model is this explicit term together with the fraction that the grid represents.

With the fluctuations on, the energy of the particles receives the variance of quantum diffusion, $1.015\times10^{-27}\, k_u^3 a_w^2 F(a_w)\gamma_0^4$ per meter, where $F$ is the fit of Genesis4 to the form of Saldin ([](references.md)). One random number is drawn for each beamlet, because independent kicks of the particles of a beamlet would destroy the cancellation of the [quiet start](glossary.md#gl-quiet-start). For the same reason the fluctuations are refused at setup together with the [slice migration](glossary.md#gl-migration), which would separate the particles of a beamlet. The numbers are drawn serially, in a fixed order of the slices, so that the result does not depend on the number of threads. Genesis4 obtains the same variance from uniform random numbers multiplied by $\sqrt3$, where Lucifer draws Gaussian ones. The radiated energy is the term $E_{\mathrm{rad}}$ of the ledger. With the switches off, which is the default, no result of either model changes in any bit.

(sec-fcmeas)=
### The measurement of the coupling factor

The coupling factor is measured with a pair of probes, which are two undulators of different numbers of periods with identical ramps and a seed in the small-signal regime. The phasor of the energy modulation is $F = (2/N)\sum_j \Delta\gamma_j e^{i\theta_j^0}$. In the difference of the phasors of the two probes the contributions of the ramps and of their detuning cancel, and the remainder is that of a length $\Delta L$ of the full field:

$$
  f_c^{\mathrm{meas}} =
  \frac{|F_B - F_A|\;\beta_0\gamma_0\sqrt2\, m_e}{|\hat E_0|\,\Delta L\,
        \mathrm{sinc}(\delta_h \Delta L/2)},
$$ (eq-fcmeas)

$$
  \delta_h = h k_u - k_{s,h}\frac{1+a_w^2}{2\gamma_0^2},
$$

where $|\hat E_0| = \sqrt{4 Z_0 P/\pi w_0^2}$ is the envelope of the Gaussian seed on the axis. The probe of a harmonic is the same undulator with a field of wavelength $\lambda_1/h$, since the model makes no distinction between the harmonics. The load of the probes has no noise at the harmonic, because the beamlets cancel every harmonic below the beamlet size ([](#sec-quiet)).

:::{admonition} Provenance
:class: note
The symmetric splitting, the treatment of the transverse momentum at the ends of a segment and its flag have no original in another code. The publications of Freund and van der Slot on MINERVA established that an unaveraged simulation of an FEL is practical. The model shares four practices with those publications: a number of steps in a period between 10 and 30, the energy ledger, the $\sin^2$ ramps and a phase that is derived from the kinematics throughout. Only the publications were used. The source of MINERVA was not read, no part of it was transcribed, and no run of it was compared with this model. The fourth-order Runge-Kutta method was chosen for the magnetic push because its order permits the measurement of $f_c$ with 20 steps in a period ([](validation.md#val-the-unaveraged-mode-fc)). The method is not symplectic, and its conservation of the emittance was measured ([](validation.md#val-the-unaveraged-mode-fc)).
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-the-unaveraged-mode-fc), [](validation.md#val-energy-change) and [](validation.md#val-spontaneous-emission-the-two).
