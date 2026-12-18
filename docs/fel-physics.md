---
title: "Lucifer, the Bmad FEL Tracker: Physics Manual"
short_title: Physics manual
tags: [explanation]
---

(sec-intro)=
## Introduction

This manual describes the physics that Lucifer integrates and the numerical methods by which it does so. It is an explanation. Each statement follows from the method, from the source of Lucifer or of Genesis 1.3 Version 4 (Genesis4), or from the published literature, and a measured number is stated here only in a worked example. The measurements that support the page are recorded in [](validation.md), [](performance.md) and [](startup-noise.md), and the text states their conclusions in words. Each section ends with a link to the record of its subject, in which the [validation suite](glossary.md#gl-validation-suite) compares the statements of the section with Genesis4, with closed forms or with independent implementations, and in which the measured [levels](glossary.md#gl-level) are stated. The comments of the source cite the sections of this manual by their labels.

The averaged model was transcribed from Genesis4, which the GNU General Public License permits. It was validated at the level of the transcription and was then expressed in the units and the conventions of Bmad. A section whose routines were transcribed ends with a collapsed block, Genesis4 source, which names each routine and its original, links the original at release 4.6.16 and states what differs. [](references.md#ref-genesis4) lists what was transcribed and what was not.

The following symbols have one meaning throughout. The rest energy of the electron, $m_e c^2$, is `m_electron` of Bmad, in eV. The speed of light $c$ is `c_light`, the impedance of free space is $Z_0 = \mu_0 c$ (`mu_0_vac*c_light`), the elementary charge $e$ is `e_charge`, and the permittivity of free space $\varepsilon_0$ is `eps_0_vac`. Genesis4 holds constants of its own, which are truncated to fewer digits: its $Z_0$ is 376.73 $\Omega$, where the value of Bmad is 376.7303 $\Omega$. The relative difference, $8.3\times10^{-7}$, is the limit of the agreement of the comparisons with Genesis4 ([](#sec-numerics)).

(sec-coords)=
## Coordinates and conventions

(sec-chart)=
### The packed chart

The particles of a [slice](glossary.md#gl-slice) are stored as one array for each coordinate (`fel_slice_struct`). The coordinates are the phase-space coordinates of Bmad, and each [macroparticle](glossary.md#gl-macroparticle) has in addition a weight $w$, which is the charge that it represents, in coulombs:

$$
  \bigl(x,\; p_x/p_0,\; y,\; p_y/p_0,\; z,\; p_z\bigr), \qquad
  w = \text{macroparticle charge [C]},
$$

where $z = -\beta c\,(t - t_{\mathrm{ref}})$ and $p_z = (P - p_0)/p_0$. The reference momentum $p_0 c$, in eV, is the only normalization that the beam stores (`fel_beam_struct%p0c`). The kinematic quantities follow from it and from $p_z$ without approximation (`fel_gamma_of`, `fel_beta_of`):

$$
  \hat P = \frac{p_0}{m_e c}(1+p_z), \qquad
  \gamma = \sqrt{\hat P^2 + 1}, \qquad
  \beta = \hat P/\gamma, \qquad
  \tau \equiv -z/\beta = c\,(t - t_{\mathrm{ref}}).
$$ (eq-kinematics)

The ponderomotive phase $\theta$ is derived from these coordinates and is not stored. Genesis4 stores a phase for each particle. Lucifer writes that phase as the sum of a reference phase $\varphi_0$, which is one number for each beam and is advanced once in each integration step, and of the lag of the particle, which the coordinate $z$ of Bmad contains:

$$
  \theta_j \;=\; \varphi_0 + k_s\, z_j/\beta_j \;=\; \varphi_0 - k_s\,\tau_j ,
  \qquad k_s = 2\pi/\lambda_s .
$$ (eq-theta)

This division of the phase can be evaluated in single precision without loss of significance. It also removes the reduction of a phase modulo $2\pi$: the coordinate $z$ is not reduced, so that [slice migration](glossary.md#gl-migration) ([](#sec-migration)) requires no rule for a phase that leaves the interval of its slice. The rate at which the reference phase advances over an element of reference wavenumber $k_u^{\mathrm{like}}$ is evaluated in a form that contains no difference of two nearly equal numbers (`fel_phi0_rate`):

$$
  \begin{aligned}
    \frac{d\varphi_0}{ds} &= k_u^{\mathrm{like}} + k_s\Bigl(1 - \frac{1}{\beta_0}\Bigr),\\[4pt]
    1 - \frac{1}{\beta_0} &= \frac{-1}{\beta_0\,\gamma_{0b}^2\,(1+\beta_0)},
      \qquad \gamma_{0b}^2 = \hat P_0^2 + 1 .
  \end{aligned}
$$ (eq-phi0rate)

Inside an undulator the reference wavenumber is $k_u^{\mathrm{like}} = k_u$. Over a field-free [interlude](glossary.md#gl-interlude) it is $k_u^{\mathrm{like}} = k_s/(2\gamma_0^2)$, the wavenumber that Genesis4 assigns to a drift ([](#sec-interlude)).

(sec-window)=
### The time window

A time-dependent beam is a sequence of slices whose [spacing](glossary.md#gl-slice-spacing) is $\Delta = \texttt{n\_wavelength}\cdot\lambda_s$, where `n_wavelength` is the key `window.n_wavelength`, a whole number of wavelengths. The [window](glossary.md#gl-window) is the set of the slices of a run.

Where the input file states no spacing, the spacing of a time-dependent run is derived from the gain. The cooperation length $\ell_c = \lambda_s/(4\pi\rho)$ is the distance by which the radiation advances relative to the beam in one gain length, and it is the length over which the slices of the beam are correlated. The derived spacing is the largest whole number of wavelengths that does not exceed a quarter of the cooperation length, and at least one wavelength, so that a cooperation length contains four slices or more. The factor of a quarter was chosen by measurement ([](validation.md#val-derived-spacing)). The Pierce parameter $\rho$ is evaluated from the beam that the input file describes and from the first FEL element, by the expression that also determines the edge of the [source filter](glossary.md#gl-source-filter) ([](#sec-source-filter)). It is evaluated before the beam is divided into slices, because the division requires the spacing. In two cases no spacing is derived, and the spacing is one wavelength. In a steady state the one slice is periodic and represents the current of the beam over its own length, so that its length is not a resolution. For a beam that is loaded from a file the input file contains no description from which $\rho$ could be evaluated, and a dump of slices has the spacing of its file. With `--verbose` the program prints the derived spacing with the cooperation length and $\rho$.

The number `n_wavelength` is an integer, because the slippage moves the field by whole slices, as is shown below. No dump format records it, and the spacing of a beam that is read from a dump is a length. `fel_n_wavelength` obtains the integer from that length: it accepts a ratio $\Delta/\lambda_s$ that differs from a whole number by at most one part in $10^9$, and refuses any other.

Where the input file states neither a length nor a number of slices, the window of a bunch that the input file describes contains every particle of the bunch and, beyond the head of the bunch, the slippage of the whole line. The slippage is the sum that the schedule of the [walk](glossary.md#gl-walk) applies (`fel_setup_slippage`), in wavelengths: $L\,(1+a_w^2)/(2\gamma_0^2\lambda_s)$ for each undulator of length $L$, which is one wavelength for each period at resonance, $\lfloor L_z/(2\gamma_0^2\lambda_s)\rfloor + 1$ for each run of interludes of total length $L_z$, 1 for the end of the lattice, and $\lfloor\delta/\lambda_s\rfloor$ for a chicane of delay $\delta$ ([](#sec-slippage), [](#sec-phasing)). The headroom is this sum $S$ in whole slices, the nearest integer to $S/\texttt{n\_wavelength}$. The field is moved by one slice whenever 0.8 of a slice of slippage has accumulated ([](#sec-slippage)), so that this number of slices is never less than the number of moves that $S$ produces. The periods of the undulators alone do not make up the sum: the interludes, the end of the lattice and the chicanes add to it, and a window that holds one wavelength for each period loses radiation at its head ([](validation.md#val-derived-window)). The [stats file](glossary.md#gl-statistics-file) records the sum by term and the part of it that the window holds, and the header of the run states their ratio ([](input-reference.md#param-slicing)).

The radiation slips toward higher slice index. The headroom is therefore at the end of high index, and the bunch occupies the slices of low index of a derived window. The length that the bunch itself requires depends on its form. A Gaussian bunch has no last particle, and its length is taken as that beyond which a slice would contain less than one electron. For a bunch of charge $Q$ and rms length $\sigma_z$ the number of electrons in the slice at the center is $n_0 = Q\,\Delta/(\sqrt{2\pi}\,\sigma_z\,e)$, and the length is $2\sigma_z\sqrt{2\ln n_0}$, which increases with the charge, as a fixed number of standard deviations does not. A bunch with $n_0 \le 1$ receives a length of $8\sigma_z$. A flat bunch has the length of its grid. A bunch that is loaded from a file extends over its own particles, and no slippage is added to its window: such a window is part of the data of the run or of the program that wrote the file, and a comparison that begins from the file begins in that window. A window whose length the input file states has the headroom that its length gives it. The bunch is centered in it, and the program prints a warning where the window is shorter than the bunch.

The window is a property neither of the beam alone nor of the field alone. The slices of the beam are a partition of the window with the spacing `window.n_wavelength`. The planes of the field have the same spacing under the [slice propagator](glossary.md#gl-propagator). Under the spectral propagator their spacing is a whole multiple of it, `field.n_wavelength`, so that one plane may extend over several slices, and a slice obtains its field from the two nearest planes with linear weights ([](spectral-field.md#spectral-coarse)). A [wavefront](glossary.md#gl-wavefront) contains the spacing $\Delta$ and no slices, because a wavefront that is transported through mirrors and gratings has none.

The slice of higher index is nearer the head of the window: it arrives earlier and has the larger $z$ of Bmad. The position in the window of a particle of slice $i$ is

$$
  z_{\mathrm{global}} = z_{\mathrm{local}} + \beta\,(i-1)\,\Delta ,
$$ (eq-zglobal)

which slice migration preserves ([](#sec-migration)) and which the concatenation of the window for a wake uses directly ([](#sec-seamwake)). A beam of one slice is a steady state: the slippage has no effect, and the window is one slice that is periodic with the period $\lambda_s$.

The spacing $\Delta$ is a distance that light travels, and it is *not* a separation in the coordinate $z$ of Bmad. The $\beta$ of Eq. [](#eq-zglobal) is that of the particle, and with $z = -\beta c\,(t - t_{\mathrm{ref}})$ it cancels at a point of the grid:

$$
  t - t_{\mathrm{ref}} = -(i-1)\,\Delta/c .
$$ (eq-tslice)

The grid of slices is therefore uniform in the arrival time $t$ and in $ct$ without approximation, and uniform in $z$ only for particles of one $\beta$. For this reason the concatenation stores the $\beta$ of each particle at its entry and not one value for the bunch. For the same reason the slippage is a displacement by a whole number of slices. The light advances relative to the beam at the rate $(1+a_w^2)/(2\gamma^2\lambda_s)$ wavelengths per unit length, which is one wavelength $\lambda_s$ in each undulator period at resonance. One slice is thus `n_wavelength` wavelengths of slippage, and the field record is moved by one index without interpolation ([](#sec-slippage)). The stats file accordingly states the two coordinates that are uniform, $t$ and $ct$, and states the $z$ of Bmad only at the reference $\beta$, since that coordinate alone requires a reference ([](#sec-stats)).

(sec-units)=
### Units

The radiation field is stored in V/m, which is the convention of `wavefront_struct`, and the program has no internal system of units. An energy of the beam in the diagnostic output is the total energy $E = \gamma\, m_e c^2$ in eV, as in Bmad, and the word energy does not denote $\gamma$ in this manual. The output `energy` of Genesis4 is $\gamma$, and the scripts that compare the two programs convert it. The internal unit $u$ of the field in Genesis4 is related to the physical field by $u = E\,k_s/(\sqrt2\, m_e c^2)$. Each formula of this manual that has an original in the internal units of Genesis4 was converted by this identity. In the converted forms the rest energy and $k_s$ cancel ([](#sec-eom), [](#sec-field)).

:::{dropdown} Genesis4 source
The chart and the conventions of the window are those of Lucifer and have no Genesis4 original. Genesis4 stores $(\theta,\gamma)$ for each particle, with $\theta$ bounded within its slice. The identity of the units combines the scale of a field dump of Genesis4 ([`writeFieldHDF5.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/writeFieldHDF5.cpp#L70)) with $E = \mathit{dfl}\,\sqrt{2 Z_0}/\mathit{dgrid}$.
:::
The levels at which these conventions are checked are recorded in [](validation.md#val-validation-from-one-command).

(sec-element)=
## The FEL element

An [FEL segment](glossary.md#gl-fel-segment) is an `undulator` or a `wiggler` element of Bmad whose attribute `fel_method` is not `off`. The program recognizes a segment by its key and its method, and not by its name. Bmad gives the two keys one table of attributes and tracks a charged particle through either in the same way. The FEL parameters of a segment follow from the attributes of the lattice. The undulator parameter is

$$
  K = \frac{c\,B_{\max}}{k_u\, m_e c^2/e c} = \frac{c\,B_{\max}}{k_u}\frac{e}{m_e c},
$$ (eq-awmap)

and the rms undulator parameter is

$$
  a_w = \begin{cases}
    K          & \text{helical (\texttt{field\_calc = helical\_model})},\\[2pt]
    K/\sqrt2   & \text{planar (\texttt{planar\_model})}.
  \end{cases}
$$

The rms value is the convention of Genesis4 for $a_w$. In the source the undulator parameter is evaluated as $K = c\,\texttt{b\_max}/(k_u\, \texttt{m\_electron})$, with `b_max` in tesla and `m_electron` in eV. The natural focusing is divided between the two transverse planes as in Genesis4, in proportion to $k_u^2$: a helical element has $k_x = k_y = \tfrac12 k_u^2$, and a planar element has $k_x = 0$ and $k_y = k_u^2$ ([](#sec-natfocus)). The integration step is the `ds_step` or the `num_steps` of the element. The bookkeeper of Bmad sets the number of steps to $n_{\mathrm{step}} = \max(1, \mathrm{nint}(L/\texttt{ds\_step}))$ for an element of length $L$, which is the number of steps that Genesis4 takes in an undulator at the same step.

Where the lattice states no step for an element, the step is derived from the gain, as the [slice spacing](glossary.md#gl-slice-spacing) is ([](#sec-window)). The one-dimensional gain length is $L_{1D} = \lambda_u/(4\pi\sqrt{3}\rho)$. The derived step is $n\lambda_u$, where $n = \max(1, \lfloor L_{1D}/(20\lambda_u)\rfloor)$ is the largest whole number of periods that does not exceed a twentieth of the gain length, and the element is integrated in $\max(1, \mathrm{nint}(L/(n\lambda_u)))$ equal steps. The fraction of a twentieth was chosen by measurement ([](validation.md#val-derived-step)). The step that the derivation replaces is the step that Bmad assigns to an undulator whose lattice states none, $\lambda_u/20$. That step resolves the oscillation of the electron within a period, which the averaged model does not contain. Bmad keeps no record that a step was not stated, and the program therefore treats a step that is equal to $\lambda_u/20$ as not stated. An element whose lattice states that value receives the derived step, and any other stated step is kept. The step is derived from the $\rho$ from which the spacing is derived. Where that $\rho$ cannot be evaluated, as for a beam that is loaded from a file, no step is derived and the element keeps the step of Bmad.

In a run of more than one slice the step is bounded by the spacing of the field as well. The walk couples a plane of the field to the slices beneath it for one step, and then moves the field by the slippage of that step, $\delta z\,(1 + a_w^2)/(2\gamma_0^2\lambda_s)$ wavelengths. Where that slippage is $r$ planes, a plane meets the beam of one plane in $r$ and passes over the others. The window then consists of $r$ sets of planes that exchange no light. Each set is a run at $r$ times the spacing, but each of its slices contains the electrons of one spacing and not of $r$, so that its shot noise is $r$ times too large, and with it the power of a start from noise. A load without noise is not affected. A derived step is therefore also at most the step whose slippage is `run.step_slip_max` slices of the beam, in whole periods and at least one. A step that the lattice states is kept, and the run is refused where the slippage of that step exceeds `run.step_slip_max` planes of the field and the beam has noise ([](input-reference.md#param-global-step-slip-max)). A plane is a slice under the slice propagator. Under the spectral propagator a plane may extend over several slices ([](spectral-field.md#spectral-coarse)), so that the bound on a derived step is then the stricter of the two. The default of the key is 1.05, which admits an undulator that is detuned by five percent. The factor $r$ was measured from noise and with a seed field ([](validation.md#val-step-slip)).

The model of a segment is its attribute `fel_method`, which is `averaged` or `unaveraged`, so that segments of both models may stand in one line. The value `averaged` selects the averaged model with the transverse maps of the `bmad_standard` tracking of Bmad ([](#sec-undbmad)), and `unaveraged` selects the model of [](#sec-unaveraged). The attribute belongs to Bmad, as `space_charge_method` does, and [](input-reference.md#lattice-attributes) describes how it is set and how Bmad treats it. The attribute `tracking_method` of the element is independent of `fel_method`. It names the method by which Bmad tracks one particle through the element, and an FEL segment leaves it at `bmad_standard`. Three choices are made for a run and not for an element, because a comparison holds each of them fixed over the line. They are the transverse maps that were transcribed from Genesis4 ([](input-reference.md#param-global-transport-model)), the number of steps of the unaveraged model in a period ([](input-reference.md#param-global-unaveraged-steps-per-period)) and the length of the [ramps](glossary.md#gl-ramp-end) at the ends of an unaveraged segment ([](input-reference.md#param-global-unaveraged-ramp-periods)). The ramps and their two effects on a segment are the subject of [](#sec-unaveraged).

The attribute `tilt` of a planar element specifies its polarization ([](#sec-vector)). The plane of the oscillation, the focusing, the transverse dependence of the coupling and the field of the unaveraged model are all rotated by the tilt, and the radiation acquires a second component.

The attributes of every segment are examined once, at setup, after the lattice has been parsed (`fel_assert_wiggler_sane`, `setup_fel_elements`). The run is refused for a segment with no `b_max` or no `l_period`, with a `field_calc` that is neither the planar nor the helical model, with a `kx` on a helical element, with an `x_pitch` or a `y_pitch` that is not zero, or with a field that is referred to the lord of a `super_slave`. A `tilt` on a helical element is refused, because the rotation of a field of circular symmetry changes nothing and the attribute is then probably a mistake. A `tilt` together with the maps that were transcribed from Genesis4 is refused, because Genesis4 has no tilt. A `ds_step` that is equal to `bmad.default_ds_step` is refused as well. Bmad assigns that value to an element for which it has no other step. An undulator with a period receives $\lambda_u/20$ in its place, so that this refusal applies only to a lattice that states that value.

Three further attributes of the element are read, and each acts as it does in the tracking of Bmad ([](validation.md#val-element-offsets)). The first is the pair of offsets `x_offset` and `y_offset`, as the totals that include the offsets of a girder. They are the `ax` and `ay` of Genesis4: the transverse dependence of the coupling in Eq. [](#eq-faw) is taken about them, both transverse maps focus about them, and the field of the unaveraged model is evaluated about them.

The second is the `kx` of a planar element, which is the transverse wavenumber of the planar model of the Bmad manual, $B_y \propto \cos(k_x x)\cosh(k_y y)$ with $k_y^2 = k_x^2 + k_u^2$. With it the pair of Eq. [](#eq-faw) becomes $-k_x^2$ and $k_x^2 + k_u^2$. The averaged maps take the strengths of `track_a_wiggler`, $k_{1x} = +\tfrac12 g_{\max}^2 (k_x/k_u)^2$ and $k_{1y} = -\tfrac12 g_{\max}^2 (k_u^2 + k_x^2)/k_u^2$, and the unaveraged model integrates the vector potential $a_x = a_0 g \cos(k_u s)\cos(k_x x)\cosh(k_y y)$, $a_y = a_0 g \cos(k_u s)(k_x/k_y)\sin(k_x x)\sinh(k_y y)$, whose curl is that field. A helical element has no such wavenumber, and a `kx` on one is refused.

The third is the pair of kicks `hkick` and `vkick`, which are the changes of $p_x/p_0$ and $p_y/p_0$ over the element. The averaged model applies half of each at the entrance face and half at the exit face, as `offset_particle` does for `track_a_wiggler`. The unaveraged model integrates them as a uniform field over the element, $b_y = p_0 h_{\rm kick}/(m c L)$ and $b_x = -p_0 v_{\rm kick}/(m c L)$, which is how the integrators of Bmad apply a kick.

The Metal [backend](glossary.md#gl-device) applies all three attributes. A transverse gradient of the undulator field, the `gradx` and `grady` of Genesis4, corresponds to no attribute of Bmad and is not modeled. The header of a run has a part `segments`, with a row for each element that has any of the three attributes. Outside the walk the element is an ordinary periodic undulator of Bmad. Its `tracking_method` is `bmad_standard`, so that its reference time and its transfer matrix are those of `track_a_wiggler`.

:::{dropdown} Genesis4 source
The division of the focusing between the planes is that of [`LatticeParser.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/LatticeParser.cpp#L329-L335): $k_x = k_y = 0.5$ for a helical undulator, 0 and 1 for a planar one, each multiplied by $k_u^2$ where the lattice is unrolled. The rule of one step of `ds_step` inside an undulator is that of [`Lattice::unrollLattice`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L340). In Lucifer the bookkeeper of Bmad applies the rule to the `ds_step` of the element, and no lattice is unrolled.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-the-programs-own-identities) and [](validation.md#val-element-offsets), and the measurements of the derived step and of its bound in [](validation.md#val-derived-step) and [](validation.md#val-step-slip).

(sec-core)=
## The FEL core

(sec-step)=
### The composition of a step

One integration step of length $\delta z$ inside an undulator consists of the following operations, in this order (`fel_track_und_step`): (i) the transverse map over the first half of the step, (ii) the longitudinal equations of motion, which are integrated with the field obtained once at the start of the step and held constant through it, (iii) the loss of energy to the wakes ([](#sec-wakes)), (iv) the transverse map over the second half of the step, and (v) the deposition of the source and the propagation of the field ([](#sec-field)). The walk then applies (vi) the slippage ([](#sec-slippage)). Under the spectral propagator the walk also carries out the deposition and the propagation of (v), for all the slices together ([](spectral-field.md#spectral-what-changes)). The reference phase $\varphi_0$ advances once in each step by Eq. [](#eq-phi0rate), with $k_u^{\mathrm{like}} = k_u$.

Slice $i$ of the beam is coupled to the plane $1 + \mathrm{mod}(i-1+\texttt{first},\, n_{\mathrm{slice}})$ of the field record, where `first` is the index that the slippage advances ([](#sec-slippage)). Where the planes of the field are coarser than the slices, a slice obtains its field from two neighboring planes with linear weights ([](spectral-field.md#spectral-coarse)).

(sec-coupling)=
### The coupling factor and the transverse dependence of the undulator field

The coupling factor of harmonic $h$ (`fel_und_coupling`) is

$$
  f_c(h) = \begin{cases}
    a_w
      & \text{helical, } h = 1; \quad 0 \text{ otherwise},\\[4pt]
    a_w\,(-1)^{(h-1)/2}\Bigl[J_{\frac{h-1}{2}}(\xi) - J_{\frac{h+1}{2}}(\xi)\Bigr]
      & \text{planar, odd } h; \quad 0 \text{ even},
  \end{cases}
$$ (eq-fc)

where $\xi = (h/2)\,a_w^2/(1+a_w^2)$. It is evaluated for each member of the [field set](glossary.md#gl-field-set) ([](#sec-field-set)). The set is the list of harmonics that the input file states. The factor vanishes for an even harmonic of a planar undulator and for every harmonic of a helical undulator above the fundamental, so that the beam does not drive such a member of the set.

The undulator field increases with the distance from the axis of the undulator, which is at the offset $(a_x, a_y)$. The factor by which $a_w$ increases is written in two forms,

$$
  \begin{aligned}
    f_{aw}(x,y)   &= 1 + \tfrac12\!\left[k_x (x-a_x)^2 + k_y (y-a_y)^2\right],\\[2pt]
    f_{aw,2}(x,y) &= 1 + k_x (x-a_x)^2 + k_y (y-a_y)^2 ,
  \end{aligned}
$$ (eq-faw)

of which the second is the square of the first to first order in the squares of the displacements. The equations of motion use the first form, and its square where the square is required. The deposition of the source uses the square root of the second form ([](#sec-field)).

(sec-eom)=
### The longitudinal equations of motion

The transverse momenta of a particle in units of $m_e c$ are $\hat p_{x,y} = \gamma\beta_{x,y}$, which the source forms as the stored $p_{x,y}/p_0$ multiplied by $p_0/m_ec$. With them and with the square of the first form of Eq. [](#eq-faw),

$$
  b_\perp = 1 + \hat p_x^2 + \hat p_y^2 + a_w^2 f_{aw}^2(x,y).
$$ (eq-btpar)

The local field $E$ is obtained by bilinear interpolation from the four points of the cell that contains the particle, and it is zero for a particle outside the grid. The complex driving term is

$$
  r = \frac{f_c(1)}{\sqrt2\, m_e c^2}\, f_{aw}(x,y)\, E^{*} \quad [\mathrm{m}^{-1}],
  \qquad \hat c = r\, e^{-i\theta}.
$$ (eq-rpart)

The equations of motion (`fel_ode`) are

$$
\begin{aligned}
  \beta_\parallel &= \sqrt{1 - \frac{b_\perp - (2/k_s)\,\mathrm{Re}\,\hat c}{\gamma^2}},\\
  \frac{d\theta}{dz} &= k_s\Bigl(1 - \frac{1}{\beta_\parallel}\Bigr) + k_u,\\
  \frac{d\gamma}{dz} &= \frac{\mathrm{Im}\,\hat c}{\beta_\parallel\,\gamma} - e_z,
\end{aligned}
$$ (eq-dgamma)

where $e_z$ is the space-charge field ([](#sec-spacecharge)) in units of $m_e c^2$ per meter. The quantities $e_z$, $r$, $\hat p_{x,y}$ and $f_{aw}$ are held constant through the stages of the integration. The integrator (`fel_runge_kutta`) is the classical fourth-order Runge-Kutta method in its incremental form.

The number $1/\beta_\parallel$ exceeds one by a quantity of order $1/\gamma^2$. Where the difference $1 - 1/\beta_\parallel$ is formed as it is written, its rounding error is $2^{-53}$ of one, and the rounding error of the rate of $\theta$ is $2^{-53}\,k_s$. With $x = 1 - \beta_\parallel^2$, which is the quantity that is subtracted under the root, `fel_ode` evaluates

$$
  1 - \frac{1}{\beta_\parallel} = \frac{-x}{\beta_\parallel\,(1 + \beta_\parallel)},
$$ (eq-thetarate)

as Eq. [](#eq-phi0rate) does for the reference phase, and the rounding error of the rate of $\theta$ is then $2^{-53}\,k_u$. Genesis4 forms the difference as it is written, and `run.transport_model = "genesis"` retains that form for the comparisons with Genesis4 ([](#sec-undbmad)).

The pair $(\theta,\gamma)$ is derived from the stored coordinates at the entry of the step by Eqs. [](#eq-kinematics)--[](#eq-theta), and the stored coordinates are obtained from it at the exit: $\hat P = \sqrt{\gamma^2-1}$, $p_z = (\hat P m_e c - p_0)/p_0$ and $z = -\beta\,(\varphi_0^{\mathrm{new}} - \theta)/k_s$, with the new $\beta$. The transformation between $\theta$ and $z$ is affine, with a displacement that does not depend on the state of the particle, and the Runge-Kutta method is invariant under such a transformation. The transformation from $\gamma$ to $p_z$ and back has a rounding error of about one unit in the last place of $\gamma$ in each step ([](#sec-numerics)).

:::{dropdown} Genesis4 source
`fel_advance` is transcribed from [`BeamSolver::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L13), with its gather of the field, its $r$ and its order of the stages. `fel_runge_kutta` is transcribed from [`BeamSolver::RungeKutta`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L89), with its incremental form unchanged, and `fel_ode` from [`BeamSolver::ODE`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L144). The coupling factor `fel_und_coupling` and the two forms `faw` and `faw2` of Eq. [](#eq-faw) are from [`Undulator::fc`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Undulator.cpp#L141), [`faw`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Undulator.cpp#L178) and [`faw2`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Undulator.cpp#L170). The weights of `fel_grid_weights` are from [`Field::getLLGridpoint`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Field.cpp#L160).

Five things differ. The field is in V/m, and the forms follow from the identity of [](#sec-units), under which $k_s$ cancels from $r$. `faw` and `faw2` have no terms for a transverse gradient of the undulator field, and they include the rotation of a `tilt`. Lucifer has no counterpart of the phase that Genesis4 adds to $\theta$ in the gather. With two polarizations the field that drives a particle is the component of the field along the polarization of the undulator ([](#sec-vector)). `fel_ode` forms the rate of $\theta$ by Eq. [](#eq-thetarate).
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command).

(sec-transverse)=
## Transverse motion

Inside an undulator the averaged model has two transverse maps. The default is the map of Bmad ([](#sec-undbmad)). The map that was transcribed from Genesis4 ([](#sec-natfocus)) is selected for a run by `run.transport_model = "genesis"` ([](input-reference.md#param-global-transport-model)). The elements between the undulators are tracked by Bmad, which is the default ([](#sec-seam)), or by the model of Genesis4 ([](#sec-interlude)), which `run.interlude_model = "genesis"` selects ([](input-reference.md#param-global-interlude-model)). The comparisons with Genesis4 require the transcribed maps.

(sec-natfocus)=
### The natural focusing of Genesis4

The transcribed map (`fel_transverse_track`) combines a drift with the natural focusing of the undulator. It is applied over each half of a step, so that its length is $\ell = \delta z/2$. With the longitudinal factor of a particle in the stored normalization,

$$
  \hat\gamma_z = \gamma_z\frac{m_ec}{p_0} = \sqrt{(1+p_z)^2 - (p_x/p_0)^2 - (p_y/p_0)^2
   - (a_w m_ec/p_0)^2},
$$ (eq-gzhat)

the focusing strengths are

$$
  \hat q_{x,y} = \frac{k_{x,y}\, a_w^2}{\gamma_0\,\beta_{\parallel 0}}\frac{m_ec}{p_0},
  \qquad
  \beta_{\parallel 0} = \sqrt{1 - \frac{1 + a_w^2}{\gamma_0^2}},
$$ (eq-qnat)

and each plane is transformed by (`fel_apply_focus`, with $\Omega = \sqrt{\hat q/\hat\gamma_z}\, \ell$)

$$
  \begin{pmatrix} x \\ p_x/p_0 \end{pmatrix} \mapsto
  \begin{pmatrix} \cos\Omega & \dfrac{\sin\Omega}{\sqrt{\hat q \hat\gamma_z}} \\[6pt]
    -\sqrt{\hat q\hat\gamma_z}\,\sin\Omega & \cos\Omega \end{pmatrix}
  \begin{pmatrix} x \\ p_x/p_0 \end{pmatrix}.
$$ (eq-focusmap)

For $\hat q<0$ the circular functions are replaced by the hyperbolic functions, and for $\hat q = 0$ the map is the drift $x \to x + p_x\,\ell/(p_0\hat\gamma_z)$. The dependence of the focusing on the energy of the particle enters through $\hat\gamma_z$, as in Genesis4.

(sec-interlude)=
### The interlude model of Genesis4

Under `run.interlude_model = "genesis"` a field-free element, which is a drift or a quadrupole, is tracked as Genesis4 tracks it, in one integration step of the length $L$ of the element. The transverse map over the first half of the element is applied first, with the quadrupole strength $\hat q = k_1\gamma_0\, m_ec/p_0$. The dependence of the strength on the energy is $k_1\gamma_0/\gamma_z$ in Genesis4, where it is $k_1 p_0/P$ in Bmad. The phase then advances, with the term of the path length evaluated once, at the middle of the element:

$$
  \Delta\theta = L\left[k_s\Bigl(1-\frac{1}{\beta_{\parallel}}\Bigr)
   + \frac{k_s}{2\gamma_0^2}\right],\qquad
  \beta_\parallel = \sqrt{1 - \frac{1 + \hat p_x^2 + \hat p_y^2}{\gamma^2}}.
$$ (eq-interludetheta)

The loss of energy to the wakes and the transverse map over the second half follow. Without space charge the slope does not depend on $\theta$ and $\gamma$ is constant, so that the Runge-Kutta method reduces to one evaluation of the slope. The difference $1 - 1/\beta_\parallel$ of that slope is formed by Eq. [](#eq-thetarate), or as it is written under `run.transport_model = "genesis"`. With space charge the Runge-Kutta method is applied in full, with $r=0$ and the $e_z$ of each particle.

The model serves to measure the effect of the [seam](glossary.md#gl-seam) of Bmad. Bmad integrates the term of the path length through the map of a quadrupole, where this model evaluates it once. The transverse momentum of a particle changes across a quadrupole, so that the two evaluations differ. The difference is a step of the bunching phase at each quadrupole, of order $10^{-3}$ rad, which accumulates along a line and is amplified by the gain ([](validation.md#val-tier2-bmad)).

(sec-undbmad)=
### The transverse map of Bmad

The default transverse map of an averaged segment (`run.transport_model = "bmad"`, `fel_transverse_track_bmad`) is that of `track_a_wiggler`, the `bmad_standard` tracking of a periodic undulator in Bmad. In the vertical plane of a planar element, and in both planes of a helical element, the focusing strength for a particle of momentum $p_0(1+p_z)$ is

$$
  k_1 = -\tfrac12\, g_{\max}^2/(1+p_z)^2, \qquad g_{\max} = K k_u\,m_ec/p_0 ,
$$

where $K$ is given by Eq. [](#eq-awmap). The horizontal plane of a planar element is a drift, unless the element has a `kx` ([](#sec-element)). A plane with focusing is transformed over each half of a step by the matrix of a quadrupole of strength $k_1$ and length $\ell = \delta z/2$. This is the matrix of `quad_mat2_calc` of Bmad, which `fel_transverse_track_bmad` contains as a transcription. The octupole term of `track_a_wiggler` is the kick $\delta p_y = k_3 L\,(1{+}p_z)\, k_u^2\, y^3/3$ with $k_3 L = 2\ell\, k_1 = \delta z\, k_1$, and the same kick in $x$ for a helical element. One kick precedes the matrix of the first half of a step, and one follows the matrix of the second half, so that a step of the walk is the map of `track_a_wiggler` for an element of one step.

The longitudinal part of `track_a_wiggler`, which advances $z$, is omitted. The longitudinal equations of motion contain the whole evolution of the phase ([](#sec-eom)), and the phase would otherwise advance twice. The map differs from that of [](#sec-natfocus) in the dependence of the focusing on the energy, which is $1/(1+p_z)^2$ in place of $1/\hat\gamma_z$, and in the octupole kicks, which Genesis4 does not have. The effect of the two differences on a run was measured: the power along a time-dependent line differs by less than one part in $10^4$ ([](validation.md#val-transport-maps)).

:::{dropdown} Genesis4 source
The maps of [](#sec-natfocus) and [](#sec-interlude), `fel_transverse_track` and `fel_apply_focus`, are transcribed from [`TrackBeam::track`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/TrackBeam.cpp#L8), [`applyDrift`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/TrackBeam.cpp#L84), [`applyFQuad`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/TrackBeam.cpp#L91) and [`applyDQuad`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/TrackBeam.cpp#L105). The longitudinal step of the interlude, `fel_track_interlude_genesis`, is the drift case of [`BeamSolver::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L13), with its order of division unchanged. These maps are applied only under `run.transport_model = "genesis"` and `run.interlude_model = "genesis"`. The map of [](#sec-undbmad) is that of Bmad. Its strengths are the local variables of `track_a_wiggler.f90` and not the stored attributes `k1x` and `k1y`, whose sign for a helical element is the opposite.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command).

(sec-field)=
## The field solver

Under the slice propagator each plane of the field is advanced over a step by the split-step Fourier method, and the source of the beam is added to it (`fel_field_step`). The transverse grid has $N$ points on a side and cells of size $\Delta x$. The paraxial kernel is formed once for each grid and each step (`fel_field_kernel_init`), on the wavenumbers that a discrete transform of $N$ points contains, which are the whole multiples of $\Delta k = 2\pi/(N\,\Delta x)$:

$$
  K_2(k_x,k_y) = -\,i\,\frac{k_x^2 + k_y^2}{2 k_s}, \qquad
  \tilde E \mapsto \tilde E\, e^{K_2\,\delta z}.
$$ (eq-k2)

The inverse transform follows, and the source is added to the plane in real space with the factor 2. Particle $j$ deposits $(\sin\theta_j + i\cos\theta_j)\, p_j$ on the four points of its cell with bilinear weights, where

$$
  p_j = \sqrt{f_{aw,2}(x_j,y_j)}\;\frac{s_w\, w_j}{\gamma_j}, \qquad
  s_w = \frac{f_c(h)\, Z_0\, \sqrt2\, c\;\delta z}{4\,\Delta x^2\,\Delta s} ,
$$ (eq-source)

and $\Delta s$ is the slice spacing. For the fundamental $h = 1$, and a harmonic is deposited with its own coupling factor and with the phase $h\theta$ ([](#sec-field-set)). Equation [](#eq-source) is the form of the source for weighted macroparticles and a field in V/m, and neither the rest energy nor $k_s$ appears in it. The quantity $\mathit{current}/n_{\mathrm{part}}$ of Genesis4 is the special case of $c\,w_j/\Delta s$ for equal weights.

The power of a plane is $P = \sum_{\mathrm{cells}}|E|^2\, \Delta x^2/(2Z_0)$. The on-axis intensity is $|E|^2/(2Z_0)$ at the point of index $\lfloor N/2\rfloor + 1$ in each direction. That point is on the axis for an odd $N$, and for an even $N$ it is displaced from the axis by half a cell in each direction. The energy of the field in the window is $U = \sum_i P_i\,\Delta s/c$.

Where the input file states neither `field.grid_n_pts` nor `field.grid_half_width`, the grid is derived from the beam ([](input-reference.md#param-wavefront-grid)). The rms size $\sigma$ of the beam is evaluated from the emittances that the input file states and from the matched Twiss parameters that the lattice states. It is the quadratic mean of the two planes, averaged over the FEL elements with their lengths as weights. The half width of the grid is $x_g = 9\sigma$ and the cell is $\sigma/7$:

$$
  x_g = 9\sigma, \qquad \Delta x = \sigma/7, \qquad
  N = 2\lceil x_g/\Delta x \rceil + 1 = 127 .
$$ (eq-gridrule)

The number of points is 127 for every beam, because $\sigma$ cancels between the two rules, and it is rounded up to 128. A cell of a seventh of the beam size resolves the beam and the mode. A smaller cell increases the emission at wide angles ([](#sec-source-filter)) and leaves the power of the mode unchanged. Nine beam sizes contain the mode, and a larger half width has no effect. The two constants were chosen by measurement ([](startup-noise.md#sn-recommendations)). The rounding to a power of two allows one derived grid to be used on the CPU and on the device. It can only decrease the cell, because the half width is held. Where the input file states one of the two quantities, the other is derived from it: a stated half width retains the rule of the cell, and a stated number of points retains the rule of the half width. The derivation requires an emittance. A run that begins from a dump therefore states its grid, or takes the grid of the field that it reads.

:::{dropdown} Genesis4 source
`fel_field_step` is transcribed from [`FieldSolverFFT::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L9) and [`FFT`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L64). The kernel of `fel_field_kernel_init` is that of [`FieldSolverFFT::init`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L117) without the filter. `fel_field_kernel_init` forms the wavenumbers directly in the order of the transform. Before release 4.6.16 Genesis4 formed them from an index that is displaced by half a unit on a grid of an even number of points ([](validation.md#val-the-transverse-grid)). The diagnostics of `fel_field_diag` follow [`DiagField::getValues`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Diagnostic.cpp#L718), in physical units. The scale of the source in the internal units, $f_c\,\mathit{vacimp}\,I\,k_s\,\delta z/(4\,\mathit{eev}\,n\,\mathit{dgrid}^2)$, becomes that of Eq. [](#eq-source) by the identity of [](#sec-units). The spectral propagator of [](spectral-field.md) has no Genesis4 original.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command) and [](validation.md#val-the-transverse-grid).

(sec-convergence)=
## Convergence of an unseeded run

An unseeded run begins with a field of zero, and the [shot noise](glossary.md#gl-shot-noise) of the beam starts the radiation. The power that such a run reports depends on two numerical parameters that have no physical counterpart: the size of the transverse cell and the number of [macroparticles](glossary.md#gl-macroparticle) in a slice. This section explains that dependence and the remedy that the program applies by default. The measurements are recorded in [](startup-noise.md), the equations of the remedy are given in [](#sec-source-filter), and the choices that follow for an input file are described in [](user-guide.md#ug-convergence).

Each [beamlet](glossary.md#gl-beamlet) occupies one point of the transverse plane, and the source of Eq. [](#eq-source) does not depend on the angle of emission. A beamlet therefore radiates into every angle that the grid represents. An electron in an undulator radiates the resonant wavelength only within the central cone. The difference is the coherent emission of each beamlet with itself. Its power is inversely proportional to the number of beamlets, and it increases as the cell decreases. At grids and loads in common use it exceeds the power of the mode. The power inside the mode has neither dependence.

The deposit alone radiates a power that is inversely proportional to the square of the cell size, because the number of transverse modes of the grid is inversely proportional to that square and a point source drives every mode equally. The power that a run reports increases more slowly than this once the largest angle of the grid exceeds an angle $\theta_t$, which two lengths of the input file determine. Between two deposits the field is propagated, and a mode at the angle $\theta$ falls behind the axial wave in phase by $k_s\theta^2\,\delta z/2$ in a step, which is the paraxial form of the red shift with angle. The field record moves by one slice relative to the beam in each length $s\lambda_u$ of undulator, where $s$ is `window.n_wavelength`. A plane of the field therefore receives the deposits of one slice of the beam over that length, and those of an independent slice afterwards. The deposits into a mode at a wide angle add coherently over one such length and incoherently from one length to the next, and a mode beyond

$$\theta_t = \sqrt{\lambda / (s\,\lambda_u)}$$

contributes the fraction $\delta z/(s\lambda_u)$ of the contribution of a mode within that angle. The exponent of the dependence of the reported power on the cell size accordingly decreases from 2 as the cell decreases, and the sum over the modes reproduces the measured exponents without a fitted parameter ([](startup-noise.md#fig-sn-cause)). The half width of the grid does not enter. The angle $\theta_t$ is proportional to $s^{-1/2}$, and for a step whose slippage is one slice the exponent is 2 at every cell.

:::{prf:example} The angle of one line
:label: ex-convergence-angle
The [Benchmark1-SASE line](glossary.md#gl-aramis) has $\lambda = 0.1$ nm and $\lambda_u = 15$ mm. At a spacing of $s = 12$ wavelengths, $\theta_t = \sqrt{10^{-10}/(12\times 0.015)} = 23.6$ µrad.
:::

The mechanism is physical, and the model lacks only the limit on the angle. A real electron loses phase at the same rate, but the red shift leaves it no power at such an angle within the bandwidth of the undulator. The model therefore represents the coherence length of the light at wide angles correctly and its spectrum incorrectly. For this reason the remedy is a limit on the source and *not* a change of the propagation.

The source filter multiplies the transform of the source by a sigmoid beyond an edge that is derived from the beam and the gain ([](#sec-source-filter)). The beam then adds nothing at the angles into which an undulator does not radiate, and the field that is already present is propagated without change. At a converged load the filter reduces the power at wide angles by about two orders of magnitude, changes the power of the mode by a few percent and does not move the point of saturation ([](startup-noise.md#sn-recommendations)). With the artifact it removes the outermost part of the physical cone, which is between a tenth and a third of the start-up power inside the cone, according to the distance of the derived edge from the cone. The saturated power does not show that loss. The filter requires one further transform in each step, and it increases the run time by about a tenth ([](startup-noise.md#sn-four-configurations)).

The filter is on by default for two reasons. No physical beam produces the emission that it removes, and a converged result requires less run time with the filter than with a larger load and no filter ([](startup-noise.md#sn-four-configurations)). A run with the filter off performs the arithmetic of Eq. [](#eq-k2) unchanged. A comparison with a program that has no such filter, or with a level that was recorded without it, is therefore made with the filter off, and the default does not affect it.

With the filter on, the dependence on the load that remains is that of the power inside the mode. At about a hundred beamlets in a slice that power rises in the exponential regime by a factor of about two ([](startup-noise.md#emission-inside-the-mode)). The rise is the action of the field of each beamlet on that beamlet, and the filter was not measured to remove it. The program prints a warning for a load of fewer than 128 beamlets in a slice, a number that was chosen by measurement ([](startup-noise.md#sn-four-configurations)). With the filter off, an estimate of the artifact that was fitted on one line was in error by more than an order of magnitude on another ([](startup-noise.md#sn-recommendations)), so that the load is then tested for each configuration ([](user-guide.md#ug-convergence)).

A beam that is read from a file may have very different numbers of particles from slice to slice, and the artifact is largest where the number is smallest. The filter is nevertheless applied to every slice and not to the thin slices alone, for three reasons. The filter represents physics that holds for every slice, and its effect on a slice of many particles has no measured consequence. The slippage transports the field from slice to slice, so that unfiltered light from the core of the bunch would pass through every filtered slice of the tail. An irregular load is the task of the [resampler](glossary.md#gl-resampler): the sample mode loads each slice anew from the distribution of the file ([](#sec-import)), with a number of beamlets that the charge of the slice determines ([](shot-noise.md#shot-fewer)).

A generated load whose beamlet size does not exceed twice the highest harmonic of the field set is refused ([](shot-noise.md#shot-size)). The report that a run prints on its load, and the warnings that name its thin slices, are described in [](user-guide.md#ug-output).

(sec-source-filter)=
## The source filter

Each beamlet occupies one point of the transverse plane, and Eq. [](#eq-source) does not depend on the angle of emission. A beamlet therefore radiates into every transverse wavenumber of the grid, up to the Nyquist wavenumber. An undulator of $N_w$ periods radiates the resonant wavelength only within the central cone of half angle $\theta_{con} = \sqrt{1+K^2}/(\gamma\sqrt{N_w})$, and the emission at larger angles is red-shifted out of the bandwidth. The difference is an artifact of the representation of the beam, and [](#sec-convergence) describes its effect on the power that a run reports. The source filter suppresses it, and this section gives the equations of the filter.

With `run.source_filter` on, the source of Eq. [](#eq-source) is transformed, and its transform is multiplied by a sigmoid in the normalized transverse wavenumber,

$$
  \sigma(k_x, k_y) = \frac{1}{1 + \exp\!\big[(\rho_k - 1)/w\big]}, \qquad
  \rho_k = \sqrt{\Big(\frac{k_x}{2 k_{\mathrm{Ny}}\, c_x}\Big)^2 +
                  \Big(\frac{k_y}{2 k_{\mathrm{Ny}}\, c_y}\Big)^2} ,
$$ (eq-sigmoid)

where $k_{\mathrm{Ny}} = \pi/\Delta x$ is the Nyquist wavenumber of the grid. The cuts $c_x$ and $c_y$ are the wavenumbers at which the sigmoid has half its height in the two planes, in units of twice the Nyquist wavenumber. The width $w$ is a fraction of the edge, so that the sigmoid on the axis is $1/(1 + e^{-1/w})$.

The edge of the filter is stated as an angle, because it is a property of the beam and of the gain and not of the grid. A cut of $c_x = c_y = 1$ corresponds to the angle $\lambda/\Delta x$, which is twice the largest angle of the grid, and the cut of the kernel is the angle of the edge divided by $\lambda/\Delta x$. Where the input file states no angle, the filter protects the angle

$$
  \theta_p = \max\!\left(\frac{4\lambda}{2\pi\sigma},\;
                              \sqrt{\frac{2\rho\lambda}{\lambda_u}}\right) ,
$$ (eq-filter-edge)

which is the larger of two angles. The first is four diffraction angles of the fundamental mode, where $\sigma$ is the rms transverse size of the loaded beam. The radiation that can couple to the mode is inside it, and the factor of four was chosen by measurement ([](startup-noise.md#sn-recommendations)). The second is the angle at which the resonant wavelength is red-shifted by the fraction $\rho$, and the emission outside it is beyond the bandwidth of the interaction. Here $\rho$ is the one-dimensional Pierce parameter in the form of Genesis4, which is evaluated from the coupling factor of the undulator and from the peak current of the loaded beam. The ratio of the first angle to the second is proportional to $1/\sqrt{z_R/L_g}$, where $z_R$ is the Rayleigh length of the mode and $L_g$ the gain length. The coefficient of the proportionality was fitted, and on the lines on which it was fitted the two angles are within a factor of two of each other ([](startup-noise.md#eq-anglerule)). Neither angle can therefore be used alone. The larger is protected, because a filter that removes part of the mode removes physical radiation, whereas a filter that leaves part of the artifact is only less effective. The program prints a warning where the ratio of the two angles is outside the interval from 0.3 to 3.

The position of the edge relative to the protected angle is a separate choice. If the edge is at $\theta_p$, the sigmoid has half its amplitude there, and the source retains a quarter of its intensity at the angle that was derived as physical. The key `run.source_filter_tolerance` is the largest fraction $\epsilon$ of the intensity of the source that the filter may remove at any angle within $\theta_p$, and the edge is placed accordingly:

$$
  \theta_{edge} = \frac{\theta_p}{1 - w \ln\!\big[t/(1-t)\big]}, \qquad
  t = \sqrt{1 - \epsilon} .
$$ (eq-filter-tolerance)

The sigmoid passes the amplitude $t$ and the intensity $t^2$ at $\theta_p$, so that the tolerance determines $t$. At $\epsilon = 3/4$ the logarithm vanishes and the edge is at $\theta_p$. This is the default: the value 0.75 is the loss that an edge at the protected angle implies, and it was not chosen independently. A smaller tolerance moves the edge outward, by the factor 1.12 at $\epsilon = 0.2$ and 1.36 at $\epsilon = 0.01$ for the default width of 0.05. The transmission at $\theta_p$ is then maintained, and more of the source at wide angles remains.

The logarithm is evaluated as $\ln t + \ln(1+t) - \ln\epsilon$, which is the same number because $\epsilon = (1-t)(1+t)$, and in which the difference $1 - t$ is not formed. If it were formed, it would be zero for every tolerance below about $2.2\times10^{-16}$, for which $1 - \epsilon$ is rounded to one, although an edge exists for such a tolerance: at a width of 0.01 and a tolerance of $10^{-17}$ the denominator of Eq. [](#eq-filter-tolerance) is 0.60. The three logarithms also cancel without rounding error at $\epsilon = 3/4$, so that the default edge is identical in every bit to the edge that is derived without a tolerance. A tolerance outside the open interval from 0 to 1 is refused before a logarithm is evaluated, because both ends are singular. At $\epsilon = 1$ the denominator is infinite and the edge is on the axis, which a test of the sign of the denominator would accept. A width that is too large for the tolerance makes the denominator zero or negative, and the run is refused with the width that would satisfy the tolerance. An angle or a pair of cuts that the input file states places the edge directly, and the tolerance is then not used ([](input-reference.md#param-global-source-filter)).

The filtered source is added to the field in the transformed plane, before the inverse transform of the plane:

$$
  \tilde E \mapsto \tilde E\, e^{K_2\,\delta z} + 2\,\sigma\,\tilde s .
$$ (eq-filtered-add)

The filter requires one forward transform of the source in each step. The field is not multiplied by $\sigma$. Only the contribution of the beam is filtered, so that a seed, a field that is read from a file and the radiation that already exists are propagated as they are without the filter. The filter is on by default ([](#sec-convergence)). A run with the filter off performs the arithmetic of Eq. [](#eq-k2) unchanged, and a level that was recorded without the filter is therefore reproduced by an input file that turns it off.

The filter acts on the averaged segments alone. The unaveraged model ([](#sec-unaveraged)) deposits from the resolved motion and forms no transformed source. The coherent source ([](#sec-coherent-source)) has already replaced the deposit of the particles by an analytic Gaussian, which has no content at wide angles. Neither case is refused, because the filter is the default and an input file that does not mention it must run. A line of both models is filtered in its averaged segments, and the coherent source turns the filter off for the whole run. Setup states each case in a message under `--verbose`, and the validation suite measures the extent of the filter from the power at the exit ([](validation.md#val-source-filter)).

Two settings of the width are refused. A width that is not positive is refused, where Genesis4 turns its filter off without a message. A width for which the sigmoid on the axis is below 0.99 is refused as well, because such a filter attenuates the coherent source together with the wide angles. The default width of Genesis4, which is 1, gives 0.73 on the axis. At that width the filter was measured to remove half of the physical start-up power inside the cone and to delay the saturation ([](startup-noise.md#tab-sn-filter)). The second refusal does not apply where the input file states the cuts, because an edge at the position of Genesis4 is used with the width of Genesis4.

The statistics of the field use the protected angle whether the filter is on or off. Each record that contains the angular moments of the field contains `power_inside_angle`, the power within $\theta_p$ of the axis, or within the angle that the input file states. It is evaluated from the transform that the moments require. This angle does not follow the edge as the tolerance decreases, so that the runs of a scan of the tolerance are measured with one acceptance. The difference between the total power and `power_inside_angle` is the emission of the point beamlets at wide angles, which an unseeded run must separate from the mode before its power is stated.

:::{dropdown} Genesis4 source
The filter is transcribed from [`FieldSolverFFT::init`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L131-L153), which forms the table of the sigmoid, from the filtered branch of [`FieldSolverFFT::FFT`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L74-L90) and from [`FieldSolverFFT::initSourceFilter`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L165-L175). The table is formed on the shifted index of Genesis4. On a grid of an even number of points that index is displaced by half a wavenumber from the modes of Eq. [](#eq-k2). The edge and the width that are derived from the beam have no Genesis4 original. Genesis4 added the filter in release 4.6.12 with its FFT solver, and its changelog describes the filter as the suppression of strongly diffracting components of the field that arise from a rough distribution of the source. At the defaults of Genesis4 the edge is outside the grid, so that its default filter is the gradual decrease of the sigmoid alone. The exponent of Eq. [](#eq-sigmoid) is limited to 700 in Lucifer and is not limited in Genesis4. The limit is not reached at the cuts of Genesis4. It is reached for a cut so small that the corner of the grid is far outside the edge, where the exponential overflows and $\sigma$ is zero in double precision.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-source-filter).

(sec-slippage)=
## Time dependence and slippage

Under the slice propagator the field record is a circular buffer over the index of the planes of the field. The slippage rotates the index, and no plane is copied. Slice $i$ of the beam is coupled to the plane

$$
  \mathrm{ifld}(i) = 1 + \mathrm{mod}(i - 1 + \texttt{first},\, n_{\mathrm{slice}})
$$ (eq-fieldindex)

of the record, and every operation that reads the record in the order of time, such as a diagnostic or a dump, uses the same map. The slippage accumulates in a running total $S$, in units of $\lambda_s$. Each step in an undulator adds

$$
  \delta_{\mathrm{slip}} = \frac{\delta z\,(1 + a_w^2)}{2\gamma_0^2\,\lambda_s},
$$ (eq-slipstep)

and whenever $|S| > 0.8\cdot\texttt{n\_wavelength}$ the record is rotated by one slice and $S$ decreases by `n_wavelength`. The plane that was coupled to the head of the window is set to zero and becomes the plane of the tail. Radiation thus leaves the window at its head, and a field of zero enters behind the bunch, so that the window is not periodic. For slippage in the backward direction the operations are reversed.

An interlude adds nothing to $S$ at its own steps, but the particles are tracked through it. The interlude model of Genesis4 evaluates the term of the path length of Eq. [](#eq-interludetheta) once in each element, and the seam of Bmad tracks each slice through the map of the element. In the seam the dependence of the path length on the momentum, which is $R_{56}$ and the corresponding transverse terms, therefore enters the $z$ of each particle and, by Eq. [](#eq-theta), its $\theta$, while the reference phase advances by `fel_phi0_rate`. The contribution of the interludes to the slippage is their length $L_z$, which is accumulated until an undulator follows. The last element of the run of interludes then receives $\lfloor L_z/(2\gamma_0^2\lambda_s)\rfloor + 1$ wavelengths of slippage. The last element of the lattice receives the same expression in every case, so that it receives one wavelength where no interlude follows the last undulator. Genesis4 does the same, and the schedule retains the addition, because a schedule without it has one rotation fewer than that of Genesis4 ([](validation.md#val-mutations)).

The total $S$ is part of the state of the field. A field dump is written in the order of time, so that the index `first` does not appear in the file. The dump contains $S$ as the attribute `slippageResidual` of its group `lucifer/field`, in wavelengths of the fundamental and with its sign, because $S$ is negative after a rotation as often as it is positive. A continuation of a run (`run.continuation`) restores $S$, and its rotations then occur at the steps at which those of the uninterrupted run occur. If $S$ began at zero, every later crossing of the threshold would be displaced by the value that was lost. The two schedules might later have the same number of rotations, but the field would in the meantime have been coupled to other slices. A continuation from a file without the attribute is refused. A run that is *not* a continuation does not use the attribute, prints a message, and begins its record at the boundary of a slice. A value whose magnitude is `n_wavelength` or more is refused in both cases ([](input-reference.md#param-global-continuation)).

Under the spectral propagator, `field.propagator = "spectral"`, the window is transformed along the slices as well ([](spectral-field.md#spectral-what-changes)). Each frequency then diffracts at its own wavenumber $k_0 + \kappa$, and the slippage is the [phase ramp](glossary.md#gl-ramp-phase) $\exp(-i\kappa\delta)$, which is continuous and has neither a threshold nor a rotation. The field is then at no time a fraction of a slice behind the beam, whereas the rotation leaves it up to a slice behind between two crossings of the threshold. Because the transform is periodic, the window is followed along $\tau$ by a [pad](glossary.md#gl-pad) of 4 free planes and by an absorbing layer of 12 planes with a $\cos^2$ profile. The escaped-field [bank](glossary.md#gl-bank) takes its planes from the first plane of the pad, each time the accumulated slippage passes a whole plane of the field ([](spectral-field.md#spectral-bank)). A step slips the field by at most one slice in one pass, and the slippage of an interlude is applied in such passes. A field dump has a `slippageResidual` of 0 under this propagator. Backward slippage is refused under it, as it is with the bank.

:::{dropdown} Genesis4 source
`fel_apply_slippage` is [`Control::applySlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Control.cpp#L158) for one node with shared memory, on which the exchange between the MPI nodes is the identity. The schedule of `fel_setup_slippage` is from [`Lattice::calcSlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L153), with the addition at the end of the line ([lines 191 to 193](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L191-L193)). The running total $S$ is the `accuslip` of Genesis4. The escaped-field bank, the pulse file and the spectral propagator have no Genesis4 original.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command), and those of the spectral propagator in [](validation.md#val-spectral).

## Loading

The load of the beam is the subject of [](particle-load.md), which was a part of this manual. The sequence of operations that generates a load is described in [](#sec-loading).

### The sample mode

The mode in which the macroparticles of each slice are generated from the distribution of the bunch is described in [](#sec-loading).

### The keep mode

The mode in which every particle of a bunch is retained is described in [](#sec-keep).

### The electrons mode

The mode in which every electron is a particle is summarized in [](#sec-electrons) and described in [](electrons-mode.md).

### Quiet start

The beamlets of the [quiet start](glossary.md#gl-quiet-start), the number of beamlets in a slice and the size of a beamlet are described in [](#sec-quiet).

### Weighted shot noise

The two methods by which the shot noise is imposed on a load, the groups and the [quiet floor](glossary.md#gl-quiet-floor) are described in [](#sec-noise).

## The resampler

The resampling of a bunch from a file into the slices is described in [](#sec-import).

(sec-pardump)=
## Particle dumps

A run writes the slices of its beam as an openPMD file (`.beam.h5`) through `hdf5_write_beam` of Bmad, and it reads a beam of slices through `hdf5_read_beam`. No other format of a sliced beam is read or written. A `beam.file` that is not openPMD is refused ([](input-reference.md#param-beam-beam-file)), and `tests/scripts/convert_genesis.py` converts a Genesis4 `.par.h5` file in the conventions of [](#sec-units) in either direction. The bunch from which the slices are loaded can in addition be written as a distribution file of Genesis4, by the key `beam.write_genesis_dist`.

The format was chosen for its representation of the charge. The macro-charge of openPMD is the weight $w_j$ of each particle, so that a beam of unequal weights is preserved. A Genesis4 `.par.h5` file contains one current for each slice, which is Eq. [](#eq-importcurrent) of [](#sec-import) in the opposite direction. A reader must divide that current equally among the particles of the slice, because Genesis4 has no weight for a particle. The conversion to that format therefore refuses a beam of unequal weights, which the file would return with equal weights.

The division into slices is the `particlePatches` of the standard, which is its partition of the record of a species. There is one patch for each slice, in the order of the window, and an empty slice is a patch of no particles. The number of patches is the number of slices of the window. The file states in addition the position of each slice in time, in the `timeOffset` of its particles, and the reader compares that position with the index of the patch. openPMD has no place for the wavelength or for the number of wavelengths in a slice. Both are taken from the input file, as `field.lambda0` and `window.n_wavelength` ([](input-reference.md#param-wavefront-lambda0)). A dump is not read without a `field.lambda0`, because a wrong wavelength would change every phase of the run. Neither the beamlet size nor the `one4one` flag of Genesis4 is stored. The flag states that each macroparticle is one electron, which the weights state already.

The reference phase is contained in the time coordinate of the file. The records of the standard have no place for $\varphi_0$, so that a reader of those records begins with $\varphi_0 = 0$. A dump of the lag $z_j$ alone would be read with each $\theta_j$ smaller by $\varphi_0$. The field is dumped with its absolute phase, so that the phase of the beam relative to the field would differ, which is a change of the state of the run. A dump therefore writes $\beta_j \theta_j / k_s$ in place of $z_j$. The time of the file is then $-\theta_j/(k_s c)$, and a reader that begins with $\varphi_0 = 0$ obtains the phase that the file states. Genesis4 stores $\theta$ itself, so that the two formats represent the same state.

The phase that is obtained in this way equals the original, but it is formed from numbers of another magnitude, and it differs from the original by the rounding error of $\varphi_0$. A segment of high gain amplifies that difference. A dump at a boundary at which a run can be continued therefore also contains the group `lucifer/checkpoint`, with $\varphi_0$ and the coordinates $z_j$ themselves. A continuation (`run.continuation`) takes both from that group and refuses a file without it ([](reading-output.md)).

The transformation of the coordinates, and not the file, limits the precision of a dump. openPMD stores absolute momenta and a time, so that $p_x/p_0$, $p_y/p_0$ and $z$ pass through $P/p_0$ and $-\beta c\,\delta t$. The momentum deviation $p_z$ is stated by the file. The difference of the energies of two dumps is therefore more accurate when it is formed from $p_z$ than when it is formed from $\gamma$, whose rounding error of one unit in the last place can exceed the difference.

## Slice migration

The transfer of a particle from one slice to another during a run, and its effect on a load of beamlets, are described in [](#sec-migration).

(sec-collective)=
## Collective effects

Three collective effects act on the beam of an averaged run: the wakes of the vacuum chamber, the space charge, and the short-range wakes of Bmad elements. None of them is applied within an unaveraged segment, and a run that combines an unaveraged segment with a wake or with space charge is refused ([](input-reference.md#element-wakes)). On the [device](glossary.md#gl-device) the wake of the chamber is applied, and space charge and the wake of a Bmad element are refused.

(sec-wakes)=
### The wakes of the vacuum chamber

The wakes of the chamber act as a rate of energy loss that is uniform within a slice. The rate is formed from three wake functions of a single particle, which are tabulated over the window at the resolution of one wavelength, $w(s_i)$ with $s_i = (i-1)\lambda_s$, in eV per meter and per electron. A negative value is a loss.

The resistive-wall wake (`fel_resistive_wall_wake`) is obtained by numerical integration of the impedance of Bane and Stupakov (SLAC-PUB-10707), with the frequency-dependent conductivity of the Drude model and the surface impedance of Leontovich:

$$
\begin{gathered}
  \sigma(k) = \frac{\sigma_0}{1 - i k c\tau}, \qquad
  \zeta(k) = (1-i)\sqrt{\frac{k}{2\sigma(k) Z_0}}, \notag\\[2pt]
  Z_{\mathrm{round}}(k) = \frac{Z_0/(2\pi a)}{1/\zeta - i k a/2},\\[2pt]
  Z_{\mathrm{flat}}(k) = \int_0^{X}\!
     \frac{Z_0/(2\pi a)\; dx}{\cosh x\,[\cosh x/\zeta - i k a\,\mathrm{sinhc}\,x]},\\[2pt]
  w(s) = -e\,\frac{2c}{\pi}\int_0^{k_{\max}} \mathrm{Re}\,Z(k)\cos(k s)\, dk .
\end{gathered}
$$ (eq-bszk)

The integral over $k$ extends to $k_{\max} = 100/s_0$ in 1000 trapezoidal intervals, where $s_0 = (2a^2/(Z_0\sigma_0))^{1/3}$, and the integral of the flat chamber extends to $X = 15$ with 20000 points.

The geometric wake of the undulator gap is $w(s) = -\frac{Z_0 c\, e}{\pi^2 a\, L_{\mathrm{gap}}}\,2\sqrt{g/2}\,\sqrt{s}$, multiplied by 0.956 for a flat chamber, and it is convolved with the derivative of the current. The wake of the surface roughness is $w(s) = \frac{r_r}{\pi}\frac{4}{a^2} \frac{e}{4\pi\varepsilon_0}\,\mathrm{Re}\!\int e^{-iq\tau} K(q)\,dq$, where the integral is taken along a contour of four segments in the complex plane of $q$, $r_r = \pi^3 h^2 a/L_r^3$ and $\tau = 2\pi s/L_r$. The value of each wake function at $s = 0$ has half weight, in accordance with the fundamental theorem of beam loading. The key `wake.write_kernels` writes the three wake functions to a file, from which a table for the wake of a Bmad element can be prepared ([](input-reference.md#param-write-wake-kernels)).

The convolution with the current and the application of the loss are `fel_wake_update` and `fel_wake_apply`. The currents of the slices are interpolated to the resolution of one wavelength, with zeros beyond the head of the window, and are converted to electrons in each interval. For each slice the wake is summed over the charge ahead of it, and the sum is averaged over the `n_wavelength` intervals of the slice. The zeros beyond the head correspond to a density that is trapezoidal within the first slice. The resulting deficit of half a slice at the head is the bound of the comparison with the wake of a Bmad element ([](validation.md#val-bmad-element-wakes-across)). The rate of energy loss of slice $i$ is

$$
  \begin{aligned}
    \mathcal{E}_i = \frac{1}{\texttt{n\_wavelength}}
      \sum_{j=0}^{\texttt{n\_wavelength}-1} \sum_{k\ge0} \Bigl[
        &N_{i,j+k}\,\bigl(w_{\mathrm{res}}+w_{\mathrm{rou}}\bigr)_k \\
        &+ N'_{i,j+k}\, w_{\mathrm{geo},k} \Bigr]
      + \mathcal{E}_{\mathrm{ext}} ,
  \end{aligned}
$$ (eq-eloss)

where $N$ is the number of electrons in an interval of one wavelength, counted from the start of slice $i$ toward the head, $N'$ is its difference between successive intervals, and $\mathcal{E}_{\mathrm{ext}}$ is the loss rate `wake.loss` that the input file states.

Each particle of slice $i$ loses $\Delta\gamma = \mathcal{E}_i\,\delta z/(m_e c^2)$ in a step. The loss is applied in every element, because the chamber continues between the undulators, and the $z$ of the particle is multiplied by $\beta_{\mathrm{new}}/\beta_{\mathrm{old}}$, so that $\theta$ is not changed by the loss. The convolution is evaluated once for as long as the currents cannot change, and again after each pass of the slice migration. With `run.device = "metal"` the kernel of the push applies the same $\Delta\gamma$ inside an undulator, as an addition to the energy offset that leaves the fixed-point phase unchanged, and the host applies it between the undulators ([](validation.md#val-device-wake)).

(sec-spacecharge)=
### Space charge

The space-charge field on a particle is the sum of a short-range field, which is resolved within a wavelength, and of a long-range field between the slices.

The short-range field (`fel_shortrange_ez`) is solved for each slice separately. The particles are assigned to radial cells about the charge-weighted centroid of the slice. The radius of the grid is `space_charge.rmax`, or 1.5 times the largest distance of a particle from the centroid where that product exceeds `space_charge.rmax`. A slice whose charge is at one transverse point has no extent. Where `space_charge.rmax` is not positive either, the run is refused. The volumes of the cells are proportional to the square of the width of a cell, so that the field of such a slice has no limit, and the force is physical, because particles at one transverse point and at different phases act on each other. A slice without charge has no field. For the azimuthal modes $m = -n_\phi, \ldots, n_\phi$ and the longitudinal harmonics $l = 1, \ldots, n_z$, the tridiagonal radial system of the potential of the harmonic is solved. The volumes of the cells are $V_1 = \pi\,dr^2$ and $V_i = \pi\, dr^2(2i-1)$, the off-diagonal elements are $2\pi(i-1)$, the logarithmic terms of the rings are $-2\pi m^2\ln\frac{i}{i-1}$, and the outer boundary contributes $-2\pi N$. The source of particle $j$, with its weight, is

$$
  \frac{Z_0}{m_ec^2}\,\frac{c\, w_j}{\Delta s}\,\frac{1}{k_s}\;
  e^{-im\phi_j}\, e^{-il\theta_j},
$$ (eq-scsource)

and the scale of the operator is $-\gamma_z^2/k_s^2$, where $\gamma_z^2 = \gamma_0^2/(1+a_w^2)$ inside an undulator and $\gamma_z^2 = \gamma_0^2$ in a drift. Each particle receives $e_z \mathrel{+}= 2\,\mathrm{Re}\bigl[e^{im\phi}e^{il\theta} u_m^l(r)\bigr]$, in units of $m_ec^2$ per meter, which enters Eq. [](#eq-dgamma).

The long-range field (`fel_longrange_esc`) is a sum over the slices of the window:

$$
  E_i = \frac{\Delta s}{2\pi c\,\varepsilon_0}\sum_{j\ne i}
    \mathrm{sgn}(i-j)\,
    \Bigl[1 - \frac{|d_{ij}|}{\sqrt{d_{ij}^2 + \sigma_{x,j}\sigma_{y,j}}}\Bigr]
    \frac{I_j}{\sigma_{x,j}\sigma_{y,j}},
$$ (eq-longrange)

$$
  d_{ij} = (j-i)\,\Delta s\,\gamma_z .
$$

The transverse scale of slice $j$ is the product $A = \sigma_{x,j}\sigma_{y,j}$, which is an effective area and *not* a sum of variances ([](validation.md#val-wakes-and-space-charge)). The bracket of Eq. [](#eq-longrange) divided by the area, $(1 - |d|/\sqrt{d^2+A})/A$, is evaluated as $1/[\sqrt{d^2+A}\,(\sqrt{d^2+A}+|d|)]$, which contains no difference of nearly equal numbers. For a slice whose charge is at one transverse point, which the migration can produce, $A = 0$ and the expression has the value $1/(2d^2)$. The field of that slice is then that of a point charge, $q/(4\pi\varepsilon_0 d^2)$. The term of a particle $j$ of slice $i$ in the equations of motion is $e_z^{\mathrm{short}}(j) - E_i/(m_ec^2)$.

The `space_charge_method` of each element determines whether space charge acts in it, and the switch `csr_and_space_charge_on` of Bmad enables it for the lattice as a whole, as in every Bmad program ([](input-reference.md#input-space-charge)). An FEL element with the method `slice` receives the two fields above. The slices are then the bins, and the `n_bin` of the `space_charge_com` of Bmad is not used. An interlude with the method `slice` receives them under the interlude model of Genesis4, within the transcribed step. An interlude in the seam of Bmad receives neither. The seam tracks the bunch of one slice at a time through `track1_bunch`, whose calculations of space charge and of coherent synchrotron radiation require the centroid orbit of the whole beam, which the walk does not hold. An interlude that states a `space_charge_method` or a `csr_method` while the switch is on is therefore refused at setup. The collective effects in the seam are the wake of the chamber and the wakes of the elements.

The transcribed solver is the one model of space charge ([](input-reference.md#param-space-charge-model)). It contains the longitudinal harmonics $l \ge 1$ of the microbunching and the factor $\gamma_z^2$ in the scale of the operator, neither of which has a counterpart in the slice model of Bmad.

(sec-seamwake)=
### The wakes of Bmad elements across the window

An element that has a short-range wake of Bmad (`sr_wake`), either as pseudomodes or as a table `z_long`, acts across the whole window. For such an element alone the slices are concatenated into one bunch in the coordinate of Eq. [](#eq-zglobal), and the wake routines of Bmad are applied to that bunch without change. In an interlude of the seam the wake is applied by `track1_bunch`, once in each passage and at the step `ds_wake`. In an interlude under the model of Genesis4 it is applied as one kick of `track1_sr_wake` after the transcribed step. In an FEL undulator it is applied as one kick of `track1_sr_wake` to the whole window, at the step nearest the middle of the element, and $z$ is rescaled so that $\theta$ is not changed, as in [](#sec-wakes).

The conventions of Bmad are the following. The index `ix_z(1)` is the head of the bunch, at the largest $z$. The wake of a pseudomode is $W(\delta z) = A\,e^{\Gamma\delta z} \sin(2\pi\phi + k\,\delta z)$, and a particle receives $W(0)/2$ from itself. A table `z_long` is positive for a deceleration, and its causal side is $\delta z<0$. The wake functions of [](#sec-wakes) are stored as a loss with its sign, so that their sign is the opposite of that of a table. The wake of an element that is superimposed or divided belongs to its lord and is found through `pointer_to_wake_ele`. The run is refused where `sr%z_max` or the extent of the table does not cover the window, and for a long-range wake ([](input-reference.md#element-wakes)).

:::{dropdown} Genesis4 source
The wake functions of [](#sec-wakes) are transcribed from [`Wake::singleWakeResistive`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L293) (`fel_resistive_wall_wake`, with its grids of integration unchanged), [`singleWakeGeometric`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L231), and [`singleWakeRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L176) with [`KernelRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L140) and [`TrapIntegrateRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L157). `fel_wake_update` is [`Collective::update`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Collective.cpp#L133), with its convolution and its half weight at $s = 0$, and `fel_wake_apply` is [`Collective::apply`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Collective.cpp#L109). In [](#sec-spacecharge), `fel_shortrange_ez` is from [`EFieldSolver::shortRange`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L197), [`analyseBeam`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L122), [`constructLaplaceOperator`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L176) and [`tridiag`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L260), and `fel_longrange_esc` from [`longRange`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L56). The entry into the equations of motion is that of [`BeamSolver::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L50-L61), `ez = getEField + eloss`.

Five things differ. The currents of the slices and the centroid are weighted by the charge. The kernel of the long-range field is evaluated in the form without a difference, and a slice of zero area has the limit of the kernel, where Genesis4 sets the area to 1. The short-range solve is refused for a slice without extent where no radius is stated. The radius of the short-range grid is enlarged for one slice at a time, where Genesis4 retains the enlarged radius. The constants are those of Bmad. [](#sec-seamwake) uses the `wake_mod.f90` of Bmad unchanged, and the concatenation has no Genesis4 original.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-wakes-and-space-charge) and [](validation.md#val-bmad-element-wakes-across).

(sec-seam)=
## The seam

Outside the FEL elements the beam is tracked by Bmad, which is the default of `run.interlude_model` ([](input-reference.md#param-global-interlude-model)). Each slice is copied into a bunch of Bmad without a transformation, because the stored coordinates are those of Bmad, and the $p_0c$ of the element is compared with that of the beam. `track1_bunch` tracks the bunch. The field is propagated over the same length by `wavefront_drift`, or by `fel_spectral_drift` under the spectral propagator. The reference phase advances by Eq. [](#eq-phi0rate) with the reference wavenumber $k_s/(2\gamma_0^2)$ of a drift, once for each element, or once for each piece of an element that `run.interlude_ds_step` divides. Under absolute time tracking the phase between the beam and the light is in addition retained across the element ([](#sec-phasing)).

The reference energy is that of the lattice, $\gamma_0 = E_{\mathrm{tot}}/m_ec^2$ at the beginning element, and the input file has no key for it. The parameters of each FEL element are likewise attributes of the lattice ([](#sec-element)). The input file states the quantities that belong to a run and not to an element, among them the wavelength `field.lambda0` and the harmonics of the field set.

The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command).

(sec-unaveraged)=
## The unaveraged mode

The unaveraged model (`fel_unaveraged_mod`), which `fel_method = unaveraged` selects for an element ([](#sec-element)), integrates the particles through the field of the undulator itself, and the radiation acts on them as a kick at each [substep](glossary.md#gl-substep). The model contains no average over a period and no resonance approximation. It retains the field on a grid and the Lorentz force, where the MINERVA code of Freund and van der Slot expands the field in modes. A step of the model requires more than an order of magnitude more run time than a step of the averaged model ([](validation.md#val-unaveraged-kept)). In return the model contains what the averaged map does not: the oscillation of the electron within a period, an account of the energy that the beam loses, a coupling that assumes no polarization, and a current with arbitrary harmonic content.

The model is also an independent test of the averaged model. Each quantity that the averaged map takes as an input, namely the coupling factor $f_c(h)$, the transverse factor $f_{aw}$ and the behavior at the ends of a segment, results from the unaveraged dynamics, so that in this model it is measured. The two models share no approximation. No routine of the averaged coupling is called from the unaveraged model, and the validation suite searches the source for such a call. The model measures its agreement with Eq. [](#eq-fc) and does *not* use that equation.

The kick and the deposit of the model resolve the whole current of the oscillation of each particle. A beam that has physical shot noise therefore radiates continuously into the band of the slowly varying envelope and loses the corresponding energy. The averaged model does not contain this spontaneous emission as a loss of the beam, because it imposes the shot noise once, when the beam is loaded. A load of beamlets without imposed noise does not show the effect, since the beamlets cancel the shot noise. The radiation of one undulator in this model is compared with the closed forms of undulator radiation in [](undulator-spectrum.md#und-unaveraged).

As in the averaged model, the slices are advanced in parallel, and the results are identical in every bit for every number of threads, because each slice has private state and the sum of the energies is taken in a fixed order.

(sec-unavg-step)=
### The substep

The substep $\delta$ is $\lambda_u/20$ by default, and fewer than 10 substeps in a period are refused ([](input-reference.md#param-global-unaveraged-steps-per-period)). The lower bound rests on the convergence of the measured coupling factor with the number of substeps ([](validation.md#val-the-unaveraged-mode-fc)), and it agrees with the range of 10 to 30 steps in a period that the publications on MINERVA report. Each substep is a symmetric (Strang) splitting: half of the magnetic push, the kick of the radiation and the deposit of the source at the midpoint, and the second half of the magnetic push. The source is added to the plane of the record from which the kick was evaluated, and the sum is then propagated by the diffraction of Eq. [](#eq-k2), with the factor 2 of the source of [](#sec-field).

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

in the notation of Eq. [](#eq-phi0rate), and the rate is the difference of two quantities of the magnitude of the slippage. The energy $\gamma$ is constant in the push, because a magnetic field does no work, and it changes only in the kick.

The field of the undulator enters through $b = \nabla\times a$, where $a = eA/m_ec$. The potential of a planar undulator is $a_x = a_0\, g(s) \cos(k_u s)\cosh(k_u y)$ with $a_0 = \sqrt2\,a_w$, and that of a helical undulator is $(a_x, a_y) = a_0\, g(s)\,(\cos k_u s, \sin k_u s)\,(1 + k_u^2 r^2/4)$ with $a_0 = a_w$. Both are models for the neighborhood of the axis, and the focusing that results from their average over a period is that of [](#sec-natfocus). An element with an offset, with a `kx` or with a kick has the more general potential of [](#sec-element).

The envelope $g(s)$ rises as $\sin^2$ over $n_{\mathrm{ramp}}$ periods at the entrance of the element and falls in the same way at its exit ([](input-reference.md#param-global-unaveraged-ramp-periods)). It is continuous in value and in slope, and the terms in $g'$ are retained in $b$. The oscillation of the electron therefore grows adiabatically and vanishes at the ends of the segment, where the kinetic momentum of this model and the averaged momentum of the averaged model are the same quantity. Inside the segment they differ, and the beam has a flag (`quiver_in_px`) that is set there. The step of the averaged model, the conversion of a slice to a bunch of Bmad and the entry of the unaveraged model test the flag. An undulator without [ramps](glossary.md#gl-ramp-end) would leave a spurious transverse momentum of $K/\gamma$ in the beam at its exit. For this reason the absence of a stated ramp is not read as a hard edge, and a hard edge is obtained only by the explicit value that the key defines.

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

The source is the deposit of Eq. [](#eq-source) without the coupling factor and with the actual current of the oscillation in its place. The factor $1/u_s$ stands where the averaged model has the $1/\gamma$ of Genesis4. With $1/u_s$ the kick and the source are dual terms of one wave equation. Both are formed from the same $u_s$, the same operands and the same bilinear weights, and the source is added to the plane from which the kick was evaluated before the unitary diffraction, $E' = D(E + 2S)$. The coherent exchange of energy then cancels identically in the sum of the energies of the beam and of the field, and only the spontaneous emission and the rounding remain in the [ledger](glossary.md#gl-ledger). The limit of the average over a period changes by a relative amount of order $1-\beta_\parallel$ in the exchange of $1/\gamma$ for $1/u_s$. The average of the pair over a period reproduces the coupling factor of [](#sec-coupling), in which the difference of the Bessel functions arises from the longitudinal oscillation of the electron in a planar undulator.

The order of the two operations is essential. If the source were added after the diffraction, $E' = DE + 2S$, the beam would lose the cross term with $E$ while the record would gain the cross term with $DE$. The difference, $4\,\mathrm{Re}\langle (D-I)E, 2S\rangle$, is of first order in the diffraction phase of a substep and is halved when the substep is halved.

The plane of the record that is stored is the field at the midpoint of the substep, $M_n = D_{h/2}E(z_n)$, which advances as $M_{n+1} = D_h(M_n + 2S_n)$, since two successive half diffractions of the symmetric splitting combine into a whole one. The scheme is of second order only if the record is transported to the midpoint at the entrance of the segment and back to the plane at its exit, by $D_{\pm h/2}$ once each. The field that a segment receives is defined on its entrance plane, and the field that it delivers is used on its exit plane. Without the two transports the particles would interact with a field half a substep from their position, and the exit plane would receive a field half a substep beyond it, which are errors of first order. With them a refinement of the substep at a fixed grid converges at second order in the field and at fourth order in the energies of the particles, the push being of fourth order ([](validation.md#val-the-unaveraged-mode-fc)). A frame that is written inside the segment is transported back by the same half substep for the output, so that it contains the field of the plane that it names.

(sec-unavg-energy)=
### The energy of a record step

The stored coordinate is the $p_z$ of Eq. [](#eq-kinematics), and the push is integrated in $\gamma$. A kick changes $\gamma$ by a quantity that is small compared with $\gamma$, so that a sum of kicks formed in $\gamma$ itself would be rounded at $2^{-53}\gamma$ at every kick, and the conversion $p_z = (\hat P - \hat P_0)/\hat P_0$ at the exit would return that rounding to the stored coordinate. The push requires $\gamma$ only to its own rounding, and $\gamma$ receives each kick. The routine `fel_unavg_step` holds in addition the energy at the entry of the record step, $\gamma_{\mathrm{in}}$, and the sum $\Delta\gamma$ of the kicks of the step, which is accumulated as a separate number. At the exit the stored coordinate gains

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

The window is an open system, because light leaves it at its head. $U_{\mathrm{esc}}$ is the energy that the slippage has transported out of the window, which under the slice propagator is added at each rotation of the record. Under the spectral propagator the energy in the pad is included in $U$, and $U_{\mathrm{esc}}$ is the energy that the absorbing layer has removed ([](#sec-slippage)). $U_{\mathrm{sp}}$ is the accumulated energy of the deposits, $\sum|\Delta E_{\mathrm{src}}|^2$. It is the one term of the energy of the field that the duality of the kick and the deposit does not take from the beam, and physically it is the spontaneous emission of a substep. $U_{\mathrm{esc}}$ vanishes in a steady state, and $U_{\mathrm{sp}}$ does not. A deposit is proportional to the substep $\delta$, so that the sum of $|\Delta E_{\mathrm{src}}|^2$ over the $L/\delta$ substeps of a length $L$ is proportional to $\delta$. The sum $E_{\mathrm{beam}} + U$ of the first two terms alone is therefore conserved to first order in the substep, and the sum of Eq. [](#eq-ledger) to rounding. $E_{\mathrm{rad}}$ is the energy that the beam has radiated under the radiation switches of `bmad_com`. It is the sum of the losses that were applied and not an expectation, and it is zero with the switches off, which is their default. The levels of both sums, and the seed power down to which the ledger is conserved, are recorded in [](validation.md#val-energy-change).

The conservation presupposes that radiation is the only channel by which the beam loses energy. A wake would transfer energy of the beam to the chamber, for which the ledger has no term, and this is one reason for which wakes and space charge are refused with this model ([](#sec-collective)).

The physical field of the scalar envelope is $E_x = \mathrm{Re}[-i\hat E e^{i\Psi}]$ for a planar undulator. For a helical undulator it is $(E_x, E_y) = (\mathrm{Re}[-i\hat E e^{i\Psi}], \mathrm{Re}[\hat E e^{i\Psi}])/\sqrt2$, which is the pair $(1, +i)$ that rotates with the electron. The intensity is $|\hat E|^2/2Z_0$ in both cases, so that the power of [](#sec-field) has the same definition in both models.

(sec-spontaneous)=
### Spontaneous emission

The classical rate of the loss of energy to spontaneous emission in an undulator is $d\gamma/ds = \tfrac23 r_e \gamma^2 k_u^2 a_w^2$, where $a_w$ is the rms value and both polarizations are included. Genesis4 uses the same coefficient, and the radiation damping of Bmad in the same undulator reproduces the rate ([](validation.md#val-spontaneous-emission-the-two)).

The two models are related to this rate in different ways. The averaged model emits the radiation and takes no energy from the beam for it. Its step adds $2S$ to the field, while the particles receive the kick of $E$ alone, so that the part $4|S|^2$ of the energy of the field is created. The optional module `&sponrad` of Genesis4, which is off by default, adds the corresponding loss. The unaveraged model conserves energy by the construction of [](#sec-unavg-kick), so that its beam loses the energy of that part of the emission which the grid represents, namely the angles up to $\theta_{\max} = \lambda/(2\,\Delta x)$. This part is a small fraction of the classical rate, and it is proportional to the solid angle that the grid represents, which identifies it as undulator radiation limited by the acceptance of the grid ([](validation.md#val-spontaneous-emission-the-two)).

Both models obey the switches `bmad.radiation_damping_on` and `bmad.radiation_fluctuations_on` of Bmad, which every tracking routine of Bmad obeys. The interludes obey them through `track1`, and the step of the FEL applies them itself. With the damping on, each particle loses $d\gamma_j = -\tfrac23 r_e \gamma_j^2 k_u^2 a_w^2 \int g^2\,ds$ in a record step, with its own $\gamma_j$ and with the integral of the square of the envelope, so that a ramp of the unaveraged model radiates according to its actual field. For the $\sin^2$ ramps the integral reduces the loss by the factor $1 - \tfrac{5}{4}\,l_{\mathrm{ramp}}/L$, and the loss of the unaveraged model is this explicit term together with the fraction that the grid represents.

With the fluctuations on, the energy of the particles receives the variance of quantum diffusion, $1.015\times10^{-27}\, k_u^3 a_w^2 F(a_w)\gamma_0^4$ per meter, where $F$ is the fit of Genesis4 to the form of Saldin ([](references.md)). One random number is drawn for each beamlet, because independent kicks of the particles of a beamlet would destroy the cancellation of the quiet start. The numbers are drawn serially, in a fixed order of the slices, so that the result does not depend on the number of threads. Genesis4 obtains the same variance from uniform random numbers multiplied by $\sqrt3$, where Lucifer draws Gaussian ones. The radiated energy is the term $E_{\mathrm{rad}}$ of the ledger. With the switches off, which is the default, no result of either model changes in any bit.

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

(sec-vector)=
### Two polarizations

The radiation has the pair of envelopes $(\hat E_x, \hat E_y)$ in three cases: where an FEL element has a tilt, where the seed is polarized in $y$, and where the field that is read from a file has both components. In every other case $\hat E_y$ is not allocated, and the arithmetic of the run is that of one component, so that each [tier](glossary.md#gl-tier) of the validation suite is reproduced in every bit. The diffraction acts on each polarization separately. The power and the intensity are the sums $|\hat E_x|^2 + |\hat E_y|^2$.

Each averaged element has a polarization vector $\hat p$ of two components, which is $(\cos t, \sin t)$ for a planar element of tilt $t$ and $(1, +i)/\sqrt2$ for a helical element. Its kick is evaluated from $E_{\mathrm{eff}} = \hat p^\dagger\!\cdot\!(\hat E_x,\hat E_y)$, and its deposit is $\hat p\,S$, which reduces to the scalar convention where one polarization is present. The handedness of the helical vector is determined by the field of the undulator. The potential $a = a_0(\cos k_u s, \sin k_u s)$ rotates the velocity counterclockwise along $s$, as the `helical_model` field of Bmad does. The physical field of a component is $\mathrm{Re}[-i\hat E_c e^{i\Psi}]$, and the phase of the carrier decreases with time, so that the pair which rotates with the electron is $(1, +i)$.

The unaveraged model requires no polarization vector. Its kinetic momenta are real, and each component of the momentum does work on, and deposits into, its own component of the field. The field of an element with a tilt is the analytic potential without the tilt, evaluated in the rotated frame. The Lorentz force selects the handedness without a vector, and a seed of the opposite handedness leaves the beam without a modulation. The scalar envelope of a helical undulator is the combination $(\hat E_x - i\hat E_y)/\sqrt2$ that rotates with the electron, and the scalar and the vector representations agree to rounding in a run from noise ([](validation.md#val-two-polarizations-vector-radiation)).

The levels at which the statements of this section are checked are recorded in [](validation.md#val-two-polarizations-vector-radiation).

(sec-field-set)=
### The field set and harmonic radiation

The walk advances an ordered set of radiation fields (`fel_field_struct`), each with its harmonic number, its wavefront, its state of slippage and its bank of escaped light. The first member is always the fundamental, with respect to which the ponderomotive phase, the advance of the reference phase and the schedule of the slippage are defined. The set is the list `field.harmonics` of the input file ([](input-reference.md#param-wavefront-harmonics)).

The field of harmonic $h$ has the wavelength $\lambda_1/h$, and it enters the physics in three places. The first is its coupling factor $f_c(h)$ of [](#sec-coupling), which vanishes for every harmonic of a helical undulator. The second is the phase $h\theta$, which is evaluated at each stage of the Runge-Kutta method in the kick and which is the phase of the deposit. The third is its own diffraction kernel and its own account of the escaped light, at $\lambda_1/h$. With the field in V/m no further factor appears. The factors $k_{s,h}$ that Genesis4 applies to each field in the kick and in the deposit are the conversion of that field to its internal units ([](#sec-units)).

All the fields share the window. The states of slippage therefore advance in wavelengths of the fundamental, and the records are rotated together. A harmonic field begins at zero and grows from the bunching of the beam, or it is read from a file. A set of one member is the walk without harmonics, in every bit. Two combinations are refused: harmonic fields together with two polarizations, and harmonic fields together with an unaveraged element, whose model has the envelope of the fundamental alone.

:::{dropdown} Genesis4 source
The convention for the harmonics is that of Genesis4. The phase $h\theta$ enters the kick of `fel_ode_multi` at each stage of the Runge-Kutta method as in [`BeamSolver::ODE`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L144), in its sum $\sum_i r_i e^{-ih_i\theta}$, and it is the phase of the deposit as in [`FieldSolver.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolver.cpp#L30), in its $\theta_h = h\,\theta$. The record of every harmonic is rotated with the slippage of the fundamental, which is the one `sample` of [`Control.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Control.cpp#L183). The field set of `fel_field_struct` corresponds to the `vector<Field*>` of Genesis4.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-harmonic-fields-and-the).

(sec-openpmd)=
### The openPMD wavefront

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

(sec-phasing)=
### Phasing between segments

The phase of the beam relative to the field between two undulator segments depends on the mode of time tracking of Bmad. In the relative mode, which is the default (`absolute_time_tracking` false), each segment begins at the phase of resonance. A change of the gap between two segments by a fraction of $2\gamma^2\lambda$, the length over which a drift slips the beam by one wavelength, does not change the bunching phase at the entrance of the next segment. Genesis4 behaves in the same way ([](validation.md#val-phasing-between-segments-measured)). The reason is that the reference phase moves with the beam: `fel_phi0_rate` follows the beam through a drift, and the rotations of the window are whole wavelengths, which do not change the phase of the carrier. The fractional slip $k_s L/(2\gamma^2)$ of the beam relative to the light therefore does not enter the coupling. The routine [`calcSlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L174-L175) of Genesis4 contains statements, disabled as comments, that would apply that fraction to $\theta$.

:::{prf:example} The length of one wavelength of slip
:label: ex-phasing-turn
The [Benchmark1-SASE line](glossary.md#gl-aramis) has $\gamma_0 = 11357.82$ and $\lambda = 0.1$ nm. The length is $2\gamma^2\lambda = 25.8$ mm.
:::

A segment is displaced from the phase of resonance by the `z_offset` of its undulator, which is the misalignment attribute of Bmad and includes the offset of a girder. The phase of resonance is defined at the nominal position of the element. A displacement $\delta$ therefore adds the entry phase $\Delta\phi = -2\pi\,\delta/(2\gamma^2\lambda)$, which is removed again at the last step of the element. The break downstream is shorter by $\delta$, and the elements downstream remain at their nominal phase. The phase is removed before the slice migration of that step, because the migration compares the phase of each particle with the interval of its slice, and an assignment made with the displaced phase would be wrong once the nominal phase is restored. The sign is that of the phase shifter of Genesis4, $\theta \to \theta - \phi$. The dependence of the bunching phase and of the exit power on the displacement agrees with the analytic slope and with a scan of the `PHASESHIFTER` element of Genesis4 ([](validation.md#val-phasing-between-segments-measured)).

In the absolute mode, which `bmad_com[absolute_time_tracking] = T` in the lattice selects and which has no key in the input file, the walk retains the true phase of the carrier across each break: $\varphi_0$ decreases by $2\pi L/(2\gamma^2\lambda)$ over an interlude element of length $L$. The phase between the segments then follows the true distances, as in a recirculating linac. A break of the wrong length detunes the next segment, and the displacement of an element changes its phase. A scan of the gap in the absolute mode reproduces the scan of `z_offset` in the relative mode.

A chicane is a break whose elements bend the reference orbit, which are sector bends and patches. The beam follows the bent orbit, and the radiation travels straight. The path of the light is therefore the chord between the faces of the two adjacent undulators, which is obtained from the floor coordinates `ele%floor` of the lattice, whereas the coordinate $z$ of a particle is measured along the arc of the reference orbit. The delay, which is the arc less the chord, is applied as rotations of the window by whole wavelengths at the last element of the break, as Genesis4 treats a chicane, and in the absolute mode its phase of the carrier is applied as well. The drift of the light is shortened by the delay. In the relative mode the fraction of a wavelength of the delay is omitted. A chicane therefore sends $\lfloor \mathrm{delay}/\lambda \rfloor$ more slices to the bank than a straight break of the same arc.

Only a closed bump leaves the light on the axis of the next undulator. The orientations of the floor coordinates and the direction of the chord are tested, and every other geometry is refused. Bends and patches are refused under the interlude model of Genesis4, whose drifts and quadrupoles cannot represent them. A `z_offset` that exceeds the break upstream of its element is refused, as is a `z_offset` on the first FEL element, which has no break upstream.

The levels at which the statements of this section are checked are recorded in [](validation.md#val-phasing-between-segments-measured).

(sec-stats)=
## Diagnostic output

This section defines the quantities that Lucifer evaluates at each record, and it gives the reasons for the choices that were made in them. The position of each quantity in the [stats file](glossary.md#gl-statistics-file) is not described here. The layout is `bmad-stats` 1.0 with the extension `fel`, which [](BMAD-STATS-SPEC.md) and [](BMAD-STATS-EXT-FEL.md) define, and [](reading-output.md) describes the file for a reader. The file contains the description of each of its datasets.

The statistics of the beam are the sufficient statistics of the `bunch_params_struct` of Bmad, with the names of that structure, for each record and each slice: the centroid, the covariance matrix `sigma`, the charge and the number of the particles that are alive, and the mean and the rms of the time. The second moments are evaluated about the mean, for the reason given in [](#sec-numerics). The largest and the smallest value of each coordinate relative to the centroid are stored with them, in the convention of Bmad. These are order statistics, which cannot be obtained from the moments, and they are accumulated in the same pass over the particles. The current and the energy of each slice are stored as well.

The Twiss parameters of each slice and of the whole window are evaluated at the ends of the elements, by the routine `calc_emittances_and_twiss_from_sigma_matrix` of Bmad from the stored moments. A slice of fewer than six particles has no Twiss parameters, and their values are NaN. The projected parameters of each plane follow from the covariance matrix directly, and the parameters of the normal modes follow from its eigendecomposition, which gives the eigen-emittances of Wolski. The two sets are stored separately, because they are two decompositions of one beam: an eigen-emittance is *not* a projected emittance. Every Twiss parameter is a function of the stored moments, and the file states this, so that a reader knows which quantities are independent. The script `tests/scripts/bunch_params_from_stats.py` reconstructs a `bunch_params_struct` from any record and slice, and the validation suite compares the reconstruction with the stored parameters.

The axis of the slices has three positions. The coordinates $ct$ and $t$ of a slice are exact and do not depend on $\beta$, and the $z$ of Bmad is given at the reference $\beta$ (Eq. [](#eq-tslice), [](#sec-window)). Each of the three datasets states that the slice of higher index is nearer the head of the window, which is the convention that the slice migration preserves ([](#sec-migration)). Without that statement a profile along the slices cannot be compared with that of another program.

The quantities of the text diagnostic file, which is the instrument of the comparisons with Genesis4, are evaluated in the same pass over the slices as the statistics. The arithmetic of each slice is that of `fel_field_diag` and `fel_slice_diag`, so that the diagnostic file of a comparison is unchanged in every bit ([](reading-output.md)).

The statistics of the field are the `wavefront_params_struct` of `wavefront_mod`, for one plane of the field. They are the centroid $(x, \theta_x, y, \theta_y)$ weighted by the intensity, the $4\times4$ matrix of the second moments of the Wigner distribution, the energy, the power, the on-axis intensity, and the emittance of each plane, which is the square root of the determinant of its $2\times2$ block and equals $M^2\lambda/4\pi$. The spatial moments are evaluated from $|E|^2$ at every record. The angular moments require one forward and two inverse transforms, and they are evaluated at the ends of the elements and when a plane enters the bank. A flag states whether the angular moments of a record are valid. The angular moments and the emittances of a record at which they were not evaluated are NaN and not zero, so that they cannot be read as results. The moments that couple the two transverse planes are not evaluated, and their elements of the matrix are zero. The spatial moments of a plane without light are zero. The moments of a pulse are obtained from those of its planes by the pooling of [](#sec-pool).

No quantity is summed over the harmonics, because a detector separates them. Each harmonic and each polarization has its own set of the same quantities. The sum over the polarizations of one wavelength is written whether one polarization is present or two, so that the meaning of a dataset does not depend on the other contents of the file.

The window is fixed, and the slippage removes the plane at its head ([](#sec-slippage)), so that the energy of that plane leaves the window. This energy is accumulated for each member of the field set, and the stats file records it as the escaped energy beside the energy of the window, together with their sum, the energy of the pulse. The energy of the window decreases once the light of the bunch reaches the head. The energy of the pulse does not, because propagation in free space conserves the energy of the escaped light. A window that contains the slippage of the line beyond the head of the bunch loses no light, and its escaped energy remains zero.

The escaped light itself is retained by the escaped-field [bank](glossary.md#gl-bank), which is on by default ([](input-reference.md#param-global-keep-escaped-field)). The slippage acts in one direction, so that light which has left the window does not interact with the beam again and evolves in free space alone. Each plane that leaves is copied to a block of as many planes as the run has threads, and a full block is written to the pulse file, an openPMD wavefront file ([](#sec-openpmd)). The moments of each plane are evaluated when its block is written, and they are stored with the position at which the plane left. During the walk the bank therefore holds one plane of the grid for each thread in memory, and the assembly of the pulse at the end of the run holds three. One plane is banked for each plane of the field that leaves the window, so that the banked planes have the spacing of the field ([](#sec-window)). The file is created when the first block that contains light is written, so that a run whose light remains in the window writes none. At the end of the run each banked plane is propagated to the exit plane of the line by `wavefront_drift`, and the pulse is then the window followed by the banked planes, with the light that left first furthest ahead. The pulse is the field that is delivered to a beamline or to another program. With `run.write_escaped` each plane is also written as it was when it left ([](input-reference.md#param-global-write-escaped)). The contents of the two files are described in [](reading-output.md). A run on the device under the slice propagator has no bank: the program turns the bank off and states this.

The beam and the field are also written at the elements that the input names ([](input-reference.md#param-global-dump-beam-at), [](#sec-pardump)).

The moments of the whole pulse at another plane require no numerical propagation. Propagation in free space over a distance $z$ is a linear transformation of the matrix of second moments, $\sigma_x^2(z) = \sigma_x^2 + 2z\,\sigma_{x\theta} + z^2\sigma_\theta^2$ for each banked plane, without approximation.

The levels at which the statements of this section are checked are recorded in [](validation.md#val-the-programs-own-identities), and the measured run time of the statistics in [](reading-output.md).

(sec-pool)=
### The whole-window row

The row of an element end for the whole window is assembled from the moments of the slices by the identity of the pooled covariance,

$$
  m = \frac{\sum_s w_s m_s}{\sum_s w_s}, \qquad
  S = \frac{\sum_s w_s \left[ S_s + (m_s - m)(m_s - m)^{\mathsf T} \right]}{\sum_s w_s},
$$ (eq-pool)

and not by a concatenation of the particles of the window into one bunch. The term between the groups, $(m_s - m)(m_s - m)^{\mathsf T}$, makes Eq. [](#eq-pool) the covariance of the whole and not an average of covariances. The moments of each slice are first transformed from the local coordinate $z$ of the slice to the coordinate of the window. `fel_concat_slices` places a particle at $z_{\rm global} = z_{\rm local} + \beta (i_s - 1)\Delta$ with the $\beta$ of the particle, so that the transformation is a shear of $(z, p_z)$ once $\beta$ is linearized about the mean $p_z$ of the slice. The pooling applies it as $S \to J S J^{\mathsf T}$, with the one off-diagonal element $J_{56} = (i_s - 1)\Delta \, {\rm d}\beta/{\rm d}p_z$. The remainder is of second order in that expansion.

The levels at which the statements of this section are checked are recorded in [](reading-output.md).

(sec-meta)=
### Provenance

The stats file has a group `meta/` that identifies the run: the input as it was resolved, the name and the text of the top-level lattice file, the number of files that the parser opened, a time, and the versions of Lucifer and of Bmad ([](reading-output.md)). Two properties of the group follow from decisions that are explained here.

The group is *not* a complete record for the reproduction of a run. It contains the top-level lattice file alone, and a `call, file =` statement of Bmad reads further files, which are absent from it. The record that the file offers for a reproduction is the table `lattice/`, which contains every tracked element with the values that the physics used, together with the resolved input. A serialization of the lattice was considered and is not possible within bounds: `write_bmad_lattice_file` writes a `grid_field` as text in the one file under `one_file$` and as separate binary files otherwise, so that no form of its output is both complete and of bounded size, and Bmad has no HDF5 format of a lattice. The `lat%creation_hash` of Bmad is no substitute, because it is formed from the inode and the size of the files and therefore depends on the computer. A complete record would require a change of Bmad: `bmad_parser` forms the list of the files that it opened, uses the list for that hash, and deallocates it before it returns.

A stats file is intended to be passed on, with a publication or to a collaborator, and by default nothing in it identifies a person. The user name and the working directory are recorded only under `run.record_environment` ([](input-reference.md#param-global-record-environment)), and the lattice file is recorded by its base name. The input file is recorded as it was read, so that an absolute path in the input file appears in the stats file. Genesis4 records the user and the working directory in every output file.

(sec-numerics)=
## Numerical practices

The second moments of the beam are evaluated in two passes: the mean is evaluated first and is subtracted before the squares are summed. In the form $\langle v^2\rangle - \langle v\rangle^2$ of one pass, the rounding error of the difference relative to $\sigma^2$ is of order $2^{-53}\langle v\rangle^2/\sigma^2$, which is of order $10^{-2}$ for an energy $\gamma \sim 10^4$ with a spread $\sigma \sim 10^{-3}$. A uniform kick of a wake, which changes the mean and leaves the spread unchanged, reveals the error. The moments of the field are evaluated in the form of one pass, since the displacement of the centroid of the field from the axis is of the order of its width or smaller, and the cancellation is then insignificant.

The comparisons with Genesis4 cannot agree more closely than the constants of the two programs. The constants of Genesis4 are truncated, and the relative difference from those of Bmad depends on the term: $8.3\times10^{-7}$ for $Z_0 = 376.73\ \Omega$, which enters the FEL core and the resistive-wall and geometric wakes, $4.7\times10^{-4}$ for $\varepsilon_0 = 8.85\times10^{-12}$ F/m in the long-range space charge, and $1.4\times10^{-3}$ for $e = 1.6\times10^{-19}$ C with $\varepsilon_0 = 8.854\times10^{-12}$ F/m in the coefficient of the roughness wake. The tolerance of each comparison with Genesis4 accounts for the terms that the comparison includes ([](validation.md#val-validation-from-one-command)).

The error of the integration step of the averaged model is approximately of first order in the step in the exponential regime. The power at saturation is insensitive to the step up to several undulator periods and is in error by tens of percent at a step of twelve periods ([](validation.md#val-the-coarsestep-measurement)). The step of twelve periods of SIMPLEX belongs to its semianalytic solver ([](references.md#ref-tanaka)) and cannot be used with this integrator. The step that the program derives is a twentieth of the gain length ([](#sec-element)).

Three operations change a result by about one unit in the last place, and the gain amplifies each change along a line. The transformation from $\gamma$ to $p_z$ and back at each step ([](#sec-eom)) is one. The evaluation of $a_w$ from the attribute `b_max` of the lattice and back is another. The third is a change of the floating-point operations that the compiler forms from unchanged source, as when a routine is moved to another file. The amplified magnitudes of the three are recorded in [](validation.md#val-rounding-kept). A comparison in every bit is therefore meaningful only between builds in which the compiler forms the same operations. The compiler may combine a multiplication and an addition into one fused operation, and it may do so differently after an edit to a routine that leaves the arithmetic of the routine unchanged. The field solve is compiled with this contraction disabled for that reason ([](validation.md#val-solve-rounding)).

State that is shared between the slices changes only at serial points of the walk. The plans of the transforms are private to each thread. The kernel $K_2$ and its propagator $e^{K_2\delta z}$ are formed serially before a parallel loop and are only read within it. The accumulators of the source belong to one call, and the slippage, the migration and the convolution of the wakes are carried out between the parallel loops. The arithmetic of a slice therefore does not depend on the thread that executes it, and the results are identical in every bit for every number of threads. The validation suite tests this property, which is the only test that detects an accumulator shared between threads.

The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command) and [](validation.md#val-the-programs-own-identities).

(sec-coherent-source)=
## The coherent source (SIMPLEX hybrid)

With `run.source_model = "coherent"` ([](input-reference.md#param-global-source-model)) the deposit of the source by the particles is replaced by the coherent retrieval of Tanaka ([](references.md#ref-tanaka)). The method was implemented from the publication, because the source of SIMPLEX has no license. The bunching factor of a slice is written as $b = b_C + b_S$, the sum of a part that is spatially coherent and of a part that is spatially incoherent. The part $b_S$ is omitted. Its radiation diffracts out of the mode, and its sampling noise in each cell of the grid is the artifact by which a run of few particles overestimates the gain. The part $b_C$ is deposited as one analytic Gaussian whose sum over the grid is the source phasor $S$ of the slice, which is the normalization of the deposit of the particles. The width of the Gaussian is $\kappa\,\sigma$, where $\kappa$ is obtained from the sums of the Laguerre-Gauss modes of orders 0 and 1 (Eq. 26 of the publication). The sums are weighted by the charge over the window, so that the slices of little charge at the edges do not determine the width.

The position of the Gaussian at the centroid of the charge of the slice, and its full $2\times2$ matrix of second moments, which includes a tilt, are an extension of the method in Lucifer. They admit a beam that is displaced or mismatched, provided that its transverse profile is Gaussian. The grid, the diffraction, the slippage, the bank, the stats file and the gather of the field by the particles are those of the default model. Two things differ beside the deposit. The source filter is off for the run, because the Gaussian has no content at wide angles ([](#sec-source-filter)). A slice of fewer than 8 particles, or one whose matrix of second moments is singular, deposits no source.

The model has a bias of its own, which is the consequence of the omission of $b_S$, and in a seeded run of few particles its error is that bias, where the deposit of the particles has the larger error of the artifact ([](validation.md#val-the-coherent-source-simplex)). The model is restricted to the cases for which it was tested. The transverse profile of each slice is tested for its excess kurtosis: the run is refused where the magnitude of the excess kurtosis of a slice exceeds $\max(0.5,\ 5\sqrt{24/m_{\mathrm{ind}}})$, where $\sqrt{24/m_{\mathrm{ind}}}$ is the standard deviation of the sample kurtosis of $m_{\mathrm{ind}}$ independent transverse samples. The test is one of significance: with the factor 5 a Gaussian beam of few particles is not refused for its sampling noise, and a structured profile, such as one of two horns, whose excess kurtosis is about $-1.5$, is refused wherever it is resolved. A slice whose charge is below 0.05 of the largest charge of a slice is not tested, because a slice in the tail of the bunch has few particles and a negligible source. The validation suite holds both cases: a displaced and tilted Gaussian beam is admitted, and a beam of two horns is refused ([](validation.md#val-levels-coherent-source)). The model is refused together with an unaveraged element, with harmonics, with two polarizations, with the spectral propagator, on the device and with the single-precision comparison, and it is refused for a start from noise. The spontaneous emission that starts a SASE process is spatially incoherent, and it is the part that the model omits, so that a start from noise has a large deficit of power ([](validation.md#val-the-coherent-source-simplex)).

The levels at which the statements of this section are checked are recorded in [](validation.md#val-the-coherent-source-simplex).
