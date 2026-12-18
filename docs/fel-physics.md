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

An unseeded run starts the field at zero and lets the beam's [shot noise](glossary.md#gl-shot-noise) seed it. The power it reports depends on two numbers with no physical counterpart: the transverse cell size and the [macroparticles](glossary.md#gl-macroparticle) per slice. This section is the whole of it. The mechanism and its scaling are [](startup-noise.md), and the equations of the filter that answers it are [](#sec-source-filter). What follows is what a user has to decide.

**What the artifact is.** Each [beamlet](glossary.md#gl-beamlet) is one transverse point on the deposition grid and the source has no angular dependence, so a beamlet radiates into every angle the grid carries. A real undulator radiates the resonant wavelength only within its central cone. The difference is the coherent emission of each beamlet with itself. It goes as one over the beamlet count and grows as the cells shrink. At grids and loads in common use it is most of the power an unseeded run reports. The power inside the mode carries none of that dependence.

**How it depends on the cell size.** The deposit alone radiates as one over the cell size squared, since the grid carries that many transverse modes and a point beamlet feeds them all alike. The power a run reports rises more slowly than that once the grid's widest angle passes a knee. The knee is set by two lengths the input file fixes without naming them. Between deposits the solver propagates the field, and a mode at angle $\theta$ slips against the axial wave by $k_s\theta^2\Delta z/2$ a step, which is the paraxial form of the angular red shift. The field record slips one slice past the beam every $s\lambda_u$ of undulator, $s$ being `window.n_wavelength`. So a field slice receives the deposits of one static beam slice for that long and of an independent one after. A wide-angle mode therefore adds coherently over one slippage of the record and incoherently across them, and the modes beyond

$$\theta_t = \sqrt{\lambda / (s\,\lambda_u)}$$

count a fraction $\Delta z/(s\lambda_u)$ of what the modes below it count. On the [Benchmark1-SASE line](glossary.md#gl-aramis) at a spacing of 12 wavelengths that angle is 23.6 µrad. The exponent of the reported power is 2.25, 1.42 and 1.08 over cells of 6.35 to 0.78 µm, and the derived sum gives 2.26, 1.47 and 0.90 with nothing fitted. The half width does not enter. The spacing moves the knee as $s^{-1/2}$, and a step of one slice rotation returns the exponent to 2 ([](startup-noise.md#fig-sn-cause)). The mechanism is physical and the cutoff is what is missing. A real electron dephases at the same rate, and the red shift leaves it no power at that angle in the undulator's band. The model gets the coherence length of the wide-angle light right and its spectrum wrong. That is why the remedy is a cutoff on the source and *not* a change to the propagation.

**What the filter does and what it costs.** It multiplies the transformed source by a sigmoid beyond a derived edge. The beam then adds nothing at angles the undulator does not radiate into, while the field already present propagates untouched. On four machines, two of them real, at a converged load it removes about a hundred times the wide-angle power. It moves the mode power a few percent and the saturation point not at all. With the artifact it removes the rim of the physical cone: 14 percent of the in-cone startup power where the derived edge sits well inside the cone, and 28 to 30 percent where the edge and the cone nearly coincide. Saturation absorbed that on every machine measured. In wall clock it costs 8 to 14 percent, the source gaining a transform pair.

**Why it is on.** What it removes is emission no physical beam produces, and it is the cheaper route to a converged answer. The four configurations below were measured on one machine at its derived grid, one seed each.

```{table} Four configurations on the Benchmark1-SASE line at the derived grid of 3.15 um cells, a 300-slice window, one seed. The wide-angle columns are the power outside the mode over the power inside it, at the mode's saturation and at the exit.
:name: tab-convergence

| macroparticles | beamlet size | beamlets | filter | wall clock | mode power at exit | wide/mode at saturation | wide/mode at exit | saturation |
|---|---|---|---|---|---|---|---|---|
| 1024 | 8 | 128 | on | 7 s | 1.64 GW | 0.000 | 0.001 | 32.9 m |
| 4096 | 8 | 512 | off | 9 s | 0.52 GW | 0.062 | 0.641 | 32.9 m |
| 8192 | 4 | 2048 | off | 12 s | 1.67 GW | 0.020 | 0.069 | 32.9 m |
| 8192 | 4 | 2048 | on | 13 s | 1.73 GW | 0.000 | 0.000 | 32.9 m |
```

The first and the third are both converged, and the first costs 60 percent of the third. The third is the reference code's own default load, which reaches convergence without any filter. The fourth shows the filter changing that answer by 4 percent, inside the fluctuation of the process. The second is the configuration to avoid: 512 beamlets without the filter leaves two thirds of the exit power outside the mode.

**When to turn it off.** There is one case: a comparison against a code that carries no such filter, or against a level recorded without one. That is what the comparison [tiers](glossary.md#gl-tier) do, and their input files say so. A run with the filter off is otherwise identical arithmetic, so the recorded levels are unmoved.

**The load, once the filter is on.** At or above 1024 macroparticles per slice in beamlets of eight, which is 128 beamlets, the total power is converged by the criterion: the run's own report reads under a hundredth. Below about 128 beamlets the power inside the mode rises in the exponential regime by about a factor of two. That rise is each beamlet's field acting back on itself, and the filter is not measured to remove it. With the filter off there is no formula that carries between machines, since the estimate fitted on the first machine was 40 times low on the third. The test is to double the macroparticles at the same beamlet size and see whether the mode power moves, or to read the run's report.

**Why the filter is not applied per slice.** An imported beam can carry very different particle counts from slice to slice, and the artifact is largest where the count is smallest. Filtering only the thin slices is therefore a natural thought, and it is refused. The filter is physics that holds for every slice, and its cost on a well-populated slice has no measured consequence, so there is nothing to save. Slippage carries the field from slice to slice, so unfiltered light from the core would pass through every filtered tail slice regardless. And an irregular load is what the [resampler](glossary.md#gl-resampler) exists for. Sample mode redraws every slice at one beamlet count from the imported distribution, which gives every slice the same statistics and leaves the filter one job.

**What the run says about its own load.** The header states `beam.n_particle` and `beam.beamlet_size`, each marked where the program derived it, and in its derived part the macroparticles of the bunch, the beamlets in the slice with the most charge and the electrons in one beamlet. A line beginning with `!` follows the header where a slice has fewer than 128 beamlets, the load the filter's convergence was measured on, or where a beamlet holds less than one electron. With the filter off no estimate carries between machines, and the two tests are a run at twice the load and the ratio `outside / inside` in the result. A generated load whose beamlet size is not above twice the highest carried harmonic is refused with the size that is accepted ([](shot-noise.md#shot-size)).

The lines beginning with `!` after the result then name the thin slices by index and position, and `run/n_thin_slice` of the stats file counts them. Those are the slices carrying charge whose beamlet count is under 128, or whose power outside the split angle is over a tenth of the power inside it, at the record where the mode peaked. A window ratio is a mean over the window, so a thin tail averages away inside it, and an imported beam with irregular counts is where a thin tail comes from. Setting `run.load_only` prints the header and stops, so the work of an input file and its load are known before any tracking ([](user-guide.md)).

(sec-source-filter)=
## The source filter

Each beamlet is a single transverse point on the deposition grid, and Eq. [](#eq-source) has no angular dependence. So a beamlet radiates into every transverse wavenumber the grid carries up to its Nyquist wavenumber. A real undulator of $N_w$ periods emits at the resonant wavelength only within the central cone of half angle $\theta_{con} = \sqrt{1+K^2}/(\gamma\sqrt{N_w})$, and emission at larger angles is red-shifted out of the bandwidth. The difference is an artifact of the representation. At grids and macroparticle counts in common use it is most of the power an unseeded run reports. What that means for an input file is [](#sec-convergence). The equations are here.

The source filter suppresses it. With `run.source_filter` on, the source of Eq. [](#eq-source) gets a forward transform of its own and is multiplied there by a sigmoid in normalized transverse spatial frequency,

$$
  \sigma(k_x, k_y) = \frac{1}{1 + \exp\!\big[(\rho_k - 1)/w\big]}, \qquad
  \rho_k = \sqrt{\Big(\frac{k_x}{k_{\mathrm{Ny}}\, c_x}\Big)^2 +
                  \Big(\frac{k_y}{k_{\mathrm{Ny}}\, c_y}\Big)^2} ,
$$ (eq-sigmoid)

in which $k_{\mathrm{Ny}} = \pi/\Delta x$ is the grid's Nyquist wavenumber. $c_x$ and $c_y$ place the sigmoid's half-height per plane in units of half that frequency. $w$ is its width as a fraction of the edge, so the sigmoid on axis is $1/(1 + e^{-1/w})$.

The edge is set as an angle, since it is a property of the beam and the gain and not of the mesh. Genesis normalizes the shifted grid index by the grid size. So $c_x = c_y = 1$ is twice the Nyquist index, the angle $\lambda/\Delta x$, off the grid, and `source_filter_angle` divided by that is what the kernel builds from. When it is left unset, the angle is

$$
  \theta_{edge} = \max\!\left(\frac{4\lambda}{2\pi\sigma},\;
                              \sqrt{\frac{2\rho\lambda}{\lambda_u}}\right) ,
$$ (eq-filter-edge)

the larger of two angles. The first is four diffraction angles of the fundamental mode, with $\sigma$ the rms transverse size of the loaded beam. The second is the angle at which the resonant wavelength red-shifts by $\rho$. Inside the first lies the radiation that can couple to the mode. Outside the second, emission is beyond the bandwidth of the interaction. Their ratio goes as $1/\sqrt{z_R/L_g}$ with a coefficient of 6.8 measured to 5 percent over four machines. So the mode angle is the larger below $z_R/L_g \approx 46$ and the $\rho$ angle above it. None of the four machines reaches that, and the measured ratios run from 1.14 to 1.86, so neither angle serves alone and the larger is taken. The larger is taken because cutting into the mode loses real radiation, while leaving artifact in only weakens the filter. $\rho$ is the one-dimensional Pierce parameter in Genesis's form, from the undulator's coupling and the peak current of the loaded beam. Both angles and which one won are recorded in `setup/` of the stats file, as `filter_mode_angle`, `filter_rho_angle` and `filter_edge_from`, and a warning is printed when their ratio leaves 0.3 to 3.

That larger angle $\theta_p$ is the one the filter protects. Where the edge goes relative to it is a separate question. An edge on $\theta_p$ puts the sigmoid's half-amplitude point there, so the source keeps a quarter of its intensity at the angle the run just derived as physical. `run.source_filter_tolerance` names the largest fraction of source intensity the filter may take anywhere inside $\theta_p$, and the edge is placed to hold it,

$$
  \theta_{edge} = \frac{\theta_p}{1 - w \ln\!\big[t/(1-t)\big]}, \qquad
  t = \sqrt{1 - \epsilon} ,
$$ (eq-filter-tolerance)

with $\epsilon$ the tolerance. The sigmoid passes amplitude $t$ at $\theta_p$ and intensity $t^2$ there, so the tolerance fixes $t$. At $\epsilon = 3/4$ the logarithm is zero, the margin is one and the edge is $\theta_p$ itself. That is the default. The 0.75 is the loss that placement implies and not a number chosen for it. Smaller tolerances move the edge out by 1.12 at 0.2 and 1.36 at 0.01. That holds the transmission across $\theta_p$ at the cost of leaving more wide-angle source in.

The logarithm is taken as $\ln t + \ln(1+t) - \ln\epsilon$, which is the same number since $\epsilon = (1-t)(1+t)$, and which never forms $1 - t$. Formed directly, $1 - t$ is exactly zero for any tolerance below about $2.2\times10^{-16}$, where $1 - \epsilon$ rounds to one. At a width of 0.01 such a tolerance still has a margin of 0.60 and is an edge the run can build. The three logarithms also cancel to the bit at $\epsilon = 3/4$, so the default edge is bitwise the edge derived with no tolerance input. A tolerance outside the open interval from 0 to 1 is refused, checked before anything takes a logarithm. Both ends are singular. At one the margin runs to positive infinity and the edge collapses onto the axis, which a test on the margin's sign would take. A width too large for the tolerance leaves the margin at or below zero and is refused with the width that would meet it. Setting the angle, or the grid-relative cuts, places the edge directly and bypasses the tolerance, and `setup/filter_edge_from` of the stats file states which happened.

The filtered source is then added to the field in Fourier space, before the one inverse transform:

$$
  \tilde E \mapsto \tilde E\, e^{K_2\,\delta z} + 2\,\sigma\,\tilde s .
$$ (eq-filtered-add)

The field itself is never multiplied by $\sigma$. Only what the beam adds is filtered, so a seed, an imported field and everything already radiated propagate exactly as they do with the filter off. The switch is on by default ([](#sec-convergence)). A run with it off takes the arithmetic of Eq. [](#eq-k2) unchanged, which is why a level recorded without it is unmoved by an input file that says so.

The unaveraged mode ([](#sec-unaveraged)) deposits from the resolved motion and builds no transformed source. The coherent source ([](#sec-coherent-source)) has already replaced the per-particle deposit by an analytic Gaussian that carries no wide-angle content. Neither is refused, since the filter is the default and an input file that never asked for it must still run. The filter is a property of each element. It reaches the averaged elements and leaves the unaveraged ones, and a mixed line filters the averaged part of itself. The coherent source turns the filter off for the whole run. Both cases say so in a message of setup under `--verbose`, and the validation suite measures them instead of reading those lines. An unaveraged line and a coherent source give the same exit power with the switch either way, and a mixed line of two averaged segments around one unaveraged segment moves by 1.2e-3. A non-positive cut or width is refused. Genesis4 turns its own filter off there, and a run that asked for the filter and silently did not get it is worse than one that stops. A width that leaves the sigmoid below 0.99 on axis is refused too, since such a filter attenuates the coherent source as much as the wide angles. Genesis4's own default of 1 puts the axis at 0.73. On the machines measured, that halves the physical in-cone startup power and delays saturation by five to nine metres ([](startup-noise.md)). The grid-relative cuts lift that check, since placing the edge where Genesis4 places it means taking its width too.

The protected angle serves the statistics whether or not the filter is on. Every record that takes the field angle moments reports `power_inside_angle`, the power within $\theta_p$ of the axis, from the transform those moments already pay for. It does not follow the edge out as the tolerance falls, so a scan of the tolerance is measured against one acceptance. Its complement to the total is the wide-angle emission of the point beamlets, which is what a SASE run has to separate from the mode before quoting a power.

:::{dropdown} Genesis4 source
The filter is transcribed from [`FieldSolverFFT::init`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L131-L153) (the sigmoid table), [`FieldSolverFFT::FFT`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L74-L90) (the filtered branch) and [`FieldSolverFFT::initSourceFilter`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L165-L175). The edge and the width derived from the beam ([](#sec-source-filter)) have no Genesis4 original. Genesis4 added the filter in release 4.6.12 with its FFT solver. Its changelog describes it as suppressing strongly diffracting field components from a rough distribution of the source term. At its defaults the edge lies beyond the grid, so its default filter is the soft roll-off of the sigmoid alone. The exponent of Eq. [](#eq-sigmoid) is clamped at 700 here, which Genesis does not do. The clamp is unreachable at Genesis4's own cuts. It matters for a cut small enough to carry the grid's corner far outside the edge, where the exponent overflows and $\sigma$ is already zero in double precision.
:::
The measured levels and how they are checked are in [](validation.md#val-source-filter).

(sec-slippage)=
## Time dependence and slippage

The field record is a circular buffer over the wavefront's slice index, rotated by slippage and never moved. Beam slice $i$ couples to record slice

$$
  \mathrm{ifld}(i) = 1 + \mathrm{mod}(i - 1 + \texttt{first},\, n_{\mathrm{slice}}),
$$ (eq-fieldindex)

and everything reading the record in time order (diagnostics, dumps) unrotates through the same map. Slippage accumulates in units of $\lambda_s$ in a running total $S$ (Genesis4's `accuslip`). Each undulator step adds

$$
  \delta_{\mathrm{slip}} = \frac{\delta z\,(1 + a_w^2)}{2\gamma_0^2\,\lambda_s},
$$ (eq-slipstep)

and whenever $|S| > 0.8\cdot\texttt{n\_wavelength}$ the record rotates one slice and $S$ drops by `n_wavelength`. The slice coupled to the window head is zeroed and re-enters at the tail. Radiation leaves at the head and fresh vacuum enters behind the bunch (a non-periodic fill). Backward slippage mirrors the direction.

Interludes rotate the record by no step of their own. The particles still advance through them. The Genesis4 interlude model samples the path-length term of Eq. [](#eq-interludetheta) once per element. The Bmad seam tracks each slice through the element's own map. So the momentum dependence of the path length, $R_{56}$ and its transverse partners, reaches every particle's $z$ and through Eq. [](#eq-theta) its $\theta$, while the reference phase follows the beam through `fel_phi0_rate`. What the interludes contribute to the record is their lengths $L_z$, accumulated until an undulator follows. The last interlude element then receives $\lfloor L_z/(2\gamma_0^2\lambda_s)\rfloor + 1$ wavelengths of autophasing, whole rotations of the record. The end-of-lattice fixup is unguarded: the final element always receives the same $+1$, even with no trailing interlude at all. That is a Genesis4 quirk kept on purpose, since guarding it leaves the record one rotation short.

$S$ travels with the record. A field dump is written in time order, which folds `first` into the file. It carries $S$ as the attribute `slippageResidual` of its group `lucifer/field`, in fundamental wavelengths and signed, since after a rotation $S$ is negative as often as not. A continuation (`run.continuation`) restores it, so its rotations fall where the continuous run's would. Started at zero instead, every later crossing of the threshold moves by the lost $S$. The two schedules may reach the same rotation count again, but the field has meanwhile been coupled to different slices, which later agreement does not undo. A continuation from a file without the attribute is refused. A run that is *not* a continuation ignores the attribute, with a message, and starts its record from a whole-slice boundary. A value whose magnitude reaches `n_wavelength` is refused in either case ([validation](validation.md)).

:::{dropdown} Genesis4 source
`fel_apply_slippage` is [`Control::applySlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Control.cpp#L158) reduced to one shared-memory node (the MPI ring exchange is the identity). The schedule of `fel_setup_slippage` is from [`Lattice::calcSlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L153), including the unguarded fixup at the end of the line ([lines 191 to 193](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L191-L193)). The guarded version fails the time-dependent tier at 0.84 of the final field. The running total $S$ is Genesis4's `accuslip`. The escaped-field [bank](glossary.md#gl-bank) and the pulse file have no Genesis4 original.
:::
The measured levels and how they are checked are in [](validation.md#val-validation-from-one-command).

The spectral propagator, `field.propagator = "spectral"` ([](spectral-field.md)), transforms the whole window along the slice axis as well, so each frequency diffracts at its own wavenumber $k_0 + \kappa$ and the slippage is the [phase ramp](glossary.md#gl-ramp-phase) $\exp(-i\kappa\delta)$, continuous, with no threshold and no rotation. The field is then never a fraction of a slice behind the beam, where the rotation leaves it up to a slice behind between crossings of the threshold. The window is followed along $\tau$ by a [pad](glossary.md#gl-pad) of 4 free slots and a $\cos^2$ sponge of 12, and every transform runs over both. The escaped-field bank takes its planes from the pad's first slot each time the accumulated slippage crosses a whole plane of the field, a slice at one plane a slice and `field.n_wavelength` wavelengths otherwise, where the pass is split in the transform domain and the plane read by a direct sum over the modes, so the bank receives the window's samples one plane apart as it does from the rotation, and the pulse file is assembled as before at the field's spacing. The sponge attenuates light the bank already holds, so nothing comes round the periodic transform to the tail. A pass slips at most one slice, and an interlude's slippage is taken in such passes. The ramp's own count of the slippage since the last crossing is `ramp_slip`, and a field dump's `slippageResidual` is 0 under it. Backward slippage is refused with the key, as it is with the bank. The spectral propagator's checks are in [](validation.md#val-spectral).

## Loading

The load of the beam is the subject of [](particle-load.md), which was a part of this manual. The sequence of operations that generates a load is described in [](#sec-loading).

### The sample mode

The mode in which every slice contains the same number of macroparticles is described in [](#sec-loading).

### The keep mode

The mode in which every particle of a bunch is retained is described in [](#sec-loading).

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

A run writes its beam as openPMD (`.beam.h5`) through Bmad's own `hdf5_write_beam`, and reads the same. There is no second format and no knob to select one. A `beam.file` that is not openPMD is refused, with the conversion command in the message, and `tests/scripts/convert_genesis.py` converts a Genesis4 `.par.h5` of [](#sec-units)'s conventions either way.

The reason is charge. openPMD's macro-charge is the per-particle weight $w_j$, so a weighted beam survives. Genesis4 `.par.h5` carries one current per slice, Eq. [](#eq-importcurrent) of [](#sec-import) read backwards, so a reader must divide it out uniformly. Genesis4 has no per-particle weight. The converter refuses to write a nonuniform-weight beam in that format, since the file would silently read back uniform.

The slice partition is `particlePatches`, the standard's own partition of a species record: one patch per slice, in window order, an empty slice as a patch of no particles. The patch count is therefore the window, and the file states nothing else about it. What openPMD has no place for comes from the input file: `lambda0`, `window.n_wavelength` and `beamlet_size`. Reading a dump with no `lambda0` is refused and never defaulted, since a wrong wavelength rescales every phase in the run. `one4one` is not stored either. The flag asserts that every macroparticle carries one electron, which is what the weights say.

The reference phase is folded into the file's time coordinate. Neither format has anywhere to put $\varphi_0$, so every reader restarts it at zero. A dump that wrote the lag $z_j$ alone would come back with every $\theta_j$ short by $\varphi_0$: a different phase against the same dumped field, which is a change of state and not of bookkeeping. So a dump writes $\beta_j \theta_j / k_s$, making the file's time $-\theta_j/(k_s c)$ and a $\varphi_0 = 0$ reader exact. Genesis4 stores $\theta$ itself and its reader does the same fold, so the two formats agree on what a dump means.

The chart, and not the file, is what could cost a digit. openPMD stores absolute momenta and a time, so $\hat p_x$, $\hat p_y$ and $z$ pass through $P/p_0$ and $-\beta c\,\delta t$. A check that differences energies between two runs should read $\hat p_z$, which the file states, and not $\gamma$, which costs an ulp of $\gamma$ against a difference many orders smaller.

## Slice migration

The transfer of a particle from one slice to another during a run, and its effect on a load of beamlets, are described in [](#sec-migration).

(sec-collective)=
## Collective effects

(sec-wakes)=
### Wake kernels

Wakes act as a per-slice energy-loss rate built from three single-particle kernels at wavelength resolution over the window, $w(s_i)$, $s_i = (i-1)\lambda_s$, in eV per meter per electron (negative = loss).

*Resistive wall* (`fel_resistive_wall_wake`) is the numerical impedance of Bane & Stupakov (SLAC-PUB-10707) with AC (Drude) conductivity and Leontovich surface impedance:

$$
\begin{gathered}
  \sigma(k) = \frac{\sigma_0}{1 - i k c\tau}, \qquad
  \zeta(k) = (1-i)\sqrt{\frac{k}{2\sigma(k) Z_0}}, \notag\\[2pt]
  Z_{\mathrm{round}}(k) = \frac{Z_0/(2\pi a)}{1/\zeta - i k a/2},\\[2pt]
  Z_{\mathrm{flat}}(k) = \int_0^{X}\!
     \frac{Z_0/(2\pi a)\; dx}{\cosh x\,[\cosh x/\zeta - i k a\,\mathrm{sinhc}\,x]},\\[2pt]
  w(s) = -e\,\frac{2c}{\pi}\int_0^{k_{\max}} \mathrm{Re}\,Z(k)\cos(k s)\, dk,
\end{gathered}
$$ (eq-bszk)

with these numerics: $k \in [0, 100/s_0]$ on 1000 trapezoid intervals, $s_0 = (2a^2/(Z_0\sigma_0))^{1/3}$, flat integral on $[0,15]$ with 20000 points. This routine is separable on purpose. It can serve as a wake source for Bmad proper, and [](#sec-seamwake) already feeds it to Bmad's machinery. *Geometric* (undulator gap, convolved with $dI/ds$): the kernel is $w(s) = -\frac{Z_0 c\, e}{\pi^2 a\, L_{\mathrm{gap}}}\,2\sqrt{g/2}\,\sqrt{s}$ ($\times0.956$ flat). *Roughness*: the kernel is $w(s) = \frac{r_r}{\pi}\frac{4}{a^2} \frac{e}{4\pi\varepsilon_0}\,\mathrm{Re}\!\int e^{-iq\tau} K(q)\,dq$ over a four-segment complex-$q$ contour, $r_r = \pi^3 h^2 a/L_r^3$, $\tau = 2\pi s/L_r$. The $s{=}0$ bin of every kernel carries half weight (the self-loading theorem).

*Convolution and application* (`fel_wake_update`, `fel_wake_apply`): slice currents interpolate to $\lambda_s$ resolution with a zero pad past the head, convert to electrons per bin, and each slice sums causally toward the head, averaged over the `n_wavelength` sub-steps. A trailing slice collects the wake of the charge ahead. The zero pad is the trapezoidal density model whose half-slice head deficit is the derived bound of the seam-wake cross-validation. The energy-loss rate per slice is

$$
  \begin{aligned}
    \mathcal{E}_i = \frac{1}{\texttt{n\_wavelength}}
      \sum_{j=0}^{\texttt{n\_wavelength}-1} \sum_{k\ge0} \Bigl[
        &N_{i,j+k}\,\bigl(w_{\mathrm{res}}+w_{\mathrm{rou}}\bigr)_k \\
        &+ N'_{i,j+k}\, w_{\mathrm{geo},k} \Bigr]
      + \mathcal{E}_{\mathrm{ext}} .
  \end{aligned}
$$ (eq-eloss)

The kick is uniform within a slice. Every particle loses $\Delta\gamma = \mathcal{E}_i\,\delta z/(m_e c^2)$ per step, in every element (the chamber does not end where the undulator does), with $z$ rescaled by $\beta_{\mathrm{new}}/ \beta_{\mathrm{old}}$ to hold $\theta$ fixed through the kick. The convolution is hoisted while currents cannot change and recomputed at the migration stride. With `run.device = "metal"` the push kernel applies the same $\Delta\gamma$ inside an undulator, as an addition to the energy offset with the fixed-point phase untouched, and the host applies it between undulators ([](validation.md#val-device-wake)).

(sec-spacecharge)=
### Space charge

*Long range* (`fel_longrange_esc`) sums over slice pairs with the kernel $(1 - |d|/\sqrt{d^2+A})/A$, $d$ the boosted separation and $A = \sigma_x\sigma_y$ the source slice's area. It is evaluated as $1/[\sqrt{d^2+A}(\sqrt{d^2+A}+|d|)]$, so that it holds its value where the subtraction would lose it. A slice whose charge sits at one transverse point, which migration can leave behind, takes the limit $1/2d^2$, and the term is then the point charge's own $q/4\pi\varepsilon_0 d^2$.

*Short range* (`fel_shortrange_ez`) works per slice. It centers on the slice's charge-weighted centroid and radially bins the particles over a radial scale that `space_charge.rmax` floors and the slice's own extent raises. A slice whose charge sits at one transverse point has no scale to offer and the solve is refused there. The cell volumes go as the cell width squared and the field has no limit. The force is real, particles at one point and different phases pushing each other, so neither a zero nor an invented length would do. Then for azimuthal modes $m = -n_\phi..n_\phi$ and longitudinal harmonics $l = 1..n_z$ it solves the radial tridiagonal system of the harmonic potential (cell volumes $V_1 = \pi\,dr^2$, $V_i = \pi dr^2(2i-1)$, off-diagonals $2\pi(i-1)$. $\log$ ring terms $-2\pi m^2\ln\frac{i}{i-1}$. Outer boundary $-2\pi N$), with the weighted source per particle

$$
  \frac{Z_0}{m_ec^2}\,\frac{c\, w_j}{\Delta s}\,\frac{1}{k_s}\;
  e^{-im\phi_j}\, e^{-il\theta_j},
$$ (eq-scsource)

and the operator scale $-\gamma_z^2/k_s^2$ ($\gamma_z^2 = \gamma_0^2/(1+a_w^2)$ inside undulators, $\gamma_0^2$ in drifts). Each particle receives $e_z \mathrel{+}= 2\,\mathrm{Re}\bigl[e^{im\phi}e^{il\theta} u_m^l(r)\bigr]$, in $m_ec^2$ per meter, entering Eq. [](#eq-dgamma). *Long range* (`fel_longrange_esc`) acts over the whole window on one node:

$$
  E_i = \frac{\Delta s}{2\pi c\,\varepsilon_0}\sum_{j\ne i}
    \mathrm{sgn}(i-j)\,
    \Bigl[1 - \frac{|d_{ij}|}{\sqrt{d_{ij}^2 + \sigma_{x,j}\sigma_{y,j}}}\Bigr]
    \frac{I_j}{\sigma_{x,j}\sigma_{y,j}},
$$ (eq-longrange)

$$
  d_{ij} = (j-i)\,\Delta s\,\gamma_z,
$$

where the size scale is the product $\sigma_x\sigma_y$, an effective area and *not* a variance sum. A variance sum in its place is caught at $1.7\times10^{-1}$. The per-particle ODE term is $e_z^{\mathrm{short}}(j) - E_i/(m_ec^2)$.

*Where it acts.* Each element's own `space_charge_method` decides, and Bmad's `csr_and_space_charge_on` turns the lattice on as a whole, exactly as in any Bmad program. An FEL element set to `slice` gets the two terms above, with the FEL slices as the bins, so Bmad's `space_charge_com` `n_bin`, set in the lattice file is not consulted. A genesis-model interlude set to `slice` gets them through the transcribed interlude step. A Bmad-seam interlude carries neither. It tracks one slice's bunch at a time through `track1_bunch`, whose own space-charge and CSR paths want the centroid orbit of the whole beam. This walk does not carry that orbit, and Bmad would return the bunch untracked with no error set. An interlude element that sets `space_charge_method` or `csr_method` while the master switch is on is therefore refused at setup. Nothing in an FEL element is Bmad's, and the seam's collective terms are the chamber wake and the element wake.

A Bmad-slice implementation of the terms above, selected by `space_charge.model`, is not implemented. The default stays the transcribed solver on the physics. It carries the microbunching harmonics ($l \ge 1$ above) and the $\gamma_z$ of Eq. [](#eq-scsource)'s operator scale, which Bmad's slice model has no counterpart for. What that model adds is a transverse kick falling as $\gamma^{-3}$.

(sec-seamwake)=
### Bmad element wakes across the window

Elements carrying Bmad `sr_wake` definitions (pseudomodes, or tabular `z_long` with binning + FFT) act across the whole window. For wake elements only, the slices concatenate into one bunch in global coordinates (Eq. [](#eq-zglobal)) and Bmad's machinery applies unmodified. Interludes get the wake through `track1_bunch` (at `ds_wake`, once per passage). FEL undulators get one whole-window `track1_sr_wake` kick at the step nearest mid-element, with $z$ rescaled to hold $\theta$ as in [](#sec-wakes). Bmad's conventions, pinned: `ix_z(1)` is the bunch head at largest $z$. The pseudomode wake is $W(\delta z) = A\,e^{\Gamma\delta z} \sin(2\pi\phi + k\,\delta z)$ with self-kick $W(0)/2$. The `z_long` table is positive-decelerating, causal side $\delta z<0$. The [](#sec-wakes) kernels are stored as signed loss, so flip the sign when bridging. Wakes on superimposed/split elements live on the lord and resolve through `pointer_to_wake_ele`. `sr%z_max` and the table extent must cover the window (refused otherwise). Lr wakes are refused. `wake.write_kernels` exports the [](#sec-wakes) kernels for building matching tables.

:::{dropdown} Genesis4 source
The kernels of [](#sec-wakes) are transcribed from [`Wake::singleWakeResistive`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L293) (`fel_resistive_wall_wake`, with its integration grids kept), [`singleWakeGeometric`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L231), and [`singleWakeRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L176) with [`KernelRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L140) and [`TrapIntegrateRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L157). `fel_wake_update` is [`Collective::update`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Collective.cpp#L133) (convolution, self-half) and `fel_wake_apply` is [`Collective::apply`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Collective.cpp#L109). In [](#sec-spacecharge), `fel_shortrange_ez` is from [`EFieldSolver::shortRange`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L197), [`analyseBeam`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L122), [`constructLaplaceOperator`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L176) and [`tridiag`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L260), and `fel_longrange_esc` from [`longRange`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L56). What differs: the slice currents and the centroid are charge-weighted. The entry into the equations of motion is that of [`BeamSolver::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L50-L61), `ez = getEField + eloss`. [](#sec-seamwake) uses Bmad's `wake_mod.f90` as-is, and the concatenation is Lucifer's own.
:::
The measured levels and how they are checked are in [](validation.md#val-bmad-element-wakes-across).

(sec-seam)=
## The seam

Outside FEL elements, each slice converts to a Bmad bunch by plain copies, since the packed chart is Bmad's, and the element's $p_0c$ is asserted against the beam's. `track1_bunch` tracks it, and the field propagates by `wavefront_drift`. The only phase bookkeeping is one $\varphi_0$ advance per element (Eq. [](#eq-phi0rate) with the drift surrogate $k_s/(2\gamma_0^2)$). The reference energy is the lattice's ($\gamma_0 = E_{\mathrm{tot}}/m_ec^2$ from the beginning element, and there is no namelist duplicate). Every FEL parameter lives on the lattice ([](#sec-element)), one specification of one truth.

The measured levels and how they are checked are in [](validation.md#val-validation-from-one-command).

(sec-unaveraged)=
## The unaveraged mode

This mode (`fel_unaveraged_mod`, selected per element by `fel_method = unaveraged`, [](#sec-element)) integrates the particles through the undulator's real field with the radiation as a co-evolving kick. There is no period averaging and no resonance approximation. It keeps the grid field and the Lorentz force where MINERVA (the published existence proof of this physics) uses modal fields. The cost is $\sim$30$\times$ per step, measured and stated. What it buys is physics the averaged map cannot reach: the full quiver dynamics, the energy accounting the beam pays, coupling that does not depend on the polarization, and arbitrary harmonic content.

The mode is also an independent check on the averaged path. Every input of the averaged map (the coupling $f_c(h)$, the roll-off $f_{aw}$, the entry/exit behavior) is an output of the underlying unaveraged dynamics, so here those inputs become measurements. The two paths share no approximation. Because the kick/deposit pair resolves each particle's full quiver current, a beam carrying physical shot noise radiates it continuously into the SVEA band and pays for it (self-interaction back-reaction). That is spontaneous-emission physics the period-averaged model does not track, since it injects shot noise once, at load time. On the saturation demo this lifts the unaveraged SASE curve $\sim$2%/m above the averaged codes and deepens the beam's energy loss. The effect is independent of particle count and steps per period. It is physics and neither statistics nor resolution. Quiet-start probes are blind to it by design, since the beamlet loading cancels shot noise. Its absolute calibration against the analytic undulator spectrum is a planned check. Like the averaged path it is parallel over slices with bit-identical results at any thread count (per-slice private state and a fixed-order energy reduction). The validation suite runs a 1-thread/8-thread byte comparison. Nothing from the averaged coupling path may appear in it, and a grep in the validation suite enforces this. The mode measures its agreement with Eq. [](#eq-fc), and does *not* take it as an input.

*The step.* The [substep](glossary.md#gl-substep) $\delta$ is $\lambda_u/20$ by default, with a floor of 10 substeps per period. This mode's own convergence measurement supports that floor, and the published 10 to 30 envelope corroborates it. Each substep is a Strang split: half magnetic push, radiation kick and source deposit at the midpoint, half magnetic push. The source then lands on the record the kick read, and the pair is carried through the shared pure diffraction (Eq. [](#eq-k2)) and the $+2\cdot$source convention of [](#sec-field). The magnetic push is classical RK4 on the exact $z$-ODEs in kinetic variables $u = \gamma\beta$,

$$
  \frac{du_x}{ds} = b_y - \frac{u_y b_z}{u_s},\quad
  \frac{du_y}{ds} = -b_x + \frac{u_x b_z}{u_s},\quad
  \frac{d\tau}{ds} = \frac{\gamma}{u_s} - \frac{1}{\beta_0},\quad
  u_s = \sqrt{\gamma^2 - 1 - u_\perp^2},
$$ (eq-unavgode)

Each term of the rate of $\tau$ exceeds one by a quantity of order $1/\gamma^2$. Their difference, formed as written, is rounded at $2^{-53}$ of one and not of the slippage, which over a stage of length $\delta$ is an error of phase of order $2^{-53}\,k_s\delta$ that differs from particle to particle. The routine `unavg_ode` therefore evaluates each term less one in closed form,

$$
  \frac{\gamma}{u_s} - 1 = \frac{1 + u_\perp^2}{u_s\,(\gamma + u_s)},\qquad
  \frac{1}{\beta_0} - 1 = \frac{1}{\hat P_0\,(\gamma_{0b} + \hat P_0)},
$$ (eq-unavgrate)

and the rate is the difference of two quantities of the size of the slippage, in the notation of Eq. [](#eq-phi0rate). The energy $\gamma$ is exact in the push ($B$ does no work, so $\gamma$ changes only in the kick). The field enters through $b = \nabla\times a$, $a = eA/m_ec$. The planar potential is $a_x = a_0\, g(s) \cos(k_u s)\cosh(k_u y)$ with $a_0 = \sqrt2\,a_w$, and the helical one is $(a_x, a_y) = a_0\, g(s)(\cos, \sin)(k_u s)\,(1 + k_u^2 r^2/4)$ with $a_0 = a_w$. These are near-axis models whose ponderomotive-average focusing reproduces [](#sec-natfocus)'s split exactly. The envelope $g(s)$ is a $\sin^2$ ramp over $n_{\mathrm{ramp}}$ periods at each end, continuous in amplitude and in slope, with the $g'$ terms retained in $b$. The quiver builds adiabatically and vanishes at the segment ends, which is where the averaged and unaveraged momentum conventions coincide. The beam carries a convention flag (`quiver_in_px`), set inside the region and asserted by every averaged-physics and seam entry. A hard-edge handoff injects $K/\gamma$ of spurious transverse momentum.

*Kick and source.* The optical phase is $\Psi = (\varphi_0 - k_u s) - k_s\tau$, with the reference $\varphi_0$ of [](#sec-chart) advancing at the averaged rate so every diagnostic stays comparable. The $k_u s$ term is undone because the particles now ride $\cos k_u s$. With the work phasor $W = -i\hat E\, e^{i\Psi}$ and the polarization-basis current $\hat\jmath = u_x$ (planar), $(u_x - iu_y)/\sqrt2$ (helical), the kick and the source are

$$
  \frac{d\gamma}{ds} = -\frac{\mathrm{Re}[W \bar{\hat\jmath}\,]}{u_s\, m_e},
  \qquad
  \mathrm{src} \mathrel{+}= i\,e^{-i\Psi}\,\hat\jmath\;
     \frac{Z_0\, c\,\delta}{2\,\Delta_{\mathrm{grid}}^2\,\Delta s}\,\frac{w}{u_s},
$$ (eq-unavgkick)

the source being the averaged deposit of Eq. [](#eq-source) with the coupling removed and the actual quiver current in its place. The $1/u_s$ (where the averaged solver carries Genesis4's $1/\gamma$) is chosen on merit. Kick and source are exact duals of one wave equation. Using the same $u_s$ in both (same operands, same bilinear weights, and the source landing on the record the kick read before the unitary diffraction, $E' = D(E + 2S)$) makes the coherent energy exchange cancel in $E+U$ identically. Only physical spontaneous emission and rounding are left in the [ledger](glossary.md#gl-ledger). The order matters. With the source added after the diffraction, $E' = DE + 2S$, the beam is charged the cross term against $E$ while the record gains it against $DE$. The difference $4\,\mathrm{Re}\langle (D-I)E, 2S\rangle$ is first order in the substep's diffraction phase, 1.2 percent of the turnover at 20 substeps a period on a seed of 100 um waist, and halving with the substep. The stored record is then the substep's midpoint field, $M_n = D_{h/2}E(z_n)$, which advances as $M_{n+1} = D_h(M_n + 2S_n)$. Consecutive half diffractions of the symmetric split merge into whole ones. That is second order only if the record is carried onto the midpoint at the segment's entry and back onto the plane at its exit, $D_{\pm h/2}$ once each. The field a segment receives sits on its entry plane, and the field it hands on is consumed at its exit plane. Without the pair the record kept its plane's name and not its plane. The particles worked against a field half a substep from where they stood, and the exit plane was handed a field half a substep past it, first order at both. A fixed-grid refinement of a diffracting seed then converged at first order. With the pair the observed order between successive resolutions is 2.8 and 2.1 for the complex field and 4.0 for the particle energies, the push being fourth order. A frame written inside the segment is carried back the same half step for the write, so it holds the field of the plane it is named for. The ledger closes 65$\times$ tighter than under the $1/\gamma$ convention. The period-averaged limit shifts by $O(1-\beta_\parallel) \sim 5\times10^{-9}$. Period-averaging the pair reproduces [](#sec-coupling): the $JJ$ Bessel factor emerges from the figure-8.

*The energy of a record step.* The stored coordinate is $p_z$ of Eq. [](#eq-kinematics), and the push is integrated in $\gamma$. A kick changes $\gamma$ by a quantity that is small compared with $\gamma$, so that a sum of kicks formed in $\gamma$ itself would be rounded at $2^{-53}\gamma$ at every kick, and the conversion $p_z = (\hat P - \hat P_0)/\hat P_0$ at the exit would return that rounding to the stored coordinate. The push requires $\gamma$ only to its own rounding, and $\gamma$ receives each kick. The routine `fel_unavg_step` holds in addition the energy at the entry of the record step, $\gamma_{\mathrm{in}}$, and the sum $\Delta\gamma$ of the kicks of the step, which is accumulated as a separate number. At the exit the stored coordinate gains

$$
  \Delta p_z = \frac{\hat P - \hat P_{\mathrm{in}}}{\hat P_0}
             = \frac{\Delta\gamma\,(\gamma + \gamma_{\mathrm{in}})}{(\hat P + \hat P_{\mathrm{in}})\,\hat P_0},
  \qquad \hat P = \sqrt{\gamma^2 - 1},\quad \hat P_0 = \frac{p_0}{m_e c},
$$ (eq-unavgenergy)

which follows from $\hat P^2 - \hat P_{\mathrm{in}}^2 = \gamma^2 - \gamma_{\mathrm{in}}^2$ and contains no difference of nearly equal numbers. The rounding of $\gamma$ enters only the ratio $(\gamma + \gamma_{\mathrm{in}})/(\hat P + \hat P_{\mathrm{in}})$. The change of the energy over a record step is then held to the rounding of $p_z$, which is smaller than the rounding of $\gamma$ by the ratio of $|p_z|$ to one. The loss of energy to radiation under the switches of `bmad_com` is added to $p_z$ in the same form. The averaged step converts $\gamma$ to $p_z$ directly ([](#sec-chart)), and its rounding is that of $\gamma$.

*The energy ledger* (check zero, written per record step to `<out_root>.ledger.txt`) is the conservation of

$$
  E_{\mathrm{beam}} + U + U_{\mathrm{esc}} - U_{\mathrm{sp}} + E_{\mathrm{rad}},
$$ (eq-ledger)

$$
  E_{\mathrm{beam}} = \sum_j w_j\,(\gamma_j - \gamma_0)\, m_e, \qquad
  U = \sum_{\mathrm{slices}} P\,\Delta s/c,
$$

with $E_{\mathrm{beam}}$ stored relative to the reference, so per-record changes are not differenced off a large baseline at its own summation-rounding floor (the two-pass-variance rule of [](#sec-numerics)), and $P$ the power of [](#sec-field). The term of a particle is formed from its stored coordinate as $\gamma_j - \gamma_0 = \hat P_0^2\, p_{z,j}\,(2 + p_{z,j})/(\gamma_j + \gamma_0)$, which follows from $\gamma_j^2 - \gamma_0^2 = \hat P_j^2 - \hat P_0^2$ and is rounded at the last digit of $p_z$ and not of $\gamma$. The kick-side change is written alongside as an internal cross-check. The last two columns make the time-dependent ledger close exactly. $U_{\mathrm{esc}}$ is the energy transmitted out of the window by slippage, banked at each zero fill (the window is an open system, so light escapes forward). $U_{\mathrm{sp}}$ is the cumulative deposit energy $\sum|\Delta E_{\mathrm{src}}|^2$, the one field-energy term the kick/deposit duality does not charge to the beam (physically, the substep's spontaneous emission). $U_{\mathrm{esc}}$ vanishes in steady state and $U_{\mathrm{sp}}$ does not. A deposit is proportional to the substep $\delta$, so that the sum of $|\Delta E_{\mathrm{src}}|^2$ over the $L/\delta$ substeps of a length $L$ is proportional to $\delta$: the sum $E_{\mathrm{beam}} + U$ of the first two terms alone is conserved to first order in the substep, and the sum of Eq. [](#eq-ledger) to rounding. $E_{\mathrm{rad}}$ is the energy the beam radiated away under `bmad_com`'s radiation switches (actual drawn sums and not expectations, and zero with the switches off, their default). The measured levels of both sums, and the seed power down to which the ledger closes, are in [](validation.md#val-energy-change). The closure premise (radiation is the beam's only exit channel) is enforced by this mode's wake and space-charge refusals. A wake would drain beam energy to the environment with no ledger column, which is one more reason those refusals exist. The physical field of the scalar envelope is $E_x = \mathrm{Re}[-i\hat E e^{i\Psi}]$ for planar. For helical it is $(E_x, E_y) = (\mathrm{Re}[-i\hat E e^{i\Psi}], \mathrm{Re}[\hat E e^{i\Psi}])/\sqrt2$, the pair $(1, +i)$ that rotates with the electron. Both give intensity $|\hat E|^2/2Z_0$, so [](#sec-field)'s power diagnostic is mode-independent.

*Spontaneous emission.* The classical rate is $d\gamma/ds = \tfrac23 r_e \gamma^2 k_u^2 a_w^2$ ($a_w$ rms, both polarizations). Bmad's own `radiation_damping` through the same undulator reproduces it to $10^{-4}$, and it is the coefficient Genesis4 uses. The two FEL modes stand in very different relations to it. The averaged (KMR) mode emits the radiation but never debits the beam. Its step adds $2S$ to the field while particles are kicked by $E$, so the $4|S|^2$ part of the field energy is created (measured on a dark segment: the field gains $134\times$ what the beam pays). Genesis4's optional `&sponrad` module exists to add that loss by hand and is off by default. The unaveraged mode conserves energy by construction ([](#sec-unaveraged)'s $1/u_s$ deposit), so its beam pays for the fraction of the emission the grid can hold: angles up to the FFT Nyquist $\theta_{\max} = \lambda/2\,dx$. At the Benchmark1-SASE parameters that is 3.3% of the analytic rate. The evidence that this is acceptance-limited undulator radiation is its scaling: over a $16\times$ range in captured solid angle the loss moves $0.84\% \to 11.4\%$, a measured $13.7\times$ against a predicted $10.5\times$. Both modes honor Bmad's global switches `bmad.radiation_damping_on` and `%radiation_fluctuations_on`, the same switches every Bmad tracking path honors. Interludes get theirs through `track1`, and this covers the custom-tracked FEL step. Damping applies $d\gamma_j = -\tfrac23 r_e \gamma_j^2 k_u^2 a_w^2 \int g^2\,ds$ per record (each particle's own $\gamma$, and the envelope integral, so the unaveraged ramps radiate by their actual strength). The averaged mode lands on the analytic rate at $9\times10^{-4}$. The unaveraged mode lands on the ramp+capture composite $(1 - \tfrac{5}{4}l_{\mathrm{ramp}}/L) + f_{\mathrm{cap}}$ at $2\times10^{-6}$ (its grid-captured self-field work adds to the explicit term). Fluctuations apply the standard quantum-diffusion variance $1.015\times10^{-27} k_u^3 a_w^2 F(a_w)\gamma_0^4$ per meter (Genesis4's fits of the Saldin form, see [](references.md)). There is one draw per beamlet, since independent per-particle kicks would break the quiet start's per-beamlet cancellation. The draws are serial in fixed slice order so the thread count stays invisible. Genesis4 reaches the same variance with uniform$\times\sqrt3$ draws where ours are Gaussian, the physical limit. Both FEL modes sit on the analytic form at $\le 2\%$. Bmad's own `runge_kutta`+fluctuations through the same undulator sits 11% below it. That is the two references' $F$-convention spread, recorded as a cross-check level and not absorbed. The radiated energy is the ledger's $E_{\mathrm{rad}}$ term (actual drawn sums, so closure stays exact). With the switches off (the default) every model is unchanged bit for bit.

*Measuring $f_c$.* Paired probes are used (12 and 20 periods, identical 2-period ramps, small-signal seed). The difference of the energy-modulation phasors $F = (2/N)\sum_j \Delta\gamma_j e^{i\theta_j^0}$ isolates the flat region (ramps and their detuning cancel exactly), and

$$
  f_c^{\mathrm{meas}} =
  \frac{|F_B - F_A|\;\beta_0\gamma_0\sqrt2\, m_e}{|\hat E_0|\,\Delta L\,
        \mathrm{sinc}(\delta_h \Delta L/2)},
$$ (eq-fcmeas)

$$
  \delta_h = h k_u - k_{s,h}\frac{1+a_w^2}{2\gamma_0^2},
$$

with $|\hat E_0| = \sqrt{4 Z_0 P/\pi w_0^2}$ the Gaussian seed's on-axis envelope. The harmonic probe is the same undulator with the field at $\lambda_1/h$ (the mode is harmonic-agnostic). The load is quiet there because the beamlet start cancels every harmonic below `beamlet_size` ([](#sec-quiet)). A quadrature load (MINERVA's) is therefore not needed for this measurement.

:::{admonition} Provenance
:class: note
The Strang split, the handoff hazard and its convention flag are Lucifer's own. MINERVA (Freund and van der Slot) is the published existence proof that unaveraged FEL simulation is practical. The published practices this mode shares with it are the 10 to 30 steps per period envelope, the energy ledger, the $\sin^2$ ramp treatment and kinematic phase everywhere. Only the published work was used. MINERVA's source was not read, no MINERVA code was transcribed, and no run of it was compared against. MINERVA precedent decided nothing here on its own. The magnetic push is explicit RK4 on merit. Fourth order is what makes $f_c$ measurable at $6\times10^{-4}$ with 20 steps/period (second-order symplectic needs $\sim$100 to match). The non-symplecticity is measured: $\gamma$ exact, emittance drift $\le 3.3\times10^{-6}$ over the longest Benchmark1-SASE segment (266 periods, 5320 steps).
:::
The measured levels and how they are checked are in [](validation.md#val-the-unaveraged-mode-fc).

(sec-vector)=
### Two polarizations

The radiation carries the envelope pair $(\hat E_x, \hat E_y)$ when any FEL element is tilted (or the seed is y-polarized). Otherwise $\hat E_y$ is never allocated and the single-component path runs with its arithmetic untouched (every tier reproduces bit for bit). Diffraction is polarization-diagonal. Power and intensity are totals $|\hat E_x|^2 + |\hat E_y|^2$. Each averaged element carries a polarization 2-vector $\hat p$: planar with tilt $t$ is $(\cos t, \sin t)$, helical is $(1, +i)/\sqrt2$. Its kick reads $E_{\mathrm{eff}} = \hat p^\dagger\!\cdot\!(\hat E_x,\hat E_y)$ and its deposit writes $\hat p\,S$, which reproduces the scalar convention exactly when one polarization is live. The helical handedness is fixed by the field. The potential $a = a_0(\cos k_u s, \sin k_u s)$ turns the velocity counterclockwise along $s$, as Bmad's `helical_model` field does. With a component's physical field $\mathrm{Re}[-i\hat E_c e^{i\Psi}]$ and the carrier decreasing in time, the pair that rotates with the electron is $(1, +i)$. The unaveraged mode's Lorentz force selects it with no vector at all, and a seed of the other handedness leaves its beam unmodulated. The unaveraged mode needs no polarization vector. The instantaneous kinetic momenta are real, and each component works against and deposits into its own field component (the tilted element's field is the untilted analytic potential evaluated in the rotated frame). The scalar helical envelope is the co-rotating combination $(\hat E_x - i\hat E_y)/\sqrt2$. On dark shot-noise runs the two representations agree at $7\times10^{-15}$.

The measured levels and how they are checked are in [](validation.md#val-two-polarizations-vector-radiation).

(sec-field-set)=
### The field set: harmonic radiation

The walk carries an ordered set of radiation fields (`fel_field_struct`: harmonic number, wavefront, slippage state, escape bank), with the fundamental always entry 1. The ponderomotive phase, the `phi0` advance and the slippage schedule are all defined against it. A harmonic field $h$ carries wavelength $\lambda_1/h$ and enters the physics in exactly three places. The first is its coupling $f_c(h)$ (the Bessel factor of [](#sec-coupling), zero for every harmonic of a helical undulator). The second is the harmonic ponderomotive phase $h\theta$, live per Runge-Kutta stage in the kick and scaling the deposit phase. The third is its own diffraction kernel and escape accounting at $\lambda_1/h$. In the V/m field convention no other factor appears. Genesis4's per-field $k_{s,h}$ factors in kick and deposit are exactly its per-field internal unit conversion, which this formulation absorbed once ([](#sec-units)). Every field shares the time window, so all slippage states advance in fundamental-wavelength units and the records rotate together on one slippage sample. Harmonic fields start dark and grow from the bunching the beam carries, or import. A single-entry set is the pre-harmonic walk, bit for bit, the same overlay discipline as [](#sec-vector). Two combinations are not yet validated together and are refused: harmonic fields with two live polarizations, and harmonic fields with an unaveraged element (the unaveraged mode carries the fundamental envelope only).

The validation (`check_harmonics.py`, the validation suite's harmonics section) is a planar steady-state segment at the Benchmark1-SASE $\gamma$, $\lambda$ and rms $a_w$, both codes tracking the same Genesis4-written start with a dark third-harmonic field. The fundamental power agrees to $5.3\times10^{-8}$ and the harmonic growth to $1.3\times10^{-4}$ of its curve maximum. A one-step dark restart from a hard-bunched beam has an exit $P_3/P_1$ that the exact deposit sum (Bessel $f_c$, $h\theta$, bilinear weights, from the dumped particles) reproduces at $3.3\times10^{-16}$. Thread byte-identity holds on a time-dependent harmonic run. Refusals are matched on their messages. `examples/harmonics/` is the runnable instance.

:::{dropdown} Genesis4 source
The harmonic convention is Genesis4's. The harmonic ponderomotive phase enters the kick of `fel_ode_multi` per Runge-Kutta stage as in [`BeamSolver::ODE`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L144), its $\sum_i r_i e^{-ih_i\theta}$, and scales the deposit phase as in [`FieldSolver.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolver.cpp#L30), its $\theta_h = h\,\theta$. Every harmonic record rotates on the fundamental's slippage sample, the one `sample` of [`Control.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Control.cpp#L183). The field set of `fel_field_struct` stands where Genesis4 holds a `vector<Field*>`.
:::

(sec-openpmd)=
### The openPMD wavefront

Radiation dumps speak one format, the openPMD `Wavefront` extension (`EXT_Wavefront.md`, standard branch `upcoming-2.0.0`), written as `.wf.h5` with a harmonic's file carrying `-h<h>`, and so do the escaped-field bank and the pulse ([](#sec-stats)). The standard document is authoritative. The validation suite verifies the written attributes against its text independently of the writer. A `field.file` that is not openPMD is refused, with the conversion command in the message, and `tests/scripts/convert_genesis.py` converts a Genesis4 field dump either way. Per-harmonic imports are matched to the field whose photon energy they carry, and a file matching none is refused.

The mapping is below, one decision per row where the extension's text under-determines the file (each carried upstream into openPMD-beamphysics's own openPMD I/O):

| what | how it is written |
|---|---|
| one mesh record `electricField` | complex compound $\{r,i\}$ components `x`, `y` (V/m), both polarizations in one file. `z` never written (paraxial) |
| required attributes | on the mesh record (the extension's heading. Its body says "series", resolved for the record: `photonEnergy` is per field) |
| `photonEnergy` | $h_{\rm Planck} c/\lambda$ in joules, identifies the harmonic |
| `temporalDomain`, `spatialDomain` | `time` (field in V/m) and `r` only. The rest refused |
| slice axis | a mesh axis, since slices are simultaneous and the iteration is not time: stored order $(z,y,x)$, declared by `axisLabels`, zero-copy for Fortran and numpy alike. One iteration per file |
| harmonics | one file per harmonic (the record name is fixed by the extension) |

The validation checks every required attribute and `unitDimension` against the spec text in h5py. The converter's Genesis4 view of a dump agrees complex-value-wise at $1.5\times10^{-16}$. The Fortran reader's re-dump is dataset-identical to the file it read. The openPMD-beamphysics `Wavefront` class agrees on the field energy through its own Genesis4 path at $1.2\times10^{-12}$. Its `from_openpmd` reads the harmonic file to the same complex values, `write_openpmd` round-trips exactly, and the Fortran reader takes what that writer produces and re-dumps it dataset-identical. All of it runs every validation pass, so the two implementations of this extension stay in step.

(sec-phasing)=
### Phasing between segments

This section states what the beam-field phase does between undulator segments. Every claim below is a scan in `check_phasing.py`. In the relative mode (the default, `absolute_time_tracking` false) segments are autophased. Scanning an inter-segment gap by fractions of $2\gamma^2\lambda$ (one full turn of drift slip, 25.8 mm on the Benchmark1-SASE line) leaves the bunching phase entering the next segment flat, measured on Genesis4 and on this code alike, both interlude models. The mechanism is the co-moving reference convention. `fel_phi0_rate` tracks the beam through a drift, and the window rotations are whole wavelengths, carrier-neutral. The fractional beam-vs-light slip $k_s L/(2\gamma^2)$ never reaches the coupling. (Genesis4's [`calcSlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L174-L175) carries commented-out code that would have applied that fraction to $\theta$. The active code re-anchors, as the measurement shows.)

The off-phase knob is the undulator's own `z_offset`: standard Bmad misalignment, girder-composed, no new element or attribute. The autophase anchor is the element's nominal reference position. So a physical displacement $\delta$ adds the real, never-re-anchored entry phase $\Delta\phi = -2\pi\,\delta/(2\gamma^2\lambda)$, returned at the element's last step. The downstream break is shorter by the same $\delta$, and downstream elements stay anchored. It is returned before the slice migration that step runs. Migration reads each particle's phase against its slice's window, and an assignment made against the displaced phase left every mover outside its new slice once the nominal phase came back. The knob is measured against the analytic slope, and against Genesis4's own `PHASESHIFTER` element scanned over $\phi = 2\pi\,\delta/(2\gamma^2\lambda)$. The two bunching-phase curves agree at $1.9\times10^{-8}$ and the exit power against $\phi$ at $9.3\times10^{-9}$. Both codes track the same Genesis4-written initial dumps, so the phase reaches the physics identically and not just the bookkeeping. On independently loaded beams the same power comparison sits at $1.4\times10^{-4}$, which measures the two [loaders](glossary.md#gl-load). That is why the check uses the shared start. The sign is Genesis4's "delay goes backwards", $\theta \to \theta - \phi$, applied persistently. Note: Genesis4's phase shifter must have finite length to register at all. A zero-length one silently does nothing.

In the absolute mode (`bmad_com[absolute_time_tracking] = T` in the lattice, honored per element through Bmad's own resolver, never an input key) the walk keeps the real carrier phase of every break: $\phi_0 \mathrel{-}= 2\pi L/(2\gamma^2\lambda)$ per interlude element, no floors (whole turns wrap). Inter-segment phasing then follows the real spacings, the recirculating-linac discipline. A wrong-length break visibly detunes the next segment, and moving an element moves its phase. The absolute-mode gap scan reproduces the relative-mode `z_offset` scan point by point (cross-mode identity).

In a chicane, a break whose elements bend the reference (sbends, patches), the beam detours while the radiation goes straight. So the light's path is the chord between the flanking undulator faces (computed from `ele%floor`, never entered by hand) while `vec(5)` is measured against the reference arc. The arc-minus-chord delay is charged as whole-wavelength window rotations on the break's last element (Genesis4's chicane semantics: "always autophasing") plus, in absolute mode, its carrier phase. The light drift is shortened by the same delay. Relative mode drops the geometric fraction (measured flat under an angle scan). Absolute mode ramps at exactly the slope an independent 2D geometric computation of $d(\mathrm{arc}-\mathrm{chord})/d\alpha$ predicts. Only a closed bump keeps the light on the next undulator's axis. Floor orientations and the chord direction are asserted, and anything else is refused. Bends and patches under the genesis-model interludes are refused too (Genesis4's drift/quad set cannot represent them), as is a `z_offset` that exceeds its upstream break. The unaveraged energy ledger closes across a chicane between two segments. The window rotations the delay buys are checked time-dependently (steady state never exercises them). A chicane banks exactly $\lfloor \mathrm{delay}/\lambda \rfloor$ more escaped slices than its arc-matched straight counterpart, at three delays, and the run is byte-identical at 1 and 8 threads. Delays for that check are chosen mid-interval. A target of exactly $3.000\lambda$ lands on the floor boundary, where the $6\times10^{-8}$ difference between the exact trace and the small-angle form decides between 2 and 3. The boundary sits at $2.99 \to 2$, $3.01 \to 3$, which independently confirms the walk's floor-derived delay against the trace at that scale.

(sec-stats)=
## Diagnostic output

This section is what Lucifer computes at each record and how each quantity is defined. Where those quantities land in the file is not. The layout is `bmad-stats` 1.0 with the `fel` extension, defined normatively by `docs/BMAD-STATS-SPEC.md` with `docs/BMAD-STATS-EXT-FEL.md`, and described for a reader by `docs/reading-output.md`. The file is self-describing, so nothing here restates it.

*Beam statistics.* Per record and per slice Lucifer accumulates the sufficient statistics of `bunch_params_struct`, named as that struct names them: `centroid`, the `sigma` covariance matrix at its natural rank, `charge_live`, `n_particle_live`, `t` and `sigma_t`. The moments are computed two-pass, for the reason [](#sec-numerics) gives. Beside them are the per-coordinate extremes `rel_max` and `rel_min`, taken relative to the centroid in Bmad's own convention, so the envelope a plot wants is the centroid plus the extreme. Those are order statistics, which no moment can reconstruct, and they are accumulated in the same sweep. `current` and `energy` in eV follow, since every consumer would otherwise re-derive them.

*Twiss.* `beam/slice_twiss/` and `beam/bunch/` hold the fully evaluated struct from Bmad's own `calc_bunch_params`, per slice and for the whole window. The projected planes follow from the sigma matrix exactly. The normal modes follow from an eigendecomposition, Wolski's eigen-emittances. The two are kept apart because they are two decompositions of one beam. An eigen-emittance is *not* a projected emittance, and carrying both on one axis would invite an average across them. Every twiss quantity is a pure function of the stored moments, and the file says so, so a reader re-deriving them knows what is independent information. Any (record, slice) reconstructs a `bunch_params_struct` (`scripts/bunch_params_from_stats.py`, transcribing Bmad's `projected_twiss_calc` and Wolski's eigen-emittances), and the validation suite holds that reconstruction against the stored twiss.

*Slice positions.* The slice axis carries three positions. `ct_slice` and `t_slice` are exact and free of $\beta$. `z_slice` is Bmad's $z$ at the reference $\beta$ and says so (Eq. [](#eq-tslice) and [](#sec-window)). All three publish `@head_direction`, the migration invariant ([](#sec-migration)) that the high slice index is the window head. Without it a per-slice profile cannot be drawn, let alone compared with another code's. Stating it on one of a set would invite the reader to assume the set agrees.

*One sweep for two instruments.* The per-record stats loop also evaluates the `diag.txt` instrument, the identical `fel_field_diag` and `fel_slice_diag` calls per slice, so each slice's arithmetic is unchanged and the diag writer only prints. Every Genesis4 tier reproduces `diag.txt` bit for bit. That removed the serial per-record diag sweeps, which cost more than the whole statistics machinery does, and the measured saving is recorded in `docs/reading-output.md`.

*Wavefront params.* The field analog (`wavefront_params_struct`, `wavefront_mod`) describes one field slice: `centroid(4)` $= (x, \theta_x, y, \theta_y)$ intensity-weighted, `sigma(4,4)` Wigner second moments, `energy`, `power`, `on_axis_intensity`, `emit_x/y` $= \sqrt{\det}$ of a plane's $2\times2$ block ($= M^2\lambda/4\pi$), and `angle_moments_valid`, which follows the `twiss_valid` pattern. Spatial moments come from $|E|^2$ every record. The $\theta$ rows need spectral sums (one forward, two inverse FFTs) and fill at element ends and bank time only. Not computed is NaN, never a zero that reads as an answer. An empty slice has no moments and says so, and a NaN propagates through whatever a consumer does with it where a sentinel would quietly plot. Pulse-level values are pooled downstream (energy-weighted mean of slice sigmas plus the variance of slice centroids, in the analysis scripts). The file stays raw.

Nothing is ever summed across harmonics: a detector separates colors. The polarization components and the harmonics each carry their own copy of the same quantities. The sum over the live polarizations of one wavelength is written whether one polarization is live or two, so no dataset's meaning depends on what else the file holds.

*Dumps at elements.* `dump_beam_at` / `dump_field_at` name elements through Bmad's own locator (`class::name` syntax for free). An entry matching nothing is refused. The dumps are openPMD, like every other dump.

*The window and the pulse.* The window is fixed. Slippage zeroes the slice at its head and re-enters it at the tail, so the energy at the head leaves the window. That energy is summed at every slippage step into `slip%u_escaped`, per field set, and the [stats file](glossary.md#gl-statistics-file) records it as `escaped_energy` beside the window's `energy`, with `pulse_energy` the two summed. The window's energy falls once the light the bunch makes reaches the head, and the pulse's does not, since free space conserves the escaped light's energy. A window holding the slippage the line applies ahead of the bunch loses nothing, and its escaped energy stays zero.

*The escaped-field bank.* `keep_escaped_field`, on by default, banks the field that slippage has transmitted beyond the window, which is fixed information. The light is what an FEL makes, so the default keeps all of it. Slippage is one-directional, so the banked light never re-interacts and evolves by free space alone. Each transmitted slice is copied at the zero fill into a block of as many planes as the run has threads, and a full block is written to the pulse file, `<out_root>-pulse.wf.h5`, an openPMD `Wavefront` file like every dump whose component datasets grow along $z$. The `wavefront_params` of each plane are taken when its block is written, one plane in each thread, and are kept with its transmission $z$. Peak memory is one grid plane for each thread, and the pulse is the one file on disk. There is one banked slice per `n_wavelength`$\cdot\lambda$ of slippage, inheriting the window's decimation. The file is made when the first block that holds a slice with light is written, and the empty slices that left ahead of that slice become its first banked planes, all zero. So a run whose light stays in the window, as a derived window holds the slippage, writes no file. The banked planes stream in transmission order after room for the window. At finalize each is propagated to the exit plane by the `exp(K2\,dz)` kernel as the planes are reversed in place, a block from each end of them at a time with one plane of each block in each thread, and the live window fills the room ahead of them. The pulse is then the live window and the banked planes, the earliest-transmitted light furthest ahead, with the z origin 0 and `zCoordinate` the exit plane. Beside the mesh the group `lucifer/pulse` holds each banked plane's transmission $z$ (`zTransmit`) and moments at banking (`wavefrontParams`), which the wavefront extension has no slot for, one row per banked plane in the mesh's order. The pulse is what goes on to a beamline or another code, and it holds everything the escaped bank holds but the raw planes. With `write_escaped` each slice also streams to `<out_root>-escaped.wf.h5`, as it was when it left. Its planes are reversed in place at finalize into the mesh's order, increasing position along the pulse, so its first plane is the slot just past the window's head and the z of its `gridGlobalOffset` is the window length, and its group `lucifer/escaped` holds the same rows as `lucifer/pulse`. Its `zCoordinate` is NaN, since no one beamline position holds planes that each left at their own. Nothing reads either file back as state. Nothing else is written, so the bytes a run keeps are also its peak, and the `storage` part of the header states them before the run tracks, with the slices that will leave. The stats file records the bytes of each member of the field set as `setup/bank_bytes_h<h>`. Whole-pulse statistics never propagate numerically. Free-space propagation is an ABCD map on `sigma(4,4)`, so $\sigma_x^2(z) = \sigma_x^2 + 2z\,\sigma_{x\theta} + z^2\sigma_\theta^2$ per banked slice, exact.

The measured levels and how they are checked are in [](reading-output.md).

(sec-pool)=
### The whole-window row

The element-end row for the whole window is assembled from the per-slice moments by the pooled-covariance identity,

$$
  m = \frac{\sum_s w_s m_s}{\sum_s w_s}, \qquad
  S = \frac{\sum_s w_s \left[ S_s + (m_s - m)(m_s - m)^{\mathsf T} \right]}{\sum_s w_s},
$$ (eq-pool)

never by concatenating the window's particles into one bunch. The between-group term is what makes [](#eq-pool) exact instead of an average of covariances. Each slice enters moved from its local $z$ chart to the global window chart. `fel_concat_slices` places a particle at $z_{\rm global} = z_{\rm local} + \beta (i_s - 1)\Delta$ with the particle's own $\beta$. So that move is a shear of $(z, p_z)$ once $\beta$ is linearized about the slice's mean $p_z$. The pool applies it as $S \to J S J^{\mathsf T}$ with the single off-diagonal $J_{56} = (i_s - 1)\Delta \, {\rm d}\beta/{\rm d}p_z$. The residual is second order in that expansion.

The measured levels and how they are checked are in [](reading-output.md).

(sec-meta)=
### Provenance

`stats.h5` carries a `meta/` group: the resolved input echo, the top-level lattice file's base name and text, how many files the parser opened, an ISO timestamp and the Bmad version. What it holds and how it is stored are in `docs/reading-output.md`. Two things about it are design and not layout.

It is *not* a reproducibility record, and it does not claim to be. `meta/lattice_source` is the top-level file only. Bmad's `call, file =` pulls in more, and every wrapper lattice in this tree records a call statement while the lattice it calls is absent. What the file offers for reproduction is the `lattice/` table, every tracked element with the values the physics used, beside the input echo. Serialization is not an option. `write_bmad_lattice_file` inlines a `grid_field` as ASCII under `one_file$` and writes sibling binary files otherwise, so no `output_form` is both complete and bounded, and Bmad has no HDF5 lattice format to borrow. `lat%creation_hash` is no substitute either. It hashes inode and size, which makes it machine specific and not a fingerprint of content. The complete record wants an upstream change: `bmad_parser` builds the full list of files it opened, uses it for that hash, and deallocates it before returning.

A stats file is meant to travel, attached to a paper, mailed to a collaborator, posted beside a figure, so nothing in it identifies a person by default. The timestamp and the Bmad version identify the run. The user name and working directory go in only under `run.record_environment`, and the lattice file is recorded as a base name. What a user writes in the input file is echoed as read, so an absolute path in the input is still an absolute path in the file. Relative paths are the user's half of that contract. Genesis4 records user and cwd unconditionally. Parity is not a reason to leak.

(sec-numerics)=
## Numerical practices

*Two-pass variance.* All second moments subtract the mean before squaring. For $\gamma \sim 10^4$ with $\sigma \sim 10^{-3}$ the one-pass $\langle v^2\rangle - \langle v\rangle^2$ form loses the entire $\sigma$ to cancellation. A uniform wake kick, which moves the mean, is what exposes the loss.

*Constants floors.* Comparisons against Genesis4 bottom out at the mismatch of its truncated constants, per term: $Z_0 = 376.73$ ($8.3\times10^{-7}$, the FEL core and resistive/geometric wakes), $\varepsilon_0 = 8.85\times10^{-12}$ in the long-range space charge ($4.7\times10^{-4}$), $e = 1.6\times10^{-19}$ and $\varepsilon_0 = 8.854\times10^{-12}$ in the roughness coefficient ($1.4\times10^{-3}$ of that kernel). Each tier's tolerance is sized to the floor of the terms it enables.

*Step size.* The measured convergence (one shared 32-slice dump at $\texttt{n\_wavelength}=12$, `ds_step` swept) is roughly first order in the exponential gain region. Saturation power holds to $\sim$3% up to six periods per step and misses by 26% at twelve. Two to three periods per step is the operating point. SIMPLEX's twelve-period economy belongs to its semianalytic solver and does not transfer.

*Ulp accounting.* The $\gamma \leftrightarrow p_z$ round trip costs $\sim$1 ulp of $\gamma$ per step (it moved tier1 from $2.5\times10^{-12}$ to $2.8\times10^{-11}$ at transcription level). A lattice-attribute round trip ($a_w$ through `b_max`) costs 1 ulp amplified to $3.4\times10^{-12}$ over the line. Moving verbatim code between compilation units shifts arithmetic 1--2 ulp (gain-amplified to $1.2\times10^{-4}$ of bunching phase). Bit-identity anchors hold within one compilation unit. Across moves, anchor at ulp tolerance and record the drift.

*Thread safety.* Cross-slice state changes only at serial points. The FFTW plan cache is threadprivate. The $K_2$ kernel and its step propagator $e^{K_2\delta z}$ build serially before parallel loops and are read-only inside them. Source accumulators are per call, and slippage/migration/wake updates run at barriers. Each slice's arithmetic is independent of which thread runs it, so results are bit-identical across thread counts. That is a checked property, and the only instrument that catches shared-accumulator races (invisible to every single-threaded check).

The measured levels and how they are checked are in [](validation.md).

(sec-coherent-source)=
## The coherent source (SIMPLEX hybrid)

`run.source_model = 'coherent'` replaces the per-particle source deposit with Tanaka's coherent retrieval (PRAB **27**, 030703 (2024), implemented from the paper, since SIMPLEX's own source is unlicensed). The slice bunch factor splits $b = b_C + b_S$. The spatially incoherent $b_S$ is dropped. Its radiation diffracts away, and its per-cell sampling noise is the artifact that makes under-populated runs overestimate gain. $b_C$ deposits as one analytic Gaussian carrying the slice's exact source phasor $S$ (the deposit's own normalization contract, $\sum \mathrm{crsource} = S$). The width is $\kappa\,\sigma$ with $\kappa$ from the order-0/1 Laguerre-Gauss sums (the paper's Eq. 26), charge-weighted across the window so near-empty edge slices cannot poison the fit. The centering and the full $2\times2$ second-moment matrix (tilt included) are this port's extension, letting offset and mismatched (but transversely Gaussian) beams through. Everything else is untouched: the grid, the FFT diffraction, slippage, banking, the stats file, and the per-particle gather.

On the seeded 6\,GeV lethargy configuration (the regime where the artifact bites hardest), the plain deposit at $M=128$ per slice fakes $\ln P$ by $+0.42$ where the $M=8192$ reference absorbs. The coherent source at the same $M=128$ stays within $0.05$, a demonstrated $64\times$ particle reduction at the model's own bias, which is $1.9\times10^{-2}$ in $|\ln P|$ at large $M$. The checks, each with its own message, are a per-slice excess-kurtosis test and four refusals. The kurtosis test is against its sampling significance ($\sqrt{24/m_\mathrm{ind}}$), charge-weighted so sparse edge slices are exempt. The refusals are for the unaveraged mode, harmonics (even harmonics are invalid in the method itself), two polarizations, and dark starts. A dark start measures a $\sim$175$\times$ startup deficit. Spontaneous, spatially incoherent emission dominates SASE startup and is exactly what the coherent model drops, so seeded runs only. The related SIMPLEX coarse-stepping observation was measured separately: 12 undulator periods per step costs $2.6\times10^{-3}$ in $|\ln P|$ on the same configuration (taper and harmonics not yet tested at coarse steps).
