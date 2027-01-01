---
title: "Coordinates, the window and the step"
short_title: Window and step
tags: [explanation]
---

This page explains the coordinates in which Lucifer stores the particles, the [window](glossary.md#gl-window) of the slices that a run follows, and the [FEL segment](glossary.md#gl-fel-segment) of a Bmad lattice. The coordinates are the phase-space coordinates of Bmad. The wavelength, the spacing of the slices, the length of the window and the integration step of a segment are derived from the beam, the undulator and the gain where the input file and the lattice do not state them. [](#fig-ws-window) shows the window and one of its slices.

:::{figure} figures/window.svg
:label: fig-ws-window
:alt: A row of sixteen slice boxes in window order, the bunch over the low-index slices, the slippage headroom at the head, a slab of four slices, and one slice enlarged to show its wavelengths, its beamlets and its transverse grid.
The window, in window order. [Slice](glossary.md#gl-slice) 1 is the tail and the slice of highest index is the head, which arrives first. The bunch occupies the slices of low index, and the headroom for the slippage is ahead of it. The light slips toward the head and leaves the window there. One slice, enlarged, is `n_wavelength` wavelengths long and contains its [macroparticles](glossary.md#gl-macroparticle) in [beamlets](glossary.md#gl-beamlet) and one transverse grid of the field. The counts drawn are for the picture. The figure is that of [](glossary.md), and `docs/figures/window_figure.py` draws it.
:::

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

[](#fig-ws-phase) shows the two parts of the phase before and after one integration step.

:::{figure} figures/chart-phase.svg
:label: fig-ws-phase
:width: 90%
:alt: Two rows, each a sinusoidal wave along the coordinate z with a dashed line at z equal to zero and one particle on the wave. An arrow from the crest behind the dashed line to that line is labeled as the reference phase, and an arrow from the dashed line to the particle is labeled as the wavenumber times z over beta. In the second row, after one step, the first arrow is longer and the particle has moved to a smaller z.
The phase of a particle as the sum of Eq. [](#eq-theta). The wave is the ponderomotive wave along $z$, and its phase at $z = 0$ is the reference phase $\varphi_0$ of the beam. The lag $k_s z_j/\beta_j$ of particle $j$ is contained in its coordinate $z_j$, which is not reduced to an interval of one wavelength. Over an integration step, in the lower row, $\varphi_0$ advances by one number for the whole beam, and each particle changes its own $z$: the open circle is the $z$ of the particle before the step. The lengths drawn are for the picture, and `docs/figures/window_step_figures.py` draws it.
:::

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

Where the input file states no wavelength, $\lambda_s$ is the resonant wavelength of the first FEL element of the lattice,

$$
  \lambda_s = \frac{\lambda_u}{2\gamma^2}\,\bigl(1 + a_w^2\bigr),
$$ (eq-ws-resonance)

for a helical and a planar undulator alike, where $a_w$ is the rms undulator parameter of Eq. [](#eq-awmap). The Lorentz factor $\gamma$ is that of the beam. A beam that the input file describes has the energy of the lattice, $\gamma = \gamma_0$. For a bunch that is read from a file, $\gamma$ is the mean over the stretch of the bunch from which the peak current is taken, as described below. In a line of several resonances, such as a taper, the wavelength is that of the first element.

The resonance is sufficient for a run that starts from noise. A field whose planes are $n$ wavelengths apart represents the relative wavelengths within $1/(2n)$ of $\lambda_s$. At the derived spacing, a quarter of the cooperation length $\lambda_s/(4\pi\rho)$ or $n = 1/(16\pi\rho)$, that interval is $\pm 8\pi\rho$, or $25\rho$ on either side, whereas the gain has a relative width of about $\rho$. The wavelengths of the largest gain are therefore represented whether $\lambda_s$ is one of them or not, and the energy at the exit does not depend on the choice within the error of the measurement ([](validation.md#val-derived-wavelength)).

A steady state contains the wavelength $\lambda_s$ alone, and its gain is that of this wavelength. The gain is largest at a wavelength longer than that of Eq. [](#eq-ws-resonance). An electron whose velocity is inclined to the axis by an angle $\theta$ is resonant at a wavelength in which $1 + a_w^2$ is replaced by $1 + a_w^2 + \gamma^2\theta^2$, so that the angles of a beam with a finite emittance lengthen the mean resonance, and the diffraction of the radiation displaces the gain in the same direction. The displacement is of the order of $\rho$, and the power at the resonance is several times lower than at the best wavelength ([](validation.md#val-derived-wavelength)). A steady state that is to have the largest gain must therefore state its wavelength.

Where the input file states no spacing, the spacing of a time-dependent run is derived from the gain and from the length of the bunch. The cooperation length $\ell_c = \lambda_s/(4\pi\rho)$ is the distance by which the radiation advances relative to the beam in one gain length, and it is the length over which the slices of the beam are correlated. The derived spacing is the largest whole number of wavelengths that exceeds neither a quarter of the cooperation length nor a quarter of the length of the bunch, which is defined below, and is at least one wavelength, so that a cooperation length contains four slices or more. The factor of a quarter was chosen by measurement ([](validation.md#val-derived-spacing)). The Pierce parameter $\rho$ is evaluated from the beam and from the first FEL element, by the expression that also determines the edge of the [source filter](glossary.md#gl-source-filter) ([](#sec-source-filter)). It is evaluated before the beam is divided into slices, because the division requires the spacing. In a steady state no spacing is derived, and the spacing is one wavelength: the one slice is periodic and represents the current of the beam over its own length, so that its length is not a resolution. A dump of slices is divided already, and the input file must state the spacing with which it was written. The wavelength of such a run is that of the field file of the dump where the input file states none. With `--verbose` the program prints the derived spacing with the cooperation length, $\rho$ and the beam from which they were evaluated.

For a beam that the input file describes, the peak current and the rms size follow from the description. A bunch that is read from the file `beam.position_file` is read before the spacing is derived, and the two quantities are evaluated from its particles. The peak current $I$ is the mean current over the stretch of the bunch that contains the most charge. The length of the stretch is the shortest that contains 1000 particles, or the cooperation length where that is shorter, as for the sampling window of the electrons mode ([](#eq-el-window)). A count of 1000 particles has a standard deviation of 3%, and the greatest of many such counts exceeds the current of the distribution by a few of these. Since $\rho$ varies as $I^{1/3}$, the excess in $\rho$ is smaller by a factor of three. The rms size is that of a beam with the two normalized emittances of the stretch in the Twiss parameters of the lattice. Where `beam.bunch_charge` replaces the charge of the file, $I$ is scaled with it. The keys that describe the length, the emittances and the energy spread of a bunch have no effect on these quantities.

The length of the bunch in this rule is $\sigma_I = Qc/(\sqrt{2\pi}\,I)$ for the charge $Q$ and the peak current $I$, which is the rms length of the Gaussian bunch of that charge and peak current. For a Gaussian bunch that the input file describes it is equal to `beam.sig_z`, for a flat bunch of length $L$ it is $L/\sqrt{2\pi} = 0.40\,L$, and for a bunch from a file it is evaluated from the particles, so that a description and a file of the same bunch give the same spacing within the error of the peak current. In a bunch shorter than a cooperation length the current varies within that length, and a spacing that is determined by $\ell_c$ alone does not resolve it. The energy at the exit of such a bunch is then too large where it is seeded, by a factor of two for a bunch of a fifth of a cooperation length and by more for a shorter one. The bound reduces the excess to a few tens of percent for these bunches and to several percent for a bunch of about a cooperation length, by measurement on Gaussian and on flat bunches ([](validation.md#val-short-bunch)). A study of the energy of a short seeded bunch to a greater accuracy requires a smaller spacing, which must be stated. The bound determines the spacing where $\sigma_I$ is less than $\ell_c$. Where `beam.current` is stated, every slice of the window has that current, and the cooperation length alone determines the spacing. The number of slices, and with it the run time, increases in inverse proportion to the spacing, and a spacing that is less than the slippage of one integration step shortens the step as well ([](#sec-element)).

The number `n_wavelength` is an integer, because the slippage moves the field by whole slices, as is shown in [](#sec-slippage). The dump of a beam does not record it, and a run that begins from a dump takes it from the input file. The planes of a field file state their spacing as a length, and a field that is not zero is refused where that length differs from the spacing of the planes of the run.

Where the input file states neither a length nor a number of slices, the window of a bunch that the input file describes contains every particle of the bunch and, beyond the head of the bunch, the slippage of the whole line. The slippage is the sum that the schedule of the [walk](glossary.md#gl-walk) applies (`fel_setup_slippage`), in wavelengths: $L\,(1+a_w^2)/(2\gamma_0^2\lambda_s)$ for each undulator of length $L$, which is one wavelength for each period at resonance, $\lfloor L_z/(2\gamma_0^2\lambda_s)\rfloor + 1$ for each run of interludes of total length $L_z$, 1 for the end of the lattice, and $\lfloor\delta/\lambda_s\rfloor$ for a chicane of delay $\delta$ ([](#sec-slippage), [](#sec-phasing)). The headroom is this sum $S$ in whole slices, the nearest integer to $S/\texttt{n\_wavelength}$. The field is moved by one slice whenever 0.8 of a slice of slippage has accumulated ([](#sec-slippage)), so that this number of slices is never less than the number of moves that $S$ produces. The periods of the undulators alone do not make up the sum: the interludes, the end of the lattice and the chicanes add to it, and a window that holds one wavelength for each period loses radiation at its head ([](validation.md#val-derived-window)). The [stats file](glossary.md#gl-statistics-file) records the sum by term and the part of it that the window holds, and the header of the run states their ratio ([](input-reference.md#param-slicing)).

The radiation slips toward higher slice index. The headroom is therefore at the end of high index, and the bunch occupies the slices of low index of a derived window. The length that the bunch itself requires depends on its form. A Gaussian bunch has no last particle, and its length is taken as that beyond which a slice would contain less than one electron. For a bunch of charge $Q$ and rms length $\sigma_z$ the number of electrons in the slice at the center is $n_0 = Q\,\Delta/(\sqrt{2\pi}\,\sigma_z\,e)$, and the length is $2\sigma_z\sqrt{2\ln n_0}$, which increases with the charge, as a fixed number of standard deviations does not. A bunch with $n_0 \le 1$ receives a length of $8\sigma_z$. A flat bunch has the length of its grid, and it occupies the smallest number of slices that contain this length. A bunch that is loaded from a file extends over its own particles, and no slippage is added to its window: such a window is part of the data of the run or of the program that wrote the file, and a comparison that begins from the file begins in that window. A window whose length the input file states has the headroom that its length gives it. The bunch is centered in it, and the program prints a warning where the window is shorter than the bunch.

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

Where the lattice states no step for an element, the step is derived from the gain, as the [slice spacing](glossary.md#gl-slice-spacing) is ([](#sec-window)). The one-dimensional gain length is $L_{1D} = \lambda_u/(4\pi\sqrt{3}\rho)$. The largest step that the derivation admits is $n\lambda_u$, where $n = \max(1, \lfloor L_{1D}/(20\lambda_u)\rfloor)$ is the largest whole number of periods that does not exceed a twentieth of the gain length. The element is integrated in $\lceil L/(n\lambda_u)\rceil$ equal steps, the fewest that are no longer than $n\lambda_u$. The step is therefore a whole number of periods where $n\lambda_u$ divides the element, and is shorter than $n\lambda_u$ otherwise. The fraction of a twentieth was chosen by measurement ([](validation.md#val-derived-step)). The step that the derivation replaces is the step that Bmad assigns to an undulator whose lattice states none, $\lambda_u/20$. That step resolves the oscillation of the electron within a period, which the averaged model does not contain. Bmad keeps no record that a step was not stated, and the program therefore treats a step that is equal to $\lambda_u/20$ as not stated. An element whose lattice states that value receives the derived step, and any other stated step is kept. The step is derived from the $\rho$ from which the spacing is derived, for a described beam as for a bunch that is read from a file. A dump of slices is read after the lattice is set up, and the step is then derived from the $\rho$ of the slices of the dump. In a run that continues another from a dump, the step is therefore that of the beam at the dump, and may differ from the step of the first run where the current or the size of the beam has changed. Where $\rho$ cannot be evaluated, as for a beam without emittance, no step is derived, the element keeps the step of Bmad, and the program prints a warning.

In a run of more than one slice the step is bounded by the spacing of the field as well. The walk couples a plane of the field to the slices beneath it for one step, and then moves the field by the slippage of that step, $\delta z\,(1 + a_w^2)/(2\gamma_0^2\lambda_s)$ wavelengths. Where that slippage is $r$ planes, a plane meets the beam of one plane in $r$ and passes over the others. The window then consists of $r$ sets of planes that exchange no light ([](#fig-ws-slip)). Each set is a run at $r$ times the spacing, but each of its slices contains the electrons of one spacing and not of $r$, so that its shot noise is $r$ times too large, and with it the power of a start from noise. A load without noise is not affected. A derived step is therefore also at most the step whose slippage is `run.step_slip_max` slices of the beam: $n$ is reduced to the largest whole number of periods within this bound, and is at least one. A derived step exceeds the bound only where the slippage of a single period does. A step that the lattice states is kept, and the run is refused where the slippage of that step exceeds [`run.step_slip_max`](input-reference.md#param-global-step-slip-max) planes of the field and the beam has noise. A plane is a slice under the slice propagator. Under the spectral propagator a plane may extend over several slices ([](spectral-field.md#spectral-coarse)), so that the bound on a derived step is then the stricter of the two. The default of the key is 1.05, which admits an undulator that is detuned by five percent. The factor $r$ was measured from noise and with a seed field ([](validation.md#val-step-slip)).

:::{figure} figures/step-slip.svg
:label: fig-ws-slip
:width: 85%
:alt: Two panels of rows of numbered boxes over ten slices. Each row is one step, and each box is a plane of the field with its number, colored by whether the number is odd or even. In the upper panel the planes move one slice to the right in each step, and the boxes over the marked slice alternate in color. In the lower panel they move two slices in each step, and the boxes over the marked slice have one color.
The planes of the field over the slices of the beam in four successive steps, for a slippage of $r = 1$ plane and of $r = 2$ planes in a step. Each box is a plane with its number, and the two colors distinguish the planes of odd and of even number. The slice that is outlined meets every plane in turn for $r = 1$. For $r = 2$ it meets the planes of one color alone, so that the window is two sets of planes that exchange no light. The empty boxes are the planes that enter at the tail. The counts drawn are for the picture, and `docs/figures/window_step_figures.py` draws it.
:::

The model of a segment is its attribute `fel_method`, which is `averaged` or `unaveraged`, so that segments of both models may stand in one line. The value `averaged` selects the averaged model with the transverse maps of the `bmad_standard` tracking of Bmad ([](#sec-undbmad)), and `unaveraged` selects the model of [](#sec-unaveraged). The attribute belongs to Bmad, as `space_charge_method` does, and [](input-reference.md#lattice-attributes) describes how it is set and how Bmad treats it. The attribute `tracking_method` of the element is independent of `fel_method`. It names the method by which Bmad tracks one particle through the element, and an FEL segment leaves it at `bmad_standard`. Three choices are made for a run and not for an element, because a comparison holds each of them fixed over the line. They are the transverse maps that were transcribed from Genesis4 ([`run.transport_model`](input-reference.md#param-global-transport-model)), the number of steps of the unaveraged model in a period ([`run.unaveraged_steps_per_period`](input-reference.md#param-global-unaveraged-steps-per-period)) and the length of the [ramps](glossary.md#gl-ramp-end) at the ends of an unaveraged segment ([`run.unaveraged_ramp_periods`](input-reference.md#param-global-unaveraged-ramp-periods)). The ramps and their two effects on a segment are the subject of [](#sec-unaveraged).

The attribute `tilt` of a planar element specifies its polarization ([](#sec-vector)). The plane of the oscillation, the focusing, the transverse dependence of the coupling and the field of the unaveraged model are all rotated by the tilt, and the radiation acquires a second component.

The attributes of every segment are examined once, at setup, after the lattice has been parsed (`fel_assert_wiggler_sane`, `setup_fel_elements`). The run is refused for a segment with no `b_max`, with a `field_calc` that is neither the planar nor the helical model, with a `kx` on a helical element, with an `x_pitch` or a `y_pitch` that is not zero, or with a field that is referred to the lord of a `super_slave`. A segment that states neither `l_period` nor `n_period` is refused earlier, by the lattice check of Bmad (`lat_sanity_check`), so that the test of the period in `fel_assert_wiggler_sane` is not reached from a lattice file. A `tilt` on a helical element is refused, because the rotation of a field of circular symmetry changes nothing and the attribute is then probably a mistake. A `tilt` together with the maps that were transcribed from Genesis4 is refused, because Genesis4 has no tilt. A `ds_step` that is equal to `bmad.default_ds_step` is refused as well. Bmad assigns that value to an element for which it has no other step. An undulator with a period receives $\lambda_u/20$ in its place, so that this refusal applies only to a lattice that states that value. A lattice in which no wiggler and no undulator carries `fel_method` has no segment, and the run is refused with a message that names the attribute and its two values, unless `run.reference_run` states that Bmad is to track every element.

Three further attributes of the element are read, and each acts as it does in the tracking of Bmad ([](validation.md#val-element-offsets)). The first is the pair of offsets `x_offset` and `y_offset`, as the totals that include the offsets of a girder. They are the `ax` and `ay` of Genesis4: the transverse dependence of the coupling in Eq. [](#eq-faw) of [](#sec-coupling) is taken about them, both transverse maps focus about them, and the field of the unaveraged model is evaluated about them.

The second is the `kx` of a planar element, which is the transverse wavenumber of the planar model of the Bmad manual, $B_y \propto \cos(k_x x)\cosh(k_y y)$ with $k_y^2 = k_x^2 + k_u^2$. With it the pair of Eq. [](#eq-faw) of [](#sec-coupling) becomes $-k_x^2$ and $k_x^2 + k_u^2$. The averaged maps take the strengths of `track_a_wiggler`, $k_{1x} = +\tfrac12 g_{\max}^2 (k_x/k_u)^2$ and $k_{1y} = -\tfrac12 g_{\max}^2 (k_u^2 + k_x^2)/k_u^2$, and the unaveraged model integrates the vector potential $a_x = a_0 g \cos(k_u s)\cos(k_x x)\cosh(k_y y)$, $a_y = a_0 g \cos(k_u s)(k_x/k_y)\sin(k_x x)\sinh(k_y y)$, whose curl is that field. A helical element has no such wavenumber, and a `kx` on one is refused.

The third is the pair of kicks `hkick` and `vkick`, which are the changes of $p_x/p_0$ and $p_y/p_0$ over the element. The averaged model applies half of each at the entrance face and half at the exit face, as `offset_particle` does for `track_a_wiggler`. The unaveraged model integrates them as a uniform field over the element, $b_y = p_0 h_{\rm kick}/(m c L)$ and $b_x = -p_0 v_{\rm kick}/(m c L)$, which is how the integrators of Bmad apply a kick.

The Metal [backend](glossary.md#gl-device) applies all three attributes. A transverse gradient of the undulator field, the `gradx` and `grady` of Genesis4, corresponds to no attribute of Bmad and is not modeled. The header of a run has a part `segments`, with a row for each element that has any of the three attributes. Outside the walk the element is an ordinary periodic undulator of Bmad. Its `tracking_method` is `bmad_standard`, so that its reference time and its transfer matrix are those of `track_a_wiggler`.

:::{dropdown} Genesis4 source
The division of the focusing between the planes is that of [`LatticeParser.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/LatticeParser.cpp#L329-L335): $k_x = k_y = 0.5$ for a helical undulator, 0 and 1 for a planar one, each multiplied by $k_u^2$ where the lattice is unrolled. The rule of one step of `ds_step` inside an undulator is that of [`Lattice::unrollLattice`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L340). In Lucifer the bookkeeper of Bmad applies the rule to the `ds_step` of the element, and no lattice is unrolled.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-the-programs-own-identities) and [](validation.md#val-element-offsets), and the measurements of the derived step and of its bound in [](validation.md#val-derived-step) and [](validation.md#val-step-slip).
