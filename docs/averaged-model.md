---
title: "The averaged model"
short_title: Averaged model
tags: [explanation]
---

This page explains the averaged model, which advances the particles through an undulator with their motion averaged over each period of the undulator. It gives the composition of a step, the coupling of a particle to the field, the longitudinal equations of motion, and the transverse maps inside an undulator and between undulators. The model was transcribed from Genesis4 and is expressed in the coordinates of [](#sec-chart).

(sec-core)=
## The FEL core

(sec-step)=
### The composition of a step

One integration step of length $\delta z$ inside an undulator consists of the following operations, in this order (`fel_track_und_step`): (i) the transverse map over the first half of the step, (ii) the longitudinal equations of motion, which are integrated with the field obtained once at the start of the step and held constant through it, (iii) the loss of energy to the wakes ([](#sec-wakes)), (iv) the transverse map over the second half of the step, and (v) the deposition of the source and the propagation of the field ([](#sec-field)). The [walk](glossary.md#gl-walk) then applies (vi) the slippage ([](#sec-slippage)). [](#fig-am-step) shows the six operations in their order. Under the [spectral propagator](glossary.md#gl-propagator) the walk also carries out the deposition and the propagation of (v), for all the slices together ([](spectral-field.md#spectral-what-changes)). The reference phase $\varphi_0$ advances once in each step by Eq. [](#eq-phi0rate) of [](#sec-chart), with $k_u^{\mathrm{like}} = k_u$.

:::{figure} figures/step-composition.svg
:label: fig-am-step
:width: 90%
:alt: Two rows of boxes joined by arrows. The upper row, for the beam, holds four boxes in order: the transverse map over the first half of the step, the integration of the phase and the energy over the step, the loss to the wakes, and the transverse map over the second half. The lower row, for the field, holds a dashed box for the field at the start of the step, from which an arrow labeled E rises to the second box of the beam, and two boxes for the source and the propagation and for the slippage, the first of which receives an arrow labeled S from the last box of the beam.
The operations of one integration step inside an undulator, in their order from left to right. The upper row acts on the particles and the lower row on the field. The field $E$ that drives the particles in (ii) is the field at the start of the step, and the source $S$ of (v) is deposited by the particles after the second transverse map. The figure holds no data, and `docs/figures/averaged_model_figures.py` draws it.
:::

[Slice](glossary.md#gl-slice) $i$ of the beam is coupled to the plane $1 + \mathrm{mod}(i-1+\texttt{first},\, n_{\mathrm{slice}})$ of the field record, where `first` is the index that the slippage advances ([](#sec-slippage)). Where the planes of the field are coarser than the slices, a slice obtains its field from two neighboring planes with linear weights ([](spectral-field.md#spectral-coarse)).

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

where $\xi = (h/2)\,a_w^2/(1+a_w^2)$. It is evaluated for each member of the [field set](glossary.md#gl-field-set) ([](#sec-field-set)). The set is the list of harmonics that the input file states. The factor vanishes for an even harmonic of a planar undulator and for every harmonic of a helical undulator above the fundamental, so that the beam does not drive such a member of the set. [](#fig-am-coupling) shows the factor as a function of $a_w$.

:::{figure} figures/coupling-factor.svg
:label: fig-am-coupling
:width: 80%
:alt: Four curves of the coupling factor divided by the undulator parameter, against the undulator parameter from zero to three. The curve of the helical fundamental is constant at one. The curve of the planar fundamental starts at one and decreases to 0.73. The curve of the third harmonic of a planar undulator starts at zero and decreases to minus 0.34, and that of the fifth harmonic starts at zero and increases to 0.23.
The coupling factor of Eq. [](#eq-fc) divided by $a_w$, as a function of $a_w$, for the first three odd harmonics of a planar undulator and for the fundamental of a helical undulator. The factor of the planar fundamental is $a_w$ where $a_w$ is small and decreases to $0.73\,a_w$ at $a_w = 3$. The ratios of the third and the fifth harmonic vanish with $a_w$, and their signs are opposite. `docs/figures/averaged_model_figures.py` evaluates the equation and draws the curves.
:::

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

as Eq. [](#eq-phi0rate) of [](#sec-chart) does for the reference phase, and the rounding error of the rate of $\theta$ is then $2^{-53}\,k_u$. Genesis4 forms the difference as it is written, and `run.transport_model = "genesis"` retains that form for the comparisons with Genesis4 ([](#sec-undbmad)).

The pair $(\theta,\gamma)$ is derived from the stored coordinates at the entry of the step by Eqs. [](#eq-kinematics)--[](#eq-theta) of [](#sec-chart), and the stored coordinates are obtained from it at the exit: $\hat P = \sqrt{\gamma^2-1}$, $p_z = (\hat P m_e c - p_0)/p_0$ and $z = -\beta\,(\varphi_0^{\mathrm{new}} - \theta)/k_s$, with the new $\beta$. The transformation between $\theta$ and $z$ is affine, with a displacement that does not depend on the state of the particle, and the Runge-Kutta method is invariant under such a transformation. The transformation from $\gamma$ to $p_z$ and back has a rounding error of about one unit in the last place of $\gamma$ in each step ([](#sec-numerics)).

:::{dropdown} Genesis4 source
`fel_advance` is transcribed from [`BeamSolver::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L13), with its gather of the field, its $r$ and its order of the stages. `fel_runge_kutta` is transcribed from [`BeamSolver::RungeKutta`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L89), with its incremental form unchanged, and `fel_ode` from [`BeamSolver::ODE`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L144). The coupling factor `fel_und_coupling` and the two forms `faw` and `faw2` of Eq. [](#eq-faw) are from [`Undulator::fc`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Undulator.cpp#L141), [`faw`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Undulator.cpp#L178) and [`faw2`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Undulator.cpp#L170). The weights of `fel_grid_weights` are from [`Field::getLLGridpoint`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Field.cpp#L160).

Five things differ. The field is in V/m, and the forms follow from the identity of [](#sec-units), under which $k_s$ cancels from $r$. `faw` and `faw2` have no terms for a transverse gradient of the undulator field, and they include the rotation of a `tilt`. Lucifer has no counterpart of the phase that Genesis4 adds to $\theta$ in the gather. With two polarizations the field that drives a particle is the component of the field along the polarization of the undulator ([](#sec-vector)). `fel_ode` forms the rate of $\theta$ by Eq. [](#eq-thetarate).
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command).

(sec-transverse)=
## Transverse motion

Inside an undulator the averaged model has two transverse maps. The default is the map of Bmad ([](#sec-undbmad)). The map that was transcribed from Genesis4 ([](#sec-natfocus)) is selected for a run by [`run.transport_model = "genesis"`](input-reference.md#param-global-transport-model). The elements between the undulators are tracked by Bmad, which is the default ([](#sec-seam)), or by the model of Genesis4 ([](#sec-interlude)), which [`run.interlude_model = "genesis"`](input-reference.md#param-global-interlude-model) selects. The comparisons with Genesis4 require the transcribed maps.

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

The model serves to measure the effect of the [seam](glossary.md#gl-seam) of Bmad. Bmad integrates the term of the path length through the map of a quadrupole, where this model evaluates it once. The transverse momentum of a particle changes across a quadrupole, so that the two evaluations differ. The difference is a step of the bunching phase at each quadrupole, of order $10^{-3}$ rad, which accumulates along a line and is amplified by the gain ([](validation.md#val-tier2-bmad)). The changelog records the measured step under 2026-12-26.

(sec-undbmad)=
### The transverse map of Bmad

The default transverse map of an averaged segment (`run.transport_model = "bmad"`, `fel_transverse_track_bmad`) is that of `track_a_wiggler`, the `bmad_standard` tracking of a periodic undulator in Bmad. In the vertical plane of a planar element, and in both planes of a helical element, the focusing strength for a particle of momentum $p_0(1+p_z)$ is

$$
  k_1 = -\tfrac12\, g_{\max}^2/(1+p_z)^2, \qquad g_{\max} = K k_u\,m_ec/p_0 ,
$$

where $K$ is given by Eq. [](#eq-awmap) of [](#sec-element). The horizontal plane of a planar element is a drift, unless the element has a `kx` ([](#sec-element)). A plane with focusing is transformed over each half of a step by the matrix of a quadrupole of strength $k_1$ and length $\ell = \delta z/2$. This is the matrix of `quad_mat2_calc` of Bmad, which `fel_transverse_track_bmad` contains as a transcription. The octupole term of `track_a_wiggler` is the kick $\delta p_y = k_3 L\,(1{+}p_z)\, k_u^2\, y^3/3$ with $k_3 L = 2\ell\, k_1 = \delta z\, k_1$, and the same kick in $x$ for a helical element. One kick precedes the matrix of the first half of a step, and one follows the matrix of the second half, so that a step of the walk is the map of `track_a_wiggler` for an element of one step. [](#fig-am-maps) shows the operations of the two maps over a step.

:::{figure} figures/transverse-maps.svg
:label: fig-am-maps
:width: 90%
:alt: Two rows over an axis from s to s plus the step, with a dashed line at the middle of the step. The row labeled bmad holds a narrow bar for an octupole kick at the start, a box for the matrix of a quadrupole over each half of the step, and a second narrow bar for an octupole kick at the end. The row labeled genesis holds a box for a drift with the natural focusing over each half of the step and no kicks.
The operations of the two transverse maps of an averaged segment over one integration step, named by the values of `run.transport_model`. Each map is applied over the two halves of the step, and operations (ii) and (iii) of [](#fig-am-step) are carried out between the halves. The map of Bmad has an octupole kick before the matrix of the first half and after the matrix of the second half, and the map of Genesis4 ([](#sec-natfocus)) has none. The figure holds no data, and `docs/figures/averaged_model_figures.py` draws it.
:::

The longitudinal part of `track_a_wiggler`, which advances $z$, is omitted. The longitudinal equations of motion contain the whole evolution of the phase ([](#sec-eom)), and the phase would otherwise advance twice. The map differs from that of [](#sec-natfocus) in the dependence of the focusing on the energy, which is $1/(1+p_z)^2$ in place of $1/\hat\gamma_z$, and in the octupole kicks, which Genesis4 does not have. The effect of the two differences on a run was measured: the power along a time-dependent line differs by less than one part in $10^4$ ([](validation.md#val-transport-maps)).

:::{dropdown} Genesis4 source
The maps of [](#sec-natfocus) and [](#sec-interlude), `fel_transverse_track` and `fel_apply_focus`, are transcribed from [`TrackBeam::track`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/TrackBeam.cpp#L8), [`applyDrift`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/TrackBeam.cpp#L84), [`applyFQuad`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/TrackBeam.cpp#L91) and [`applyDQuad`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/TrackBeam.cpp#L105). The longitudinal step of the [interlude](glossary.md#gl-interlude), `fel_track_interlude_genesis`, is the drift case of [`BeamSolver::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L13), with its order of division unchanged. These maps are applied only under `run.transport_model = "genesis"` and `run.interlude_model = "genesis"`. The map of [](#sec-undbmad) is that of Bmad. Its strengths are the local variables of `track_a_wiggler.f90` and not the stored attributes `k1x` and `k1y`, whose sign for a helical element is the opposite.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command).
