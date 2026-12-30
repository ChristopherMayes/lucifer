---
title: "Wakes and space charge"
short_title: Wakes and space charge
tags: [explanation]
---

This page explains the collective effects, which are the forces that the charge of the beam exerts on its own particles through the wall of the vacuum chamber, through the elements of the lattice and through its own field. They act in the averaged model alone.

(sec-collective)=
## Collective effects

Three collective effects act on the beam of an averaged run: the wakes of the vacuum chamber, the space charge, and the short-range wakes of Bmad elements. None of them is applied within an unaveraged segment, and a run that combines an unaveraged segment with a wake or with space charge is refused ([](input-reference.md#element-wakes)). On the [device](glossary.md#gl-device) the wake of the chamber is applied, and space charge and the wake of a Bmad element are refused.

(sec-wakes)=
### The wakes of the vacuum chamber

The wakes of the chamber act as a rate of energy loss that is uniform within a [slice](glossary.md#gl-slice). The rate is formed from three wake functions of a single particle, which are tabulated over the [window](glossary.md#gl-window) at the resolution of one wavelength, $w(s_i)$ with $s_i = (i-1)\lambda_s$, in eV per meter and per electron. A negative value is a loss. [](#fig-ce-sum) shows the intervals of one wavelength and one term of the sum that forms the rate.

:::{figure} figures/wake-sum.svg
:label: fig-ce-sum
:width: 95%
:alt: A row of boxes, each an interval of one wavelength, grouped by threes into four slices from slice i to slice i plus 3, with two dashed boxes beyond the head that hold zero. The second interval of slice i is labeled j, and an interval of slice i plus 2 is labeled j plus k. A curved arrow leads from the second to the first with the label of the number of electrons times the wake, and the distance between them is marked as k wavelengths.
One term of the sum of Eq. [](#eq-eloss), which forms the rate of energy loss of slice $i$. Each slice is divided into `n_wavelength` intervals of one wavelength. The $N_{i,j+k}$ electrons of the interval that is $k$ intervals ahead of interval $j$ of the slice act on that interval through the wake function at the distance $s_k = k\lambda_s$. The sum over $k$ is averaged over the intervals $j$ of the slice, and the intervals beyond the head of the window hold no charge. The numbers of slices and of intervals drawn are for the picture, and `docs/figures/collective_effects_figures.py` draws it.
:::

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

The integral over $k$ extends to $k_{\max} = 100/s_0$ in 1000 trapezoidal intervals, where $s_0 = (2a^2/(Z_0\sigma_0))^{1/3}$, and the integral of the flat chamber extends to $X = 15$ with 20000 points. [](#fig-ce-resistive) shows the wake function of the two chambers.

:::{figure} figures/resistive-wake.svg
:label: fig-ce-resistive
:width: 80%
:alt: Four curves of the wake function against the distance behind the source, from zero to eight in units of s zero. The two curves of the round chamber start at minus one, and the two of the flat chamber start at minus 0.62. Each curve rises through zero near one unit and then oscillates about zero. The two curves without a relaxation time are damped within about four units, and the two with a relaxation time oscillate with a larger amplitude and a longer period.
The resistive-wall wake function of Eq. [](#eq-bszk) as a function of the distance $s$ behind the source, for a round and for a flat chamber. The distance is in units of $s_0$ and the wake in units of $e Z_0 c/\pi a^2$, in which the function depends on the chamber through the ratio $c\tau/s_0$ alone. At $s = 0$ the wake of the round chamber is $-1$ and that of the flat chamber is $-0.62$. The relaxation time increases the amplitude and the period of the oscillation that follows. `docs/figures/collective_effects_figures.py` evaluates the integrals on the grids that the text states and draws the curves.
:::

The geometric wake of the undulator gap is $w(s) = -\frac{Z_0 c\, e}{\pi^2 a\, L_{\mathrm{gap}}}\,2\sqrt{g/2}\,\sqrt{s}$, multiplied by 0.956 for a flat chamber, and it is convolved with the derivative of the current. The wake of the surface roughness is $w(s) = \frac{r_r}{\pi}\frac{4}{a^2} \frac{e}{4\pi\varepsilon_0}\,\mathrm{Re}\!\int e^{-iq\tau} K(q)\,dq$, where the integral is taken along a contour of four segments in the complex plane of $q$, $r_r = \pi^3 h^2 a/L_r^3$ and $\tau = 2\pi s/L_r$. The value of each wake function at $s = 0$ has half weight, in accordance with the fundamental theorem of beam loading. The key [`wake.write_kernels`](input-reference.md#param-write-wake-kernels) writes the three wake functions to a file, from which a table for the wake of a Bmad element can be prepared.

The convolution with the current and the application of the loss are `fel_wake_update` and `fel_wake_apply`. The currents of the slices are interpolated to the resolution of one wavelength, with zeros beyond the head of the window, and are converted to electrons in each interval. For each slice the wake is summed over the charge ahead of it, and the sum is averaged over the `n_wavelength` intervals of the slice ([](#fig-ce-sum)). The zeros beyond the head correspond to a density that is trapezoidal within the first slice. The resulting deficit of half a slice at the head is the bound of the comparison with the wake of a Bmad element ([](validation.md#val-bmad-element-wakes-across)). The rate of energy loss of slice $i$ is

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

Each particle of slice $i$ loses $\Delta\gamma = \mathcal{E}_i\,\delta z/(m_e c^2)$ in a step. The loss is applied in every element, because the chamber continues between the undulators, and the $z$ of the particle is multiplied by $\beta_{\mathrm{new}}/\beta_{\mathrm{old}}$, so that $\theta$ is not changed by the loss. The convolution is evaluated once for as long as the currents cannot change, and again after each pass of the [slice migration](glossary.md#gl-migration).

With `run.device = "metal"` the kernel of the push applies the same loss within an undulator. At the entry of each FEL element the host evaluates the decrement $\Delta\gamma$ of every slice in double precision and copies the values to the device (`fel_device_set_wake`). The kernel adds the value of its slice to the energy offset of each particle after the stages of its Runge-Kutta integration, in the pass that it executes without the wake, and no quantity is copied back to the host for the purpose. The device holds the phase of a particle as a fixed-point variable of its own, so that the addition is the whole of the kick and the phase is not changed, where the CPU rescales $z$. Between the undulators the beam of a device run resides on the host, and the host applies the loss there. The slice migration of a device run is performed on the host at the last step of an element, where the loss rates are evaluated again as on the CPU, and the values that are copied at the entry of the next element are the new ones. With `wake.on` false the kernel does not read the values. The wake of a Bmad element on an FEL element remains refused with the device ([](#sec-seamwake)), because its kick is applied once at the middle of the element on the host.

The decrement is added to a single-precision number, and the accuracy of the addition is determined by the size of the decrement in units of the spacing of that number. The energy offset of a particle is of the order of the energy spread $\sigma_\gamma$ of the beam, and the spacing of a single-precision number of magnitude one is $2^{-23}$. A decrement of $n$ spacings is therefore rounded by at most $1/(2n)$ of itself, in either direction. The rounding errors of the steps and of the particles have both signs, and their sum in the energy removed from the beam is smaller in proportion than the error of one addition. With the device in the role of the single-precision [twin](glossary.md#gl-twin), the comparison of `run.fp32_check` includes the wake, because the device executes the whole step. The twin on the CPU does not apply the decrement, and a run that combines it with a wake is refused. The levels of the checks are recorded in [](validation.md#val-device-wake), and the changelog records the sizes of the decrement for two configurations under 2026-11-13 and 2026-12-25.

(sec-spacecharge)=
### Space charge

The space-charge field on a particle is the sum of a short-range field, which is resolved within a wavelength, and of a long-range field between the slices.

The short-range field (`fel_shortrange_ez`) is solved for each slice separately. The particles are assigned to radial cells about the charge-weighted centroid of the slice. The radius of the grid is `space_charge.rmax`, or 1.5 times the largest distance of a particle from the centroid where that distance exceeds `space_charge.rmax`. A slice whose charge is at one transverse point has no extent. Where `space_charge.rmax` is not positive either, the run is refused. The volumes of the cells are proportional to the square of the width of a cell, so that the field of such a slice has no limit, and the force is physical, because particles at one transverse point and at different phases act on each other. A slice without charge has no field. For the azimuthal modes $m = -n_\phi, \ldots, n_\phi$ and the longitudinal harmonics $l = 1, \ldots, n_z$, the tridiagonal radial system of the potential of the harmonic is solved. The volumes of the cells are $V_1 = \pi\,dr^2$ and $V_i = \pi\, dr^2(2i-1)$, the off-diagonal elements are $2\pi(i-1)$, the logarithmic terms of the rings are $-2\pi m^2\ln\frac{i}{i-1}$, and the outer boundary contributes $-2\pi N$. The source of particle $j$, with its weight, is

$$
  \frac{Z_0}{m_ec^2}\,\frac{c\, w_j}{\Delta s}\,\frac{1}{k_s}\;
  e^{-im\phi_j}\, e^{-il\theta_j},
$$ (eq-scsource)

and the scale of the operator is $-\gamma_z^2/k_s^2$, where $\gamma_z^2 = \gamma_0^2/(1+a_w^2)$ inside an undulator and $\gamma_z^2 = \gamma_0^2$ in a drift. Each particle receives $e_z \mathrel{+}= 2\,\mathrm{Re}\bigl[e^{im\phi}e^{il\theta} u_m^l(r)\bigr]$, in units of $m_ec^2$ per meter, which enters Eq. [](#eq-dgamma) of [](#sec-eom).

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

The transverse scale of slice $j$ is the product $A = \sigma_{x,j}\sigma_{y,j}$, which is an effective area and *not* a sum of variances ([](validation.md#val-wakes-and-space-charge)). The bracket of Eq. [](#eq-longrange) divided by the area, $(1 - |d|/\sqrt{d^2+A})/A$, is evaluated as $1/[\sqrt{d^2+A}\,(\sqrt{d^2+A}+|d|)]$, which contains no difference of nearly equal numbers. For a slice whose charge is at one transverse point, which the migration can produce, $A = 0$ and the expression has the value $1/(2d^2)$. The field of that slice is then that of a point charge, $q/(4\pi\varepsilon_0 d^2)$. The term of a particle $j$ of slice $i$ in the equations of motion is $e_z^{\mathrm{short}}(j) - E_i/(m_ec^2)$. [](#fig-ce-longrange) shows the field of Eq. [](#eq-longrange) along a bunch.

:::{figure} figures/longrange-field.svg
:label: fig-ce-longrange
:width: 80%
:alt: Three antisymmetric curves of the long-range field against the position along the bunch, from minus five to five rms lengths. Each curve is negative behind the center of the bunch, zero at the center and positive ahead of it, with its extremes between 1.1 and 1.3 rms lengths from the center. The extremes are 0.45 for the ratio 1, 0.33 for the ratio 3 and 0.17 for the ratio 10.
The long-range field of Eq. [](#eq-longrange) along a bunch whose current is Gaussian, with the peak $I_0$ and the rms length $\sigma_s$, and whose slices have one area $A$. The position $s$ of a slice increases toward the head, and the field is in units of $I_0/(2\pi c\,\varepsilon_0\gamma_z\sqrt{A})$. The field vanishes at the center of the bunch and has opposite signs in its two halves, with its extremes between 1.1 and 1.3 rms lengths from the center. In these units the field decreases as the ratio of the length $\gamma_z\sigma_s$ to the transverse size $\sqrt{A}$ increases. `docs/figures/collective_effects_figures.py` evaluates the sum over 801 slices and draws the curves.
:::

The `space_charge_method` of each element determines whether space charge acts in it, and the switch `csr_and_space_charge_on` of Bmad enables it for the lattice as a whole, as in every Bmad program ([](input-reference.md#input-space-charge)). An FEL element with the method `slice` receives the two fields above. The slices are then the bins, and the `n_bin` of the `space_charge_com` of Bmad is not used. An [interlude](glossary.md#gl-interlude) with the method `slice` receives them under the interlude model of Genesis4, within the transcribed step. An interlude in the [seam](glossary.md#gl-seam) of Bmad receives neither. The seam tracks the bunch of one slice at a time through `track1_bunch`, whose calculations of space charge and of coherent synchrotron radiation require the centroid orbit of the whole beam, which the [walk](glossary.md#gl-walk) does not hold. An interlude that states a `space_charge_method` or a `csr_method` while the switch is on is therefore refused at setup. The collective effects in the seam are the wake of the chamber and the wakes of the elements.

The transcribed solver is the one model of space charge ([`space_charge.model`](input-reference.md#param-space-charge-model)). It contains the longitudinal harmonics $l \ge 1$ of the microbunching and the factor $\gamma_z^2$ in the scale of the operator, neither of which has a counterpart in the slice model of Bmad. The slice model of Bmad has in addition a transverse force, which defocuses the beam and is proportional to $1/\gamma^3$, and the transcribed solver applies no transverse force. Because of this dependence on the energy, the force is significant in an injector and not in an undulator line.

(sec-seamwake)=
### The wakes of Bmad elements across the window

An element that has a short-range wake of Bmad (`sr_wake`), either as pseudomodes or as a table `z_long`, acts across the whole window. For such an element alone the slices are concatenated into one bunch in the coordinate of Eq. [](#eq-zglobal) of [](#sec-window), and the wake routines of Bmad are applied to that bunch without change. In an interlude of the seam the wake is applied by `track1_bunch`, once in each passage and at the step `ds_wake`. In an interlude under the model of Genesis4 it is applied as one kick of `track1_sr_wake` after the transcribed step. In an FEL undulator it is applied as one kick of `track1_sr_wake` to the whole window, at the step nearest the middle of the element, and $z$ is rescaled so that $\theta$ is not changed, as in [](#sec-wakes).

The conventions of Bmad are the following. The index `ix_z(1)` is the head of the bunch, at the largest $z$. The wake of a pseudomode is $W(\delta z) = A\,e^{\Gamma\delta z} \sin(2\pi\phi + k\,\delta z)$, and a particle receives $W(0)/2$ from itself. A table `z_long` is positive for a deceleration, and its causal side is $\delta z<0$. The wake functions of [](#sec-wakes) are stored as a loss with its sign, so that their sign is the opposite of that of a table. The wake of an element that is superimposed or divided belongs to its lord and is found through `pointer_to_wake_ele`. The run is refused where `sr%z_max` or the extent of the table does not cover the window, and for a long-range wake ([](input-reference.md#element-wakes)). A drift of Bmad accepts no wake, and a pipe is used in its place. The parser of Bmad reports a wake on an element that cannot have one and returns, and the run is refused for a lattice in which the parser reports an error.

:::{dropdown} Genesis4 source
The wake functions of [](#sec-wakes) are transcribed from [`Wake::singleWakeResistive`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L293) (`fel_resistive_wall_wake`, with its grids of integration unchanged), [`singleWakeGeometric`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L231), and [`singleWakeRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L176) with [`KernelRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L140) and [`TrapIntegrateRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L157). `fel_wake_update` is [`Collective::update`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Collective.cpp#L133), with its convolution and its half weight at $s = 0$, and `fel_wake_apply` is [`Collective::apply`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Collective.cpp#L109). In [](#sec-spacecharge), `fel_shortrange_ez` is from [`EFieldSolver::shortRange`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L197), [`analyseBeam`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L122), [`constructLaplaceOperator`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L176) and [`tridiag`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L260), and `fel_longrange_esc` from [`longRange`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L56). The entry into the equations of motion is that of [`BeamSolver::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L50-L61), `ez = getEField + eloss`.

Five things differ. The currents of the slices and the centroid are weighted by the charge. The kernel of the long-range field is evaluated in the form without a difference, and a slice of zero area has the limit of the kernel, where Genesis4 sets the area to 1. The short-range solve is refused for a slice without extent where no radius is stated. The radius of the short-range grid is enlarged for one slice at a time, where Genesis4 retains the enlarged radius. The constants are those of Bmad. [](#sec-seamwake) uses the `wake_mod.f90` of Bmad unchanged, and the concatenation has no Genesis4 original.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-wakes-and-space-charge) and [](validation.md#val-bmad-element-wakes-across).
