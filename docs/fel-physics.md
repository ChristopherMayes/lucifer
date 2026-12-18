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

## Coordinates and conventions

The coordinates of a particle, the time [window](glossary.md#gl-window) and the units are described in [](#sec-coords), on the page [](window-and-step.md).

## The FEL element

The [FEL segment](glossary.md#gl-fel-segment) of a Bmad lattice and its integration step are described in [](#sec-element), on the page [](window-and-step.md).

## The FEL core

The integration step of the averaged model, the coupling factor and the longitudinal equations of motion are described in [](#sec-core), on the page [](averaged-model.md).

## Transverse motion

The transverse maps inside an undulator and between undulators are described in [](#sec-transverse), on the page [](averaged-model.md).

## The field solver

The advance of a plane of the field by diffraction and its source are described in [](#sec-field), on the page [](radiation-field.md).

(sec-convergence)=
## Convergence of an unseeded run

An unseeded run begins with a field of zero, and the [shot noise](glossary.md#gl-shot-noise) of the beam starts the radiation. The power that such a run reports depends on two numerical parameters that have no physical counterpart: the size of the transverse cell and the number of [macroparticles](glossary.md#gl-macroparticle) in a [slice](glossary.md#gl-slice). This section explains that dependence and the remedy that the program applies by default. The measurements are recorded in [](startup-noise.md), the equations of the remedy are given in [](#sec-source-filter), and the choices that follow for an input file are described in [](user-guide.md#ug-convergence).

Each [beamlet](glossary.md#gl-beamlet) occupies one point of the transverse plane, and the source of Eq. [](#eq-source) of [](#sec-field) does not depend on the angle of emission. A beamlet therefore radiates into every angle that the grid represents. An electron in an undulator radiates the resonant wavelength only within the central cone. The difference is the coherent emission of each beamlet with itself. Its power is inversely proportional to the number of beamlets, and it increases as the cell decreases. At grids and loads in common use it exceeds the power of the mode. The power inside the mode has neither dependence.

The deposit alone radiates a power that is inversely proportional to the square of the cell size, because the number of transverse modes of the grid is inversely proportional to that square and a point source drives every mode equally. The power that a run reports increases more slowly than this once the largest angle of the grid exceeds an angle $\theta_t$, which two lengths of the input file determine. Between two deposits the field is propagated, and a mode at the angle $\theta$ falls behind the axial wave in phase by $k_s\theta^2\,\delta z/2$ in a step, which is the paraxial form of the red shift with angle. The field record moves by one slice relative to the beam in each length $s\lambda_u$ of undulator, where $s$ is `window.n_wavelength`. A plane of the field therefore receives the deposits of one slice of the beam over that length, and those of an independent slice afterwards. The deposits into a mode at a wide angle add coherently over one such length and incoherently from one length to the next, and a mode beyond

$$\theta_t = \sqrt{\lambda / (s\,\lambda_u)}$$

contributes the fraction $\delta z/(s\lambda_u)$ of the contribution of a mode within that angle. The exponent of the dependence of the reported power on the cell size accordingly decreases from 2 as the cell decreases, and the sum over the modes reproduces the measured exponents without a fitted parameter ([](startup-noise.md#fig-sn-cause)). The half width of the grid does not enter. The angle $\theta_t$ is proportional to $s^{-1/2}$, and for a step whose slippage is one slice the exponent is 2 at every cell.

:::{prf:example} The angle of one line
:label: ex-convergence-angle
The [Benchmark1-SASE line](glossary.md#gl-aramis) has $\lambda = 0.1$ nm and $\lambda_u = 15$ mm. At a spacing of $s = 12$ wavelengths, $\theta_t = \sqrt{10^{-10}/(12\times 0.015)} = 23.6$ µrad.
:::

The mechanism is physical, and the model lacks only the limit on the angle. A real electron loses phase at the same rate, but the red shift leaves it no power at such an angle within the bandwidth of the undulator. The model therefore represents the coherence length of the light at wide angles correctly and its spectrum incorrectly. For this reason the remedy is a limit on the source and *not* a change of the propagation.

The [source filter](glossary.md#gl-source-filter) multiplies the transform of the source by a sigmoid beyond an edge that is derived from the beam and the gain ([](#sec-source-filter)). The beam then adds nothing at the angles into which an undulator does not radiate, and the field that is already present is propagated without change. At a converged load the filter reduces the power at wide angles by about two orders of magnitude, changes the power of the mode by a few percent and does not move the point of saturation ([](startup-noise.md#sn-recommendations)). With the artifact it removes the outermost part of the physical cone, which is between a tenth and a third of the start-up power inside the cone, according to the distance of the derived edge from the cone. The saturated power does not show that loss. The filter requires one further transform in each step, and it increases the run time by about a tenth ([](startup-noise.md#sn-four-configurations)).

The filter is on by default for two reasons. No physical beam produces the emission that it removes, and a converged result requires less run time with the filter than with a larger load and no filter ([](startup-noise.md#sn-four-configurations)). A run with the filter off performs the arithmetic of Eq. [](#eq-k2) of [](#sec-field) unchanged. A comparison with a program that has no such filter, or with a level that was recorded without it, is therefore made with the filter off, and the default does not affect it.

With the filter on, the dependence on the load that remains is that of the power inside the mode. At about a hundred beamlets in a slice that power rises in the exponential regime by a factor of about two ([](startup-noise.md#emission-inside-the-mode)). The rise is the action of the field of each beamlet on that beamlet, and the filter was not measured to remove it. The program prints a warning for a load of fewer than 128 beamlets in a slice, a number that was chosen by measurement ([](startup-noise.md#sn-four-configurations)). With the filter off, an estimate of the artifact that was fitted on one line was in error by more than an order of magnitude on another ([](startup-noise.md#sn-recommendations)), so that the load is then tested for each configuration ([](user-guide.md#ug-convergence)).

A beam that is read from a file may have very different numbers of particles from slice to slice, and the artifact is largest where the number is smallest. The filter is nevertheless applied to every slice and not to the thin slices alone, for three reasons. The filter represents physics that holds for every slice, and its effect on a slice of many particles has no measured consequence. The slippage transports the field from slice to slice, so that unfiltered light from the core of the bunch would pass through every filtered slice of the tail. An irregular load is the task of the [resampler](glossary.md#gl-resampler): the sample mode loads each slice anew from the distribution of the file ([](#sec-import)), with a number of beamlets that the charge of the slice determines ([](shot-noise.md#shot-fewer)).

A generated load whose beamlet size does not exceed twice the highest harmonic of the [field set](glossary.md#gl-field-set) is refused ([](shot-noise.md#shot-size)). The report that a run prints on its load, and the warnings that name its thin slices, are described in [](user-guide.md#ug-output).

(sec-source-filter)=
## The source filter

Each beamlet occupies one point of the transverse plane, and Eq. [](#eq-source) of [](#sec-field) does not depend on the angle of emission. A beamlet therefore radiates into every transverse wavenumber of the grid, up to the Nyquist wavenumber. An undulator of $N_w$ periods radiates the resonant wavelength only within the central cone of half angle $\theta_{con} = \sqrt{1+K^2}/(\gamma\sqrt{N_w})$, and the emission at larger angles is red-shifted out of the bandwidth. The difference is an artifact of the representation of the beam, and [](#sec-convergence) describes its effect on the power that a run reports. The source filter suppresses it, and this section gives the equations of the filter.

With `run.source_filter` on, the source of Eq. [](#eq-source) of [](#sec-field) is transformed, and its transform is multiplied by a sigmoid in the normalized transverse wavenumber,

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

The filter requires one forward transform of the source in each step. The field is not multiplied by $\sigma$. Only the contribution of the beam is filtered, so that a seed, a field that is read from a file and the radiation that already exists are propagated as they are without the filter. The filter is on by default ([](#sec-convergence)). A run with the filter off performs the arithmetic of Eq. [](#eq-k2) of [](#sec-field) unchanged, and a level that was recorded without the filter is therefore reproduced by an input file that turns it off.

The filter acts on the averaged segments alone. The unaveraged model ([](#sec-unaveraged)) deposits from the resolved motion and forms no transformed source. The coherent source ([](#sec-coherent-source)) has already replaced the deposit of the particles by an analytic Gaussian, which has no content at wide angles. Neither case is refused, because the filter is the default and an input file that does not mention it must run. A line of both models is filtered in its averaged segments, and the coherent source turns the filter off for the whole run. Setup states each case in a message under `--verbose`, and the validation suite measures the extent of the filter from the power at the exit ([](validation.md#val-source-filter)).

Two settings of the width are refused. A width that is not positive is refused, where Genesis4 turns its filter off without a message. A width for which the sigmoid on the axis is below 0.99 is refused as well, because such a filter attenuates the coherent source together with the wide angles. The default width of Genesis4, which is 1, gives 0.73 on the axis. At that width the filter was measured to remove half of the physical start-up power inside the cone and to delay the saturation ([](startup-noise.md#tab-sn-filter)). The second refusal does not apply where the input file states the cuts, because an edge at the position of Genesis4 is used with the width of Genesis4.

The statistics of the field use the protected angle whether the filter is on or off. Each record that contains the angular moments of the field contains `power_inside_angle`, the power within $\theta_p$ of the axis, or within the angle that the input file states. It is evaluated from the transform that the moments require. This angle does not follow the edge as the tolerance decreases, so that the runs of a scan of the tolerance are measured with one acceptance. The difference between the total power and `power_inside_angle` is the emission of the point beamlets at wide angles, which an unseeded run must separate from the mode before its power is stated.

:::{dropdown} Genesis4 source
The filter is transcribed from [`FieldSolverFFT::init`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L131-L153), which forms the table of the sigmoid, from the filtered branch of [`FieldSolverFFT::FFT`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L74-L90) and from [`FieldSolverFFT::initSourceFilter`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/FieldSolverFFT.cpp#L165-L175). The table is formed on the shifted index of Genesis4. On a grid of an even number of points that index is displaced by half a wavenumber from the modes of Eq. [](#eq-k2) of [](#sec-field). The edge and the width that are derived from the beam have no Genesis4 original. Genesis4 added the filter in release 4.6.12 with its FFT solver, and its changelog describes the filter as the suppression of strongly diffracting components of the field that arise from a rough distribution of the source. At the defaults of Genesis4 the edge is outside the grid, so that its default filter is the gradual decrease of the sigmoid alone. The exponent of Eq. [](#eq-sigmoid) is limited to 700 in Lucifer and is not limited in Genesis4. The limit is not reached at the cuts of Genesis4. It is reached for a cut so small that the corner of the grid is far outside the edge, where the exponential overflows and $\sigma$ is zero in double precision.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-source-filter).

## Time dependence and slippage

The slippage of the field along the slices is described in [](#sec-slippage), on the page [](radiation-field.md).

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

Each particle of slice $i$ loses $\Delta\gamma = \mathcal{E}_i\,\delta z/(m_e c^2)$ in a step. The loss is applied in every element, because the chamber continues between the undulators, and the $z$ of the particle is multiplied by $\beta_{\mathrm{new}}/\beta_{\mathrm{old}}$, so that $\theta$ is not changed by the loss. The convolution is evaluated once for as long as the currents cannot change, and again after each pass of the [slice migration](glossary.md#gl-migration). With `run.device = "metal"` the kernel of the push applies the same $\Delta\gamma$ inside an undulator, as an addition to the energy offset that leaves the fixed-point phase unchanged, and the host applies it between the undulators ([](validation.md#val-device-wake)).

(sec-spacecharge)=
### Space charge

The space-charge field on a particle is the sum of a short-range field, which is resolved within a wavelength, and of a long-range field between the slices.

The short-range field (`fel_shortrange_ez`) is solved for each slice separately. The particles are assigned to radial cells about the charge-weighted centroid of the slice. The radius of the grid is `space_charge.rmax`, or 1.5 times the largest distance of a particle from the centroid where that product exceeds `space_charge.rmax`. A slice whose charge is at one transverse point has no extent. Where `space_charge.rmax` is not positive either, the run is refused. The volumes of the cells are proportional to the square of the width of a cell, so that the field of such a slice has no limit, and the force is physical, because particles at one transverse point and at different phases act on each other. A slice without charge has no field. For the azimuthal modes $m = -n_\phi, \ldots, n_\phi$ and the longitudinal harmonics $l = 1, \ldots, n_z$, the tridiagonal radial system of the potential of the harmonic is solved. The volumes of the cells are $V_1 = \pi\,dr^2$ and $V_i = \pi\, dr^2(2i-1)$, the off-diagonal elements are $2\pi(i-1)$, the logarithmic terms of the rings are $-2\pi m^2\ln\frac{i}{i-1}$, and the outer boundary contributes $-2\pi N$. The source of particle $j$, with its weight, is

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

The transverse scale of slice $j$ is the product $A = \sigma_{x,j}\sigma_{y,j}$, which is an effective area and *not* a sum of variances ([](validation.md#val-wakes-and-space-charge)). The bracket of Eq. [](#eq-longrange) divided by the area, $(1 - |d|/\sqrt{d^2+A})/A$, is evaluated as $1/[\sqrt{d^2+A}\,(\sqrt{d^2+A}+|d|)]$, which contains no difference of nearly equal numbers. For a slice whose charge is at one transverse point, which the migration can produce, $A = 0$ and the expression has the value $1/(2d^2)$. The field of that slice is then that of a point charge, $q/(4\pi\varepsilon_0 d^2)$. The term of a particle $j$ of slice $i$ in the equations of motion is $e_z^{\mathrm{short}}(j) - E_i/(m_ec^2)$.

The `space_charge_method` of each element determines whether space charge acts in it, and the switch `csr_and_space_charge_on` of Bmad enables it for the lattice as a whole, as in every Bmad program ([](input-reference.md#input-space-charge)). An FEL element with the method `slice` receives the two fields above. The slices are then the bins, and the `n_bin` of the `space_charge_com` of Bmad is not used. An [interlude](glossary.md#gl-interlude) with the method `slice` receives them under the interlude model of Genesis4, within the transcribed step. An interlude in the [seam](glossary.md#gl-seam) of Bmad receives neither. The seam tracks the bunch of one slice at a time through `track1_bunch`, whose calculations of space charge and of coherent synchrotron radiation require the centroid orbit of the whole beam, which the [walk](glossary.md#gl-walk) does not hold. An interlude that states a `space_charge_method` or a `csr_method` while the switch is on is therefore refused at setup. The collective effects in the seam are the wake of the chamber and the wakes of the elements.

The transcribed solver is the one model of space charge ([](input-reference.md#param-space-charge-model)). It contains the longitudinal harmonics $l \ge 1$ of the microbunching and the factor $\gamma_z^2$ in the scale of the operator, neither of which has a counterpart in the slice model of Bmad.

(sec-seamwake)=
### The wakes of Bmad elements across the window

An element that has a short-range wake of Bmad (`sr_wake`), either as pseudomodes or as a table `z_long`, acts across the whole window. For such an element alone the slices are concatenated into one bunch in the coordinate of Eq. [](#eq-zglobal) of [](#sec-window), and the wake routines of Bmad are applied to that bunch without change. In an interlude of the seam the wake is applied by `track1_bunch`, once in each passage and at the step `ds_wake`. In an interlude under the model of Genesis4 it is applied as one kick of `track1_sr_wake` after the transcribed step. In an FEL undulator it is applied as one kick of `track1_sr_wake` to the whole window, at the step nearest the middle of the element, and $z$ is rescaled so that $\theta$ is not changed, as in [](#sec-wakes).

The conventions of Bmad are the following. The index `ix_z(1)` is the head of the bunch, at the largest $z$. The wake of a pseudomode is $W(\delta z) = A\,e^{\Gamma\delta z} \sin(2\pi\phi + k\,\delta z)$, and a particle receives $W(0)/2$ from itself. A table `z_long` is positive for a deceleration, and its causal side is $\delta z<0$. The wake functions of [](#sec-wakes) are stored as a loss with its sign, so that their sign is the opposite of that of a table. The wake of an element that is superimposed or divided belongs to its lord and is found through `pointer_to_wake_ele`. The run is refused where `sr%z_max` or the extent of the table does not cover the window, and for a long-range wake ([](input-reference.md#element-wakes)).

:::{dropdown} Genesis4 source
The wake functions of [](#sec-wakes) are transcribed from [`Wake::singleWakeResistive`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L293) (`fel_resistive_wall_wake`, with its grids of integration unchanged), [`singleWakeGeometric`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L231), and [`singleWakeRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L176) with [`KernelRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L140) and [`TrapIntegrateRoughness`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/Wake.cpp#L157). `fel_wake_update` is [`Collective::update`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Collective.cpp#L133), with its convolution and its half weight at $s = 0$, and `fel_wake_apply` is [`Collective::apply`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Collective.cpp#L109). In [](#sec-spacecharge), `fel_shortrange_ez` is from [`EFieldSolver::shortRange`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L197), [`analyseBeam`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L122), [`constructLaplaceOperator`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L176) and [`tridiag`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L260), and `fel_longrange_esc` from [`longRange`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/EFieldSolver.cpp#L56). The entry into the equations of motion is that of [`BeamSolver::advance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/BeamSolver.cpp#L50-L61), `ez = getEField + eloss`.

Five things differ. The currents of the slices and the centroid are weighted by the charge. The kernel of the long-range field is evaluated in the form without a difference, and a slice of zero area has the limit of the kernel, where Genesis4 sets the area to 1. The short-range solve is refused for a slice without extent where no radius is stated. The radius of the short-range grid is enlarged for one slice at a time, where Genesis4 retains the enlarged radius. The constants are those of Bmad. [](#sec-seamwake) uses the `wake_mod.f90` of Bmad unchanged, and the concatenation has no Genesis4 original.
:::
The levels at which the statements of this section are checked are recorded in [](validation.md#val-wakes-and-space-charge) and [](validation.md#val-bmad-element-wakes-across).

(sec-seam)=
## The seam

Outside the FEL elements the beam is tracked by Bmad, which is the default of `run.interlude_model` ([](input-reference.md#param-global-interlude-model)). Each slice is copied into a bunch of Bmad without a transformation, because the stored coordinates are those of Bmad, and the $p_0c$ of the element is compared with that of the beam. `track1_bunch` tracks the bunch. The field is propagated over the same length by `wavefront_drift`, or by `fel_spectral_drift` under the [spectral propagator](glossary.md#gl-propagator). The reference phase advances by Eq. [](#eq-phi0rate) of [](#sec-chart) with the reference wavenumber $k_s/(2\gamma_0^2)$ of a drift, once for each element, or once for each piece of an element that `run.interlude_ds_step` divides. Under absolute time tracking the phase between the beam and the light is in addition retained across the element ([](#sec-phasing)).

The reference energy is that of the lattice, $\gamma_0 = E_{\mathrm{tot}}/m_ec^2$ at the beginning element, and the input file has no key for it. The parameters of each FEL element are likewise attributes of the lattice ([](#sec-element)). The input file states the quantities that belong to a run and not to an element, among them the wavelength `field.lambda0` and the harmonics of the field set.

The levels at which the statements of this section are checked are recorded in [](validation.md#val-validation-from-one-command).

(sec-unaveraged)=
## The unaveraged mode

The unaveraged model (`fel_unaveraged_mod`), which `fel_method = unaveraged` selects for an element ([](#sec-element)), integrates the particles through the field of the undulator itself, and the radiation acts on them as a kick at each [substep](glossary.md#gl-substep). The model contains no average over a period and no resonance approximation. It retains the field on a grid and the Lorentz force, where the MINERVA code of Freund and van der Slot expands the field in modes. A step of the model requires more than an order of magnitude more run time than a step of the averaged model ([](validation.md#val-unaveraged-kept)). In return the model contains what the averaged map does not: the oscillation of the electron within a period, an account of the energy that the beam loses, a coupling that assumes no polarization, and a current with arbitrary harmonic content.

The model is also an independent test of the averaged model. Each quantity that the averaged map takes as an input, namely the coupling factor $f_c(h)$, the transverse factor $f_{aw}$ and the behavior at the ends of a segment, results from the unaveraged dynamics, so that in this model it is measured. The two models share no approximation. No routine of the averaged coupling is called from the unaveraged model, and the validation suite searches the source for such a call. The model measures its agreement with Eq. [](#eq-fc) of [](#sec-coupling) and does *not* use that equation.

The kick and the deposit of the model resolve the whole current of the oscillation of each particle. A beam that has physical shot noise therefore radiates continuously into the band of the slowly varying envelope and loses the corresponding energy. The averaged model does not contain this spontaneous emission as a loss of the beam, because it imposes the shot noise once, when the beam is loaded. A load of beamlets without imposed noise does not show the effect, since the beamlets cancel the shot noise. The radiation of one undulator in this model is compared with the closed forms of undulator radiation in [](undulator-spectrum.md#und-unaveraged).

As in the averaged model, the slices are advanced in parallel, and the results are identical in every bit for every number of threads, because each slice has private state and the sum of the energies is taken in a fixed order.

(sec-unavg-step)=
### The substep

The substep $\delta$ is $\lambda_u/20$ by default, and fewer than 10 substeps in a period are refused ([](input-reference.md#param-global-unaveraged-steps-per-period)). The lower bound rests on the convergence of the measured coupling factor with the number of substeps ([](validation.md#val-the-unaveraged-mode-fc)), and it agrees with the range of 10 to 30 steps in a period that the publications on MINERVA report. Each substep is a symmetric (Strang) splitting: half of the magnetic push, the kick of the radiation and the deposit of the source at the midpoint, and the second half of the magnetic push. The source is added to the plane of the record from which the kick was evaluated, and the sum is then propagated by the diffraction of Eq. [](#eq-k2) of [](#sec-field), with the factor 2 of the source of [](#sec-field).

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

The source is the deposit of Eq. [](#eq-source) of [](#sec-field) without the coupling factor and with the actual current of the oscillation in its place. The factor $1/u_s$ stands where the averaged model has the $1/\gamma$ of Genesis4. With $1/u_s$ the kick and the source are dual terms of one wave equation. Both are formed from the same $u_s$, the same operands and the same bilinear weights, and the source is added to the plane from which the kick was evaluated before the unitary diffraction, $E' = D(E + 2S)$. The coherent exchange of energy then cancels identically in the sum of the energies of the beam and of the field, and only the spontaneous emission and the rounding remain in the [ledger](glossary.md#gl-ledger). The limit of the average over a period changes by a relative amount of order $1-\beta_\parallel$ in the exchange of $1/\gamma$ for $1/u_s$. The average of the pair over a period reproduces the coupling factor of [](#sec-coupling), in which the difference of the Bessel functions arises from the longitudinal oscillation of the electron in a planar undulator.

The order of the two operations is essential. If the source were added after the diffraction, $E' = DE + 2S$, the beam would lose the cross term with $E$ while the record would gain the cross term with $DE$. The difference, $4\,\mathrm{Re}\langle (D-I)E, 2S\rangle$, is of first order in the diffraction phase of a substep and is halved when the substep is halved.

The plane of the record that is stored is the field at the midpoint of the substep, $M_n = D_{h/2}E(z_n)$, which advances as $M_{n+1} = D_h(M_n + 2S_n)$, since two successive half diffractions of the symmetric splitting combine into a whole one. The scheme is of second order only if the record is transported to the midpoint at the entrance of the segment and back to the plane at its exit, by $D_{\pm h/2}$ once each. The field that a segment receives is defined on its entrance plane, and the field that it delivers is used on its exit plane. Without the two transports the particles would interact with a field half a substep from their position, and the exit plane would receive a field half a substep beyond it, which are errors of first order. With them a refinement of the substep at a fixed grid converges at second order in the field and at fourth order in the energies of the particles, the push being of fourth order ([](validation.md#val-the-unaveraged-mode-fc)). A frame that is written inside the segment is transported back by the same half substep for the output, so that it contains the field of the plane that it names.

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

The window is an open system, because light leaves it at its head. $U_{\mathrm{esc}}$ is the energy that the slippage has transported out of the window, which under the slice propagator is added at each rotation of the record. Under the spectral propagator the energy in the [pad](glossary.md#gl-pad) is included in $U$, and $U_{\mathrm{esc}}$ is the energy that the absorbing layer has removed ([](#sec-slippage)). $U_{\mathrm{sp}}$ is the accumulated energy of the deposits, $\sum|\Delta E_{\mathrm{src}}|^2$. It is the one term of the energy of the field that the duality of the kick and the deposit does not take from the beam, and physically it is the spontaneous emission of a substep. $U_{\mathrm{esc}}$ vanishes in a steady state, and $U_{\mathrm{sp}}$ does not. A deposit is proportional to the substep $\delta$, so that the sum of $|\Delta E_{\mathrm{src}}|^2$ over the $L/\delta$ substeps of a length $L$ is proportional to $\delta$. The sum $E_{\mathrm{beam}} + U$ of the first two terms alone is therefore conserved to first order in the substep, and the sum of Eq. [](#eq-ledger) to rounding. $E_{\mathrm{rad}}$ is the energy that the beam has radiated under the radiation switches of `bmad_com`. It is the sum of the losses that were applied and not an expectation, and it is zero with the switches off, which is their default. The levels of both sums, and the seed power down to which the ledger is conserved, are recorded in [](validation.md#val-energy-change).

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

### Two polarizations

The field of two polarizations is described in [](#sec-vector), on the page [](radiation-field.md).

### The field set and harmonic radiation

The field set and the radiation at harmonics are described in [](#sec-field-set), on the page [](radiation-field.md).

### The openPMD wavefront

The format in which a field is written is described in [](#sec-openpmd), on the page [](radiation-field.md).

(sec-phasing)=
### Phasing between segments

The phase of the beam relative to the field between two undulator segments depends on the mode of time tracking of Bmad. In the relative mode, which is the default (`absolute_time_tracking` false), each segment begins at the phase of resonance. A change of the gap between two segments by a fraction of $2\gamma^2\lambda$, the length over which a drift slips the beam by one wavelength, does not change the bunching phase at the entrance of the next segment. Genesis4 behaves in the same way ([](validation.md#val-phasing-between-segments-measured)). The reason is that the reference phase moves with the beam: `fel_phi0_rate` follows the beam through a drift, and the rotations of the window are whole wavelengths, which do not change the phase of the carrier. The fractional slip $k_s L/(2\gamma^2)$ of the beam relative to the light therefore does not enter the coupling. The routine [`calcSlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L174-L175) of Genesis4 contains statements, disabled as comments, that would apply that fraction to $\theta$.

:::{prf:example} The length of one wavelength of slip
:label: ex-phasing-turn
The [Benchmark1-SASE line](glossary.md#gl-aramis) has $\gamma_0 = 11357.82$ and $\lambda = 0.1$ nm. The length is $2\gamma^2\lambda = 25.8$ mm.
:::

A segment is displaced from the phase of resonance by the `z_offset` of its undulator, which is the misalignment attribute of Bmad and includes the offset of a girder. The phase of resonance is defined at the nominal position of the element. A displacement $\delta$ therefore adds the entry phase $\Delta\phi = -2\pi\,\delta/(2\gamma^2\lambda)$, which is removed again at the last step of the element. The break downstream is shorter by $\delta$, and the elements downstream remain at their nominal phase. The phase is removed before the slice migration of that step, because the migration compares the phase of each particle with the interval of its slice, and an assignment made with the displaced phase would be wrong once the nominal phase is restored. The sign is that of the phase shifter of Genesis4, $\theta \to \theta - \phi$. The dependence of the bunching phase and of the exit power on the displacement agrees with the analytic slope and with a scan of the `PHASESHIFTER` element of Genesis4 ([](validation.md#val-phasing-between-segments-measured)).

In the absolute mode, which `bmad_com[absolute_time_tracking] = T` in the lattice selects and which has no key in the input file, the walk retains the true phase of the carrier across each break: $\varphi_0$ decreases by $2\pi L/(2\gamma^2\lambda)$ over an interlude element of length $L$. The phase between the segments then follows the true distances, as in a recirculating linac. A break of the wrong length detunes the next segment, and the displacement of an element changes its phase. A scan of the gap in the absolute mode reproduces the scan of `z_offset` in the relative mode.

A chicane is a break whose elements bend the reference orbit, which are sector bends and patches. The beam follows the bent orbit, and the radiation travels straight. The path of the light is therefore the chord between the faces of the two adjacent undulators, which is obtained from the floor coordinates `ele%floor` of the lattice, whereas the coordinate $z$ of a particle is measured along the arc of the reference orbit. The delay, which is the arc less the chord, is applied as rotations of the window by whole wavelengths at the last element of the break, as Genesis4 treats a chicane, and in the absolute mode its phase of the carrier is applied as well. The drift of the light is shortened by the delay. In the relative mode the fraction of a wavelength of the delay is omitted. A chicane therefore sends $\lfloor \mathrm{delay}/\lambda \rfloor$ more slices to the [bank](glossary.md#gl-bank) than a straight break of the same arc.

Only a closed bump leaves the light on the axis of the next undulator. The orientations of the floor coordinates and the direction of the chord are tested, and every other geometry is refused. Bends and patches are refused under the interlude model of Genesis4, whose drifts and quadrupoles cannot represent them. A `z_offset` that exceeds the break upstream of its element is refused, as is a `z_offset` on the first FEL element, which has no break upstream.

The levels at which the statements of this section are checked are recorded in [](validation.md#val-phasing-between-segments-measured).

(sec-stats)=
## Diagnostic output

This section defines the quantities that Lucifer evaluates at each record, and it gives the reasons for the choices that were made in them. The position of each quantity in the [stats file](glossary.md#gl-statistics-file) is not described here. The layout is `bmad-stats` 1.0 with the extension `fel`, which [](BMAD-STATS-SPEC.md) and [](BMAD-STATS-EXT-FEL.md) define, and [](reading-output.md) describes the file for a reader. The file contains the description of each of its datasets.

The statistics of the beam are the sufficient statistics of the `bunch_params_struct` of Bmad, with the names of that structure, for each record and each slice: the centroid, the covariance matrix `sigma`, the charge and the number of the particles that are alive, and the mean and the rms of the time. The second moments are evaluated about the mean, for the reason given in [](#sec-numerics). The largest and the smallest value of each coordinate relative to the centroid are stored with them, in the convention of Bmad. These are order statistics, which cannot be obtained from the moments, and they are accumulated in the same pass over the particles. The current and the energy of each slice are stored as well.

The Twiss parameters of each slice and of the whole window are evaluated at the ends of the elements, by the routine `calc_emittances_and_twiss_from_sigma_matrix` of Bmad from the stored moments. A slice of fewer than six particles has no Twiss parameters, and their values are NaN. The projected parameters of each plane follow from the covariance matrix directly, and the parameters of the normal modes follow from its eigendecomposition, which gives the eigen-emittances of Wolski. The two sets are stored separately, because they are two decompositions of one beam: an eigen-emittance is *not* a projected emittance. Every Twiss parameter is a function of the stored moments, and the file states this, so that a reader knows which quantities are independent. The script `tests/scripts/bunch_params_from_stats.py` reconstructs a `bunch_params_struct` from any record and slice, and the validation suite compares the reconstruction with the stored parameters.

The axis of the slices has three positions. The coordinates $ct$ and $t$ of a slice are exact and do not depend on $\beta$, and the $z$ of Bmad is given at the reference $\beta$ (Eq. [](#eq-tslice) of [](#sec-window)). Each of the three datasets states that the slice of higher index is nearer the head of the window, which is the convention that the slice migration preserves ([](#sec-migration)). Without that statement a profile along the slices cannot be compared with that of another program.

The quantities of the text diagnostic file, which is the instrument of the comparisons with Genesis4, are evaluated in the same pass over the slices as the statistics. The arithmetic of each slice is that of `fel_field_diag` and `fel_slice_diag`, so that the diagnostic file of a comparison is unchanged in every bit ([](reading-output.md)).

The statistics of the field are the `wavefront_params_struct` of `wavefront_mod`, for one plane of the field. They are the centroid $(x, \theta_x, y, \theta_y)$ weighted by the intensity, the $4\times4$ matrix of the second moments of the Wigner distribution, the energy, the power, the on-axis intensity, and the emittance of each plane, which is the square root of the determinant of its $2\times2$ block and equals $M^2\lambda/4\pi$. The spatial moments are evaluated from $|E|^2$ at every record. The angular moments require one forward and two inverse transforms, and they are evaluated at the ends of the elements and when a plane enters the bank. A flag states whether the angular moments of a record are valid. The angular moments and the emittances of a record at which they were not evaluated are NaN and not zero, so that they cannot be read as results. The moments that couple the two transverse planes are not evaluated, and their elements of the matrix are zero. The spatial moments of a plane without light are zero. The moments of a pulse are obtained from those of its planes by the pooling of [](#sec-pool).

No quantity is summed over the harmonics, because a detector separates them. Each harmonic and each polarization has its own set of the same quantities. The sum over the polarizations of one wavelength is written whether one polarization is present or two, so that the meaning of a dataset does not depend on the other contents of the file.

The window is fixed, and the slippage removes the plane at its head ([](#sec-slippage)), so that the energy of that plane leaves the window. This energy is accumulated for each member of the field set, and the stats file records it as the escaped energy beside the energy of the window, together with their sum, the energy of the pulse. The energy of the window decreases once the light of the bunch reaches the head. The energy of the pulse does not, because propagation in free space conserves the energy of the escaped light. A window that contains the slippage of the line beyond the head of the bunch loses no light, and its escaped energy remains zero.

The escaped light itself is retained by the escaped-field [bank](glossary.md#gl-bank), which is on by default ([](input-reference.md#param-global-keep-escaped-field)). The slippage acts in one direction, so that light which has left the window does not interact with the beam again and evolves in free space alone. Each plane that leaves is copied to a block of as many planes as the run has threads, and a full block is written to the pulse file, an openPMD [wavefront](glossary.md#gl-wavefront) file ([](#sec-openpmd)). The moments of each plane are evaluated when its block is written, and they are stored with the position at which the plane left. During the walk the bank therefore holds one plane of the grid for each thread in memory, and the assembly of the pulse at the end of the run holds three. One plane is banked for each plane of the field that leaves the window, so that the banked planes have the spacing of the field ([](#sec-window)). The file is created when the first block that contains light is written, so that a run whose light remains in the window writes none. At the end of the run each banked plane is propagated to the exit plane of the line by `wavefront_drift`, and the pulse is then the window followed by the banked planes, with the light that left first furthest ahead. The pulse is the field that is delivered to a beamline or to another program. With `run.write_escaped` each plane is also written as it was when it left ([](input-reference.md#param-global-write-escaped)). The contents of the two files are described in [](reading-output.md). A run on the device under the slice propagator has no bank: the program turns the bank off and states this.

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
