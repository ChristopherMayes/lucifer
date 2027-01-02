---
title: "The particle load"
short_title: Particle load
tags: [explanation]
---

The [load](glossary.md#gl-load) is the set of [macroparticles](glossary.md#gl-macroparticle) with which a run begins. It is generated once, before the first step, from a bunch. The bunch has one of two sources: its description in the `beam_init` structure of Bmad, or a file of particles. The load represents the charge of the bunch in each [slice](glossary.md#gl-slice) of the [window](glossary.md#gl-window), and the key `beam.load_mode` determines the particles that do so. [](#fig-pl-path) shows the paths from a source to the load. Among them is that of a dump of slices, `beam.file`, which is a load already and on which no mode acts.

:::{figure} figures/load-path.svg
:label: fig-pl-path
:width: 90%
:alt: A diagram of four columns. The first holds three sources: a Bmad description, drawn as the nested ellipses of a Gaussian distribution, a file of particles, drawn as points of several sizes along a curve, and a dump of slices. The other three are the values of beam.load_mode. For the description and for the file, plots of a transverse coordinate as a function of the arrival coordinate show the particles of each mode between the boundaries of nine slices. Under "sample" every slice that contains charge has four points, larger where the bunch has more charge. Under "keep" the points are a bunch from Bmad, of equal area, or the points of the file unchanged. Under "electrons" there are many small points of equal area. Arrows lead from "sample" and "keep" to a box that shows one slice under quiet_start, as rows of four evenly spaced points, and under shot_noise by the two values of shot_noise_method, as the same points with unequal areas for "weight" or as points of equal area at displaced phases for "first_order". Arrows lead from that box, from "electrons" and from the dump of slices to a bar named the load.
The paths from a source to the load. The upper two rows show the particles that each value of `beam.load_mode` generates from a bunch ([](#sec-loading)), in the plane of the arrival coordinate $\tau$ and one transverse coordinate $x$, with the boundaries of the slices. The area of a marker is proportional to the charge that the particle represents. The description drawn is a Gaussian distribution, and the file drawn has a current with a maximum near each end and a centroid that varies along the bunch. A slice without charge receives no particles. The box under the sample mode and the keep mode shows one slice in the plane of the phase $\theta$ and $x$: five [beamlets](glossary.md#gl-beamlet) ([](#sec-quiet)), and the same macroparticles with the shot noise of either value of `beam.shot_noise_method` ([](#sec-noise)). A dump of slices, `beam.file`, is a load already. The figure is a schematic, and its numbers of slices and of particles are chosen for the picture.
:::

The page describes the method: the three modes and the two switches ([](#pl-modes)), the sequence of operations that generates a load and the modes in turn ([](#sec-loading)), the [quiet start](glossary.md#gl-quiet-start) ([](#sec-quiet)), the [shot noise](glossary.md#gl-shot-noise) imposed on a load ([](#sec-noise)), and the [resampler](glossary.md#gl-resampler) of a bunch from a file ([](#sec-import)). The page follows from the method and from the source of the program, and it contains no result of a run. Its last section, [](#pl-evidence), states where the measurements of the load are recorded.

Three pages continue this one. [](shot-noise.md) derives in closed form the noise of each load. [](electrons-mode.md) describes the mode in which every electron is a particle. [](migration.md) describes the [migration](glossary.md#gl-migration) of a particle from one slice to another during the run, whose effect depends on the load.

(pl-modes)=
## The three modes and the two switches

The key `beam.load_mode` has three values. They differ in the number of particles of a slice and in the weight of a particle, which is the charge that it represents.

| `beam.load_mode` | particles in a slice | weight of a particle |
|---|---|---|
| `"sample"`, the default | `beam.n_particle`, or fewer in a slice of few electrons ([](#pl-fewer)) | the charge of the slice divided by the number of its particles, before the noise is imposed |
| `"keep"` | the particles of the bunch that arrived in the slice, each as $b$ copies under the quiet start | the weight of the particle of the bunch, divided by $b$ under the quiet start |
| `"electrons"` | the electrons of the slice | $Q/N$ for a window of charge $Q$ and $N$ electrons, which differs from $e$ by at most one part in $2N$ |

Here $b$ is the number of macroparticles in a [beamlet](glossary.md#gl-beamlet), the key `beamlet_size`.

[](#fig-pl-slice) shows one slice under each of the three values, and [](#fig-pl-count) shows the two columns of the table as functions of the number of electrons in the slice. In the sample mode the number of particles is the same in every slice of many electrons, and the weight of a particle is proportional to the charge of its slice. In the other two modes the weight of a particle does not depend on its slice, and the number of particles is proportional to the charge of the slice.

:::{figure} figures/load-slice.svg
:label: fig-pl-slice
:alt: Three panels with the same axes, the phase from 0 to 2 pi on the horizontal axis and a transverse coordinate in units of its rms value on the vertical axis. Left, "sample": 24 points of equal area in six rows of four, the four points of a row evenly spaced in phase and each row displaced in phase from the others. Middle, "keep": 24 points in six rows of four evenly spaced points, the area of the points differing from row to row, with one point of each row circled. Right, "electrons": 96 small points of equal area at irregular positions.
One slice of one wavelength that contains 96 electrons, under each value of `beam.load_mode` with the quiet start: the phase $\theta$ of each particle and one of its transverse coordinates. The area of a marker is proportional to the charge that the particle represents. Left: 6 beamlets of 4 macroparticles, each macroparticle representing 4 electrons. The 6 transverse samples are generated from the distribution of the bunch at the slice. The members of a beamlet lie on one horizontal line, and the 24 phases form one uniform grid. Middle: the 6 particles of a bunch that arrived in the slice, which represent between 8 and 28 electrons, each at its own phase, which is circled, with its 3 other copies. Right: 96 electrons, each generated from the distribution of the bunch at the slice with coordinates of its own. The number 96 is here the charge of the slice in units of $e$, and in a run it is drawn. The figure is a schematic. Every number in it is for the picture, and the positions were drawn at random.
:::

:::{figure} figures/load-count.svg
:label: fig-pl-count
:width: 80%
:alt: Two plots that share a logarithmic horizontal axis, the number of electrons in the slice from 1 to one million. Top: the number of particles in the slice on a logarithmic axis. The curve "sample" rises in proportion to the number of electrons and is constant at 2048 above a few thousand electrons. The curves "keep" and "electrons" are straight lines in proportion to the number of electrons, "electrons" a factor of 250 above "keep". Bottom: the number of electrons per particle on a logarithmic axis. The curve "sample" is constant at one quarter below a hundred electrons and rises in proportion to the number of electrons above a few thousand. The curve "keep" is constant at 250 and the curve "electrons" is constant at 1.
The number of particles in a slice (top) and the number of electrons that one particle represents (bottom), as functions of the number $N_\lambda$ of electrons in the slice, under each value of `beam.load_mode`. The curve `"sample"` is the default load, 512 beamlets of 4 macroparticles under the weight method, for which the mean number of beamlets in a slice is that of [](#pl-fewer): a slice of many electrons contains 2048 macroparticles, and a slice of few electrons contains approximately one beamlet for each electron, three of whose four macroparticles have no weight. The curve `"keep"` is a bunch whose particles each represent 1000 electrons, a number chosen for the picture, under the quiet start with 4 copies. The curve `"electrons"` is one particle for every electron. The number of particles of the sample mode exceeds that of the electrons mode in a slice of fewer than about 2000 electrons.
:::

Two switches act on a load of the first two modes. The switch `quiet_start` arranges the macroparticles in beamlets, whose bunching vanishes ([](#sec-quiet)). The switch `shot_noise` imposes on the load the shot noise of the electrons that it represents ([](#sec-noise)). Their four combinations are the following.

| `quiet_start` | `shot_noise` | the load |
|---|---|---|
| true | true | Quiet beamlets with the shot noise of the beam imposed on them. This is the load of a SASE run. |
| true | false | Quiet beamlets and no noise. This is the load of a steady state, and that of a time-dependent run from which the start-up noise is to be left out. |
| false | true | The groups of the load as they are, with the shot noise of the beam imposed on them by the first-order kick, which the input file must select. This is the load of a bunch that was made quiet by other means. |
| false | false | The bunch as it is, with the noise of its macroparticles. |

In the electrons mode neither switch is used: the particles are independent, and the shot noise is a property of the load.

The key `beam.file` is separate from all of the above. It names a dump of slices, which is loaded as it is, together with the field of `field.file`.

(sec-loading)=
## Loading

A load has a source and a mode. The source is the `beam_init` structure of Bmad, which either describes the bunch, by its charge, its length, its emittances and its energy spread, or names in `beam.position_file` a file of particles in the openPMD-beamphysics format. Either source supplies a current as a function of the arrival coordinate and, at each arrival coordinate, a distribution of the other five coordinates. For a described bunch both are evaluated from the description. For a file, the distribution at a slice is that of the particles of the file within a sampling window centered on the slice, and the current is the charge of those particles divided by the length of the window.

The mode is `beam.load_mode`, and it determines the particles of the load ([](#fig-pl-path)):

| `beam.load_mode` | the particles of a slice | a described bunch | a file of particles |
|---|---|---|---|
| `"sample"` | Macroparticles of equal weight, generated from the distribution of the bunch at the slice. Their weight follows from the current. | [](#pl-described) | The resampler, [](#pl-file) |
| `"keep"` | The particles of a bunch that arrived in the slice, each with its own weight. | Bmad generates the bunch, of `beam.n_particle` particles ([](#sec-keep)). | The bunch is the file ([](#sec-keep)). |
| `"electrons"` | The electrons of the slice, whose number is drawn from the charge of the slice, each generated from the distribution of the bunch at the slice. | [](#sec-electrons) | [](#sec-electrons). A file whose particles are single electrons is retained as it is. |

The sample mode and the electrons mode therefore do not depend on the number of particles of a file, except through the accuracy with which those particles determine the distribution. The keep mode is the one mode whose particles are those of the source.

The meaning of `beam.n_particle` follows the load. In the sample mode it is the number of macroparticles in a slice. In the keep mode with a described bunch it is the number of particles of the bunch that Bmad generates, and it must be stated. In the keep mode with a file it is not used, and in the electrons mode a value is refused, with a file as with a described bunch.

The switches `quiet_start` and `shot_noise` then act on a load of the sample mode or of the keep mode ([](#sec-quiet), [](#sec-noise)).

Where particles of a bunch are assigned to slices, which is the case in the keep mode and with a file, the position of a particle in the window is $s = -\tau$, where $\tau = c\,(t - t_{\mathrm{ref}})$ is the arrival coordinate of Eq. [](#eq-kinematics) of [](#sec-chart). The position increases toward the head, as the phase of Eq. [](#eq-theta) does, and it is shifted so that the latest particle is at zero. The particles that arrive first are therefore in the slices of the highest index that contain charge. The extent of the bunch in $s$ is $\tau_{\mathrm{total}}$, and the spacing of the slices is $\Delta s = \texttt{n\_wavelength}\, \lambda_0$. The Bmad routine `init_beam_distribution` produces the particles from either source, and a file is read in full. That routine applies `beam.n_particle` as a limit on the number of particles read from a file, and the limit is suppressed.

### The sample mode

With `load_mode = "sample"`, the default, a slice contains `beam.n_particle` macroparticles, which includes the phase copies of the quiet start. The weight of a macroparticle is the charge of its slice divided by that number, so that the current of the load follows that of the bunch. A slice of few electrons contains fewer macroparticles, and a slice with no charge contains none, as [](#pl-fewer) states. The two loads of Genesis4, `&beam` with a `&profile` and `importdistribution`, both correspond to this mode.

(pl-described)=
#### A bunch from its description

When no file is named, the loader evaluates `beam_init` analytically for each slice, and no bunch is generated. In each slice it generates $m = n_{\mathrm{part}}/b$ transverse samples from the distribution matched to the Twiss parameters of the lattice, where $n_{\mathrm{part}}$ is `beam.n_particle` and $b$ is `beamlet_size`, and assigns one energy to each. It uses the fields `n_particle`, which is the number per slice, `a_norm_emit` and `b_norm_emit`, `sig_pz`, where $\delta\gamma = \beta_0 p_0 \,\texttt{sig\_pz}/mc$, `bunch_charge`, `sig_z` and `distribution_type(3)`. A value in any other field of the structure is refused, since a field that was set and then ignored would describe a bunch other than the one that is loaded. The Twiss parameters are always those of the lattice ([](#sec-element)). The current is derived from the bunch and is not an input:

$$
  \begin{aligned}
    I(s_i) &= \frac{Q c}{\sqrt{2\pi}\,\sigma_z}\, e^{-s_i^2/2\sigma_z^2}
      && \text{(Gaussian)},\\[4pt]
    I(s_i) &= \frac{Q c}{x_{\max}-x_{\min}}\, f_i
      && \text{(GRID: Bmad's uniform, flat)},
  \end{aligned}
$$ (eq-derivedcurrent)

The Gaussian current is evaluated at the centers $s_i$ of the slices. For the flat profile $f_i$ is the fraction of slice $i$ that the bunch covers. It is 1 in the interior of the bunch, and it is less than 1 in the slice at each end where the end of the bunch lies within the slice. The fractions sum to the length of the bunch in units of a slice, so that the charge of the load is $Q$ for a bunch of any length. The charge of a slice that is covered in part is distributed over the whole of the slice, and the ends of the bunch are therefore resolved to one slice. The bunch is centered in a window that the input file states, and it occupies the slices of low index of a derived window ([](#sec-window)). Where the input file gives `beam.current`, that uniform current is used in its place, and with no window it is the current of the steady state, which has one slice. The steady state is stated in this way. A bunch charge with $\sigma_z = 0$ and no extent of a flat profile is refused, since a charge is a current only over a length.

When the window is not stated, it covers the described bunch. For a Gaussian bunch the window extends to the position at which a slice would contain less than one electron: its length is $2\sigma_z\sqrt{2\ln N_0}$, where $N_0$ is the number of electrons in the central slice. A bunch whose central slice contains less than one electron has no such length, and its window is $8\sigma_z$ long. For a uniform bunch the window has the smallest number of slices that contain the extent of the grid. The key `window.window_length` replaces this length, for example to provide room for [slippage](glossary.md#gl-slippage), and a warning states how much of the bunch a shorter window excludes.

(pl-file)=
#### A bunch from a file

With `beam.position_file` the bunch is resampled slice by slice ([](#sec-import)). The macroparticles of a slice are generated from the particles of the bunch within the sampling window of the slice, and the current of the slice is obtained from the same window.

The file is read before the numerical parameters of the run are derived. The spacing of the slices, the integration step and the transverse grid that the input file or the lattice leaves unset are then derived from its particles, under each of the three modes ([](#sec-window)).

(sec-keep)=
### The keep mode

With `load_mode = "keep"` every particle of the bunch is retained. The bunch is the file that `beam.position_file` names. When no file is named, it is a bunch of `beam.n_particle` particles that `init_beam_distribution` generates from the description, and every field of `beam_init` that Bmad uses then has its effect. Under the quiet start each particle becomes a beamlet of $b$ copies of weight $w/b$, which share its five other coordinates. Without the quiet start it remains one particle of its whole weight $w$. The number of macroparticles in a slice therefore follows the charge: it is the number of particles of the bunch that arrived in the slice, multiplied by $b$ under the quiet start. The window is $\lceil \tau_{\mathrm{total}}/\Delta s \rceil$ slices from the latest particle, unless the input file states `window.n_slice` or `window.window_length`. The number is rounded up so that no particle is outside the window, whereas the resampler, which follows Genesis4, rounds to the nearest integer ([](#sec-import)). In a stated window the bunch is centered, and a warning gives the number of particles outside it. No random number is used before the noise is imposed, so that a given bunch always produces the same load.

The copies are placed within the wavelength that contains the particle. Let $\theta_0 = k_s (s - s_i) \bmod 2\pi\,\texttt{n\_wavelength}$ be the phase of the particle within its slice, $s_i$ being here the position at which the slice begins. Copy $j$, $j = 0,\ldots,b-1$, is placed at

$$
  \theta_j = 2\pi\left\lfloor \frac{\theta_0}{2\pi} \right\rfloor + \left( \theta_0 + \frac{2\pi j}{b} \right) \bmod 2\pi ,
$$

and $z = \beta\theta/k_s$ is the coordinate that is stored ([](#sec-chart)). The copies are evenly spaced over that wavelength, so that the bunching of the beamlet vanishes at every harmonic below $b$, and no copy lies outside the slice of its particle ([](#fig-pl-slice), middle). The averaged step depends on $z$ only through $\theta$ modulo $2\pi$, so that a displacement of a copy by one wavelength changes neither the force on it nor its contribution to the field. Slice migration therefore separates a beamlet of this mode only by the drift of its members, as it separates a beamlet of the sample mode ([](migration.md#mig-keep)).

The transverse momenta are exact, $P_x/(mc)$ divided by $p_0/(mc)$, whereas the resampler uses $\gamma x'$ ([](#sec-import)). Every charge-weighted moment of the five coordinates other than the phase is consequently a moment of the load, slice by slice. This property is the purpose of the mode, which is intended for a bunch obtained from a simulation of the accelerator. The current of each slice and its five first moments are written to `<out_root>.import.txt` at full precision, and the checks of this exactness read them there ([](validation.md#val-the-load-path)).

(sec-electrons)=
### The electrons mode

With `load_mode = "electrons"` the load contains one particle for every electron of the bunch, each with coordinates and a phase of its own. There are no beamlets, and the shot noise is a property of the load, so that the keys of the beamlets and of the imposed noise are not used, and a value other than the default in any of them is refused ([](electrons-mode.md#el-keys)). For a described bunch the electrons are generated from the description, and no bunch of particles is generated ([](electrons-mode.md#el-load)). With `beam.position_file` the electrons of each slice are drawn from the particles of the file within the sampling window of the slice, so that their number is that of the charge of the file ([](electrons-mode.md#el-file)). A file in which each particle is already one electron is retained as it is.

The particles of a run occupy 68 bytes per electron, 0.42 GB per pC of charge in the window. The load, its keys, the number of particles and their memory, the run time, and the measurements on the examples, among them the comparison with the weight load, are the subject of [](electrons-mode.md).

(sec-quiet)=
## Quiet start

With `quiet_start = true`, the default, the load consists of beamlets. A beamlet is one transverse sample and one energy at $b$ phases, $\theta = \theta_0 + j\,2\pi/b$, so that its contribution to the bunching vanishes, to rounding, at every harmonic below $b$ ([](#fig-pl-phasors-quiet)). Before the noise is imposed, the weights within a beamlet are equal, since the cancellation is that of the single beamlet. The averaged step depends on $z$ only through $\theta$, which is periodic with the period $2\pi$. A beamlet that is displaced as a whole therefore remains quiet at every harmonic, whereas a beamlet whose members are displaced singly does not. The [quiet floor](glossary.md#gl-quiet-floor) of [](#sec-noise) measures the second case.

:::{figure} generated/shot-noise/phasors-quiet.svg
:label: fig-pl-phasors-quiet
:width: 80%
:alt: Two unit circles with eight points each. On the left the points are at irregular phases and a bunching phasor is drawn from the center. On the right the points are evenly spaced and the bunching is zero.
Eight macroparticles of equal weight on the unit circle, each at $e^{-i\theta_j}$. The arrow is their mean, the bunching phasor at the fundamental. Left: independent phases, as with `quiet_start = false`. Right: a beamlet of 8, whose phasors sum to zero. [](shot-noise.md) shows the same figure with the derivation.
:::

### A slice of several wavelengths

A slice is `window.n_wavelength` wavelengths long and contains the charge of all of them, and its macroparticles are distributed over all of its periods (`fel_slice_fill`, [](#fig-pl-slice-fill)). The $N = b\,n_b$ macroparticles of a slice of $n_b$ beamlets lie on one uniform grid over the slice, at $(j + \tfrac12)\,n/N$ periods for $j = 0, \ldots, N-1$, where $n$ is the number of wavelengths of the slice. A beamlet consists of the $b$ grid points whose phases within a period differ by a multiple of $2\pi/b$. It cancels at every harmonic as before. Its points may lie in several periods of the slice, and in the slice of [](#fig-pl-slice-fill) each beamlet lies within one period. The charge in any interval of the slice is then uniform to within one macroparticle, the weights are equal, and a dump of the beam has no structure at the length of the slice: the sum of $e^{-ikz}$ over a quiet slice vanishes, to rounding, at the multiples $m k_s/n$ with $m = 1, \ldots, N-1$. In the keep mode a particle is placed at its own phase within its slice.

:::{figure} generated/shot-noise/slice-fill.svg
:label: fig-pl-slice-fill
:width: 85%
:alt: Two panels with position in the slice on the horizontal axis, from 0 to 3 wavelengths. In the upper panel six rows of eight evenly spaced points lie within the first wavelength, each row displaced slightly from the one below. In the lower panel the same six rows are distributed over three wavelengths, two rows in each wavelength. A bottom row in each panel shows all 48 points on one even grid.
The positions of the macroparticles of a quiet slice of 6 beamlets of 8 macroparticles. Each row is one beamlet, and the bottom row shows all 48 macroparticles, which lie on one uniform grid over the slice. Upper panel: a slice of one wavelength (`window.n_wavelength = 1`). Lower panel: a slice of three wavelengths, in which each beamlet lies within one wavelength and the beamlets are distributed equally among the three.
:::

For a slice of one wavelength the arrangement places the particles as a load within one period does. The averaged step is insensitive to the period in which a particle lies, whereas a dump that is tracked further by another code is not.

### A load without the quiet start

With `quiet_start = false` no beamlets are loaded. The analytic generator assigns to every particle its own five coordinates and a phase distributed uniformly. The resampler retains the coordinates of the copies and assigns an independent phase to each. The keep mode retains the phase and the whole weight of each particle. Each of these loads has the noise of its macroparticles at every harmonic, as a bunch of that number of electrons would have. A bunch that was made quiet by other means is loaded in this way, and `shot_noise` then identifies its groups ([](#pl-groups)).

### The number of beamlets and the size of a beamlet

When `beam.n_particle` is not set in the sample mode, the load has 512 beamlets per slice, each of the beamlet size. The default is a number of beamlets since the result depends on the number of beamlets in a slice and not on the number of macroparticles. The value 512 was chosen by measurement, which [](shot-noise.md#shot-count-measured) records.

The key `beamlet_size` is a quantity of the load. When it is not set, it is derived from the harmonics that the [field set](glossary.md#gl-field-set) contains, as twice the highest harmonic plus 2: 4 for the fundamental alone, 8 with the third harmonic and 12 with the fifth. In the sample mode it is the smallest divisor of `beam.n_particle` that is not less than this value. The unaveraged mode uses the same size. For evenly spaced phases the harmonic $b - h$ is not distinguished from the harmonic $h$, so that a smaller beamlet gives a harmonic of the field set the bunching of a lower one. The measurements of this effect are in [](shot-noise.md#shot-size-measured).

During a run the size is used once, in the number of independent transverse samples of the coherent source ([](#sec-coherent-source)). That number is the number of distinct transverse positions in the slice, which is exact for copies, and a dump is therefore loaded without the key.

(sec-noise)=
## The imposed shot noise

With `shot_noise = true` the shot noise of the beam is imposed on the load by the method that `beam.shot_noise_method` names. This is the default of a time-dependent run, whether or not it has a seed field, because the shot noise is a property of the electrons and is present in either case. In the presence of a seed field the noise is amplified together with the seed, and it may be neglected only where the power of the seed far exceeds the power that the noise contributes to the same mode ([](validation.md#val-noise-default)). The default is false where no noise can be imposed: in the steady state, whose single periodic slice represents a beam of infinite length, for a load without the quiet start, whose macroparticles have a noise of their own, and for a dump of slices, which is loaded as it was written. The weight method applies to the beamlets of this loader, and the first-order kick applies to any load.

### The weight method

The default is `"weight"`. No phase is changed. Each macroparticle is assigned a whole number of electrons, distributed as the electrons of a beam are distributed among the macroparticles, with the total of the bunch fixed: the numbers are one multinomial draw of the electrons of the bunch over its macroparticles. The bunching of a slice is then a sum over independent electrons, and $\langle|b(h)|^2\rangle = 1/N_\lambda$ holds exactly at every harmonic below `beamlet_size` and for any number of electrons, where $N_\lambda$ is the number of electrons of the slice ([](shot-noise.md#shot-weight)). The charge of a slice fluctuates about its mean as that of a beam does, and the loaded charge is exactly that of the bunch.

In the keep mode under the quiet start, a beamlet is one particle of the bunch with its copies, and it retains its own charge. A particle of $N$ electrons, with $N \ge 1$, is represented by $\lfloor N \rfloor$ electrons or by one more, with the probability for which the mean of the reciprocal of that number is $1/N$, and the electrons are assigned to the copies with equal probability. The weight of a copy is then the charge of the particle multiplied by the fraction of its electrons that the copy was assigned. A particle of less than one electron is represented by one electron ([](shot-noise.md#shot-weight)). The level $1/N_\lambda$ is then exact for a bunch whose particles each represent at least one electron, and it is low in a slice that contains particles of less than one electron.

A load with `quiet_start = false` has no beamlets of this loader, in the sample mode and in the keep mode alike. The weight method refuses such a load, and the message names the two remedies, which are the quiet start and the first-order kick.

### The first-order kick

The other value, `"first_order"`, displaces the phases by the algorithm of [Fawley (2002)](references.md#ref-fawley), generalized to weights, and applies to any load. Each group of macroparticles that share their transverse coordinates is assigned one phasor for each harmonic, whose amplitude is determined by the number of electrons of the group, which is its charge divided by $e$:

$$
  \begin{aligned}
    \theta_{gj} &\mathrel{-}= \sum_{h=0}^{n_h-1} a_{gh}\,
       \sin\!\bigl((h{+}1)\theta_{gj} + \phi_{gh}\bigr),\\[4pt]
    a_{gh} &= \frac{2}{h+1}\sqrt{\frac{-\ln u_{gh}}{n_{g}}},
      \qquad n_{g} = \frac{w_g}{e},
  \end{aligned}
$$ (eq-fawley)

where $n_h = \lfloor (b-1)/2 \rfloor$, $u_{gh}$ is uniform in $(0,1)$, $\phi_{gh}$ is uniform in $[0,2\pi)$, and the [kicks](glossary.md#gl-kick-noise) are evaluated from the unperturbed phases. To first order in the kick this gives $\langle|b(h)|^2\rangle = 1/N_\lambda$ for any distribution of the weight among the groups. The kick is small when a group contains many electrons. [](shot-noise.md) derives in closed form the noise that a kick imposes at any number of electrons. For the kick of Eq. [](#eq-fawley) the noise power at the fundamental is low by approximately $2.4/n_g$ where a group contains many electrons, which is 0.95 of the shot-noise power at 50 electrons per group. The closed form of [](shot-noise.md#shot-kick) gives 0.16 at one electron.

This is the kick of Genesis4, and the checks that compare a load with that of Genesis4 select it. A group of less than one electron is kicked as one electron, and the report of the load lists the slices in which this occurred ([](shot-noise.md#shot-clamp)).

(pl-groups)=
### The groups

The groups are identified by the first of three rules that applies, and the rule that was used is recorded as `setup/noise_groups` in the [stats file](glossary.md#gl-statistics-file):

1. The beamlets, when this loader generated them.
2. Otherwise the particles whose five coordinates other than the phase are equal bit for bit. Copies generated by another loader have this property, and no other particles do.
3. Otherwise the particles in each [deposit](glossary.md#gl-deposit) cell of the field grid, which is the finest structure that the source term resolves.

### The quiet floor

Before the noise is imposed, the loader evaluates the quiet floor of each slice, $\max_h |b(h)|^2 N_\lambda$ over $h = 1,\ldots,b-1$, and refuses `shot_noise` for a slice in which it exceeds $0.01$, with the value in the message. The noise of a load that already has its own would otherwise be counted twice. A generated load without the quiet start has a value of the order of $N_\lambda/N_{\mathrm{part}}$, which is far above the threshold. A bunch that was made quiet outside the loader has a value at the level of rounding and is accepted.

(pl-fewer)=
### Fewer beamlets in a slice of little charge

Under the first-order kick a beamlet that represents few electrons receives less than the shot noise of those electrons, and [](shot-noise.md) derives the level as a function of the number of electrons per beamlet. For this reason, under the first-order kick and the quiet start, the sample mode does not load the same number of beamlets in every slice. A slice of $N_\lambda$ electrons is loaded with at most $N_\lambda/N_{\min}$ beamlets, where $N_{\min}$ is `beam.beamlet_min_electrons`, which is one electron by default, and with one beamlet when it contains fewer than $N_{\min}$ electrons. The charge of the slice is unchanged. The generator produces that number of base samples, and the resampler reduces its candidates to that number of base samples. [](shot-noise.md#shot-fewer) states the rule, and [](shot-noise.md#shot-min-measured) records the measurements that concern its default.

The weight method does not use the key. Under it a beamlet in which no macroparticle is assigned an electron is omitted from the load, so that a slice of few electrons contains approximately one beamlet for each electron ([](shot-noise.md#shot-weight)). In a bunch of many electrons the number of electrons that the draw assigns to one beamlet of a slice of $N_\lambda$ electrons and $n_b$ beamlets is a Poisson variable of mean $N_\lambda/n_b$. The mean number of beamlets of the slice is therefore $n_b\,(1 - e^{-N_\lambda/n_b})$, which is the curve of the sample mode in [](#fig-pl-count). Under either method, and without the noise, a slice with no charge contains no particles in the sample mode. With the key at 0 and the first-order kick every slice contains `beam.n_particle` macroparticles, which a comparison with Genesis4 requires. The case of a beamlet of less than one electron, which [](shot-noise.md#shot-clamp) treats, remains only in a slice of less than one electron, in the keep mode, and with the key at 0.

:::{dropdown} Genesis4 source
`fel_fawley_noise` is transcribed from [`ShotNoise::applyShotNoise`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Loading/ShotNoise.cpp#L34) and generalized by $n_{bl} = n_e/m \to w_g/e$ (identical for uniform weights). Genesis4 sets a group under one electron to one electron silently ([line 47](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Loading/ShotNoise.cpp#L47)). Lucifer does the same and reports the slices it happened in. Genesis4 gives every slice the same beamlets, and `fel_beamlet_count` has no Genesis4 original. The generator, the resampler and the keep mode share the code (`fel_impose_noise`). Genesis4's `importdistribution` applied the noise whether or not its `shotnoise` flag said so. Here the two switches decide. The grouping of an arbitrary bunch (`fel_group_noise`), the weight load (`fel_weight_noise`) and the closed forms of [](shot-noise.md) have no Genesis4 original.
:::

The measured levels and how they are checked are in [](validation.md#val-shot-noise-under-weights), which compares the load with the closed forms.

(sec-import)=
## The resampler

In the sample mode a bunch from a file is resampled into the slices (`fel_import_mod`). The centers of the slices are at $(i-1)\Delta s$, and $n_{\mathrm{slice}} = \mathrm{nint}(\tau_{\mathrm{total}}/\Delta s)$ when the number is not given. For each slice, every particle within a sampling window of length $d s_{\mathrm{len}} = \texttt{slice\_width}\cdot\tau_{\mathrm{total}}$ centered on the slice, with strict inequalities at its ends, is a candidate, and the current of the slice is obtained from the same window,

$$
  I_i = \frac{c\sum_{j\in\mathrm{window}} w_j}{d s_{\mathrm{len}}},
$$ (eq-importcurrent)

the sum being over the weights of the candidates.

(pl-window)=
### The sampling window

The key `beam.resample.slice_width` states the length of the window as a fraction of the length of the bunch, as in Genesis4, and a stated value is kept. Where the input file does not state it, the length is derived from the density of the bunch,

$$
  d s_{\mathrm{len}} = \max\bigl( \Delta s,\; \min( W_q,\; 0.01\,\tau_{\mathrm{total}} ) \bigr),
$$ (eq-pl-window)

where $W_q$ is the shortest length that contains 3.5 percent of the charge, which is that length where the bunch is densest. The key is then assigned the fraction that corresponds to this length.

The length of the window is a compromise. The moments of a slice are those of its candidates, so that their statistical error decreases with the number of candidates and hence with the length. The energy of the candidates is used without regard to their positions in the window, so that a chirp of the energy is loaded as energy spread. For a chirp $d\delta/ds$ that is constant over a window of length $W$, the variance of the relative energy deviation $\delta$ of a slice becomes $\sigma_\delta^2 + (W\,d\delta/ds)^2/12$. A maximum of the current that is shorter than the window is lowered, as Eq. [](#eq-el-peak) gives.

A fraction of the length $\tau_{\mathrm{total}}$ alone, which is the rule of Genesis4, makes the window depend on the first and the last particle of the file. A long tail that contains little charge lengthens the window in the dense part of the bunch, and the chirp of the dense part over that window may then exceed its energy spread. The length $W_q$ does not depend on the extent of a tail. For a Gaussian bunch of rms length $\sigma$ the two lengths are nearly equal: $W_q$ is $0.088\,\sigma$, and a file of 100,000 particles has a length of approximately $9\,\sigma$. The lower limit of one slice ensures that every particle of the bunch lies in a window. The part of the charge was chosen by measurement: the window gave the emittance, the energy spread and the radiated energy of a Gaussian bunch that a hundredth of its length gives, and it restored the energy spread and the radiated energy of a bunch with a chirp and a tail ([](#val-sampling-window)).

The same length is used for every slice. A window that contains fewer than 1000 particles of the bunch at its densest is reported by a warning, since the current of a slice then has a statistical error of more than about 3 percent.

### The particles of a slice

The set of candidates is reduced to $n_{\mathrm{part}}/b$ base samples by random deletion, or is enlarged by an interpolation in phase space. The interpolation normalizes the five coordinates $(\gamma,x,y,\hat p_x, \hat p_y)$ to zero mean and unit rms value, selects a parent at random, and finds the nearest of the original particles under a metric in which the weight of each coordinate is a new random number. The child is placed at the midpoint of the two, displaced in each coordinate by the difference multiplied by a number uniform in $[-1,1]$. The phase $\theta$ is then assigned uniformly over one spacing of the beamlet and repeated in $b$ copies, and the noise of [](#sec-noise) is imposed with $n_e = \mathrm{nint}(I\lambda_0\,\texttt{n\_wavelength}/(e c))$.

The quantities $p_x$ and $p_y$ of the file are slopes, and the conversion from slope to momentum, $\hat p = x'\gamma$, is made when a particle is copied into the set of candidates. No matching or centering transformation is applied, since a Bmad lattice contains its optics and `init_beam_distribution` generates matched bunches. A bunch of zero charge is refused.

The keys `beam.resample.n_particle_per_slice` and `beam.resample.beamlet_size` belong to the validation route of the resampler, `beam.resample.use_beam_init`. On that route the resampler is given a bunch that Bmad generated, so that it can be compared, on a known bunch, with Genesis4 importing the same file. On the ordinary route the two numbers are `beam.n_particle` and `beamlet_size`, which the generator also uses.

A bunch is written as a distribution file of Genesis4 under `beam.write_genesis_dist`, with the columns `t`, `p`, `x`, `xp`, `y` and `yp` and the total charge, and as an openPMD file under `beam.write_openpmd_file`. The column `t` of the distribution file is the arrival time of the particle relative to the reference, $t - t_{\mathrm{ref}} = \tau/c$. Genesis4 forms the position $s = -ct$ from it, which is the position defined in [](#sec-loading), so that the two programs assign the same particles to the same sampling windows. The same holds for a distribution file that another program writes with the arrival time in this column. The input file has no key for the reference energy of the bunch, which is the energy `e_tot` of the lattice.

:::{dropdown} Genesis4 source
`fel_import_bunch` is transcribed from [`SDDSBeam::init`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/SDDSBeam.cpp#L58) (window, current, ordering), [`removeParticles`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/SDDSBeam.cpp#L606), [`addParticles`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/SDDSBeam.cpp#L471) and [`distance`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/SDDSBeam.cpp#L590). Slice centers are from [`Time::getPosition`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/GenTime.cpp#L98). The slice current is the weighted generalization of Genesis4's count$\cdot dQ$, and $\hat p = \gamma x'$ is kept as Genesis4 has it. Genesis4's `match` and `center` transforms have no counterpart here. Its `align*` inputs are parsed but unused in Genesis4, and are not transcribed. Genesis4 reads a `shotnoise` flag for the import and does not consult it, and imposes the noise on every slice of nonzero current. Here the noise follows `beam.shot_noise`, as on every other load. The derived sampling window (`fel_sampling_window`) has no Genesis4 original. The `one4one` import of Genesis4 is not transcribed in the resampler, since a particle with a weight of its own makes it unnecessary. The keep mode and the generated bunch have no Genesis4 original.
:::

The measured levels and how they are checked are in [](validation.md#val-distribution-import-a-bunchstruct).

(pl-evidence)=
## Where the load is measured

This page contains no result of a run. The measurements that concern the load are recorded on the pages of their subjects.

| subject | record |
|---|---|
| the number of beamlets in a slice and the size of a beamlet | [](shot-noise.md#shot-count-measured), [](shot-noise.md#shot-size-measured) |
| the rule of fewer beamlets in a slice of little charge | [](shot-noise.md#shot-min-measured) |
| the imposed noise compared with the closed forms, and the spectrum of a loaded bunch | [](shot-noise.md#shot-measured), [](shot-noise.md#shot-spectrum) |
| the derived sampling window of the resampler | [](validation.md#val-sampling-window) |
| the electrons mode: its memory, its run time and its comparison with the weight load | [](electrons-mode.md#el-measured) |
| the electrons drawn from a file: the kernel, the sampling window and the comparison with Genesis4 | [](electrons-mode.md#el-file-measured) |
| the checks of the keep mode, of the resampler and of the imposed noise | [](validation.md#val-the-load-path), [](validation.md#val-distribution-import-a-bunchstruct), [](validation.md#val-shot-noise-under-weights) |
| the radiation that migration adds to a load of beamlets | [](migration.md#mig-measured) |
