---
title: "The electrons mode: one particle for every electron"
short_title: Electrons mode
tags: [explanation, record]
---

The [load](glossary.md#gl-load) of a run ordinarily represents the electrons of a [slice](glossary.md#gl-slice) by a much smaller number of [macroparticles](glossary.md#gl-macroparticle), on which the [shot noise](glossary.md#gl-shot-noise) of the beam is imposed ([](shot-noise.md)). With `beam.load_mode = "electrons"` the load instead contains one particle for every electron of the bunch. Every particle has coordinates and a phase of its own, there are no [beamlets](glossary.md#gl-beamlet), and the shot noise is a property of the load. The electrons are generated from the description of the bunch or from the particles of a bunch file.

The page has two parts. The first describes the mode: the load from a described bunch ([](#el-load)) and from a file ([](#el-file)), the keys that the mode does and does not use ([](#el-keys)), the number of particles and the memory that they occupy ([](#el-size)), the run time ([](#el-time)) and the limits of the mode ([](#el-scope)). It follows from the method and from the sizes of the arrays of the program, and it contains no result of a run. The second part, [](#el-measured), records what was measured on the examples of the repository, and its numbers belong to those examples and to the machines named there.

(el-load)=
## The load

The charge $Q$ of the [window](glossary.md#gl-window) is counted as the nearest whole number of electrons, $N = \mathrm{nint}(Q/e)$, and every particle has the weight $Q/N$, which differs from $e$ by at most one part in $2N$. The loaded charge is therefore $Q$ exactly.

The numbers of electrons in the slices are one multinomial draw. The slices are taken in order, and slice $i$, whose charge $Q_i$ follows from the current profile of the bunch ([](#sec-loading)), receives a binomial share of the electrons not yet assigned, with a probability equal to $Q_i$ divided by the charge not yet loaded. The numbers $N_i$ sum to $N$, and each fluctuates about its mean as the number of electrons in a slice of a real bunch does. Each electron is then assigned four transverse coordinates from the Gaussian distribution matched to the Twiss parameters of the lattice, an energy from the Gaussian distribution of width `sig_pz`, and a phase distributed uniformly over the $2\pi\,\texttt{n\_wavelength}$ of its slice. The current is taken as uniform within a slice, as it is in the other modes.

No two particles share a coordinate. For $N_i$ independent phases

$$
  \Bigl\langle \Bigl|\sum_{j=1}^{N_i} e^{-ik\theta_j}\Bigr|^2 \Bigr\rangle = N_i
$$ (eq-electrons-noise)

at every wavenumber $k$ for which $k\,\texttt{n\_wavelength}$ is a nonzero integer. The bunching of a slice consequently has the mean square $1/N_i$ at the fundamental and at every harmonic, which is the shot noise of $N_i$ electrons ([](shot-noise.md#shot-real)). No noise is imposed on the load.

Each slice takes its random numbers from a state of its own, which is seeded by `run.ran_seed` and the index of the slice. The slices are loaded in threads, and the load does not depend on the number of threads.

(el-file)=
## A bunch from a file

With `beam.position_file` the bunch is a file of particles, each of which ordinarily represents many electrons. The electrons of each slice are then drawn from the distribution that the particles of the file near the slice describe ([](#fig-el-file)). The number of electrons of the load is that of the charge of the file, and it does not depend on the number of particles of the file.

:::{figure} figures/electrons-file.svg
:label: fig-el-file
:width: 85%
:alt: A plot of the relative momentum deviation against the arrival coordinate. Points that rise from the lower left to the upper right are the particles of a file. A shaded band of length W about the position s_i contains the points that are the candidates of the slice, and a straight line through them is the linear fit. A narrower band of length Delta s at the center is the slice, and it contains many small points, the electrons, scattered about the line.
The draw of the electrons of one slice from the particles of a file, in the plane of the arrival coordinate $\tau$ and the relative momentum deviation $\delta$. The particles within the sampling window of length $W$ about the center $s_i$ of the slice are its candidates. The line is the linear fit of $\delta$ of the candidates against $\tau$. Each electron takes the deviation of one candidate from the line, is displaced by the kernel where one is set, and is placed about the line at a uniform position within the slice of length $\Delta s$. The spread of the electrons about the line is that of the candidates, and the variation of the line over the part of the window outside the slice does not enter the slice. The figure is a schematic. Every count in it is for the picture, and the positions were drawn at random.
:::

### The candidates and the numbers of electrons

Let particle $j$ of the file have the arrival coordinate $\tau_j$ of Eq. [](#eq-kinematics) of [](#sec-chart), the weight $w_j$, and the five coordinates $\mathbf{u}_j = (x, p_x/p_0, y, p_y/p_0, \delta)$. The slices are placed as the keep mode places them ([](#sec-keep)): from the latest particle, or with the bunch centered in a stated window. The index of a slice increases toward the head of the bunch, that is toward smaller $\tau$. The candidates of slice $i$, whose center has the arrival coordinate $s_i$, are the particles of the sampling window,

$$
  C_i = \{\, j : |\tau_j - s_i| < W/2 \,\}, \qquad Q_i = \sum_{j \in C_i} w_j .
$$ (eq-el-candidates)

The charge $Q$ of the particles inside the window of the run is counted as $N = \mathrm{nint}(Q/e)$ electrons of weight $Q/N$, as for a described bunch. The numbers $N_i$ of electrons in the slices are one multinomial draw of the $N$ electrons with the probabilities $Q_i/\sum_k Q_k$. The current of the load is therefore that of the file averaged over the length $W$, and the loaded charge is $Q$ exactly.

### The draw of one electron

A correlation of a coordinate with the arrival time over the window, such as the chirp of the energy, would add to the spread of that coordinate in the slice if the candidates were taken as they are. Each coordinate of the candidates is therefore fitted by a linear function of the arrival coordinate, by least squares with the weights $w_j$,

$$
  \mathbf{u}_j = \mathbf{a}_i + \mathbf{b}_i\,(\tau_j - s_i) + \mathbf{r}_j , \qquad j \in C_i ,
$$ (eq-el-fit)

and the draw is made from the residuals $\mathbf{r}_j$. A window of fewer than three candidates has $\mathbf{b}_i = 0$. Let $S_i$ be the covariance of the residuals with the weights $w_j$, and $L_i$ its Cholesky factor, $S_i = L_i L_i^{T}$. An electron of the slice selects a candidate $j$ with the probability $w_j/Q_i$ and receives the coordinates

$$
  \mathbf{u} = \mathbf{m}_i + \mathbf{b}_i\,(\tau - s_i) + c_i\,\frac{\mathbf{r}_j + h\,L_i\,\mathbf{g}}{\sqrt{1+h^2}} , \qquad c_i^2 = \frac{n_{\mathrm{eff}} - q_i}{n_{\mathrm{eff}} - p} ,
$$ (eq-el-draw)

where $\tau$ is the arrival coordinate of the electron, which is distributed uniformly over the slice, $\mathbf{m}_i$ is the mean of the slice, which Eq. [](#eq-el-mean) gives, $\mathbf{g}$ is five independent normal numbers of unit variance and $h$ is the width of the kernel in units of the rms values of the candidates. The last term is the simulation from a kernel estimate of the density with a Gaussian kernel of covariance $h^2 S_i$, which requires no evaluation of the estimate ([Silverman 1986](references.md#ref-silverman)). The kernel alone would increase the covariance to $(1+h^2)S_i$, and the division by $\sqrt{1+h^2}$ restores it. The term $\mathbf{b}_i(\tau - s_i)$ gives the electron the mean of the fit at its own arrival coordinate, so that the variation of a mean along the slice is loaded. It contributes the covariance $\mathbf{b}_i\mathbf{b}_i^{T}\Delta s^2/12$ to the slice.

The factor $c_i$ accounts for the parameters of the fit. The fit takes $p$ parameters of each coordinate from the candidates, the mean and the slope, so that $p = 2$, or $p = 1$ where no slope is fitted. The expectation of $S_i$ is therefore less than the covariance of the distribution that the candidates sample by the factor $(n_{\mathrm{eff}} - p)/n_{\mathrm{eff}}$, where $n_{\mathrm{eff}}$ is the effective number of candidates of Eq. [](#eq-el-kernel). The statistical error of the slope adds to the slice, in the mean, the part $q_i/n_{\mathrm{eff}}$ of that covariance, where $q_i = \Delta s^2/(12\,\sigma_\tau^2)$ and $\sigma_\tau^2$ is the variance of the arrival coordinates of the candidates, so that $q_i = \Delta s^2/W^2$ for a window that the candidates fill uniformly. With the factor $c_i$ of Eq. [](#eq-el-draw), the covariance of the electrons of a slice, $\Sigma_i = c_i^2 S_i + \mathbf{b}_i\mathbf{b}_i^{T}\Delta s^2/12$, has as its expectation that of the bunch over the slice. The difference $n_{\mathrm{eff}} - p$ is taken as not less than 1. Where $q_i > n_{\mathrm{eff}}/2$, the candidates occupy a small part of the slice and do not determine the slope over it. The term $\mathbf{b}_i(\tau - s_i)$ is then omitted, and $q_i = 0$. The mean of the electrons of a slice is thus $\mathbf{m}_i$ and their covariance is $\Sigma_i$, for any $h$. The phase of the electron within the slice is $2\pi\,\texttt{n\_wavelength}\,(s_i - \tau + \Delta s/2)/\Delta s$, which increases toward the head and is distributed uniformly over the $2\pi\,\texttt{n\_wavelength}$ of the slice, so that Eq. [](#eq-electrons-noise) holds as it does for a described bunch.

The value $\mathbf{a}_i$ of the fit at the center of the slice is the mean of the coordinate over the window, whereas the mean of the electrons of the slice is to be the mean of the coordinate over the slice. Let $\mathbf{f}(\tau)$ be the mean of a coordinate along the bunch. To the second order in the lengths, its mean over the window is $\mathbf{f} + \mathbf{f}''W^2/24$ and its mean over the slice is $\mathbf{f} + \mathbf{f}''\Delta s^2/24$, and the amplitude of a modulation of wavenumber $k$ is multiplied by $\sin(kW/2)/(kW/2)$ in the first and by $\sin(k\Delta s/2)/(k\Delta s/2)$ in the second. Let $\mathbf{a}_i^{-}$ and $\mathbf{a}_i^{+}$ be the values, at their own centers, of the lines fitted to the particles of the windows centered at $s_i - W$ and at $s_i + W$. Their second difference is $\mathbf{f}''W^2$ to the same order, and the mean of the slice is taken as

$$
  \mathbf{m}_i = \mathbf{a}_i - \frac{1}{24}\left( 1 - \frac{\Delta s^2}{W^2} \right)\left( \mathbf{a}_i^{+} - 2\,\mathbf{a}_i + \mathbf{a}_i^{-} \right) .
$$ (eq-el-mean)

This is the mean over the slice with an error of the fourth order: the amplitude of the modulation in $\mathbf{m}_i$, in units of that of its mean over the slice, is $1 - (1 - r^2)(9 - r^2)(kW)^4/1920$ with $r = \Delta s/W$. For a period of 8 windows and a slice much shorter than the window this is 0.998, where the line alone gives 0.974. For a window of one slice, $\mathbf{m}_i = \mathbf{a}_i$ is the mean over the slice. The three windows contain different particles, so that the standard error of $\mathbf{m}_i$ is that of $\mathbf{a}_i$ multiplied by a factor that is at most $\sqrt{(13/12)^2 + 2/24^2} = 1.085$. A polynomial of the second degree fitted over the one window removes the same term, with a standard error of its value at the center that is 1.5 times that of $\mathbf{a}_i$. The statistical error of the means of the windows lowers the gain, and the two forms were compared by measurement for that reason ([](#el-forms)): the polynomial of the second degree lowered the radiated energy of a bunch without such a variation by about one percent, and Eq. [](#eq-el-mean) by less than a tenth of a percent. Where one of the two neighboring windows contains fewer than three particles, $\mathbf{m}_i = \mathbf{a}_i$.

The candidate is found by a bisection of the cumulative charge of the particles, which are sorted once by their arrival coordinate. The number of operations for one electron therefore increases as the logarithm of the number of candidates. Each slice has a random state of its own, as in [](#el-load), and the slices are loaded in threads.

The draw reproduces the first and second moments of the candidates, and the linear dependence of the first moments on the arrival time from one slice to the next. Three properties of the file are altered. A dependence of a mean on the arrival time that is not linear over the window contributes to the spread of the slice. Structure of the distribution that is narrower than $h$ times its rms value is smoothed. Since the kernel is Gaussian, the excess kurtosis of each coordinate is reduced by the factor $(1+h^2)^{-2}$.

### The width of the kernel

The width is

$$
  h = \kappa \left( \frac{4}{3\,n_{\mathrm{eff}}} \right)^{1/5}, \qquad n_{\mathrm{eff}} = \frac{\bigl(\sum_{j\in C_i} w_j\bigr)^2}{\sum_{j\in C_i} w_j^2} ,
$$ (eq-el-kernel)

where $\kappa$ is the key `beam.electrons_smoothing`. The default is $\kappa = 0$, for which there is no kernel: each electron has the residual of a candidate multiplied by $c_i$, and the electrons of a slice are a sample, with replacement, of the candidates of its window. For $\kappa = 1$ the width is that which minimizes the mean integrated square error of the estimate of a Gaussian density in one coordinate ([Silverman 1986](references.md#ref-silverman)), and it is 0.27 for 1000 candidates of equal weight. The corresponding width for a density in five coordinates, $(4/7n)^{1/9}$, is 0.44 at that number.

The kernel of Eq. [](#eq-el-draw) has the covariance of all the candidates of the window, and it preserves that covariance. It does not preserve a part of the distribution that is narrower than the whole. Let the candidates consist of a core of covariance $S_c$ and of a halo, and let the covariance of all of them be $S = q\,S_c$ with $q > 1$. An electron that selects a candidate of the core is displaced from it with the covariance $h^2 S$, so that the covariance of those electrons is

$$
  S_c' = \frac{1 + q\,h^2}{1 + h^2}\; S_c ,
$$ (eq-el-core)

which exceeds that of the core. With a tenth of the particles in a halo three times as wide as the core in every transverse coordinate, $q = 1.8$, and at $h = 0.25$ the emittance of the core is increased by 4.7% in each plane. The gain is determined by the core of the beam, and the radiated energy of such a bunch on a seeded line was found to be lower with $\kappa = 1$ than with no kernel by an amount of the order of ten percent ([](#el-forms)). The increase depends on the number of candidates of a window, which the derived window holds near 1000, and not on the number of particles of the file, so that a file of more particles does not remove it. With no kernel the load differs from the bunch by the sampling error of the file alone ([](#el-file-error)), which decreases as the number of its particles increases. The default is no kernel for that reason.

A kernel reduces the statistical error of the density of the electrons in one coordinate, which without a kernel is that of the sample of candidates ([](#el-kernel)). For a Gaussian bunch on a seeded line it reduces the scatter of the radiated energy from one file to another, and the mean of the radiated energy changes by less than half a percent with its width ([](#el-files), [](#el-forms)). The width for one coordinate was compared in those measurements with the width for five coordinates and with a width taken from the distance of a candidate to its neighbors.

### The sampling window

The length $W$ is the key `beam.electrons_window`, in meters. A stated length shorter than one slice is refused, since the particles between the windows of two slices would enter no draw. A longer window contains more candidates, so that the moments of a slice have a smaller statistical error, and it averages the current and the moments of the bunch over a greater length. When the key is not set, the window is derived from the file. Let $W_n$ be the shortest length that contains 1000 particles of the file, which is the length of 1000 particles where the bunch is densest, and let $L_c = \lambda_0/(4\pi\rho)$ be the cooperation length of [](#sec-window), with the one-dimensional Pierce parameter $\rho$ evaluated from the first FEL element and from the current and the rms size of the file over the stretch of length $W_n$ that holds the most charge. Where $L_c$ is shorter than $W_n$, the current of that stretch is a mean below the peak of the bunch, and $\rho$ and $L_c$ are evaluated again over a stretch of length $L_c$, in three evaluations at most. Then

$$
  W = \min\bigl( \max(W_n, \Delta s),\; \max(L_c, \Delta s) \bigr) .
$$ (eq-el-window)

A window of 1000 candidates determines the current of a slice to 3% and each of its variances to 4.5%, as the standard errors of a sample of that size. The cooperation length is the length over which the radiation averages the properties of the beam, so that a longer window would remove from the load a variation of the bunch to which the gain responds. Where the cooperation length limits the window, the file has fewer than 1000 particles in that length, and a warning states their number. For a file of 1000 particles or fewer, $W_n$ is the length of the bunch, and a warning states the number of its particles where the cooperation length does not limit the window. The number 1000 and the limit were examined by measurement on bunches a few cooperation lengths long ([](#el-window)): the derived window gave the gain of a window of one slice, a window of a cooperation length or more lowered it as the averaging of the current does, and the scatter of the gain from one file to another followed the number of particles of the file and not the length of the window ([](#el-files)).

The length $W_n$ is taken where the bunch is densest, and one length is used for every slice. By Eq. [](#eq-el-candidates) the current of the load is that of the file averaged over $W$, so that a maximum of the current that is narrower than the window is lowered. The peak of a Gaussian maximum of rms length $\sigma$, averaged over a length $W$, is multiplied by

$$
  \sqrt{2\pi}\;\frac{\sigma}{W}\;\mathrm{erf}\!\left( \frac{W}{2\sqrt2\,\sigma} \right) ,
$$ (eq-el-peak)

which is 0.99 for $W = \sigma/2$ and 0.79 for $W = 2.5\,\sigma$. A length of 1000 particles that is taken in a part of the bunch of lower current is longer than $W_n$ in the ratio of the two currents, and a window of that length lowers a narrow maximum accordingly. With the window of the densest part, a slice of lower current has fewer than 1000 candidates, in proportion to its current. The sampling error of the load is not increased by this, since it is determined by the particles of the file and not by the candidates of a window ([](#el-file-error)).

The derived length and the width of the kernel at the slice of the greatest charge are printed in the header of the run, and are recorded as `params/beam/electrons_window`, `setup/electrons_window_particles` and `setup/electrons_kernel_width` of the [stats file](glossary.md#gl-statistics-file).

(el-file-error)=
### The sampling error of a file

A file of $M$ particles is one sample of the bunch that it represents. The draw reproduces the distribution of the candidates of each window, and with it the departure of the sample from the bunch: the statistical errors of the current, of the means and of the covariance of a window, and the departure of the form of the distribution from that of the bunch at given second moments. The radiated energy of the load therefore differs from that of the bunch by an amount that varies from one file to another. The windows of the slices divide the same $M$ particles among them, and a longer window enters each particle in the draw of more slices without adding a particle, so that this error is determined by $M$ and not by $W$.

The error has a scatter between files and a mean over files. Let $F$ be a quantity of the run, and let $\theta_a$ be the properties of the beam to which it responds over a length of the bunch: the current, the means and the second moments. In the file each of them has a statistical error of zero mean, and the covariances of these errors are in inverse proportion to the number of particles of the file in that length. To the second order in the errors,

$$
  \langle F \rangle - F(\theta) = \frac12 \sum_{a,b} \frac{\partial^2 F}{\partial\theta_a\,\partial\theta_b}\; \mathrm{cov}(\theta_a, \theta_b) ,
$$ (eq-el-error-mean)

where the average is over files. The scatter of $F$ between files therefore decreases as $M^{-1/2}$, and the departure of its mean from the value of the bunch as $M^{-1}$. An average over files or over seeds does not remove the departure of the mean. It is large in units of $F$ where $F$ is near an extremum with respect to the properties of the beam, and where $F$ is a difference of larger quantities.

The scatter was measured on two seeded lines for Gaussian bunches a few cooperation lengths long ([](#el-files)). The scatter over the seeds of one file is that of the bunch loaded from its description, so that the remainder of the scatter of the loads from files is that between the files. The standard deviation of the radiated energy between files decreases approximately as $M^{-1/2}$ and is of the order of a few percent for files of some tens of thousands of particles. The larger part of it is carried by the form of the distribution beyond its second moments: the statistical errors of the mean and of the covariance of a window change the radiated energy by a few tenths of a percent each, with opposite signs.

The mean was measured on the same lines for the Gaussian bunch and for four other forms: a flat current with sharp edges, a horn one cooperation length long on a pedestal, a transverse halo, and an energy modulated with a period of two cooperation lengths ([](#el-forms)). Each form was compared with a file of the same bunch in which every particle is one electron. For files of some tens of thousands of particles the radiated energy of the Gaussian bunch and of the flat current, and the greatest power of the horn, were those of the reference within a standard error of half a percent to one percent. Three departures of the mean were found, and each decreased as the number of particles of the file increased. The parts of a bunch that absorb a seed, which are those of low current, absorbed less by one to three percent. The bunch with the modulated energy radiated more by a few percent. The bunch with the halo radiated less by some tenths of a percent, which is the effect on the gain of the statistical error of the means of a window. The numbers of candidates that the header of a run states do not measure these departures, which depend on the form of the bunch and on the quantity.

A kernel replaces the form of the distribution of the candidates by a smoother one. For a Gaussian bunch it reduces the scatter from one file to another, and in the measurement it removed one half or more of the departure of the energy absorbed ([](#el-forms)). For a bunch that is not Gaussian it removes structure that the file contains ([](#el-kernel)): the radiated energy of the bunch with the halo was lower by about a tenth with the kernel of $\kappa = 1$, at any number of particles of the file. The error of a load with no kernel decreases as the file gains particles, and the error that the kernel introduces does not, so that the default is no kernel. At a given width of the kernel the scatter decreases only with the number of particles of the file.

### A file of single electrons

A file in which each particle is already one electron is not drawn from. Its particles are retained at their own coordinates, as in the keep mode without the [quiet start](glossary.md#gl-quiet-start). Such a file is recognized by its weights: the charges are equal, and their sum is as many electrons as there are particles.

:::{dropdown} Sources
`load_electrons_from_bunch`, `window_bounds`, `window_moments` and `window_mean` of `src/fel_init_mod.f90` have no Genesis4 original. Under its `one4one` option Genesis4 imports a distribution in [`SDDSBeam::init`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/SDDSBeam.cpp#L58): the number of particles of a slice is the charge of the sampling window rounded to a whole number of electrons, and the candidates are enlarged to that number by [`addParticles`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/SDDSBeam.cpp#L471), the interpolation of [](#sec-import), which examines every candidate for every added particle. Here the numbers are drawn, the kernel is that of Eq. [](#eq-el-draw), and the linear fit of Eq. [](#eq-el-fit) has no counterpart in Genesis4. The removal and restoration of a correlation with the arrival time is that of Qiang et al., who use a cubic spline for the energy alone and a uniform kernel of stated size ([Qiang et al. 2009](references.md#ref-qiang-2009)).
:::

(el-keys)=
## The keys of the mode

The keys of the beamlets and of the imposed noise have no meaning in this mode. A value other than the default in `beam.n_particle`, `quiet_start`, `beamlet_size`, `beamlet_min_electrons` or `shot_noise_method` is refused, and `shot_noise` is not read. The two keys of the draw from a file are refused where no file is drawn from. The file `<out_root>.resolved.toml` of a run states every key at its default, and is accepted as the input file of the same run.

The transverse grid, the step and the window are derived as in the other modes ([](input-reference.md)).

| key | in the electrons mode |
|---|---|
| `beam.load_mode` | `"electrons"` |
| `beam.bunch_charge` | Determines the number of particles, $6.24\times10^{6}$ per pC. |
| `beam.position_file` | Names a bunch file from which the electrons are drawn ([](#el-file)). |
| `beam.electrons_window` | The length of the sampling window of a bunch file, derived when it is not set. |
| `beam.electrons_smoothing` | The width of the kernel of the draw from a bunch file, as a multiple of Eq. [](#eq-el-kernel). |
| `run.ran_seed` | Seeds the numbers of electrons in the slices and the state of every slice. |
| `run.write_final_beam` | False unless it is set, since the beam file at the exit would contain every electron. |
| `run.migrate` | Moves an electron to the neighboring slice when its phase leaves its own ([](#el-migration)). |

(el-migration)=
### Migration

A particle of this load is one electron, so that a move to the neighboring slice separates no beamlet, and the radiation that [migration](glossary.md#gl-migration) adds to a load of beamlets ([](#sec-migration)) does not arise. The pass runs in threads. It leaves in every slice the particles that a serial scan of the slices in order leaves there, in the same order, so that a result does not depend on the number of threads.

(el-size)=
## The number of particles and their memory

The number of particles is the charge of the window divided by the elementary charge, $N = Q/e$, which is $6.24\times10^{6}$ per pC. It does not depend on the grid, on the number of slices or on any other key.

On the host a particle occupies 64 bytes: six coordinates and a weight in FP64, and a label of 8 bytes that follows the particle. A slice is allocated with a margin of one sixteenth for the particles that migrate into it, so that the particles of a run occupy 68 bytes per electron.

On the [device](glossary.md#gl-device), `run.device = "metal"`, a particle occupies 32 bytes: five coordinates and a weight in [FP32](glossary.md#gl-fp32), and a phase held as an 8-byte integer. The device allocates every slice at the number of particles of the largest slice, so that its memory is 32 bytes times the number of slices times that number. This equals 32 bytes per electron for a uniform current and exceeds it otherwise. The host retains its own particles during a run on the device, together with 8 bytes per particle for the phase of the previous step. The memory of the device is therefore required in addition to that of the host and does not replace it.

| charge in the window | particles | host, FP64 | device, FP32 |
|---|---|---|---|
| 0.1 pC | $6.24\times10^{5}$ | 0.0424 GB | 0.0200 GB |
| 1 pC | $6.24\times10^{6}$ | 0.424 GB | 0.200 GB |
| 10 pC | $6.24\times10^{7}$ | 4.24 GB | 2.00 GB |
| 100 pC | $6.24\times10^{8}$ | 42.4 GB | 20.0 GB |
| 1000 pC | $6.24\times10^{9}$ | 424 GB | 200 GB |

:::{figure} figures/electrons-memory.svg
:label: fig-electrons-memory
:width: 80%

The memory of the particles as a function of the charge in the window, at 68 bytes per electron on the host and at 32 bytes per electron on the device for a uniform current. The upper axis is the number of particles. The broken line is at $2^{31}-1$ particles, 344 pC, above which a beam file and an element wake are refused. `docs/figures/electrons_memory_figure.py` draws the figure and prints the table.
:::

Two further quantities of memory increase with the number of particles. In an [interlude](glossary.md#gl-interlude) each thread converts one slice at a time to a Bmad bunch of 224 bytes per particle, and retains the bunch of the largest slice that it has converted. The memory of the interludes is therefore at most 224 bytes times the number of threads times the number of particles of the largest slice. The beam file at the exit, where it is requested, is written through a Bmad bunch of 224 bytes per particle that contains the whole window.

A Bmad bunch is indexed by a default integer. A beam file, and an element wake of Bmad, which requires the whole window as one bunch ([](#sec-seamwake)), are therefore refused above $2^{31}-1$ particles, which is 344 pC. The tracking itself counts particles in 8-byte integers and has no such limit.

The memory of the field, of the record of the run and of the [escaped field](glossary.md#gl-bank) is that of the other modes and does not depend on the number of particles.

(el-time)=
## The run time

The particle push, the deposit of the source and the statistics pass over every electron at every step, and every interlude and every migration pass does so once. The solve of the field that follows the deposit is that of the other modes: its operation count depends on the grid and on the number of planes of the field, and not on the number of particles. The program times the deposit and the solve together as the field solve. The measured division of the [walk](glossary.md#gl-walk) among these phases is given for one example in [](#el-measured).

(el-threads)=
### The current profile and the threads

Each slice is advanced by one thread, and the threads divide the slices of the window among themselves. In the push, the deposit, the statistics and an interlude the time of a slice is proportional to the number of its particles. In this mode that number is the number of electrons of the slice, so that the time of a slice follows the current. In the sample mode every slice holds nearly the same number of macroparticles, and in the keep mode a slice holds the particles of the file that lie within it.

The loops over slices that pass over the particles are scheduled according to the numbers of particles of the slices. Under the static schedule of OpenMP each thread takes one block of adjacent slices, and the loop lasts as long as the block of the most particles. Under the dynamic schedule a thread takes the next slice of the window whenever it has finished one. The program evaluates for both schedules the share of the threads that is kept at work, with the time of a slice taken as proportional to its number of particles, and selects the dynamic schedule where its share exceeds 1.05 times that of the blocks. A window of uniform current therefore keeps the static schedule, under which a thread advances the same slices at every step, and a bunch whose current falls toward the ends of the window is advanced under the dynamic schedule. The selection is repeated after every migration pass that moves a particle. The stats file records it as `timing/slice_schedule`, and the two shares as `timing/slice_share_static` and `timing/slice_share_dynamic`. Where the environment variable `OMP_SCHEDULE` is set, the loops follow it in place of the selection. The loops over the planes of the field alone, such as those of the [spectral propagator](glossary.md#gl-propagator) and of the diffraction of the field in a break, keep the static schedule.

The result of a run does not depend on the schedule or on the number of threads. A slice is advanced from its own particles and its own plane of the field, and every sum over slices that enters a result is formed after the loop in the order of the slices.

One slice is advanced by one thread, so that a loop lasts at least as long as its largest slice. With $T$ threads, $N$ particles in the window and $N_{\max}$ in the largest slice, no schedule keeps more than the share

$$
\eta = \min\left(1, \frac{N}{T\,N_{\max}}\right)
$$ (eq-el-share)

of the threads at work. For a Gaussian bunch in a window of $n$ slices that extends to $a$ rms lengths on either side of its center,

$$
\frac{N}{N_{\max}} = \frac{\sqrt{2\pi}\,\operatorname{erf}(a/\sqrt{2})}{2a}\,n ,
$$ (eq-el-share-gauss)

which is $n/3.2$ at $a = 4$. Such a window keeps all of the threads at work only where it has more than $3.2\,T$ slices, and with fewer slices a loop lasts as long as its largest slice. Under the static schedule the share is the ratio of the mean number of particles of a block to the largest. For blocks of many slices that ratio tends to the ratio of the mean current of the window to its peak current, which is $1/3.2$ in the same window. In a window of uniform current the largest block holds $\lceil n/T\rceil$ slices, so that either schedule keeps the share $n/(T\lceil n/T\rceil)$ of the threads at work, which is 0.78 for 300 slices on 128 threads. The two schedules are compared by measurement in [](#el-threads-measured).

(el-scope)=
## Scope

The [validation suite](glossary.md#gl-validation-suite) tests the mode ([](validation.md#val-electron-load)): the number and the weights of the particles, the noise of [](#eq-electrons-noise) at the harmonics and between them, the independence of the slices, the refusals, the migration pass, the independence of a tracked Gaussian bunch of the number of threads and of the schedule, and the pulse energy after one undulator as a ratio to that of the weight load. For a bunch file it tests the numbers of electrons, the moments of the slices against those of the candidates, the noise, a chirped bunch, the comparison with the `one4one` import of Genesis4, and the pulse energy after one undulator against that of the described bunch.

A run is on one node, and its memory is that of [](#el-size).

With `bmad_com%radiation_fluctuations_on` the slices of an interlude are tracked one after another, so that the random numbers are taken in a fixed order.

The validation suite runs the mode on the CPU alone. No test covers it under `run.device = "metal"`.

(el-measured)=
## Measurements

The sections above describe the mode and hold for any run. This section records measurements. Every number in it was obtained on an example of the repository, on the machine and with the number of threads stated, and is revised when the example or the program changes.

### Memory and run time of `lcls_electrons`

The example [`lcls_electrons`](generated/examples/lcls_electrons.md) is the window of the example `lcls`, 30.8 pC, with 192,386,391 electrons in 300 slices over 132 m. By [](#el-size) its particles occupy 13.1 GB. The run reached 16.9 GB on 12 threads and 31.3 GB on 128, the difference being the bunches of the interludes. It is run by hand and by no test.

| phase | Apple M3 Max, 12 threads | two AMD EPYC 7763, 128 threads |
|---|---|---|
| particle push | 4330 s | 974 s |
| statistics | 1253 s | 217 s |
| field solve | 746 s | 195 s |
| interludes | 375 s | 133 s |
| walk | 6704 s | 1519 s |

The two runs gave the same exit power, pulse energy and bunching to every digit that the program prints. The conditions of the measurement, and the time of an interlude by part as a function of the number of threads, are given in [](performance.md#perf-electrons).

With `bmad_com%radiation_fluctuations_on`, where the slices of an interlude are tracked one after another, an interlude took 4.1 times as long on twelve threads.

(el-threads-measured)=
### A Gaussian bunch and a uniform current

A Gaussian bunch of $1.06\times10^{7}$ electrons in a window of eight rms lengths and 300 slices, on four undulators of the LCLS line, was compared with the same electrons at a uniform current on an Apple M3 Max on 2026-12-06. On twelve threads the walk of the Gaussian bunch takes 35.8 s under the dynamic schedule and that of the uniform current 36.7 s under the static schedule. With the static schedule the Gaussian bunch took 100.2 s, with 4.1 of the twelve threads at work in the particle push. The results of the runs are the same to the bit under both schedules. On a node of two AMD EPYC 7763 the same day, with the bunch and the window four times as long, 1200 slices, the walk of the Gaussian bunch on 128 threads takes 31.8 s under the dynamic schedule, that of the uniform current 32.1 s, and that of the Gaussian bunch under the static blocks 86.5 s. With 300 slices on 128 threads, where Eq. [](#eq-el-share) gives 94 threads, the push of the Gaussian bunch keeps 88.7 threads at work. The tables by the number of threads and by phase are in [](performance.md#perf-thread-balance).

### The migration pass

On $9.6\times10^{6}$ electrons in 96 slices, 8 passes that moved $1.9\times10^{6}$ particles took 0.054 s on twelve threads, 0.13% of the walk.

(el-compare)=
### Comparison with the weight load

The weight load of the sample mode represents the same shot noise with a number of macroparticles that does not depend on the charge ([](shot-noise.md#shot-weight)). The two loads were compared at the charge of a short window over many seeds, with a seed field, and at the full charge of a machine.

#### Start-up from noise

In the window of the example `sase`, which contains $1.8\times10^{6}$ electrons in 96 slices, the two loads were run over 48 seeds each on a 128-point grid, the weight load with 2048 macroparticles per slice. The uncertainty of each ratio is the standard error.

| position | mean pulse energy, electrons over weight load |
|---|---|
| 4 m | $1.00 \pm 0.03$ |
| 12 m | $1.00 \pm 0.05$ |
| 20 m | $0.95 \pm 0.06$ |
| 30 m | $0.87 \pm 0.09$ |
| 57 m, the exit | $0.83 \pm 0.11$ |

The pulse energy of a single seed at the exit has a standard deviation of 0.6 to 0.7 of its mean in either load. The first 16 of the seeds gave $0.63 \pm 0.13$ at the exit, and the other 32 gave $0.95 \pm 0.16$. The start-up level is therefore the same to between 3% and 5%, and the ratio at the exit is known to 11%.

#### Gain with a seed

The gain was compared without that scatter by seeding the same window with 100 MW, a power beside which the noise is small. The pulse energy of the electrons load is then within 3% of that of the weight load along the whole line and within 1.3% at the exit. It is within 2% of that of a load with no noise, at 2048 and at 32768 macroparticles per slice.

#### The full charge of LCLS

The example `lcls_electrons` is the window of the example `lcls` with its $1.9\times10^{8}$ electrons. The example `lcls` represents the same window with 2048 macroparticles per slice. Each run is one seed.

| quantity | electrons | weight load |
|---|---|---|
| particles | 192,386,391 | 614,400 |
| gain length | 3.537 m | 3.549 m |
| saturation point | 65.02 m | 65.20 m |
| largest power of a slice at saturation | 36.9 GW | 37.0 GW |
| pulse energy at the exit | 278 µJ | 285 µJ |
| power outside the split angle divided by the power inside it | $2.3\times10^{-5}$ | $6.1\times10^{-4}$ |

The gain length, the saturation point and the power at saturation agree to better than 1%, and the pulse energy at the exit to 2.5%. The power radiated at wide angles is 27 times smaller for the electrons, which are 313 times as numerous in a slice as the macroparticles of the weight load.

(el-file-measured)=
### Electrons drawn from a bunch file

The records of this section were made on 2026-12-05 for the draw of [](#el-file), with the release build of the program as of the changelog entry of that day that added the draw, GNU Fortran 15.3.0, on an Apple M3 Max. Genesis4 is version 4.6.16. The record of the kernel runs no program. The record of [](#el-files) was made on 2026-12-10 and states its own build. The record of [](#el-forms) was made on 2026-12-12 and states its own builds. The records before it were made with the draw of their day: the derived window was the median, over the particles of the file, of the length that contains 1000 of them, the default width of the kernel was that of $\kappa = 1$, the mean of a slice was the value $\mathbf{a}_i$ of the line, and the slope of the line was not carried along the slice. [](#el-forms) repeats the measurement of the Gaussian bunch with the draw of [](#el-file).

(el-kernel)=
#### The width of the kernel

The draw of Eq. [](#eq-el-draw) was measured by itself, without the program, by `docs/figures/electrons_kernel_figure.py --measure`. A distribution in five coordinates was sampled as $n$ candidates of equal weight, 400,000 electrons were drawn from the candidates, and the electrons were compared with the distribution, over 12 sets of candidates for each value. The four distributions have unit rms in every coordinate and a correlation of $x$ with $p_x$: a Gaussian, a uniform disc in $(x, y)$, a Gaussian core with a tenth of the particles in a halo three times as wide in $(x, p_x)$, and an energy with the arcsine distribution of a sinusoidal modulation convolved with a Gaussian. The measure is the error $\epsilon_1 = \int |\hat f(u) - f(u)|\,du$ of the density $\hat f$ of the electrons in one coordinate, as a histogram of 80 bins, against the density $f$ of the distribution. Four widths were compared: none, so that each electron is a copy of a candidate, the width of Eq. [](#eq-el-kernel), the width of Silverman for five coordinates, $(4/7n)^{1/9}$, and a width of each candidate equal to the distance to its fourth nearest candidate, in coordinates of unit covariance, divided by $\sqrt5$.

:::{figure} figures/electrons-kernel.svg
:label: fig-el-kernel
:width: 90%
:alt: Four panels on logarithmic axes, the error epsilon 1 from 0.007 to 1 against the number of candidates n from 30 to 10000. The panels are the Gaussian in x, the uniform disc in x, the core and halo in x, and the arcsine distribution in the energy. In every panel the error of the copies falls as the inverse square root of n, from 0.9 at 30 candidates to 0.05 at 10000. The three kernels lie below the copies at small n. On the Gaussian and on the core and halo the three kernels are close to each other, between 0.2 at 30 and 0.02 at 10000. On the disc and on the arcsine distribution the width of Silverman for one coordinate is the lowest curve from 100 candidates, and the width for five coordinates and the neighbor width cross above the copies between 1000 and 3000 candidates. A horizontal line near 0.009 in each panel is the error of 400,000 samples of the distribution itself.
The error $\epsilon_1$ of the density of the electrons in one coordinate against the number $n$ of candidates, for four distributions and four widths of the kernel. The horizontal line is the error of 400,000 samples of the distribution itself. The width of Silverman for one coordinate, which is Eq. [](#eq-el-kernel) with $\kappa = 1$, is the lowest or within the scatter of the lowest on each distribution. On the uniform disc and on the arcsine distribution the two wider kernels have a larger error than copies of the candidates above 1000 to 3000 candidates, since they smooth an edge or a maximum of the density. `docs/figures/electrons-kernel.tsv` holds every value, with the emittance, the rms energy and the kurtosis of each draw.
:::

:::{table} The error $\epsilon_1$ at $n = 1000$ candidates, in $x$ for the first three distributions and in the energy for the fourth, from `docs/figures/electrons-kernel.tsv`. The last two columns are the width of Eq. [](#eq-el-kernel) multiplied by one half and by two.
:label: tab-el-kernel

| distribution | copies | Silverman, one coordinate | Silverman, five coordinates | neighbor | $\kappa = 1/2$ | $\kappa = 2$ |
|---|---|---|---|---|---|---|
| Gaussian | 0.176 | 0.045 | 0.036 | 0.057 | 0.086 | 0.039 |
| uniform disc | 0.165 | 0.088 | 0.115 | 0.121 | 0.075 | 0.133 |
| core and halo | 0.175 | 0.058 | 0.068 | 0.049 | 0.081 | 0.064 |
| arcsine energy | 0.157 | 0.093 | 0.192 | 0.186 | 0.071 | 0.241 |
:::

The script applies the factor of Eq. [](#eq-el-draw) with $p = 1$, since the candidates have no arrival time and no slope is fitted. The emittance of $(x, p_x)$ and the variance of the energy of the electrons are then those of the candidates multiplied by $n/(n-1)$ for every width, as Eq. [](#eq-el-draw) requires. They differ from those of the distribution by the sampling error of the candidates, whose rms over the 12 sets at $n = 1000$ is between 1% and 4% for the Gaussian. The neighbor width, which differs from one candidate to the next, gave the electrons of the Gaussian a kurtosis of 3.2 to 3.6 in $x$. The width for one coordinate was therefore taken, with $\kappa = 1$: one half of it has the smaller error on the two distributions with an edge and the larger on the two without, and twice the width has more than twice the error on the arcsine distribution.

The same script enlarges the candidates by the rule of `addParticles` of Genesis4, to 8 times their number. At 1000 candidates of the Gaussian the emittance of the enlarged set was 0.94 of that of the distribution and its rms energy 0.96, as means over the 12 sets. At 300 and at 3000 candidates the emittance was 0.94 and the rms energy 0.98 and 0.97.

(el-chirp)=
#### A correlation of the energy with the arrival time

The Gaussian bunch of the `electron-load` section of the validation suite, 20,000 particles with $\sigma_z = 6$ nm and a relative energy spread of $8.8\times10^{-5}$, was given a linear chirp of 2.5 times its energy spread across 15 nm and loaded as 400,000 electrons at three sampling windows, with `run.ran_seed = 6100`. The spread is the rms over the 40 slices within $\sigma_z$ of the center of the bunch. The third column is the rms of the candidates of those slices as they are in the file, which is the spread that a draw without the fit of Eq. [](#eq-el-fit) would give.

| `beam.electrons_window` | candidates of a slice | energy spread of a slice, in units of that of the file without the chirp | the same for the candidates without the fit |
|---|---|---|---|
| 1.5 nm | 1699 | 1.006 | 1.005 |
| 5 nm | 5566 | 1.004 | 1.031 |
| 15 nm | 14340 | 1.004 | 1.187 |

With the fit the energy spread of a slice does not depend on the length of the window within 0.6%. It includes the variation of the chirp along the slice of 0.3 nm, which is $10^{-4}$ of the spread. The check holds it within 2% ([](validation.md#val-electron-load)).

(el-window)=
#### The sampling window, the number of particles of the file and the gain

The dependence of the gain on the sampling window and on the file was measured by `tests/scripts/measure_electrons_file.py` on two lines. A Gaussian bunch with a peak current of 3000 A and a normalized emittance of 0.4 µm in each plane, with no correlation among its coordinates, is tracked through the first undulators of the line with a seed of 100 MW. At that power the contribution of the shot noise is small, so that one run measures the gain of its load. The measured quantity is the radiated energy, which is the pulse energy at the exit less the energy of the seed. The bunch is loaded in the electrons mode from its description ([](#el-load)) and from files that Bmad generated from the same description. Each ratio of [](#tab-el-window) is the radiated energy of a load from a file divided by that of the load from the description with the same `run.ran_seed`, as a mean over the seeds 101 to 104 or over the first two of them.

On the [Aramis line](glossary.md#gl-aramis) of `examples/aramis.bmad` the bunch has $\sigma_z = 30$ nm, which is 1.9 cooperation lengths of 15.5 nm, the slices are 1.6 nm long, and three undulators are tracked. On the LCLS line of `examples/lcls/lcls.bmad` the bunch has $\sigma_z = 60$ nm, which is 2.9 cooperation lengths of 20.6 nm, the slices are 5.1 nm long, and five undulators are tracked. The described bunch radiates 0.188 µJ on the first line and 0.768 µJ on the second, and the rms scatter of each over the four seeds is 0.9%.

:::{table} The radiated energy of one file of 20,000 particles, in units of that of the described bunch, against the sampling window. The emittances are the slice emittances of the load, as means over the slices above half the greatest charge, in units of those of the described bunch. The last column is the described bunch with the rms length $\sqrt{\sigma_z^2 + W^2/12}$ that the window gives the current.
:label: tab-el-window

| line | $W$ | candidates of the densest slice | $h$ | seeds | radiated energy | $\epsilon_x$ | $\epsilon_y$ | described, lengthened |
|---|---|---|---|---|---|---|---|---|
| Aramis | 1.6 nm, one slice | 459 | 0.311 | 2 | 0.991 | 0.994 | 1.002 | |
| Aramis | 4.6 nm, derived | 1277 | 0.253 | 4 | 0.984 | 0.996 | 1.006 | |
| Aramis | 15.5 nm, $L_c$ | 4179 | 0.200 | 2 | 0.951 | 0.999 | 1.004 | 0.983 |
| Aramis | 62 nm, $4L_c$ | 13972 | 0.157 | 2 | 0.733 | 1.001 | 1.002 | 0.762 |
| LCLS | 5.1 nm, one slice | 715 | 0.285 | 2 | 0.995 | 0.994 | 1.003 | |
| LCLS | 9.2 nm, derived | 1273 | 0.254 | 4 | 0.995 | 0.999 | 1.003 | |
| LCLS | 20.6 nm, $L_c$ | 2795 | 0.217 | 2 | 0.986 | 0.999 | 1.006 | 0.994 |
| LCLS | 82 nm, $4L_c$ | 10151 | 0.167 | 2 | 0.904 | 1.001 | 1.004 | 0.909 |
:::

Between a window of one slice and the derived window the radiated energy differs by less than the scatter over the seeds. A window of one cooperation length lowers it by 1% to 5%, and a window of four by 10% to 27%. The described bunch whose current has the same rms length reproduces the reduction to within 3% on the first line and 1% on the second, so that the reduction is that of the averaged current. These bunches are two to three cooperation lengths long, and a longer bunch is averaged less by the same window. Every row of a line is the same file. The radiated energy of one file differs from the mean over files with a standard deviation of 2.2% on the first line and of 1.5% on the second, and the ratio of two windows on one file varies by 0.8% from file to file ([](#el-files)). The table therefore gives the dependence on the window, and the mean over files is given below.

(el-files)=
#### The sampling error of a file

A file is one sample of the bunch. The record of this subsection was made on 2026-12-10 by `tests/scripts/measure_electrons_file.py files`, on the two lines and with the seeded bunch above, with GNU Fortran 15.3.0 on an Apple M3 Max. A set is a number of files of $M$ particles that Bmad generated from the description of the bunch, file $k$ with the seed $7 + k$, each loaded in one run with `run.ran_seed` $= 200 + k$. The described bunch was run with the 32 seeds from 200 to 231. As a mean over those seeds it radiates 0.1869 µJ on the Aramis line and 0.7685 µJ on the LCLS line, and the standard deviation of its radiated energy over the seeds is 0.84% and 0.98% of the mean. The radiated energy of a set is the mean over its files divided by the mean of the described bunch, and its standard error is that of the two means. Where two sets hold the same files, their ratio is taken file by file, since the two loads of a file have the same seed, and its standard error is that of the mean of those ratios.

Two dependences among the runs were examined. A file with $k$ below 32 has the `run.ran_seed` of one run of the described bunch. Over the 32 such pairs with files of 20,000 particles the correlation of the two radiated energies is $-0.06$ on the first line and $-0.09$ on the second, so that the two means are taken as independent. The files that Bmad generates with one seed and two numbers of particles are not independent of each other: the correlation of the radiated energies of the files of 20,000 and of 80,000 particles with the same $k$ is 0.66 on the first line and 0.77 on the second. The rows of one line in [](#tab-el-files) therefore have errors in common.

The runs were made by a release build of the program as of the changelog entries of 2026-12-09, to which the replacements of [](#tab-el-replaced) had been added. That build is not part of the program. With no replacement it gave the rows of the release build of the program to every digit that the file holds, on 14 runs of the two lines: the described bunch, and files at the derived window, at a stated window and with $\kappa = 4$. `docs/figures/electrons-files.tsv` holds every run, and `docs/figures/electrons_files_figure.py` draws the figure and prints the five tables from it.

The scatter of the radiated energy over the runs of a set has two parts, that between the files and that between the seeds of one file. They were separated on 16 files of 20,000 particles of the first line and on 8 of the second, each loaded with several seeds, $200 + k + 100j$ for the load $j$ of file $k$.

:::{table} The two parts of the scatter of the radiated energy of files of 20,000 particles, in units of the mean of the described bunch: the standard deviation over the seeds of one file, from the variance over the seeds as a mean over the files, and the standard deviation between files, from the variance of the means of the files less the part that the seeds leave in a mean.
:label: tab-el-seeds

| line | particles of a file | files | seeds of a file | standard deviation over the seeds of one file | standard deviation between files | described bunch, standard deviation over its seeds |
|---|---|---|---|---|---|---|
| Aramis | 20,000 | 16 | 6 | 0.82 ± 0.06% | 2.43 ± 0.45% | 0.84% |
| LCLS | 20,000 | 8 | 4 | 0.89 ± 0.13% | 1.03 ± 0.33% | 0.98% |
:::

The standard deviation over the seeds of one file is that of the described bunch over its seeds, within its error, on both lines. The seed of a run therefore contributes to the load from a file what it contributes to the load from the description, and the remainder of the scatter of a set is that between the files. The runs of a set differ in file and in seed. In the tables below the standard deviation of the radiated energy between files is accordingly that over the runs of a set less that of the described bunch over its seeds, in quadrature.

:::{figure} figures/electrons-files.svg
:label: fig-el-files
:width: 95%
:alt: Two panels. The left panel has logarithmic axes, the standard deviation of the radiated energy between files in percent from 0.4 to 25 against the particles of a file from 200 to 200,000. Six points of the Aramis line fall from 19 percent at 200 particles through 10 at 1000, 5.3 at 5000, 2.2 at 20,000 and 1.1 at 80,000 to 0.9 at 200,000, along a dotted line of slope minus one half. Three points of the LCLS line, 2.3 percent at 5000, 1.5 at 20,000 and 0.9 at 80,000, lie near a second dotted line of the same slope below the first. The right panel has linear axes, the standard deviation of the radiated energy over the runs in percent from 0 to 3.3 against the width of the kernel from 0 to 4. The curve of the Aramis line falls from 2.9 percent with no kernel through 2.4 at the width 0.25 and 1.9 at 0.43 to 1.5 at the width 1 and 1.3 at the width 4. The curve of the LCLS line falls from 1.7 through 1.6 and 1.4 to 1.1 and 0.9. Two dashed horizontal lines at 0.84 and 0.98 percent are the described bunch of each line over its seeds.
The scatter of the radiated energy from one bunch file to another, on the Aramis line over three undulators and on the LCLS line over five, for a Gaussian bunch seeded with 100 MW. Left: the standard deviation of the radiated energy between files against the number of particles of a file, at the derived window and the default width of the kernel, with the dependence $M^{-1/2}$ drawn from the value at 20,000 particles of each line. Right: the standard deviation over the runs of files of 20,000 particles against the width $h$ of the kernel, which includes the scatter over the seeds, and as dashed lines that of the described bunch over its seeds. A bar is the standard error of a standard deviation. `docs/figures/electrons-files.tsv` holds every run.
:::

:::{table} The radiated energy of the electrons drawn from files of $M$ particles, at the derived window and the default width of the kernel, in units of that of the described bunch and with its standard error. $W$ and the candidates are ranges over the files and $h$ is a mean. The last column is the described bunch with the rms length $\sqrt{\sigma_z^2 + W^2/12}$ that the mean window of the set gives the current, over the described bunch, seed by seed over 16 seeds, where such a bunch was run.
:label: tab-el-files

| line | particles of a file | files | $W$ | candidates of the densest slice | $h$ | radiated energy | standard deviation between files | described, lengthened |
|---|---|---|---|---|---|---|---|---|
| Aramis | 200 | 16 | 12.8 to 16.9 nm | 39 to 56 | 0.494 | 0.9583 ± 0.0446 | 18.6% |  |
| Aramis | 1,000 | 32 | 14.7 to 16.2 nm | 193 to 228 | 0.363 | 0.9887 ± 0.0181 | 10.3% | 0.9818 ± 0.0002 |
| Aramis | 5,000 | 32 | 15.1 to 16.0 nm | 991 to 1073 | 0.264 | 0.9834 ± 0.0094 | 5.3% | 0.9818 ± 0.0002 |
| Aramis | 20,000 | 64 | 4.5 to 5.0 nm | 1225 to 1398 | 0.253 | 1.0005 ± 0.0033 | 2.2% | 0.9983 ± 0.0002 |
| Aramis | 80,000 | 16 | 1.6 nm | 1728 to 1805 | 0.238 | 1.0019 ± 0.0037 | 1.1% |  |
| Aramis | 200,000 | 8 | 1.6 nm | 4250 to 4392 | 0.199 | 1.0046 ± 0.0047 | 0.9% |  |
| LCLS | 5,000 | 32 | 19.8 to 20.8 nm | 656 to 718 | 0.287 | 0.9930 ± 0.0046 | 2.3% | 0.9937 ± 0.0001 |
| LCLS | 20,000 | 32 | 9.1 to 10.0 nm | 1219 to 1370 | 0.253 | 0.9997 ± 0.0036 | 1.5% | 0.9986 ± 0.0001 |
| LCLS | 80,000 | 16 | 5.1 nm | 2723 to 2840 | 0.217 | 0.9965 ± 0.0038 | 0.9% |  |
:::

The mean over the files of 20,000 particles is the radiated energy of the described bunch within its standard error, which is 0.3% on the first line and 0.4% on the second, and the means over the files of 80,000 and of 200,000 particles are within one standard error of it. A file of 5000 particles or fewer has fewer than 1000 particles in a cooperation length, so that its window is the cooperation length. The means over the files of 5000 and of 1000 particles are within one standard error of the described bunch of the lengthened current. The slice emittances of the loads, as means over the files of a set and in units of those of the described bunch, are between 0.994 and 1.000 for files of 1000 particles or more, and 0.980 and 0.988 for files of 200. No difference between the load from a file and the load from the description was therefore found, other than the averaging of the current over the window.

The standard deviation between files is 2.2% for 20,000 particles on the first line and 1.5% on the second ([](#fig-el-files)). On the first line it decreases from 19% at 200 particles to 0.9% at 200,000. Every value of both lines is within 1.2 standard errors of the dependence $M^{-1/2}$ drawn from the value at 20,000 particles of its line.

:::{table} The files of a set loaded a second time with a stated window $W$: the radiated energy over that of the same file at the derived window, the standard deviation of those ratios over the files, and the standard deviation of the radiated energy between files at each of the two windows. The last column is the described bunch lengthened by $W$ over the described bunch lengthened by the mean of the derived windows, seed by seed over 16 seeds. The derived window of the files of 80,000 particles is one slice, for which no lengthened bunch was run, and that row is over the described bunch itself.
:label: tab-el-files-window

| line | particles of a file | files | $W$ | candidates of the densest slice | over the same file at the derived window | standard deviation of those ratios | standard deviation between files, at $W$ | at the derived window | described, lengthened by the two windows |
|---|---|---|---|---|---|---|---|---|---|
| Aramis | 20,000 | 32 | 15.5 nm | 4014 to 4234 | 0.9869 ± 0.0015 | 0.8% | 2.3% | 2.3% | 0.9834 ± 0.0001 |
| Aramis | 80,000 | 16 | 4.7 nm | 4951 to 5120 | 0.9958 ± 0.0019 | 0.8% | 1.4% | 1.1% | 0.9983 ± 0.0002 |
| LCLS | 20,000 | 32 | 9.5 nm | 1247 to 1357 | 1.0001 ± 0.0012 | 0.7% | 1.3% | 1.5% | 1 |
| LCLS | 20,000 | 32 | 20.5 nm | 2673 to 2864 | 0.9967 ± 0.0013 | 0.7% | 1.4% | 1.5% | 0.9951 ± 0.0001 |
:::

A stated window of one cooperation length contains three times the candidates of the derived window on the first line and twice on the second, and the standard deviation between files is unchanged by it: 2.3% at both windows on the first line and 1.4% against 1.5% on the second, for files of 20,000 particles, and 1.4% against 1.1% for the files of 80,000, where the standard error of each standard deviation is 0.3%. The sampling error of a file therefore follows the number of its particles and not the number of candidates of a window. The radiated energy at the longer window differs from that at the derived window as the two lengthened currents differ, by $+0.35\%$, $-0.25\%$ and $+0.16\%$ in the three rows with a longer window, which are 2.3, 1.3 and 1.2 standard errors. On the second line a stated window equal to the mean of the derived windows, which lie between 9.1 and 10.0 nm, leaves the mean unchanged and changes the radiated energy of one file with a standard deviation of 0.7%. The standard deviation of the ratio of two windows on one file is 0.7% to 0.8% in every row, whether the window changes by a twentieth or by a factor of three, and it is of the size of the scatter over the seeds of one file.

:::{table} The files of 20,000 particles loaded a second time with a factor $\kappa$ of the width of the kernel (`beam.electrons_smoothing`), at the derived window: the radiated energy over that of the same file at $\kappa = 1$, the standard deviation of those ratios over the files, and the standard deviation of the radiated energy over the runs at each of the two widths, which includes the scatter over the seeds. The value 1.68 gives the width of Silverman for five coordinates at this number of candidates.
:label: tab-el-smoothing

| line | $\kappa$ | $h$ | files | over the same file at $\kappa = 1$ | standard deviation of those ratios | standard deviation over the runs | at $\kappa = 1$ |
|---|---|---|---|---|---|---|---|
| Aramis | 0 | 0.000 | 32 | 1.0032 ± 0.0013 | 0.7% | 2.9% | 2.4% |
| Aramis | 1.68 | 0.425 | 32 | 0.9998 ± 0.0013 | 0.8% | 1.9% | 2.4% |
| Aramis | 4 | 1.012 | 32 | 1.0014 ± 0.0035 | 2.0% | 1.5% | 2.4% |
| Aramis | 16 | 4.047 | 32 | 1.0023 ± 0.0041 | 2.3% | 1.3% | 2.4% |
| LCLS | 0 | 0.000 | 16 | 1.0009 ± 0.0008 | 0.3% | 1.7% | 1.6% |
| LCLS | 1.68 | 0.425 | 16 | 0.9996 ± 0.0008 | 0.3% | 1.4% | 1.6% |
| LCLS | 4 | 1.013 | 16 | 1.0003 ± 0.0023 | 0.9% | 1.1% | 1.6% |
| LCLS | 16 | 4.049 | 32 | 0.9998 ± 0.0021 | 1.2% | 1.0% | 1.8% |
:::

The mean does not depend on the width of the kernel. The ratio to the default width on the same files is within 0.4% of 1 at every width on both lines, and it differs from 1 by more than two standard errors only with no kernel on the first line. The standard deviation over the runs decreases as the kernel widens, from 2.9% with no kernel to 1.3% at $\kappa = 16$ on the first line and from 1.7% to 1.0% on the second, where the described bunch has 0.84% and 0.98% over its seeds ([](#fig-el-files)). At $\kappa = 16$ the kernel is four times as wide as the distribution of the candidates, so that the electrons of a slice are nearly Gaussian deviates with the mean, the slope and the covariance of its window. The bunch of this record is Gaussian, and a wide kernel is then closer to the bunch than the candidates are. The width of Eq. [](#eq-el-kernel) rests on the densities of [](#el-kernel), where a kernel wider than the default has the larger error on a distribution with an edge.

The parts of the draw that carry the scatter were separated with the build named above, on the first 16 files of 20,000 particles of each line. Four properties of the draw of a slice were replaced, each by one with a smaller statistical error. The numbers of electrons of the slices were drawn from a Gaussian current with the mean and the rms length of the file, in place of the charge of each window. The mean of a window and its slope (Eq. [](#eq-el-fit)) were replaced by the mean of the whole file with no slope. The covariance of a window was replaced by that of the whole file, the residual of a candidate being transformed from the first covariance to the second. For the form of the distribution, each electron was a Gaussian deviate with the covariance of its window, in place of the residual of a candidate with its kernel. The moments of a file of 20,000 particles have a quarter of the statistical error of those of a window of 1300 candidates.

:::{table} The first 16 files of 20,000 particles of each line, loaded with properties of the draw replaced: the radiated energy over that of the same file and seed with no replacement, the standard deviation of those ratios over the files, and the standard deviation of the radiated energy over the runs, which includes the scatter over the seeds.
:label: tab-el-replaced

| line | replaced | files | over the same file with no replacement | standard deviation of those ratios | standard deviation over the runs |
|---|---|---|---|---|---|
| Aramis | none | 16 | 1 | | 2.8% |
| Aramis | numbers of electrons | 16 | 1.0014 ± 0.0011 | 0.4% | 2.8% |
| Aramis | mean and slope | 16 | 1.0049 ± 0.0008 | 0.3% | 2.7% |
| Aramis | covariance | 16 | 0.9946 ± 0.0030 | 1.2% | 2.8% |
| Aramis | those three | 16 | 1.0000 ± 0.0035 | 1.4% | 2.7% |
| Aramis | form of the distribution | 16 | 1.0040 ± 0.0068 | 2.7% | 1.4% |
| Aramis | all four | 16 | 1.0048 ± 0.0069 | 2.7% | 0.7% |
| LCLS | none | 16 | 1 | | 1.6% |
| LCLS | numbers of electrons | 16 | 1.0011 ± 0.0010 | 0.4% | 1.5% |
| LCLS | mean and slope | 16 | 1.0023 ± 0.0003 | 0.1% | 1.6% |
| LCLS | covariance | 16 | 0.9978 ± 0.0013 | 0.5% | 1.7% |
| LCLS | form of the distribution | 16 | 1.0003 ± 0.0034 | 1.4% | 0.9% |
| LCLS | all four | 16 | 1.0014 ± 0.0034 | 1.4% | 0.7% |
:::

The mean of a window and its slope, taken from the whole file, raise the radiated energy by 0.5% on the first line and by 0.2% on the second, and the covariance of the whole file lowers it by the same amounts, so that the statistical errors of the first and of the second moments of a window have opposite effects that cancel within their errors. On the first line the three replacements of the numbers and the moments together give $1.0000 \pm 0.0035$. None of them reduces the standard deviation over the runs. The Gaussian form reduces it from 2.8% to 1.4% on the first line and from 1.6% to 0.9% on the second, and with all four replacements it is 0.7% on both lines, where the described bunch has 0.84% and 0.98% over its seeds. The larger part of the scatter from one file to another is therefore carried by the form of the distribution of the candidates beyond their second moments, and the remainder by the moments of the windows.


(el-forms)=
#### Bunches that are not Gaussian

The draw of [](#el-file) was measured on bunches of four forms that are not Gaussian, and again on the Gaussian bunch, by `tests/scripts/measure_electrons_forms.py` on 2026-12-12. The lines, the seed of 100 MW and the slices are those of [](#el-window). The runs were made by release builds, with GNU Fortran 15.3.0 on an Apple M3 Max, of two states of the program. The first is the program of 2026-12-11, before the changelog entry of 2026-12-12, and its draw is that of the records above. The second is the program of that entry, which introduced the derived window of the densest part of the bunch, the default of no kernel, the mean of Eq. [](#eq-el-mean) and the term of Eq. [](#eq-el-draw) along the slice. `docs/figures/electrons-forms.tsv` holds every run, with the day of its state of the program, and `docs/figures/electrons_forms_figure.py` draws the figure and prints the tables from it.

Each form is a map of the Gaussian bunch of its line, made by `tests/scripts/bunch_forms.py`, and has the charge, the peak current of 3000 A and the rms emittances of that bunch. The flat current is uniform over the length $\sqrt{2\pi}\,\sigma_z$ and has sharp edges. The horn is a Gaussian maximum of the current with a full width at half maximum of one cooperation length, on a uniform pedestal of 600 A. The maximum holds 17.6% of the charge on the first line and 11.6% on the second, and the pedestal is 310 nm and 664 nm long. The halo has a tenth of its particles three times as wide as the others in each of the four transverse coordinates, in the Gaussian current. The modulation is a sinusoidal variation of the mean energy along the Gaussian current, with an amplitude of three times the rms energy spread and a period of two cooperation lengths, which is 19 slices on the first line and 8 on the second.

The reference of a form is a file in which each particle is one electron. It holds as many independent particles of the form as the bunch has electrons, 4,696,792 on the first line and 9,393,584 on the second, and the program retains the particles of such a file as they are ([](#el-file)), so that the reference involves no sampling window, no kernel and no file of fewer particles. File $k$ is generated with the seed $5000 + k$ and loaded with `run.ran_seed` $= 200 + k$. For the Gaussian bunch and for the flat current the bunch loaded from its description is compared with the reference, the flat current being `beam.z_distribution = "GRID"` between `beam.z_min` and `beam.z_max`. A set is a number of files of $M$ particles. File $k$ is the map of the Gaussian file that Bmad generates with `beam.n_particle` $= M$ and the seed $M + 7 + k$, and it is loaded with `run.ran_seed` $= 200 + k$, at the derived window and the default width of the kernel or with `beam.electrons_window` or `beam.electrons_smoothing` set. The window of a run holds the extent of the form, twice the slippage of the undulators and 8 slices.

Four quantities of a run are compared with the reference. The radiated energy is the pulse energy at the exit less the energy of the seed. The greatest power is that of a slice at the exit. The energy above the seed power is the sum, over the slices of the window whose power at the exit exceeds that of the seed, of the excess. The energy absorbed is the corresponding sum of the deficit over the slices whose power is below that of the seed, and it is the energy above the seed power less the radiated energy. The last three are given since the radiated energy of two of the forms is a difference. The pedestal of the horn absorbs more of the seed than the horn radiates, so that the radiated energy of that form is negative. In the modulated bunch the slices near the extrema of the energy gain and the others absorb, and the radiated energy is 0.59 of the energy above the seed power on the first line.

:::{table} The references. The charge of the load at the first record, and the mean over the runs of the radiated energy, of the greatest power of a slice at the exit and of the energy above the seed power, with the standard deviation of the radiated energy over the runs in units of the mean. The last column is the radiated energy of the bunch loaded from its description over that of the files of single electrons, with the standard error of the two means.
:label: tab-el-forms-references

| line | form | load | runs | charge of the load | radiated energy | standard deviation over the runs | greatest power at the exit | energy above the seed power | radiated energy over that of the files of single electrons |
|---|---|---|---|---|---|---|---|---|---|
| Aramis | Gaussian | files of single electrons | 8 | 0.7525 pC | 187.166 nJ | 0.6% | 1196.3 MW | 198.117 nJ |  |
| Aramis | Gaussian | from the description | 32 | 0.7525 pC | 186.927 nJ | 0.8% | 1189.5 MW | 197.926 nJ | 0.9987 ± 0.0027 |
| Aramis | flat current | files of single electrons | 16 | 0.7525 pC | 272.708 nJ | 0.9% | 1631.7 MW | 275.801 nJ |  |
| Aramis | flat current | from the description | 16 | 0.7525 pC | 272.952 nJ | 1.0% | 1636.3 MW | 276.070 nJ | 1.0009 ± 0.0034 |
| Aramis | horn on a pedestal | files of single electrons | 16 | 0.7525 pC | -30.313 nJ | 1.5% | 278.0 MW | 20.032 nJ |  |
| Aramis | transverse halo | files of single electrons | 16 | 0.7525 pC | 756.983 nJ | 0.2% | 3759.3 MW | 763.243 nJ |  |
| Aramis | modulated energy | files of single electrons | 16 | 0.7525 pC | 18.237 nJ | 3.2% | 359.8 MW | 31.106 nJ |  |
| LCLS | Gaussian | files of single electrons | 8 | 1.5050 pC | 766.984 nJ | 0.9% | 2392.9 MW | 772.854 nJ |  |
| LCLS | Gaussian | from the description | 16 | 1.5050 pC | 770.208 nJ | 1.2% | 2401.5 MW | 776.094 nJ | 1.0042 ± 0.0043 |
| LCLS | flat current | files of single electrons | 8 | 1.5050 pC | 1069.245 nJ | 0.7% | 2644.8 MW | 1070.108 nJ |  |
| LCLS | flat current | from the description | 16 | 1.5412 pC | 1101.184 nJ | 0.6% | 2649.5 MW | 1101.916 nJ | 1.0299 ± 0.0029 |
| LCLS | horn on a pedestal | files of single electrons | 16 | 1.5050 pC | 123.897 nJ | 1.1% | 721.7 MW | 127.483 nJ |  |
| LCLS | transverse halo | files of single electrons | 8 | 1.5050 pC | 1648.247 nJ | 0.9% | 4925.3 MW | 1651.361 nJ |  |
| LCLS | modulated energy | files of single electrons | 16 | 1.5050 pC | 211.385 nJ | 1.1% | 1202.1 MW | 218.824 nJ |  |
:::

The reference of a form in the tables below is the mean over its files of single electrons. These files are independent samples of the bunch, so that the standard deviation over the runs contains the shot noise and the sampling of the bunch by its own electrons. It is largest for the modulated bunch on the first line, 3.2% of a radiated energy that is the difference of two larger energies.

The bunch loaded from its description agrees with the reference for the Gaussian bunch on both lines and for the flat current on the first line, within one standard error of the ratio. For the flat current on the second line the description does not load the bunch of the file. The flat current is 47.0 slices long on the first line and 29.3 slices on the second. The load from a description gives the full current to every slice whose center lies within the length of the bunch, which is 30 slices on the second line, so that its charge is 1.5412 pC where the bunch has 1.5050 pC. Its radiated energy is 1.030 ± 0.003 of that of the files of single electrons, in which the slice at each end holds a part of the full current.

Since 2026-12-30 a slice of a described flat bunch has the full current times the fraction of the slice that the bunch covers ([](#pl-described)). The 16 runs of the flat current from its description on the second line were made again on that day, with the same seeds and the release build of that state of the program. The charge of the load is that of the bunch, and the radiated energy agrees with that of the files of single electrons within one standard error ([](#tab-el-forms-flat)). Five of these runs, made on that day with the program before the change, differ in the radiated energy from the runs of 2026-12-12 by $1.1\times10^{-5}$, so that the other changes of the program between the two days do not contribute. The files were not run again. The other tables of this record contain the runs of the earlier states alone.

:::{table} The flat current loaded from its description on the second line, before and after the change of 2026-12-30. The energies and the power are means over the runs, and the last column has the standard error of the two means.
:label: tab-el-forms-flat

| line | state of the program | runs | charge of the load | radiated energy | greatest power at the exit | radiated energy over that of the files of single electrons |
|---|---|---|---|---|---|---|
| LCLS | 2026-12-12 | 16 | 1.5412 pC | 1101.184 nJ | 2649.5 MW | 1.0299 ± 0.0029 |
| LCLS | 2026-12-30 | 16 | 1.5050 pC | 1068.883 nJ | 2648.7 MW | 0.9997 ± 0.0028 |
:::

One file of single electrons and one description of the Gaussian bunch were run by both states of the program on the first line. The radiated energies of the two states are equal to every digit, since the states differ only in the draw from a file of fewer particles.

:::{table} The draw from files of 20,000 particles at the derived window and the default width of the kernel, in the two states of the program. $W$ and the candidates are ranges over the files. The greatest current of a slice of the load is a mean over the files in units of that of the reference.
:label: tab-el-forms-draws

| line | form | state of the program | $\kappa$ | files | $W$ | candidates of the slice of the greatest charge | greatest current of a slice |
|---|---|---|---|---|---|---|---|
| Aramis | Gaussian | 2026-12-11 | 1 | 32 | 4.56 to 4.94 nm | 1232 to 1382 | 1.026 |
| Aramis | Gaussian | 2026-12-12 | 0 | 64 | 3.38 to 3.73 nm | 961 to 999 | 1.037 |
| Aramis | flat current | 2026-12-11 | 1 | 32 | 3.72 to 3.79 nm | 1043 to 1115 | 1.064 |
| Aramis | flat current | 2026-12-12 | 0 | 32 | 3.30 to 3.52 nm | 968 to 999 | 1.067 |
| Aramis | horn on a pedestal | 2026-12-11 | 1 | 32 | 16.31 to 16.86 nm | 3569 to 3748 | 0.839 |
| Aramis | horn on a pedestal | 2026-12-12 | 0 | 96 | 3.46 to 3.90 nm | 947 to 999 | 1.006 |
| Aramis | transverse halo | 2026-12-11 | 1 | 32 | 4.56 to 4.94 nm | 1232 to 1382 | 1.025 |
| Aramis | transverse halo | 2026-12-12 | 0 | 32 | 3.38 to 3.73 nm | 962 to 994 | 1.034 |
| Aramis | modulated energy | 2026-12-11 | 1 | 32 | 4.56 to 4.94 nm | 1232 to 1382 | 1.025 |
| Aramis | modulated energy | 2026-12-12 | 0 | 96 | 3.38 to 3.73 nm | 955 to 999 | 1.036 |
| LCLS | Gaussian | 2026-12-12 | 0 | 32 | 6.76 to 7.46 nm | 934 to 996 | 1.031 |
| LCLS | flat current | 2026-12-12 | 0 | 16 | 6.59 to 7.04 nm | 957 to 987 | 1.064 |
| LCLS | horn on a pedestal | 2026-12-11 | 1 | 16 | 21.54 to 22.45 nm | 2307 to 2465 | 0.854 |
| LCLS | horn on a pedestal | 2026-12-12 | 0 | 48 | 7.01 to 8.01 nm | 916 to 994 | 1.004 |
| LCLS | transverse halo | 2026-12-11 | 1 | 16 | 9.12 to 9.84 nm | 1220 to 1336 | 1.020 |
| LCLS | transverse halo | 2026-12-12 | 0 | 32 | 6.76 to 7.46 nm | 934 to 996 | 1.031 |
| LCLS | modulated energy | 2026-12-11 | 1 | 16 | 9.12 to 9.84 nm | 1220 to 1336 | 1.020 |
| LCLS | modulated energy | 2026-12-12 | 0 | 48 | 6.76 to 7.46 nm | 934 to 996 | 1.030 |
:::

:::{table} The files of [](#tab-el-forms-draws). The radiated energy, the greatest power, the energy above the seed power and the energy absorbed are means over the files in units of the reference, each with the standard error of the two means. The standard deviation between files is that of the radiated energy over the runs of the set less that over the runs of the reference, in quadrature.
:label: tab-el-forms-defaults

| line | form | state of the program | files | radiated energy | standard deviation between files | greatest power at the exit | energy above the seed power | energy absorbed |
|---|---|---|---|---|---|---|---|---|
| Aramis | Gaussian | 2026-12-11 | 32 | 0.9980 ± 0.0059 | 3.0% | 0.9998 ± 0.0085 | 0.9978 ± 0.0056 | 0.9943 ± 0.0073 |
| Aramis | Gaussian | 2026-12-12 | 64 | 1.0007 ± 0.0048 | 3.3% | 1.0077 ± 0.0072 | 0.9997 ± 0.0045 | 0.9819 ± 0.0067 |
| Aramis | flat current | 2026-12-11 | 32 | 0.9961 ± 0.0051 | 2.4% | 1.0118 ± 0.0079 | 0.9965 ± 0.0051 | 1.0304 ± 0.0125 |
| Aramis | flat current | 2026-12-12 | 32 | 0.9949 ± 0.0053 | 2.6% | 1.0123 ± 0.0080 | 0.9952 ± 0.0053 | 1.0164 ± 0.0122 |
| Aramis | horn on a pedestal | 2026-12-11 | 32 | 1.0173 ± 0.0117 | 6.0% | 0.9535 ± 0.0120 | 0.9513 ± 0.0182 | 0.9911 ± 0.0028 |
| Aramis | horn on a pedestal | 2026-12-12 | 96 | 0.9783 ± 0.0088 | 7.9% | 1.0112 ± 0.0078 | 1.0088 ± 0.0121 | 0.9904 ± 0.0022 |
| Aramis | transverse halo | 2026-12-11 | 32 | 0.9025 ± 0.0019 | 1.1% | 0.9299 ± 0.0036 | 0.9039 ± 0.0019 | 1.0815 ± 0.0078 |
| Aramis | transverse halo | 2026-12-12 | 32 | 0.9941 ± 0.0022 | 1.2% | 1.0011 ± 0.0040 | 0.9941 ± 0.0022 | 0.9899 ± 0.0093 |
| Aramis | modulated energy | 2026-12-11 | 32 | 1.3642 ± 0.0308 | 11.5% | 1.1245 ± 0.0116 | 1.2012 ± 0.0169 | 0.9701 ± 0.0067 |
| Aramis | modulated energy | 2026-12-12 | 96 | 1.0865 ± 0.0200 | 15.9% | 1.0380 ± 0.0076 | 1.0366 ± 0.0108 | 0.9659 ± 0.0058 |
| LCLS | Gaussian | 2026-12-12 | 32 | 1.0033 ± 0.0046 | 1.6% | 1.0072 ± 0.0072 | 1.0031 ± 0.0045 | 0.9749 ± 0.0165 |
| LCLS | flat current | 2026-12-12 | 16 | 0.9980 ± 0.0048 | 1.5% | 1.0255 ± 0.0069 | 0.9980 ± 0.0048 | 0.9339 ± 0.0381 |
| LCLS | horn on a pedestal | 2026-12-11 | 16 | 0.9772 ± 0.0070 | 2.4% | 0.9377 ± 0.0104 | 0.9797 ± 0.0068 | 1.0655 ± 0.0291 |
| LCLS | horn on a pedestal | 2026-12-12 | 48 | 1.0148 ± 0.0061 | 3.5% | 1.0174 ± 0.0086 | 1.0141 ± 0.0059 | 0.9894 ± 0.0177 |
| LCLS | transverse halo | 2026-12-11 | 16 | 0.9222 ± 0.0035 | 0.0% | 0.9279 ± 0.0063 | 0.9225 ± 0.0035 | 1.1210 ± 0.0327 |
| LCLS | transverse halo | 2026-12-12 | 32 | 1.0003 ± 0.0043 | 1.3% | 1.0043 ± 0.0078 | 1.0003 ± 0.0043 | 1.0020 ± 0.0272 |
| LCLS | modulated energy | 2026-12-11 | 16 | 1.2498 ± 0.0081 | 2.1% | 1.1498 ± 0.0104 | 1.2402 ± 0.0079 | 0.9682 ± 0.0142 |
| LCLS | modulated energy | 2026-12-12 | 48 | 1.0216 ± 0.0061 | 3.6% | 1.0121 ± 0.0084 | 1.0211 ± 0.0058 | 1.0074 ± 0.0115 |
:::

With the program of 2026-12-11 three of the forms departed from their references on both lines. The derived window of the horn was 16.3 nm to 16.9 nm on the first line and 21.5 nm to 22.5 nm on the second, since more than half of the particles of that file are in the pedestal, where 1000 particles occupy a greater length than at the maximum. The greatest current of a slice of the load was 0.84 and 0.85 of that of the reference, where Eq. [](#eq-el-peak) gives 0.83 on both lines for a maximum of 2400 A with a full width at half maximum of one cooperation length on a pedestal of 600 A. The greatest power at the exit was 0.954 ± 0.012 and 0.938 ± 0.010. The radiated energy of the halo was 0.903 ± 0.002 and 0.922 ± 0.004, which is the effect of the kernel of $\kappa = 1$ ([](#tab-el-forms-settings)). The energy of the modulated bunch above the seed power was 1.20 ± 0.02 and 1.240 ± 0.008, which is the effect of the mean of a slice ([](#tab-el-forms-builds)): the value of the line at the center of the window is the mean of the energy over the window, in which the amplitude of the modulation is reduced, and the variation of the mean energy within a slice was not loaded. The Gaussian bunch and the flat current of the first line did not depart.

With the program of 2026-12-12 the radiated energy of the Gaussian bunch and of the flat current is that of the reference within one standard error on both lines, and the standard error is 0.5%. The greatest power of the horn is 1.011 ± 0.008 of that of the reference on the first line and 1.017 ± 0.009 on the second. The standard error of the quantity of the horn and of the modulated bunch is 0.8% and 1.1% on the first line, with 96 files of each, and 0.9% and 0.6% on the second, with 48.

Three departures on the first line exceed two standard errors. The radiated energy of the halo is lower than that of the reference by 0.6% ± 0.2%. The energy of the modulated bunch above the seed power is higher by 3.7% ± 1.1%. The energy absorbed is lower for the Gaussian bunch, for the horn and for the modulated bunch, by 1.8% ± 0.7%, 1.0% ± 0.2% and 3.4% ± 0.6%. The radiated energy of the horn, which is 0.978 ± 0.009 of that of the reference, follows from the energy absorbed, since that bunch absorbs 50.3 nJ and gains 20.0 nJ above the seed power. Each of these departures decreases as the number of particles of the file increases ([](#tab-el-forms-particles)). On the second line the radiated energy of the halo is 1.000 ± 0.004. The energy of the modulated bunch above the seed power is higher than that of the reference by 2.1% ± 0.6%, and the radiated energy of the horn by 1.5% ± 0.6%, which is 2.4 standard errors. Neither was followed to files of more particles on that line. The energy absorbed is between 0.1% and 3.5% of the radiated energy there, and its ratios to the reference have standard errors of 1% to 4%. The forms of a line are maps of the same Gaussian files, so that their departures at one number of particles are correlated.

The greatest current of a slice of the load exceeds that of the reference by 3% to 7% for the forms other than the horn. The current of a slice has a statistical error of 3% from the 1000 candidates of its window, and the greatest of several slices is taken. The greatest power of the flat current, 1.012 ± 0.008 and 1.026 ± 0.007 of that of the reference on the two lines, is the greatest of the slices of a plateau in the same way. The standard deviation of the radiated energy of the Gaussian bunch between files is 3.3% with no kernel and was 3.0% with the earlier program.

:::{figure} figures/electrons-forms.svg
:label: fig-el-forms
:width: 95%
:alt: Two panels. The left panel shows the quantity over that of the same file with no kernel, from 0.4 to 1.0, against the width of the kernel h from 0 to 1.07, for five forms. The transverse halo falls from 1 with no kernel to 0.99 at h = 0.07, 0.97 at 0.13, 0.90 at 0.27, 0.70 at 0.53 and 0.42 at 1.07. The Gaussian bunch, the flat current, the horn and the modulated energy remain between 0.97 and 1.01 up to h = 0.53. The right panel shows the quantity in units of the reference, from 0.96 to 1.05, against the number of particles of a file on a logarithmic axis from 5000 to 2,000,000. The modulated energy falls from 1.037 at 20,000 particles to 1.021 at 80,000, 1.010 at 160,000 and 0.997 at 2,000,000. The horn is 1.011 at 20,000 and at 80,000 and 1.001 at 160,000. The Gaussian bunch is 0.977 at 5000 particles, 1.001 at 20,000, 1.009 at 80,000 and 1.002 at 200,000. The flat current and the halo are between 0.994 and 1.006. The bars are between 0.001 and 0.015.
The electrons drawn from bunch files on the Aramis line with the program of 2026-12-12. The quantity of a form is its radiated energy, for the horn the greatest power at the exit and for the modulated bunch the energy above the seed power. Left: the quantity at a width of the kernel over that of the same file with no kernel, against the mean width $h$ of the kernel, for files of 20,000 particles. Right: the quantity at the derived window with no kernel, in units of the reference, against the number of particles of a file, the points of the forms at one number being drawn side by side. A bar is the standard error of the mean. `docs/figures/electrons-forms.tsv` holds every run.
:::

:::{table} Files of 20,000 particles in the state of the program of 2026-12-12, loaded again with a stated factor $\kappa$ of the width of the kernel or a stated window $W$. The quantity named in a row is taken over that of the same file at the derived window with no kernel, as a mean over the files with its standard error, and the next column is the standard deviation of those ratios. The last column is the energy absorbed, taken in the same way. The first row of a form is the files of the other rows at the defaults. The width of the kernel is between $0.266\,\kappa$ and $0.270\,\kappa$ in every file.
:label: tab-el-forms-settings

| line | form | $\kappa$ | $W$ | files | candidates of the slice of the greatest charge | quantity | over the same file at the defaults | standard deviation of those ratios | energy absorbed over the same file at the defaults |
|---|---|---|---|---|---|---|---|---|---|
| Aramis | Gaussian | 0 | 3.38 to 3.73 nm | 32 | 962 to 994 | radiated energy | 1 |  | 1 |
| Aramis | Gaussian | 1 | 3.38 to 3.73 nm | 32 | 962 to 994 | radiated energy | 0.9963 ± 0.0015 | 0.8% | 1.0132 ± 0.0028 |
| Aramis | flat current | 0 | 3.30 to 3.52 nm | 16 | 968 to 997 | radiated energy | 1 |  | 1 |
| Aramis | flat current | 0.5 | 3.30 to 3.52 nm | 16 | 968 to 997 | radiated energy | 1.0006 ± 0.0008 | 0.3% | 1.0041 ± 0.0017 |
| Aramis | flat current | 1 | 3.30 to 3.52 nm | 16 | 968 to 997 | radiated energy | 1.0011 ± 0.0019 | 0.7% | 1.0079 ± 0.0037 |
| Aramis | flat current | 2 | 3.30 to 3.52 nm | 16 | 968 to 997 | radiated energy | 1.0033 ± 0.0039 | 1.6% | 1.0138 ± 0.0077 |
| Aramis | flat current | 0 | 1.60 nm | 16 | 457 to 493 | radiated energy | 1.0030 ± 0.0028 | 1.1% | 0.9803 ± 0.0107 |
| Aramis | flat current | 0 | 15.50 nm | 16 | 4180 to 4282 | radiated energy | 0.9852 ± 0.0033 | 1.3% | 1.1952 ± 0.0154 |
| Aramis | horn on a pedestal | 0 | 3.46 to 3.90 nm | 16 | 947 to 993 | greatest power | 1 |  | 1 |
| Aramis | horn on a pedestal | 0.5 | 3.46 to 3.90 nm | 16 | 947 to 993 | greatest power | 1.0002 ± 0.0017 | 0.7% | 1.0044 ± 0.0008 |
| Aramis | horn on a pedestal | 1 | 3.46 to 3.90 nm | 16 | 947 to 993 | greatest power | 0.9984 ± 0.0046 | 1.8% | 1.0074 ± 0.0022 |
| Aramis | horn on a pedestal | 2 | 3.46 to 3.90 nm | 16 | 947 to 993 | greatest power | 0.9962 ± 0.0103 | 4.1% | 1.0034 ± 0.0038 |
| Aramis | horn on a pedestal | 0 | 1.60 nm | 16 | 401 to 458 | greatest power | 1.0075 ± 0.0053 | 2.1% | 1.0098 ± 0.0021 |
| Aramis | horn on a pedestal | 0 | 15.50 nm | 16 | 3397 to 3621 | greatest power | 0.9548 ± 0.0066 | 2.6% | 0.9980 ± 0.0015 |
| Aramis | transverse halo | 0 | 3.43 to 3.68 nm | 16 | 962 to 994 | radiated energy | 1 |  | 1 |
| Aramis | transverse halo | 0.25 | 3.43 to 3.68 nm | 16 | 962 to 994 | radiated energy | 0.9928 ± 0.0001 | 0.0% | 1.0072 ± 0.0013 |
| Aramis | transverse halo | 0.5 | 3.43 to 3.68 nm | 16 | 962 to 994 | radiated energy | 0.9719 ± 0.0003 | 0.1% | 1.0268 ± 0.0031 |
| Aramis | transverse halo | 1 | 3.43 to 3.68 nm | 16 | 962 to 994 | radiated energy | 0.8968 ± 0.0007 | 0.3% | 1.0924 ± 0.0063 |
| Aramis | transverse halo | 2 | 3.43 to 3.68 nm | 16 | 962 to 994 | radiated energy | 0.6957 ± 0.0015 | 0.6% | 1.2553 ± 0.0100 |
| Aramis | transverse halo | 4 | 3.43 to 3.68 nm | 16 | 962 to 994 | radiated energy | 0.4248 ± 0.0021 | 0.8% | 1.5030 ± 0.0139 |
| Aramis | transverse halo | 0 | 1.60 nm | 16 | 434 to 479 | radiated energy | 0.9883 ± 0.0012 | 0.5% | 1.0109 ± 0.0065 |
| Aramis | transverse halo | 0 | 15.50 nm | 16 | 4041 to 4240 | radiated energy | 0.9941 ± 0.0010 | 0.4% | 1.0233 ± 0.0055 |
| Aramis | modulated energy | 0 | 3.43 to 3.68 nm | 16 | 962 to 994 | energy above the seed power | 1 |  | 1 |
| Aramis | modulated energy | 0.5 | 3.43 to 3.68 nm | 16 | 962 to 994 | energy above the seed power | 0.9941 ± 0.0018 | 0.7% | 1.0095 ± 0.0027 |
| Aramis | modulated energy | 1 | 3.43 to 3.68 nm | 16 | 962 to 994 | energy above the seed power | 0.9848 ± 0.0041 | 1.7% | 1.0210 ± 0.0066 |
| Aramis | modulated energy | 2 | 3.43 to 3.68 nm | 16 | 962 to 994 | energy above the seed power | 0.9768 ± 0.0098 | 3.9% | 1.0282 ± 0.0121 |
| Aramis | modulated energy | 0 | 1.60 nm | 16 | 434 to 479 | energy above the seed power | 0.9888 ± 0.0093 | 3.7% | 1.0063 ± 0.0082 |
| Aramis | modulated energy | 0 | 15.50 nm | 16 | 4041 to 4240 | energy above the seed power | 2.0865 ± 0.0269 | 10.8% | 0.9358 ± 0.0075 |
| LCLS | horn on a pedestal | 0 | 7.01 to 8.01 nm | 16 | 922 to 989 | greatest power | 1 |  | 1 |
| LCLS | horn on a pedestal | 0 | 20.55 nm | 16 | 2193 to 2376 | greatest power | 0.9438 ± 0.0044 | 1.8% | 1.1025 ± 0.0269 |
| LCLS | transverse halo | 0 | 6.86 to 7.36 nm | 16 | 934 to 995 | radiated energy | 1 |  | 1 |
| LCLS | transverse halo | 1 | 6.86 to 7.36 nm | 16 | 934 to 995 | radiated energy | 0.9190 ± 0.0008 | 0.3% | 1.1424 ± 0.0108 |
| LCLS | modulated energy | 0 | 6.86 to 7.36 nm | 16 | 934 to 995 | energy above the seed power | 1 |  | 1 |
| LCLS | modulated energy | 0 | 20.55 nm | 16 | 2679 to 2848 | energy above the seed power | 1.5492 ± 0.0081 | 3.2% | 0.8691 ± 0.0124 |
:::

The left panel of [](#fig-el-forms) shows the series over the width of the kernel. With $\kappa = 1$ the radiated energy of the halo is 0.897 of that of the same file with no kernel on the first line and 0.919 on the second, and Eq. [](#eq-el-core) gives an emittance of the core that is larger by 5.3% at that width. The ratio differs between files by 0.3%, so that the decrease belongs to the draw and not to the file. It is 0.7% at $\kappa = 1/4$ and 58% at $\kappa = 4$. For the flat current, the horn and the modulated bunch a kernel changes the quantity by 0.6% or less at $\kappa = 1/2$ and by 2.3% or less at $\kappa = 2$. Two changes at $\kappa = 1$ exceed two standard errors, a decrease of the radiated energy of the Gaussian bunch by 0.4% ± 0.2% and of the energy of the modulated bunch above the seed power by 1.5% ± 0.4%.

A kernel raises the energy absorbed. With $\kappa = 1$ it is higher than that of the same file with no kernel by 1.3% ± 0.3% for the Gaussian bunch, 0.7% ± 0.2% for the horn and 2.1% ± 0.7% for the modulated bunch, which is one half or more of the deficit of that energy against the reference ([](#tab-el-forms-defaults)), and by 0.8% ± 0.4% for the flat current. The deficit is therefore in part an effect of the electrons of a slice being a sample of its candidates. For the halo the kernel raises the energy absorbed by 9%, as it lowers the gain.

A window of one slice has 400 to 490 candidates in the slice of the greatest charge. It changes the quantity of the flat current, of the horn and of the modulated bunch by 1.1% or less, within 1.4 standard errors, and it lowers the radiated energy of the halo by 1.2% ± 0.1%, which is twice the departure of the derived window from the reference. A window of one cooperation length lowers the radiated energy of the flat current by 1.5% ± 0.3% and that of the halo by 0.6% ± 0.1%, as the averaging of the current over the window does for the Gaussian bunch ([](#tab-el-files-window)). It lowers the greatest power of the horn by 4.5% ± 0.7% on the first line and by 5.6% ± 0.4% on the second, the greatest current of a slice being reduced as Eq. [](#eq-el-peak) states. For the modulated bunch that window is one half of the period of the modulation, and the energy above the seed power is 2.09 ± 0.03 times that of the derived window on the first line and 1.55 ± 0.01 times on the second, since the means of the slices do not then follow the modulation. The derived window reaches the cooperation length only for a file that has fewer than 1000 particles in that length, and the program states a warning for such a file ([](#el-file)).

:::{table} Files of $M$ particles at the derived window with no kernel, in the state of the program of 2026-12-12, in units of the reference as in [](#tab-el-forms-defaults). The standard deviation between files is zero where that over the runs of the set does not exceed that over the runs of the reference.
:label: tab-el-forms-particles

| line | form | particles of a file | files | candidates of the slice of the greatest charge | radiated energy | standard deviation between files | greatest power at the exit | energy above the seed power | energy absorbed |
|---|---|---|---|---|---|---|---|---|---|
| Aramis | Gaussian | 200 | 16 | 41 to 49 | 1.1900 ± 0.0607 | 20.4% | 1.2752 ± 0.0978 | 1.1538 ± 0.0578 | 0.5357 ± 0.0389 |
| Aramis | Gaussian | 1,000 | 16 | 199 to 227 | 1.0427 ± 0.0336 | 12.8% | 1.0140 ± 0.0342 | 1.0331 ± 0.0309 | 0.8687 ± 0.0333 |
| Aramis | Gaussian | 5,000 | 16 | 972 to 998 | 0.9770 ± 0.0146 | 5.9% | 0.9855 ± 0.0224 | 0.9784 ± 0.0140 | 1.0015 ± 0.0177 |
| Aramis | Gaussian | 20,000 | 64 | 961 to 999 | 1.0007 ± 0.0048 | 3.3% | 1.0077 ± 0.0072 | 0.9997 ± 0.0045 | 0.9819 ± 0.0067 |
| Aramis | Gaussian | 80,000 | 16 | 1714 to 1797 | 1.0089 ± 0.0058 | 2.0% | 1.0126 ± 0.0072 | 1.0080 ± 0.0054 | 0.9922 ± 0.0072 |
| Aramis | Gaussian | 200,000 | 8 | 4296 to 4392 | 1.0018 ± 0.0041 | 0.7% | 1.0049 ± 0.0078 | 1.0018 ± 0.0038 | 1.0016 ± 0.0068 |
| Aramis | flat current | 20,000 | 32 | 968 to 999 | 0.9949 ± 0.0053 | 2.6% | 1.0123 ± 0.0080 | 0.9952 ± 0.0053 | 1.0164 ± 0.0122 |
| Aramis | flat current | 80,000 | 16 | 1762 to 1829 | 1.0055 ± 0.0041 | 1.0% | 1.0159 ± 0.0054 | 1.0055 ± 0.0041 | 1.0028 ± 0.0127 |
| Aramis | flat current | 160,000 | 16 | 3475 to 3633 | 0.9999 ± 0.0033 | 0.1% | 1.0006 ± 0.0046 | 0.9999 ± 0.0032 | 1.0031 ± 0.0147 |
| Aramis | horn on a pedestal | 20,000 | 96 | 947 to 999 | 0.9783 ± 0.0088 | 7.9% | 1.0112 ± 0.0078 | 1.0088 ± 0.0121 | 0.9904 ± 0.0022 |
| Aramis | horn on a pedestal | 80,000 | 32 | 1657 to 1803 | 0.9887 ± 0.0088 | 4.4% | 1.0110 ± 0.0066 | 1.0130 ± 0.0115 | 0.9984 ± 0.0021 |
| Aramis | horn on a pedestal | 160,000 | 32 | 3332 to 3474 | 0.9992 ± 0.0073 | 3.3% | 1.0009 ± 0.0052 | 0.9982 ± 0.0087 | 0.9988 ± 0.0020 |
| Aramis | transverse halo | 20,000 | 32 | 962 to 994 | 0.9941 ± 0.0022 | 1.2% | 1.0011 ± 0.0040 | 0.9941 ± 0.0022 | 0.9899 ± 0.0093 |
| Aramis | transverse halo | 80,000 | 16 | 1714 to 1797 | 0.9999 ± 0.0022 | 0.8% | 1.0110 ± 0.0049 | 0.9999 ± 0.0022 | 1.0044 ± 0.0076 |
| Aramis | transverse halo | 160,000 | 16 | 3419 to 3518 | 0.9992 ± 0.0013 | 0.4% | 1.0019 ± 0.0030 | 0.9994 ± 0.0012 | 1.0193 ± 0.0059 |
| Aramis | modulated energy | 20,000 | 96 | 955 to 999 | 1.0865 ± 0.0200 | 15.9% | 1.0380 ± 0.0076 | 1.0366 ± 0.0108 | 0.9659 ± 0.0058 |
| Aramis | modulated energy | 80,000 | 16 | 1714 to 1797 | 1.0389 ± 0.0253 | 8.6% | 1.0160 ± 0.0078 | 1.0210 ± 0.0131 | 0.9957 ± 0.0098 |
| Aramis | modulated energy | 160,000 | 16 | 3419 to 3518 | 1.0242 ± 0.0174 | 5.0% | 1.0120 ± 0.0075 | 1.0100 ± 0.0096 | 0.9898 ± 0.0070 |
| Aramis | modulated energy | 2,000,000 | 8 | 42505 to 42891 | 0.9919 ± 0.0153 | 1.8% | 1.0021 ± 0.0078 | 0.9969 ± 0.0100 | 1.0040 ± 0.0073 |
| LCLS | Gaussian | 5,000 | 16 | 657 to 714 | 0.9917 ± 0.0069 | 2.3% | 0.9901 ± 0.0130 | 0.9917 ± 0.0069 | 0.9924 ± 0.0384 |
| LCLS | Gaussian | 20,000 | 32 | 934 to 996 | 1.0033 ± 0.0046 | 1.6% | 1.0072 ± 0.0072 | 1.0031 ± 0.0045 | 0.9749 ± 0.0165 |
| LCLS | Gaussian | 80,000 | 16 | 2725 to 2833 | 0.9995 ± 0.0046 | 1.0% | 1.0070 ± 0.0069 | 0.9994 ± 0.0046 | 0.9879 ± 0.0173 |
:::

The right panel of [](#fig-el-forms) shows the series over the number of particles of a file. From 80,000 particles the derived window is one slice on both lines, since 1000 particles occupy less than a slice at the maximum, and the candidates of a slice increase in proportion to $M$.

The departures of [](#tab-el-forms-defaults) decrease as $M$ increases. The radiated energy of the halo is 1.000 ± 0.002 of that of the reference at 80,000 particles and 0.999 ± 0.001 at 160,000. The energy of the modulated bunch above the seed power is 1.021 ± 0.013, 1.010 ± 0.010 and 0.997 ± 0.010 at 80,000, 160,000 and 2,000,000 particles. The energy absorbed by the horn is 0.998 ± 0.002 at 80,000 particles and 0.999 ± 0.002 at 160,000, and its radiated energy 0.989 ± 0.009 and 0.999 ± 0.007. The energy absorbed by the Gaussian bunch is 0.992 ± 0.007 at 80,000 particles and 1.002 ± 0.007 at 200,000. The deficit of the energy absorbed by the horn, 1.0%, 0.2% and 0.1% at the three numbers of particles, is that of a departure of the mean in inverse proportion to $M$ ([](#el-file-error)). The other series are consistent with that dependence and do not determine the exponent. One value among those of the energy absorbed stands apart, that of the halo at 160,000 particles, which is 1.019 ± 0.006. That energy is 6.3 nJ of a radiated energy of 757 nJ, and no cause was found.

The standard deviation of the radiated energy of the Gaussian bunch between files on the first line is 12.8% at 1000 particles, 3.3% at 20,000 and 0.7% at 200,000, which is a decrease approximately as $M^{-1/2}$. For the modulated bunch it is 15.9% at 20,000 particles and 1.8% at 2,000,000, in units of a radiated energy that is a difference.

A file of 200 particles of the Gaussian bunch has 41 to 49 candidates in the window of the slice of the greatest charge, which the cooperation length limits, and the program states a warning. Its radiated energy is 1.19 ± 0.06 of that of the reference and its energy absorbed 0.54 ± 0.04. At 1000 particles the two are 1.04 ± 0.03 and 0.87 ± 0.03, and at 5000 particles 0.98 ± 0.01 and 1.00 ± 0.02. On the second line the radiated energy is 0.992 ± 0.007, 1.003 ± 0.005 and 1.000 ± 0.005 at 5000, 20,000 and 80,000 particles.

:::{table} The slices of the pedestal of the horn, which are those with a charge between 0.1 and 0.3 of the greatest of a slice: the normalized emittances and the relative energy spread of the load at the first record, as means over those slices weighted by the charge and over the files, in units of those of the reference. The energy absorbed by the bunch is given in the same units, and for a stated window also over that of the same file at the derived window. The rows are files at the derived window and the default width of each state of the program, which is $\kappa = 1$ in the first and no kernel in the second, and files of 20,000 particles at the stated windows of [](#tab-el-forms-settings).
:label: tab-el-forms-pedestal

| line | state of the program | particles of a file | $W$ | files | emittance in $x$ | emittance in $y$ | relative energy spread | energy absorbed | over the same file at the derived window |
|---|---|---|---|---|---|---|---|---|---|
| Aramis | 2026-12-11 | 20,000 | 16.31 to 16.86 nm | 32 | 0.9998 ± 0.0008 | 0.9974 ± 0.0006 | 1.0008 ± 0.0005 | 0.9911 ± 0.0028 | 1 |
| Aramis | 2026-12-12 | 20,000 | 3.46 to 3.90 nm | 96 | 0.9926 ± 0.0005 | 0.9919 ± 0.0005 | 0.9988 ± 0.0003 | 0.9904 ± 0.0022 | 1 |
| Aramis | 2026-12-12 | 20,000 | 1.60 nm | 16 | 0.9825 ± 0.0008 | 0.9804 ± 0.0009 | 0.9980 ± 0.0008 | 0.9999 ± 0.0054 | 1.0098 ± 0.0021 |
| Aramis | 2026-12-12 | 20,000 | 15.50 nm | 16 | 0.9999 ± 0.0010 | 0.9973 ± 0.0008 | 1.0003 ± 0.0008 | 0.9882 ± 0.0051 | 0.9980 ± 0.0015 |
| Aramis | 2026-12-12 | 80,000 | 1.60 nm | 32 | 0.9952 ± 0.0004 | 0.9962 ± 0.0004 | 0.9993 ± 0.0002 | 0.9984 ± 0.0021 |  |
| Aramis | 2026-12-12 | 160,000 | 1.60 nm | 32 | 0.9973 ± 0.0003 | 0.9975 ± 0.0003 | 0.9999 ± 0.0002 | 0.9988 ± 0.0020 |  |
| LCLS | 2026-12-11 | 20,000 | 21.54 to 22.45 nm | 16 | 0.9974 ± 0.0008 | 0.9954 ± 0.0006 | 1.0005 ± 0.0007 | 1.0655 ± 0.0291 | 1 |
| LCLS | 2026-12-12 | 20,000 | 7.01 to 8.01 nm | 48 | 0.9915 ± 0.0007 | 0.9896 ± 0.0006 | 0.9998 ± 0.0005 | 0.9894 ± 0.0177 | 1 |
| LCLS | 2026-12-12 | 20,000 | 20.55 nm | 16 | 0.9972 ± 0.0008 | 0.9949 ± 0.0007 | 1.0004 ± 0.0007 | 1.0768 ± 0.0299 | 1.1025 ± 0.0269 |
:::

At the derived window a slice of the pedestal has about 200 candidates on both lines, a fifth of those of a slice at the maximum. The emittances of the slices of the pedestal are then lower than those of the reference by 0.7% to 1.0%. On the first line they are lower by 1.8% to 2.0% with a window of one slice, which has about 85 candidates there, by 0.4% to 0.5% and by 0.3% in the files of 80,000 and 160,000 particles, whose slices of the pedestal have about 340 and 680, and by 0.3% or less with the two windows near 16 nm, which have more than 800. The departure is in inverse proportion to the number of candidates, as is the bias of the emittance of a sample, which is the square root of a determinant of its second moments. The relative energy spread is within 0.2% of that of the reference in every row.

The number of candidates of a slice of the pedestal does not determine the energy absorbed, which on the first line is nearly all absorbed in the pedestal. With the window of 15.5 nm, which has four times the candidates, it is 0.998 ± 0.002 of that of the same file at the derived window. With the window of one slice it is larger by 1.0% ± 0.2%, the emittances being lower by a further 1.0%, so that two errors of opposite sign then cancel. The deficit of 1.0% ± 0.2% at the derived window decreases with the number of particles of the file, to 0.2% ± 0.2% at 80,000 and 0.1% ± 0.2% at 160,000. One length of the window for every slice was retained for these reasons ([](#el-file)). On the second line the horn radiates 124 nJ and absorbs 3.6 nJ, and the energy absorbed is not determined to better than 2%.

:::{table} Files of 20,000 particles loaded by builds that differ in the mean of a slice, each with the derived window of the densest part of the bunch and no kernel, in units of the reference. The last row of a form is the program of 2026-12-12. The quantity named in a row is taken over that of the same file in that program, as a mean over the files with its standard error.
:label: tab-el-forms-builds

| line | form | mean of a slice | files | radiated energy | greatest power at the exit | energy above the seed power | quantity | over the same file in the last build |
|---|---|---|---|---|---|---|---|---|
| Aramis | transverse halo | the value of the line at the center | 32 | 0.9950 ± 0.0021 | 1.0015 ± 0.0040 | 0.9950 ± 0.0022 | radiated energy | 1.0009 ± 0.0000 |
| Aramis | transverse halo | the value at the center of a polynomial of the second degree | 32 | 0.9859 ± 0.0022 | 0.9960 ± 0.0041 | 0.9859 ± 0.0022 | radiated energy | 0.9917 ± 0.0004 |
| Aramis | transverse halo | the line and its second difference, for the value at the center | 32 | 0.9944 ± 0.0022 | 1.0012 ± 0.0040 | 0.9944 ± 0.0022 | radiated energy | 1.0003 ± 0.0000 |
| Aramis | transverse halo | the same, with the slope of the line along the slice | 32 | 0.9941 ± 0.0022 | 1.0011 ± 0.0040 | 0.9941 ± 0.0022 | radiated energy | 1 |
| Aramis | modulated energy | the value of the line at the center | 16 | 1.2888 ± 0.0352 | 1.0953 ± 0.0139 | 1.1489 ± 0.0170 | energy above the seed power | 1.0985 ± 0.0017 |
| Aramis | modulated energy | the value at the center of a polynomial of the second degree | 16 | 1.0744 ± 0.0372 | 1.0332 ± 0.0136 | 1.0275 ± 0.0182 | energy above the seed power | 0.9819 ± 0.0048 |
| Aramis | modulated energy | the line and its second difference, for the value at the center | 32 | 1.0850 ± 0.0266 | 1.0493 ± 0.0109 | 1.0346 ± 0.0139 | energy above the seed power | 0.9964 ± 0.0006 |
| Aramis | modulated energy | the line and its second difference, for the mean over the slice | 32 | 1.1219 ± 0.0269 | 1.0600 ± 0.0110 | 1.0555 ± 0.0140 | energy above the seed power | 1.0165 ± 0.0006 |
| Aramis | modulated energy | the same, with the slope of the line along the slice | 96 | 1.0865 ± 0.0200 | 1.0380 ± 0.0076 | 1.0366 ± 0.0108 | energy above the seed power | 1 |
:::

The builds of [](#tab-el-forms-builds) are not states of the program. Each was made from the program of 2026-12-12 with another mean of a slice, in order to compare the forms of that mean that [](#el-file) describes. For the halo, whose means do not vary along the bunch, the value at the center of a polynomial of the second degree gives a radiated energy that is lower by 0.83% ± 0.04% than that of the same file in the program, and the other three forms agree within 0.1%. The standard error of the value of the polynomial is 1.5 times that of the value of the line, and the statistical error of the means of the slices lowers the gain. For the modulated bunch the value of the line at the center gives 1.099 ± 0.002 of the energy above the seed power of the program, and the polynomial 0.982 ± 0.005. The line with its second difference, taken as the value at the center, gives 0.996, and taken as the mean over the slice it gives 1.017 where the slope of the line is not carried along the slice. The last row is Eq. [](#eq-el-mean) with the term $\mathbf{b}_i(\tau - s_i)$ of Eq. [](#eq-el-draw), which loads the variation of the mean energy within a slice.

(el-file-genesis)=
#### Comparison with the import of Genesis4

Genesis4 imported the same file of 20,000 particles, without the chirp, under `one4one`, with `slicewidth` equal to the derived window of this load divided by the length of the bunch. The number of particles in every slice of Genesis4 was the charge of the window rounded to a whole number of electrons, with no exception among its slices, and the numbers of electrons of this load, as means over 8 seeds, differed from the mean of the two neighboring slices of Genesis4 by 1.5% rms. The rms of each coordinate over the slices that hold more than a quarter of the greatest number is given as a ratio.

| coordinate | Genesis4 over this load, less 1 | Genesis4 over the candidates of the file, less 1 |
|---|---|---|
| $x$ | $-0.032$ | $-0.031$ |
| $y$ | $-0.025$ | $-0.025$ |
| energy | $-0.033$ | |
| $p_x$ | | $-0.033$ |
| $p_y$ | | $-0.027$ |

This load has the covariance $\Sigma_i$ of Eq. [](#eq-el-draw), which the check holds within its sampling error ([](validation.md#val-electron-load)). The slices of Genesis4 are narrower than the particles of the file by 2% to 3% in each coordinate, in agreement with the measurement of its rule on a Gaussian in [](#el-kernel). The rule places each added particle between a candidate and the candidate nearest to it, which lies on average toward the center of the distribution ([](#sec-import)). The slice emittance of Genesis4 in $x$ is 6% below that of this load.

(el-file-gain)=
#### The gain against Genesis4

The Gaussian bunch of [](#el-window) on the Aramis line, with the seed of 100 MW over three undulators, was run through Genesis4 under `one4one` by `tests/scripts/measure_electrons_file.py genesis`. Genesis4 loaded the bunch once from a file of 20,000 particles, with the `slicewidth` of [](#el-file-genesis) for the derived window of 4.6 nm, and once from the description of the bunch, with the Twiss parameters at the head of the Bmad lattice. This program was run from the same file and from the description. Both codes used a transverse grid of 64 points over a half width of 200 µm, and `run.source_filter` was off here, since Genesis4 has no such filter.

Genesis4 places the latest particle of a file at the start of its window, where the seed leaves the tail of the bunch as the field slips forward. The window of Genesis4 was therefore started before the file, so that the bunch is centered in the window as this program centers it. The radiated energy of both codes is the sum, over the slices from the tail of the bunch to the head of the window, of the power less that of the seed. Each value is one run, and this program was run with `run.ran_seed = 101`.

:::{figure} figures/electrons-file-gain.svg
:label: fig-el-file-gain
:width: 85%
:alt: Five curves of the radiated energy in microjoules against the position s from 0 to 13.5 m. All five fall to about minus 0.012 near 6.5 m and then rise. Three curves lie on one another and reach 0.19 at the exit: Genesis4 from the description, this program from the description, and this program with the electrons drawn from the file. Genesis4 from the file rises above them from 7 m and reaches 0.26 at the exit. This program from the description with the moments of the load of Genesis4 lies between and reaches 0.23.
The radiated energy along the first three undulators of the Aramis line for a bunch seeded with 100 MW. Genesis4 and this program agree where each loads the bunch from its description, and the electrons that this program draws from a file of 20,000 particles follow the same curve. The load of the same file by Genesis4 radiates more. The dotted curve is this program from the description with the slice emittances and the energy spread of that load. `docs/figures/electrons-file-gain.tsv` holds the curves.
:::

:::{table} The radiated energy at 13.49 m, the exit of the third undulator.
:label: tab-el-file-gain

| load | radiated energy | in units of Genesis4 from the description |
|---|---|---|
| Genesis4, from the description | 0.1889 µJ | 1 |
| this program, from the description | 0.1888 µJ | 0.999 |
| this program, electrons drawn from the file | 0.1861 µJ | 0.985 |
| Genesis4, from the file | 0.2592 µJ | 1.372 |
| this program, from the description with the slice emittances and the energy spread of the load of Genesis4 from the file | 0.2326 µJ | 1.231 |
:::

The two codes agree on the described bunch to 0.1%, where the scatter of one run over the seeds is 0.9%. The electrons drawn from the file radiate 1.5% less than the described bunch, which is within the standard deviation of 2.2% between files ([](#tab-el-files)). The load of the same file by Genesis4 radiates 37% more than the load of the description by Genesis4. The slice emittances of that load are 0.930 and 0.978 of the described values and its energy spread is 0.960, as means over the slices above half the peak current. This program, run from the description with those emittances and that energy spread, radiates 23% more than with the described values. The narrower second moments of the load of Genesis4 thus account for about two thirds of its excess, and the remainder was not attributed.
