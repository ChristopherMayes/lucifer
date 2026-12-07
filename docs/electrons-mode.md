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
:alt: A plot of the relative momentum deviation against the arrival coordinate. Points that rise from the lower left to the upper right are the particles of a file. A shaded band of length W about the position s_i contains the points that are the candidates of the slice, and a straight line through them is the linear fit. A narrower band of length Delta s at the center is the slice, and it contains many small points, the electrons, scattered about the value of the line at the center of the slice with no slope.
The draw of the electrons of one slice from the particles of a file, in the plane of the arrival coordinate $\tau$ and the relative momentum deviation $\delta$. The particles within the sampling window of length $W$ about the center $s_i$ of the slice are its candidates. The line is the linear fit of $\delta$ of the candidates against $\tau$. Each electron takes the deviation of one candidate from the line, is displaced by the kernel, and is placed about the value of the line at $s_i$, at a uniform position within the slice of length $\Delta s$. The spread of the electrons is that of the candidates about the line, and the variation of the line over the window does not enter it. The figure is a schematic. Every count in it is for the picture, and the positions were drawn at random.
:::

### The candidates and the numbers of electrons

Let particle $j$ of the file have the arrival coordinate $\tau_j$ of Eq. [](#eq-kinematics) of [](#sec-chart), the weight $w_j$, and the five coordinates $\mathbf{u}_j = (x, p_x/p_0, y, p_y/p_0, \delta)$. The slices are placed as the keep mode places them ([](#sec-keep)): from the earliest particle, or with the bunch centered in a stated window. The candidates of slice $i$, whose center is $s_i$, are the particles of the sampling window,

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
  \mathbf{u} = \mathbf{a}_i + c_i\,\frac{\mathbf{r}_j + h\,L_i\,\mathbf{g}}{\sqrt{1+h^2}} , \qquad c_i^2 = \frac{n_{\mathrm{eff}}}{n_{\mathrm{eff}} - p} ,
$$ (eq-el-draw)

where $\mathbf{g}$ is five independent normal numbers of unit variance and $h$ is the width of the kernel in units of the rms values of the candidates. This is the simulation from a kernel estimate of the density with a Gaussian kernel of covariance $h^2 S_i$, which requires no evaluation of the estimate ([](references.md#ref-silverman)). The kernel alone would increase the covariance to $(1+h^2)S_i$, and the division by $\sqrt{1+h^2}$ restores it. The factor $c_i$ accounts for the parameters of the fit. The fit takes $p$ parameters of each coordinate from the candidates, the mean and the slope, so that $p = 2$, or $p = 1$ where no slope is fitted. The expectation of $S_i$ is therefore less than the covariance of the distribution that the candidates sample by the factor $(n_{\mathrm{eff}} - p)/n_{\mathrm{eff}}$, where $n_{\mathrm{eff}}$ is the effective number of candidates of Eq. [](#eq-el-kernel), and $\Sigma_i = c_i^2 S_i$ has that covariance as its expectation. The difference $n_{\mathrm{eff}} - p$ is taken as not less than 1. The mean of the electrons of a slice is thus $\mathbf{a}_i$, the value of the fit at the center of the slice, and their covariance is $\Sigma_i$, for any $h$. The phase of the electron is distributed uniformly over the $2\pi\,\texttt{n\_wavelength}$ of the slice, so that Eq. [](#eq-electrons-noise) holds as it does for a described bunch.

The candidate is found by a bisection of the cumulative charge of the particles, which are sorted once by their arrival coordinate. The number of operations for one electron therefore increases as the logarithm of the number of candidates. Each slice has a random state of its own, as in [](#el-load), and the slices are loaded in threads.

The draw reproduces the first and second moments of the candidates, and the linear dependence of the first moments on the arrival time from one slice to the next. Three properties of the file are altered. A dependence of a mean on the arrival time that is not linear over the window contributes to the spread of the slice. Structure of the distribution that is narrower than $h$ times its rms value is smoothed. Since the kernel is Gaussian, the excess kurtosis of each coordinate is reduced by the factor $(1+h^2)^{-2}$.

### The width of the kernel

The width is

$$
  h = \kappa \left( \frac{4}{3\,n_{\mathrm{eff}}} \right)^{1/5}, \qquad n_{\mathrm{eff}} = \frac{\bigl(\sum_{j\in C_i} w_j\bigr)^2}{\sum_{j\in C_i} w_j^2} ,
$$ (eq-el-kernel)

where $\kappa$ is the key `beam.electrons_smoothing`, whose default is 1. For $\kappa = 1$ this is the width that minimizes the mean integrated square error of the estimate of a Gaussian density in one coordinate ([](references.md#ref-silverman)), and it is 0.27 for 1000 candidates of equal weight. The corresponding width for a density in five coordinates, $(4/7n)^{1/9}$, is 0.44 at that number. The width for one coordinate is used since the quantities that a run depends on are projections of the distribution on one or two coordinates. The choice was made by measurement on distributions that are not Gaussian, against the width for five coordinates and against a width taken from the distance of a candidate to its neighbors ([](#el-kernel)). The gain of a seeded line was found to depend on the width only weakly, within the scatter between one file and another ([](#el-window)). With $\kappa = 0$ there is no kernel, and each electron has the residual of a candidate multiplied by $c_i$.

### The sampling window

The length $W$ is the key `beam.electrons_window`, in meters. A stated length shorter than one slice is refused, since the particles between the windows of two slices would enter no draw. A longer window contains more candidates, so that the moments of a slice have a smaller statistical error, and it averages the current and the moments of the bunch over a greater length. When the key is not set, the window is derived from the file. Let $W_n$ be the median, over the particles of the file, of the length centered on a particle that contains 1000 particles, and let $L_c = \lambda_0/(4\pi\rho)$ be the cooperation length of [](#sec-window), with the one-dimensional Pierce parameter $\rho$ evaluated from the first FEL element and from the current and the rms size of the file over the stretch of length $W_n$ that holds the most charge. Where $L_c$ is shorter than $W_n$, the current of that stretch is a mean below the peak of the bunch, and $\rho$ and $L_c$ are evaluated again over a stretch of length $L_c$, in three evaluations at most. Then

$$
  W = \min\bigl( \max(W_n, \Delta s),\; \max(L_c, \Delta s) \bigr) .
$$ (eq-el-window)

A window of 1000 candidates determines the current of a slice to 3% and each of its variances to 4.5%, as the standard errors of a sample of that size. The cooperation length is the length over which the radiation averages the properties of the beam, so that a longer window would remove from the load a variation of the bunch to which the gain responds. Where the cooperation length limits the window, the file has fewer than 1000 particles in that length, and a warning states their number. For a file of 1000 particles or fewer, $W_n$ is the length of the bunch, and a warning states the number of its particles where the cooperation length does not limit the window. The number 1000 and the limit were examined by measurement on bunches a few cooperation lengths long ([](#el-window)): the derived window gave the gain of a window of one slice, a window of a cooperation length or more lowered it as the averaging of the current does, and the gain varied more from one file to another where a file had fewer than 1000 particles in a cooperation length.

The derived length and the width of the kernel at the slice of the greatest charge are printed in the header of the run, and are recorded as `params/beam/electrons_window`, `setup/electrons_window_particles` and `setup/electrons_kernel_width` of the [stats file](glossary.md#gl-statistics-file).

### A file of single electrons

A file in which each particle is already one electron is not drawn from. Its particles are retained at their own coordinates, as in the keep mode without the [quiet start](glossary.md#gl-quiet-start). Such a file is recognized by its weights: the charges are equal, and their sum is as many electrons as there are particles.

:::{dropdown} Sources
`load_electrons_from_bunch`, `window_bounds` and `window_moments` of `src/fel_init_mod.f90` have no Genesis4 original. Under its `one4one` option Genesis4 imports a distribution in [`SDDSBeam::init`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/SDDSBeam.cpp#L58): the number of particles of a slice is the charge of the sampling window rounded to a whole number of electrons, and the candidates are enlarged to that number by [`addParticles`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/SDDSBeam.cpp#L471), the interpolation of [](#sec-import), which examines every candidate for every added particle. Here the numbers are drawn, the kernel is that of Eq. [](#eq-el-draw), and the linear fit of Eq. [](#eq-el-fit) has no counterpart in Genesis4. The removal and restoration of a correlation with the arrival time is that of Qiang et al., who use a cubic spline for the energy alone and a uniform kernel of stated size ([](references.md#ref-qiang-2009)).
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

The [validation suite](glossary.md#gl-validation-suite) tests the mode in its `electron-load` section ([](validation.md#val-electron-load)): the number and the weights of the particles, the noise of [](#eq-electrons-noise) at the harmonics and between them, the independence of the slices, the refusals, the migration pass, the independence of a tracked Gaussian bunch of the number of threads and of the schedule, and the pulse energy after one undulator as a ratio to that of the weight load. For a bunch file it tests the numbers of electrons, the moments of the slices against those of the candidates, the noise, a chirped bunch, the comparison with the `one4one` import of Genesis4, and the pulse energy after one undulator against that of the described bunch.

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

The records of this section were made on 2026-12-05 for the draw of [](#el-file), with the release build of the program as of the changelog entry of that day that added the draw, GNU Fortran 15.3.0, on an Apple M3 Max. Genesis4 is version 4.6.16. The record of the kernel runs no program.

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
| 5 nm | 5566 | 1.003 | 1.031 |
| 15 nm | 14340 | 1.004 | 1.187 |

With the fit the energy spread of a slice does not depend on the length of the window within 0.6%. The check holds it within 2% ([](validation.md#val-electron-load)).

(el-window)=
#### The sampling window, the number of particles of the file and the gain

The dependence of the gain on the sampling window and on the file was measured by `tests/scripts/measure_electrons_file.py` on two lines. A Gaussian bunch with a peak current of 3000 A and a normalized emittance of 0.4 µm in each plane, with no correlation among its coordinates, is tracked through the first undulators of the line with a seed of 100 MW. At that power the contribution of the shot noise is small, so that one run measures the gain of its load. The measured quantity is the radiated energy, which is the pulse energy at the exit less the energy of the seed. The bunch is loaded in the electrons mode from its description ([](#el-load)) and from files that Bmad generated from the same description. Each ratio below is the radiated energy of a load from a file divided by that of the load from the description with the same `run.ran_seed`, as a mean over the seeds 101 to 104 or over the first two of them.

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

Between a window of one slice and the derived window the radiated energy differs by less than the scatter over the seeds. A window of one cooperation length lowers it by 1% to 5%, and a window of four by 10% to 27%. The described bunch whose current has the same rms length reproduces the reduction to within 3% on the first line and 1% on the second, so that the reduction is that of the averaged current. These bunches are two to three cooperation lengths long, and a longer bunch is averaged less by the same window.

A file is one sample of the bunch. The sampling error that it carries was measured with five files of each number of particles, generated with five seeds, each loaded at the derived window over two seeds of the run.

:::{table} The radiated energy over five files, in units of that of the described bunch: the mean and the rms deviation over the files. A file of 5000 or of 1000 particles has fewer than 1000 in a cooperation length, and its window is the cooperation length, at which the described bunch of the lengthened current radiates 0.983 on the Aramis line.
:label: tab-el-files

| line | particles of a file | $W$ | candidates of the densest slice | $h$ | mean | rms over the files |
|---|---|---|---|---|---|---|
| Aramis | 20,000 | 4.6 to 4.8 nm | 1245 to 1359 | 0.25 | 0.979 | 0.008 |
| Aramis | 5000 | 15.4 to 15.8 nm | 993 to 1073 | 0.26 | 0.991 | 0.019 |
| Aramis | 1000 | 15.0 to 16.2 nm | 200 to 227 | 0.36 | 0.943 | 0.087 |
| LCLS | 20,000 | 9.2 to 9.6 nm | 1251 to 1370 | 0.25 | 0.995 | 0.011 |
:::

On the Aramis line one file of 200,000 particles, whose derived window is one slice with 4268 candidates, gave 0.996 over four seeds, and one file of 200 particles, with 45 candidates in a window of 15.8 nm, gave 0.878. On the LCLS line one file of 5000 particles, with 695 candidates in a window of 20.2 nm, gave 1.010.

The scatter over the files falls from 9% for files of 1000 particles, which have 200 candidates in a cooperation length, to 2% for files of 5000 and to 1% for files of 20,000, whose derived window is less than half a cooperation length. The mean over the five files of 20,000 particles is 0.5% below the described bunch on the LCLS line, which is its standard error. On the Aramis line it is 2% below, which is six times its standard error. The slice emittances of those loads do not account for that difference: their means over the five files are 0.999 and 1.003 of the described values. The cause of the difference was not determined.

The width of the kernel was varied on the same five files of the Aramis line.

:::{table} The radiated energy over the five files of 20,000 particles of the Aramis line, in units of that of the described bunch, against `beam.electrons_smoothing`. The value 1.68 gives the width of Silverman for five coordinates at this number of candidates.
:label: tab-el-smoothing

| $\kappa$ | $h$ | mean | rms over the files |
|---|---|---|---|
| 0 | 0 | 0.976 | 0.010 |
| 1 | 0.253 | 0.979 | 0.008 |
| 1.68 | 0.426 | 0.982 | 0.008 |
| 4 | 1.01 | 0.990 | 0.012 |
:::

The mean rises by 1.4% from no kernel to a kernel as wide as the distribution, which is of the size of the scatter over the files. The gain therefore does not select a width, and the width of Eq. [](#eq-el-kernel) rests on the densities of [](#el-kernel).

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

Genesis4 places the earliest particle of a file at the start of its window, where the seed leaves the tail of the bunch as the field slips forward. The window of Genesis4 was therefore started before the file, so that the bunch is centered in the window as this program centers it. The radiated energy of both codes is the sum, over the slices from the tail of the bunch to the head of the window, of the power less that of the seed. Each value is one run, and this program was run with `run.ran_seed = 101`.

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

The two codes agree on the described bunch to 0.1%, where the scatter of one run over the seeds is 0.9%. The electrons drawn from the file radiate 1.5% less than the described bunch, as in [](#tab-el-files). The load of the same file by Genesis4 radiates 37% more than the load of the description by Genesis4. The slice emittances of that load are 0.930 and 0.978 of the described values and its energy spread is 0.960, as means over the slices above half the peak current. This program, run from the description with those emittances and that energy spread, radiates 23% more than with the described values. The narrower second moments of the load of Genesis4 thus account for about two thirds of its excess, and the remainder was not attributed.
