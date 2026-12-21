---
title: "Grid and particle-count dependence of SASE power"
short_title: SASE convergence
tags: [explanation, record]
---

Self-amplified spontaneous emission (SASE) is simulated by starting the radiation field at zero and letting the [shot noise](glossary.md#gl-shot-noise) of the electron beam seed the instability. Such a simulation is commonly called unseeded. The field power an unseeded simulation reports depends on two numerical parameters that have no physical counterpart: the transverse cell size of the field grid and the number of [macroparticles](glossary.md#gl-macroparticle) per [slice](glossary.md#gl-slice). The dependence is large. In the measurements of this page the exit power of a short bunch changes by two orders of magnitude between the coarsest and the finest grid, and four times the macroparticles reduces it several times ([](#sn-bunch-length)).

The power of a SASE simulation is usually the quantity of interest. A power that moves by two orders of magnitude with the discretization cannot be quoted without a convergence statement. The standard comparison between codes cannot detect the dependence. Two codes that discretize the transverse plane and the particle distribution in the same way agree with each other at every grid and every particle count, whatever the physical answer is.

The measurements reported here separate the physical power from the numerical part by resolving the far field of the radiation into the part inside the mode of the FEL and the part outside it. The power inside the mode is the same for every grid and every particle count within the statistical fluctuation of SASE. It starts at the physical spontaneous emission of the beam and saturates where theory predicts. The power outside the mode carries the whole dependence. It is the radiation of the point-like macroparticle [beamlets](glossary.md#gl-beamlet) into the angles the grid can represent. It scales inversely with the number of beamlets, and it increases as the cells shrink. At the grids and particle counts in common use, and with no filter on the source, the total field power of an unseeded simulation is mostly this part. The [source filter](glossary.md#gl-source-filter) of Lucifer, which is on by default, removes it ([](#sec-convergence)). Two of these findings are known. Tanaka established in 2024 that the power inside the mode is what amplifies, and that two codes agreeing with each other can both depend on the macroparticle count. The agreement of the power inside the cone with the spontaneous emission is the known behaviour of the loading. The measurements here add the far-field split against z, the separation of the beamlet count from the particle count, and the dependence on the cell size ([](#prior-work)).

The page has two parts. The first describes the model, derives the dependence of the emission outside the mode on the cell size and the ratio of the two angles from which the edge of the source filter is derived, and reviews the prior work and the remedies. Everything above the heading [Measurements](#sn-measurements) follows from the method and from the literature and holds for any undulator line, and a result for a named line stands in a worked example. The second part is the record of the measurements: the method, the two parts of the emission in turn, the comparison with Genesis4, the criterion for the grid, the time [window](glossary.md#gl-window) and the particle count, and the source filter on four lines.

(sn-model)=
## The model

The particle [loader](glossary.md#gl-load) groups the macroparticles of a slice into beamlets that share their transverse coordinates and energy and differ only in phase, with the phases spaced uniformly over one radiation period. This is the [quiet start](glossary.md#gl-quiet-start): a beamlet has no bunching at any harmonic until the loader imposes it. The loader then imposes the shot noise, so that the rms bunching of each slice at each harmonic equals the shot-noise value $1/\sqrt{N_\lambda}$ for the $N_\lambda$ electrons the slice represents. Fawley's algorithm perturbs the phases ([Fawley 2002](references.md#ref-fawley)). It is the method `first_order` of the program, and the default method assigns a number of electrons to each macroparticle and leaves the phases unchanged ([](#sec-noise)).

:::{prf:example} The shot noise of one slice
:label: ex-sn-bunching
On the [Benchmark1-SASE line](glossary.md#gl-aramis) the current is 3.0 kA and the wavelength is 0.1 nm. A slice of twelve wavelengths represents $N_\lambda = 12\lambda I/(ec) = 7.5\times10^{4}$ electrons, and its rms bunching is $1/\sqrt{N_\lambda} = 3.7\times10^{-3}$.
:::

Each beamlet occupies a single transverse point on the deposition grid. The paraxial field solver carries every transverse wavenumber up to the Nyquist wavenumber of the grid, and the source term has no angular dependence. A point beamlet therefore radiates its noise at the resonant wavelength into every angle the grid can represent. A real undulator of $N_w$ periods emits at the resonant wavelength only within the central cone of half angle $\theta_{con} = \sqrt{1+K^2}/(\gamma\sqrt{N_w})$. Emission at an angle $\theta$ is red-shifted by the relative amount $\gamma^2\theta^2/(1+K^2)$. Emission outside the cone is therefore outside the bandwidth $1/N_w$ of the undulator and, at the angles a fine grid represents, far outside the bandwidth $\rho$ of the FEL. The model applies no such cutoff. Spontaneous emission enters the field in no other way. The key `bmad.radiation_fluctuations_on` acts on the particle energies and never on the field.

Once the beam is bunched, each beamlet radiates coherently with its own bunching factor, again into every angle the grid can represent. A real beam radiates coherently only within the mode of the FEL, because the bunching is correlated across the beam only there. The wide-angle emission of $N_b$ beamlets of charge $Q_b$ and bunching $b$ is $N_b (Q_b b)^2$ times a geometric factor set by the grid. The coherent emission is $(N_b Q_b b)^2$ times the coupling to the mode. The ratio of the two is therefore of order $1/N_b$ times a factor that depends on the cell size. This part of the power is an artifact of the macroparticle representation.

(sn-exponent)=
## The exponent of the cell size

The number of transverse modes the grid carries scales as $1/dx^2$, and a deposit alone follows that exponent whatever its shape function. The power outside the mode that a run reports follows that exponent on a coarse grid and rises more slowly on a fine one, so the shortfall arises between the deposit and the plane at which the field is recorded. It is the coherence of a wide-angle mode along $z$. The solver propagates the field between deposits, and a mode at angle $\theta$ slips against the axial wave by $k_s\theta^2\Delta z/2$ per step, the paraxial form of the angular red shift. The field record slips one slice past the beam every $s\lambda_u$ of undulator, $s$ being the [slice spacing](glossary.md#gl-slice-spacing) in wavelengths. A field slice therefore receives the deposits of one static beam slice for $N_{\rm ref} = s\lambda_u/\Delta z$ steps and of an independent one after. A block of $N$ deposits adds as $\sin^2(N\phi/2)/\sin^2(\phi/2)$, which is $N^2$ while the block is coherent and $N$ once it is not. Every mode of a coarse grid therefore counts fully and the exponent is 2. The modes beyond the knee at $\theta_t = \sqrt{\lambda/(s\lambda_u)}$ count $1/N_{\rm ref}$ of that, and the exponent falls where the Nyquist angle of the grid exceeds the knee. [](#ex-convergence-angle) evaluates the knee for one line.

Three consequences follow. The knee is proportional to $s^{-1/2}$. The step determines the contrast above the knee, and at a step of one slice of slippage the exponent is 2 at every cell. The half width of the grid does not enter. The sum over the modes of the grid, with nothing fitted, gives the exponent at each cell, and the record compares it with four sweeps ([](#sn-outside)).

(sn-angles)=
## The two angles of the source filter

The source filter places its edge at the larger of two angles ([](#sec-source-filter)): four diffraction angles of the mode, $4\lambda/(2\pi\sigma_x)$, and the angle $\sqrt{2\rho\lambda/\lambda_u}$ at which the resonant wavelength is red-shifted by $\rho$. One number determines their ratio. With the Rayleigh length $z_R = 4\pi\sigma_x^2/\lambda$ of a Gaussian mode of the rms size $\sigma_x$ of the beam, and the one-dimensional power gain length $L_{1D} = \lambda_u/(4\pi\sqrt{3}\,\rho)$,

$$
  \frac{4\lambda/(2\pi\sigma_x)}{\sqrt{2\rho\lambda/\lambda_u}} \;=\; \sqrt{\frac{32\sqrt{3}\,L_{1D}}{z_R}} \;\approx\; \frac{7.44}{\sqrt{z_R/L_{1D}}} .
$$ (eq-angle-ratio)

The quotient $L_{1D}/z_R$ is the diffraction parameter $\eta_d$ of Ming Xie's fit ([Xie 2000](references.md#ref-sase-theory)), so that the ratio of the two angles is $\sqrt{32\sqrt{3}\,\eta_d}$ and is determined by that one known parameter. The mode angle is therefore the larger of the two wherever $z_R/L_{1D}$ is below $32\sqrt{3} \approx 55$. With the gain length $L_g$ of a three-dimensional fit in place of $L_{1D}$, the coefficient is smaller by the factor $\sqrt{L_{1D}/L_g}$, which differs from line to line. The record states the coefficient on four lines and the range of the ratio over which the default of the filter was measured ([](#sn-range)).

(prior-work)=
## Prior work

Penman and McNeil solved the loading of shot noise on macroparticles in one dimension ([Penman and McNeil 1992](references.md#ref-penman-mcneil)). Fawley gave the multidimensional algorithm on beamlets that Genesis4 and Lucifer use, with the higher harmonics loaded to the same statistics and the spontaneous emission of the loaded beam as its test ([Fawley 2002](references.md#ref-fawley)). McNeil, Poole and Robb extended the loading to unaveraged models ([McNeil, Poole and Robb 2003](references.md#ref-mcneil-2003)). None of these addresses the transverse plane beyond the beamlet sharing one position. Fawley, and Huang and Kim, examined what a grid code does with the spontaneous emission it loads ([Fawley 2003](references.md#ref-fawley-2003), [Huang and Kim 2003](references.md#ref-huang-kim-2003)). A transverse grid represents an artificially limited number of modes. The on-axis far-field intensity and the power within the central cone agree with the analytic spontaneous emission. The total spontaneous power depends on the mode content of the code. It grows by more than an order of magnitude from an axisymmetric code to a three-dimensional one, while the two agree in the exponential regime. The agreement inside the cone reported on this page is therefore the known behaviour of the loading. The disagreement outside the cone is the known dependence on the mode content, here in the direction of too much rather than too little. The grid carries the resonant wavelength to angles where the real emission is red-shifted.

Litvinenko stated that a macroparticle radiates as a single charge many times the electron's, and so radiates anomalously strongly. He proposed paired clones of opposite charge to separate the induced from the spontaneous part ([Litvinenko 2015](references.md#ref-litvinenko)). Pausch and co-workers give the mechanism exactly for the radiation diagnostics of particle-in-cell codes. A point-like macroparticle radiates coherently with its whole weight, the Fourier transform of its shape function bounds that emission above the inverse cell size, and a form factor over the electrons it represents restores the incoherent part ([Pausch et al. 2018](references.md#ref-pausch)). Andriyash, Lehe and Malka note that the spontaneous emission of a simulation with few macroparticles can differ greatly from the physical one ([Andriyash, Lehe and Malka 2015](references.md#ref-andriyash)). Tanaka established the point for FEL grid codes ([Tanaka 2024](references.md#ref-tanaka)). SIMPLEX and GENESIS agree with each other while both overestimate the gain at low macroparticle counts. The local bunching factor holds a spatially incoherent component whose radiation diverges by diffraction and takes no part in the amplification. Dropping that component and adding the physical spontaneous emission back analytically converges with far fewer macroparticles. His grid was fixed. The measurements here add the separation of the beamlet count from the particle count, the dependence on the cell size, the scaling law, and the far-field split against z. The diagnosis and the shared dependence of two codes are his.

Remedies of three kinds exist. Genesis4 carries an angular filter on the source term since release 4.6.12, `source_filter`, a sigmoid in normalized spatial frequency applied to the transformed source term. Its changelog describes the filter as suppressing strongly diffracting field components from a rough distribution of the source term ([Genesis4](references.md#ref-genesis4)). MINERVA represents the field in 20 to 30 Gaussian modes and requires at least 8000 particles per slice, more for transverse resolution or harmonics ([Freund et al. 2017](references.md#ref-minerva)). A field of a few tens of smooth modes carries no wide-angle content. Tanaka's coherent retrieval keeps a few Laguerre-Gauss orders of the bunching and is the extreme filter. Hwang and Qiang treat the artificial noise of particle migration across the longitudinal mesh, the corresponding problem in the other direction ([Hwang and Qiang 2018](references.md#ref-hwang-qiang)). No printed guidance on the cell size was found beyond the Genesis4 manual's advice to use an odd number of grid points for a point on axis. Here 255 and 256 points agree.

(sn-remedies)=
## The remedies beside the filter

Tanaka's coherent retrieval keeps the lowest Laguerre-Gauss orders of the bunching and adds the physical spontaneous emission back analytically ([Tanaka 2024](references.md#ref-tanaka)). Lucifer carries it as `run.source_model = "coherent"` ([](#sec-coherent-source)), which refuses a dark start, because the model omits the spatially incoherent emission from which an unseeded run starts. Litvinenko's clones separate the induced from the spontaneous radiation by pairing each macroparticle with one of opposite charge ([Litvinenko 2015](references.md#ref-litvinenko)). A deposition kernel of fixed physical width, wider than one cell, is the real-space form of the form factor of Pausch and co-workers ([Pausch et al. 2018](references.md#ref-pausch)). Any of the three changes the field the two codes compute from the same distributions. Each would therefore be a switch, off by default, and measured against the power inside the mode rather than against Genesis4.

(sn-measurements)=
## Measurements

The sections above are general. This section is the record of the measurements, and it is kept as measured. Every run of it was made on 2026-10-23 with the production build of Lucifer at commit `631235b`, from a tree with uncommitted changes, and with Genesis4 4.6.15. One part is older and states its own day ([](#sn-four-configurations)). The runs of Lucifer were made on the GPU [backend](glossary.md#gl-device) `metal`, which computes in single precision, and those of Genesis4 on the CPU. No [keystone](glossary.md#gl-keystone) repeats a run of this record. A keystone writes the twelve generated tables again from the four committed files of the runs and requires that no table changes.

*Measured 2026-10-23. Kept as measured, without its computer, its toolchain and its number of threads.*

Every measured table below is written from the record of the runs that measured it, one JSON file for each line that `tests/scripts/startup_noise.py` writes beside its figures, and the record states what was run.

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-provenance -->
:end-before: <!-- end tab-sn-provenance -->
```

The script [startup_noise.py](../tests/scripts/startup_noise.py) runs the simulations, draws the figures and writes every number quoted here to a JSON file, which is [startup-noise.json](generated/startup-noise/startup-noise.json) for the Benchmark1-SASE line. The script and the four files are part of this documentation. The script is run on demand:

```
python3 startup_noise.py --exe <lucifer> --genesis <genesis4> \
        --examples <examples> --latdir <tests> --workdir <dir> --out <dir> \
        [--machine aramis|flash|flash1|lcls]
```

The option `--machine` selects one of the four lines, whose lattices are `examples/aramis.bmad`, `tests/bmad/flash.bmad`, `examples/flash1/flash1.bmad` and `examples/lcls/lcls.bmad`. Every run is kept in the work directory under the text of its input file, so that a second pass runs only the input files that have changed. The nine experiments of the script are listed in [](#tab-sn-experiments).

Every input file of Lucifer states the grid in `field.grid_n_pts` and `field.grid_half_width`, the number of macroparticles in `beam.n_particle`, a beamlet size of eight, a uniform current with `beam.z_distribution = "GRID"`, a field that starts at zero with `field.seed_power = 0`, and the source filter, which is off in every row that names no filter. The script states `beam.shot_noise_method = "first_order"`, which was the one method of the program on the day of the measurements. No input file states `run.ran_seed`, so that every run has the default seed, and each row of a table is one run.

:::{table} The experiments of `tests/scripts/startup_noise.py`, under the letter that the script gives each, with the part of the record that holds the result.
:label: tab-sn-experiments

| experiment | what is varied | part of the record |
|---|---|---|
| a | the cell size and the number of macroparticles, in a window of 300 slices | [](#sn-outside), [](#emission-inside-the-mode) |
| b | the beamlet size at one number of macroparticles, and the number of macroparticles at one number of beamlets | [](#sn-outside) |
| c | the cell size and the number of macroparticles, in the window of 96 slices of the examples | [](#sn-bunch-length) |
| d | the same, in a window of 600 slices through a line of twice the length | [](#sn-bunch-length) |
| e | no run: the gain length and the estimates of the theory | [](#sn-method) |
| f | the grid and the field solver of Genesis4, with Lucifer started from the distributions of Genesis4 | [](#sn-genesis) |
| g | the edge and the width of the source filter, on each of the four lines | [](#sn-filter), [](#sn-filter-second), [](#sn-filter-third), [](#sn-range) |
| h | `run.source_filter_tolerance`, on each of the four lines | [](#sn-tolerance) |
| i | the step, the slice spacing and the half width, on one segment | [](#sn-outside) |
:::

(sn-method)=
### Method

The beam and the undulator line are those of the Benchmark1-SASE case distributed with Genesis4, which the examples in this documentation also use ([](#tab-sn-beam), [](#tab-sn-lattice)). The line is six FODO cells, each holding two helical undulator segments of 266 periods, two quadrupoles and four drifts, for twelve segments and 57 m in all. The simulation settings are those of [](#tab-sn-simulation), with beamlets of eight and the shot noise of the method `first_order` in every measurement on this page, and the quantities derived from them that the page uses are in [](#tab-sn-derived).

```{table} Electron beam parameters. The beam is matched to the periodic focusing of the cell.
:name: tab-sn-beam

| quantity | symbol | value | unit |
|---|---|---|---|
| beam energy | $E$ | 5.80 | GeV |
| Lorentz factor | $\gamma$ | 11358 | |
| peak current, uniform along the window | $I$ | 3.0 | kA |
| normalized emittance, both planes | $\varepsilon_n$ | 0.40 | µm |
| rms relative energy spread | $\sigma_\gamma/\gamma$ | $8.8\times10^{-5}$ | |
| rms energy spread | $\sigma_\gamma$ | 1.0 | |
| matched beta function, horizontal, at the cell entrance | $\beta_x$ | 8.54 | m |
| matched beta function, vertical, at the cell entrance | $\beta_y$ | 17.4 | m |
| rms beam size at the mean beta function | $\sigma_x$ | 21 | µm |
```

```{table} Undulator line. Each FODO cell holds two undulator segments with a drift, a quadrupole and a drift after each.
:name: tab-sn-lattice

| quantity | symbol | value | unit |
|---|---|---|---|
| undulator type | | helical | |
| undulator period | $\lambda_u$ | 15.0 | mm |
| rms undulator parameter | $a_w$ | 0.849 | |
| segment length | | 3.99 | m |
| periods per segment | $N_w$ | 266 | |
| number of segments | | 12 | |
| drift after each segment | | 0.44 | m |
| quadrupole length | | 0.08 | m |
| quadrupole strength, alternating in sign | $k_1$ | 2.0 | m$^{-2}$ |
| drift after each quadrupole | | 0.24 | m |
| cell length | | 9.5 | m |
| line length | | 57 | m |
| resonant wavelength | $\lambda$ | 1.00 | A |
```

```{table} Simulation settings.
:name: tab-sn-simulation

| quantity | value | unit |
|---|---|---|
| integration step | 45 | mm |
| periods per step | 3 | |
| field grid half width | 200 | µm |
| field grid points per side | 64, 128, 256, 512 | |
| cell size | 6.35, 3.15, 1.57, 0.78 | µm |
| macroparticles per slice | 1024, 4096, 16384, 65536 | |
| beamlet size | 8 | |
| slice spacing, long window | 12 | wavelengths |
| slices, long window | 300 | |
| slices, doubled line | 600 | |
```

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-derived -->
:end-before: <!-- end tab-sn-derived -->
```

The time window holds 300 slices at a spacing of twelve wavelengths, 360 nm in all. It is longer than the slippage accumulated over the line, so the interior of the window behaves as a long bunch. The sixty slices nearest the tail lag by the cooperation length, and the thirty slices nearest the head collect the field that slips forward out of the interior ([](#fig-sn-profile)). Every power quoted on this page is therefore the mean over slices 80 to 230 of the per-slice power.

```{figure} generated/startup-noise/window-profile.png
:name: fig-sn-profile

Power per slice against the slice index, from the tail to the head of the window, at the ends of undulators 1, 2, 4, 8 and 12, for 1.57 µm cells and 4096 macroparticles per slice. The shaded band marks the interior slices 80 to 230 over which the powers on this page are averaged.
```

The field is written to file at the ends of undulators 1, 2, 4, 8 and 12, at z of 4.0, 8.7, 18.2, 37.2 and 56.2 m. The far field of each record is its two-dimensional Fourier transform, and the power within an angular radius of 3 µrad is separated from the power outside it. The cut is four diffraction angles of the mode and close to the angle at which the resonant wavelength shifts by $\rho$, so it contains the radiation that can take part in the interaction. At saturation the split is the same for cuts of 2 and 5 µrad. Early in the line the far field is flat in angle, so a cut of radius $\theta$ contains a share of the wide-angle emission proportional to $\theta^2$. The coherent part becomes identifiable once it rises above that share, from about z = 10 m.

One simulation on the CPU in double precision, at 6.35 µm and 1024 particles, differs from the corresponding GPU simulation by $1.5\times10^{-3}$ in the interior power and by $1.9\times10^{-3}$ in the power within the cut. That is the level at which the two backends agree in general ([](validation.md#val-device)).

The theory used for comparison is Ming Xie's fitting formula for the gain length and the effective shot-noise power and saturation estimates of Saldin, Schneidmiller and Yurkov ([Xie 2000, and Saldin, Schneidmiller and Yurkov 2010](references.md#ref-sase-theory)). The script computes the theoretical quantities from the parameters of [](#tab-sn-beam) and [](#tab-sn-lattice). The one-dimensional gain length is 1.34 m and Ming Xie's three-dimensional power gain length is 1.79 m of undulator. The effective shot-noise power is 1.9 kW per slice and the number of electrons per coherence volume is $N_c = 1.5\times10^{6}$. The saturation length is 30.5 m. The saturated power is 0.5 GW by the estimate of Saldin, Schneidmiller and Yurkov and 8.1 GW by Ming Xie's. A seeded steady-state simulation on the same line, with a 5 kW seed and 8192 macroparticles, has a power e-folding length of 2.25 m along the line. That is 1.9 m of undulator once the drift spaces are excluded, within 6 percent of the fit.

(sn-outside)=
### Emission outside the mode

```{figure} generated/startup-noise/power-outside-and-inside-the-mode.png
:name: fig-sn-split

Power per slice outside (left) and inside (right) an angular radius of 3 µrad against z. Top: 1024 macroparticles per slice at four cell sizes. Bottom: 1.57 µm cells at four particle counts. The dashed line is the effective shot-noise power amplified as $\exp(z/L_g)/9$ with Ming Xie's gain length, capped at his saturated power.
```

At the end of the first segment the power outside the cut is independent of the particle count and increases as the cells shrink ([](#tab-sn-floor), [](#fig-sn-split), [](#fig-sn-scaling)). It rises as $1/dx^2$ over the first halving of the cell and more slowly over the next two: the exponent is 2.25, 1.42 and 1.08 over the three halvings. The shortfall is derived in [](#sn-exponent): the deposits into a mode beyond the knee add coherently over one slice of slippage alone. A field slice receives the deposits of one static beam slice for $N_{\rm ref}$ steps, here four steps, and the knee is at 23.6 µrad here. That angle sits between the second and third grids' Nyquist angles of 15.9 and 31.9 µrad, where the exponent starts to fall, and the fourth grid reaches 63.9 µrad. The sum over the grid's own modes, with nothing fitted, gives 2.26, 1.47 and 0.90.

```{figure} generated/startup-noise/cell-size-cause.png
:name: fig-sn-cause

The exponent of the wide-angle power at the first segment's end against the derivation, on one segment at 1024 macroparticles. Top left: the floor against the cell size, with the derived sum scaled at 1.57 µm and $1/dx^2$ dashed. Top middle: the exponent over the 3.15 to 1.57 µm halving against the slice spacing, which moves the knee as $s^{-1/2}$. Top right: the same exponent over the 1.57 to 0.78 µm halving against the step at fixed spacing, which moves the contrast above the knee and returns the exponent to 2 at one step a rotation. Bottom left: the exponent against the half width, which does not enter. Bottom middle: the wide-angle power against $z$ with the derived sum and a line through the origin. Bottom right: the power after each of the first thirteen steps, with the slice rotations marked.
```

Four sweeps test the derivation, each moving one thing ([](#fig-sn-cause)). The half width at 200, 400 and 800 µm leaves the exponent over the 3.15 to 1.57 µm halving at 1.42, 1.41 and 1.41, so the window is not in it. The slice spacing at 3, 6, 12, 24 and 48 wavelengths moves the knee. That exponent reads 2.06, 1.84, 1.42, 1.01 and 0.74 against 2.07, 1.90, 1.47, 0.98 and 0.63 derived. The step at 22.5, 44.8, 89.7 and 179 mm leaves the first two exponents within 0.04 and moves the third from 0.65 to 2.04. At one step a rotation the exponent is 2 at every cell. Along the segment the wide-angle power is linear in $z$ to one percent of the derived sum. Over the first thirteen steps it rises by 53, 63, 67 and then 22 kW per slice three times over, the fourth step of each block being the rotation. The derivation reads 0.1 to 0.25 low on the finest halving, where the incoherent floor is a little higher than a block of identical deposits gives. The sweeps and the sum are experiment i of `tests/scripts/startup_noise.py`. A second pass over its work directory reproduces every number, since every run is cached there by its input file text.

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-floor -->
:end-before: <!-- end tab-sn-floor -->
```

At the same point the power within the cut varies by a third across every grid and every particle count, and the unfiltered rows of [](#tab-sn-filter) carry it. The spontaneous power of the beam within the central cone, eq. (1) of Saldin, Schneidmiller and Yurkov, is 0.71 MW and independent of the number of periods. The share of it within 3 µrad of the 7.1 µrad cone of one segment is the analytic value of [](#tab-sn-startup-four), and the measured power equals it within a few percent. The loaded noise therefore radiates the physical power at the angles where a real beam radiates. What the model adds is the emission outside the cone. This comparison holds where the first segment is short in gain lengths, as it is here. Over four lines the measured ratio tracks that length, from below one at the shortest first segment to above two at the longest ([](#tab-sn-startup-four)).

```{figure} generated/startup-noise/wide-angle-vs-cell-size-and-particle-count.png
:name: fig-sn-scaling

Left: power per slice outside 3 µrad at z = 3.99 m against the cell size, with $1/dx^2$ (dashed) and $1/dx$ (dotted) for comparison. Right: power per slice inside (solid) and outside (dashed) 3 µrad at z = 18.2 m against the particle count, for four cell sizes.
```

Beyond the first segments the power outside the cut grows with the bunching, and it then depends on the particle count. At 1.57 µm and z = 56 m it is 4.2 GW, 0.96 GW, 0.26 GW and 0.096 GW per slice for 128, 512, 2048 and 8192 beamlets. Varying the beamlet size at a fixed particle count, and the particle count at a fixed beamlet count, separates the two ([](#tab-sn-beamlets), [](#fig-sn-beamlets)).

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-beamlets -->
:end-before: <!-- end tab-sn-beamlets -->
```

```{figure} generated/startup-noise/beamlets-vs-particles.png
:name: fig-sn-beamlets

Power per slice inside (top) and outside (bottom) 3 µrad against z, at 1.57 µm cells. Left: 4096 macroparticles per slice with beamlet sizes of 4, 8 and 16. Right: 512 beamlets with 2048 and 8192 macroparticles per slice.
```

The power outside the cut is inversely proportional to the beamlet count and independent of the particle count at a fixed beamlet count. This is the coherent emission of each beamlet with itself.

(emission-inside-the-mode)=
### Emission inside the mode

The power within the cut follows the same curve for every grid and every particle count ([](#fig-sn-split), right), within the statistical fluctuation of the interior mean. That fluctuation is about 25 percent for 150 slices and a coherence length of about 10 slices. At z = 37.2 m it is 1.8 to 3.9 GW per slice in fifteen of the sixteen simulations. The saturation point of the doubled line falls between 28 and 33 m in every simulation, against the estimate of 30.5 m. The saturated power lies between the two estimates of 0.5 and 8.1 GW. The interior bunching factor at 37 m is 0.20 to 0.30 in the same fifteen simulations.

Two departures from convergence are measured. In the exponential regime the power within the cut rises as the beamlet count falls: 3.5, 5.4 and 9.7 MW per slice at z = 18.2 m for 1024, 512 and 256 beamlets at 4096 particles. At 1.57 µm it is 11 MW for 128 beamlets against 6.9 MW for 8192. This is consistent with the field of a beamlet acting back on the beamlet itself. The effect is a factor of about two in the exponential regime at 128 beamlets per slice, the load below which the program prints a warning. The sixteenth simulation, with 0.78 µm cells and 1024 particles, is the one in which the wide-angle emission reaches 6.8 GW per slice at 37 m, above the coherent saturated power. That emission is drawn from the beam: the bunching factor there is 0.08 and the power within the cut 0.49 GW, a fifth of the other simulations.

(sn-bunch-length)=
### Short and long bunches

```{figure} generated/startup-noise/line-and-doubled.png
:name: fig-sn-lines

Left: total window power against z for a window of 96 slices at three wavelengths, at two cell sizes and two particle counts. Right: power per interior slice against z for a window of 600 slices at twelve wavelengths through a line of twice the length, with the saturated power estimates of Ming Xie (dashed) and of Saldin, Schneidmiller and Yurkov (dotted), and the latter's saturation length (vertical).
```

The SASE examples in this documentation use a window of 96 slices at a spacing of three wavelengths, a bunch 29 nm long, about two cooperation lengths and a small fraction of the slippage over the line ([](#tab-sn-derived)). The field leaves such a bunch within a segment and a half, so the window power is the emission of the bunched beam into the field passing through it. Most of that emission is the wide-angle part ([](#tab-sn-window), [](#fig-sn-lines), left). With 1024 macroparticles per slice, the exit power of this 29 nm bunch is 0.25 GW with 6.35 µm cells and 37 GW with 0.78 µm cells. At either cell size, four times the macroparticles reduces the exit power by about a factor of six.

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-window -->
:end-before: <!-- end tab-sn-window -->
```

The two simulations with 65536 particles still differ by a factor of 3.6, which is the ratio of the wide-angle emission between the two cell sizes. The window power of this bunch is therefore the wide-angle emission at every particle count measured. The powers that the SASE examples reported before the filter became the default were of this kind: 3.04 GW for the `sase` example at 256 grid points and 2048 particles, and 1.83 GW for the `migration` example at 128 points and 1024 particles. The ratios those examples measure, [slice migration](glossary.md#gl-migration) enabled against disabled and a wakefield enabled against disabled, are taken at one grid and one particle count and remain valid as ratios.

A window of 600 slices through a line of twice the length gives the long-bunch result ([](#fig-sn-lines), right). With 65536 particles the interior power at 3.15 and 1.57 µm agrees. It peaks at 2.22 and 2.26 GW per slice at z = 37 m and falls to 0.23 and 0.30 GW at 114 m as the saturated field loses coherence. With 1024 particles the same simulations saturate at the same position but hold 1.2 and 2.8 GW at 114 m, which is the accumulated wide-angle emission. The saturated power and the saturation position are insensitive to the startup level. Saturation does not remove the particle-count dependence of the total power reported after it.

(sn-genesis)=
### Comparison with Genesis4

Genesis4 discretizes the transverse plane and the particle distribution in the same way as Lucifer, and the FEL physics of Lucifer's averaged tracking is transcribed from it ([](validation.md)). The two codes therefore share the dependence described here, and their agreement cannot detect it. The comparison uses an unseeded simulation of the same line with a window of 32 slices spanning 9.6 nm and 2048 macroparticles per slice, at 151, 255 and 511 grid points, with both of Genesis4's field solvers ([](#tab-sn-genesis)). Genesis4 4.6.15 generates the noisy beam and writes its initial particle and field distributions, and Lucifer is started from those same distributions. The two codes agree on the exit power at all three grids to the level in [](#tab-sn-genesis), with a worst relative difference over all records of $2.1\times10^{-6}$. The power itself changes by a factor of 36 across the three grids. That bunch is 0.6 cooperation lengths long, so its power is wide-angle emission by the analysis above. Genesis4's alternating-direction implicit solver gives less wide-angle power than its FFT solver at the finest grid. Its finite-difference form of the transverse Laplacian damps the wavenumbers nearest the Nyquist wavenumber, which the FFT solver propagates exactly.

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-genesis -->
:end-before: <!-- end tab-sn-genesis -->
```

(sn-recommendations)=
### The criterion of convergence and the estimate of the load

This section states the criterion by which a simulation of this record is called converged and the measured relations on which the choices for an input file rest. The choices themselves are in the guide [](#ug-convergence).

The criterion compares the power within an angular radius of about four diffraction angles of the mode, $4\lambda/(2\pi\sigma_x)$, with the power outside it. A converged simulation has the outside part below about a tenth of the inside part at saturation. Lucifer measures this and reports it. Every element end that takes the field angle moments stores the power inside that radius beside the total. The run closes by printing the two at the record where the mode peaked and at the last record, with a warning where the outside part exceeds a tenth of the inside part at either. The same numbers are in the [statistics file](glossary.md#gl-statistics-file), in `run/` for those two records and per record and per slice in `field/total/power_inside_angle`. A second simulation with twice the macroparticles at the same beamlet size is the other test: the mode power agrees within the SASE fluctuation, about 25 percent for a window of 150 interior slices, while wide-angle emission halves.

The share of the wide-angle emission was fitted on one line. At saturation the ratio of the wide-angle emission to the mode power measured on the Benchmark1-SASE line is
$$\frac{P_{wide}}{P_{mode}} \approx \frac{90}{N_b}\,F(dx),\qquad F = 0.078,\ 0.37,\ 1,\ 2.1 \text{ at } dx = 6.35,\ 3.15,\ 1.57,\ 0.78\ \mu\mathrm{m},$$
where $N_b$ is the number of beamlets per slice and $F$ is the floor's own dependence on the cell size, [](#tab-sn-floor) relative to its 1.57 µm row. The derived sum above reproduces that dependence to 12 percent. The fit is over cells of 0.78 to 6.35 µm and 128 to 2048 beamlets at the eighth undulator's end, and its residual is 0.77 to 1.56. The run at 0.78 µm and 128 beamlets is set aside, since the artifact drains that beam. The earlier form $(1.57\,\mu\mathrm{m}/dx)^2$ fits to 0.44 to 1.38, high where the knee has passed. The prefactor is for the beam of [](#tab-sn-beam) and scales with the bunching factor squared. At saturation the wide-angle power's exponent also depends on the beamlet count: 2.5, 2.0 and 1.5 over the three halvings at 128 beamlets against 1.6, 1.2 and 1.0 at 8192. Beyond 2048 beamlets the factor therefore overstates the ratio by up to three, which is the direction a criterion may err in. It does not carry to another line. On FLASH1 at 13.7 nm the same expression is 40 times low over cell sizes of 3.9 to 31 µm. The form serves for the choice of a load before a run, and the number that decides the question is the one the run reports. Keeping the ratio below a tenth requires $N_b > 1000\,F(dx)$, which puts the measured ratio at 0.04 to 0.09 at every cell. That is 373 beamlets at 3.15 µm and 1000 at 1.57, or 2984 and 8000 macroparticles per slice at a beamlet size of 8.

The source filter is the third relation. `run.source_filter` is true by default, on the measurements of this page: four lines, two of them at the published parameters of a facility, over the angle ratios of [](#tab-sn-filter-four). At a converged load it removes about a hundred times the wide-angle power while moving the mode power a few percent and the saturation point not at all. It makes 1024 macroparticles per slice reach the answer of the unfiltered 8192 at 60 percent of the run time. The comparison [tiers](glossary.md#gl-tier) turn it off, since they compare with a code that carries no such filter. The four configurations measured side by side, with their run times, are in [](#sn-four-configurations), and the explanation is [](#sec-convergence).

The cell size follows from the beam and not from the field. Cells of about $\sigma_x/7$, 3 µm here, resolve the beam and the mode. Finer cells increase the wide-angle emission, as $1/dx^2$ up to the knee at $\sqrt{\lambda/(s\lambda_u)}$ and more slowly beyond it, and leave the mode power unchanged. A half width of about nine beam sizes contains the mode, and above that the half width does not enter. Lucifer derives both from the beam when the input file states neither. That fixes the point count at 127 before it is rounded up to 128, since the beam size cancels between the two rules ([](#sec-field)). On the [Benchmark1-SASE line](glossary.md#gl-aramis) that is 128 points over 192 µm against the 256 over 200 µm that the `sase` example states. With the filter off it lowers the ratio of wide-angle to mode power at the exit of the `sase` example from 24 to 5.0.

The window follows from the cooperation length. A long-bunch result requires a window several cooperation lengths long, 16 nm here, and the slices within a few cooperation lengths of the tail are not representative. A shorter window is a short-bunch problem, and its total power was dominated by wide-angle emission at every particle count measured here.

The bunching factor is a further indication. In the converged simulations the interior bunching factor at saturation is 0.20 to 0.30. A markedly lower value with a high total power indicates that wide-angle emission is draining the beam.

(sn-filter)=
### The source filter, measured

Of the four remedies, one is in Lucifer and is measured against the split that this page defines. `run.source_filter` multiplies the transformed source by a sigmoid in normalized transverse spatial frequency, transcribed from Genesis4's own filter and agreeing with it at 2.2e-6 ([](#sec-source-filter), [](validation.md#val-source-filter)). Two things set it: where the sigmoid's edge sits, and how sharply it falls. Both matter, and the second decides whether the filter helps or harms.

The measurement is the sweep of this page at 1.57 µm cells, with the filter's edge at the central cone of one segment, 7.1 µrad, and at the 3 µrad cut this page splits at, each at two widths. Genesis4's own default width of 1 is in the same units as the edge, which puts the sigmoid at 0.73 on axis. At that width the filter attenuates the coherent source as much as the wide angles. The sharp rows use a width of 0.05 of the edge. Genesis4's default edge, `xcut = 1`, lies at twice the Nyquist angle, off the grid, so its default filter is the soft roll-off alone.

The derived default rows set no filter parameter. The run computes the edge from the beam and the gain as the larger of four mode diffraction angles, 2.97 µrad here, and the angle at which the resonant wavelength red-shifts by ρ, 2.61 µrad ([](#sec-source-filter)), at the default width. It coincides with the 3 µrad cut that was chosen by hand for this page, and the two rows are the same filter to the digits shown.

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-filter -->
:end-before: <!-- end tab-sn-filter -->
```

```{figure} generated/startup-noise/source-filter.png
:name: fig-sn-filter

Power per slice inside 3 µrad (circles) and outside it (crosses) against z, with the filter off and at four settings, for 1024 and 4096 macroparticles per slice at 1.57 µm cells.
```

Free propagation conserves angle, so once the source is cut beyond the edge nothing arrives there. A sharp edge on the 3 µrad cut leaves about a megawatt per slice outside it at the exit where the unfiltered run at the same load had nearly a gigawatt. That column states the effect that the filter is meant to have. The other three columns state its effect on the mode.

At Genesis4's default width the filter halves the power inside the cone at the end of the first undulator, the in-cone column of [](#tab-sn-filter) at width 1 against the unfiltered row. The unfiltered value is the physical spontaneous emission the beam radiates into that angle. The filter removes half the startup seed along with the artifact, and the gain arrives late. The bunching at 37 m falls by a third to two thirds, and saturation moves out by five to ten metres. The power at the exit is then no better a measure of the line than before, since the run has not finished saturating.

At a sharp edge on the 3 µrad cut, the derived default, the in-cone startup power is about a sixth under the unfiltered run's at the same load. The sigmoid's fall, 0.15 µrad wide, sits inside the measurement cut and trims the edge of the physical cone. Saturation absorbs it. At 4096 particles the bunching at 37 m is unchanged to 5 percent and the saturation point does not move. The power inside the mode at the exit rises by a fifth, which is the mode keeping power that used to diffract away, and that is inside the fluctuation of the process. At 1024 particles the same filter nearly doubles the mode power and raises the bunching at 37 m by over a quarter, and saturation moves out by nearly five metres. The sections above found that at 128 beamlets the wide-angle emission drains the beam. The filter removes the drain, and the beam at 1024 particles then saturates where the beam at 4096 does. A sharp edge at the cone, 7.1 µrad, removes about ten times the wide-angle power and leaves a tenth of it, since the emission between the cut and the cone is the larger share.

With the default filter on, the outside part is 0.2 percent of the inside part at the exit, and the total power is a converged quantity by the criterion of [](#sn-recommendations). The filter adds 14 percent to the run time at 4096 macroparticles, 31 s against 27 s, since the source gains a transform pair.

Two cautions follow. The width matters. Genesis4's default leaves the sigmoid at 0.73 on axis, and a filter meant to remove only the wide angles requires a width well below the edge it cuts at. Where the edge is set as an angle, the program therefore refuses a width that puts the sigmoid on axis below 0.99, and the message names the width that would pass. An edge near the mode trims the physical seed by a measured 14 percent that saturation hides. A filter removes what it removes and restores nothing. The seed a soft filter takes out is what Tanaka's remedy adds back analytically ([Tanaka 2024](references.md#ref-tanaka)). This measurement supports that add-back.

(sn-four-configurations)=
#### Four configurations at the derived grid

Recorded on 2026-09-07, with the program at commit `c288c06`, before the manual separated its measurements from its explanations. The table is kept as it was recorded. Each row is one run with one random seed. The computer, the build and the number of threads of the run times were not recorded, and no committed script reproduces the table.

```{table} Four configurations on the Benchmark1-SASE line at the derived grid of 3.15 um cells, a 300-slice window, one seed. The wide-angle columns are the power outside the mode over the power inside it, at the mode's saturation and at the exit.
:name: tab-convergence

| macroparticles | beamlet size | beamlets | filter | wall clock | mode power at exit | wide/mode at saturation | wide/mode at exit | saturation |
|---|---|---|---|---|---|---|---|---|
| 1024 | 8 | 128 | on | 7 s | 1.64 GW | 0.000 | 0.001 | 32.9 m |
| 4096 | 8 | 512 | off | 9 s | 0.52 GW | 0.062 | 0.641 | 32.9 m |
| 8192 | 4 | 2048 | off | 12 s | 1.67 GW | 0.020 | 0.069 | 32.9 m |
| 8192 | 4 | 2048 | on | 13 s | 1.73 GW | 0.000 | 0.000 | 32.9 m |
```

The first and the third rows are converged, and the run time of the first is 60 percent of that of the third. The third row is the default load of Genesis4, which is converged without a filter. In the fourth row the filter changes the mode power of the third by 4 percent, which is within the fluctuation of SASE. In the second row, 512 beamlets without the filter, two thirds of the power at the exit is outside the mode.

At 1024 macroparticles in beamlets of eight, which is 128 beamlets, the power outside the mode is under a hundredth of the power inside it with the filter on. The warning of the program for a slice of fewer than 128 beamlets states that load.

Two further numbers were recorded with the default on that day. The filter increased the run time by 8 to 14 percent: one second in twelve at the derived grid of the table, and 31 s against 27 s at the finer grid of [](#tab-sn-filter). The filter removes the outermost part of the physical cone with the artifact. The loss is 14 percent of the in-cone start-up power where the derived edge is well inside the cone ([](#tab-sn-filter)), and 28 to 30 percent where the edge and the cone nearly coincide ([](#tab-sn-filter-flash), [](#tab-sn-filter-flash1)).

(sn-filter-second)=
### The default on a second line

A default that is verified on one line is verified against the coincidences of that line. On the Benchmark1-SASE line the two angles the default is built from, four mode diffraction angles and the ρ angle, are 2.96 and 2.61 µrad. Both sit in the wide band between the mode and the grid's Nyquist angle of 32 µrad, so an edge four times too wide would look as good as the right one. A second line, with a different grid and wavelength, is what tests the conversion from the angle to Genesis4's `xcut`.

The second line is a probe at FLASH's scales, `tests/bmad/flash.bmad`: 10 nm from an 803 MeV beam through twelve helical segments of 165 periods at 27.3 mm, 1.5 kA, 1.5 µm normalized emittance. Its beam is five times the size of that of the Benchmark1-SASE line and its wavelength a hundred times longer. It is not FLASH, and no number in it comes from a FLASH publication. FLASH1 itself is the third line below. Its quadrupoles hold a mean beta function of 10 m over the cell, and the Twiss it states is that cell's matched periodic solution. A beta function of 10 m with zero alpha is not that solution, and every number in this section is measured on the matched beam. Its rms beam size is five times that of the Benchmark1-SASE line and its ratio of Rayleigh length to gain length is 2.2 times smaller. The two angles therefore come out in a different ratio ([](#tab-sn-filter-four)), and the mode angle is again the larger, by a wider margin. The central cone of one segment is 66.6 µrad, so on this line the default edge and the physical cone nearly coincide. The grid is the beam's, 128 points at 15.7 µm cells, and the load is 1024 macroparticles per slice in a 300-slice window. Its lattice states no integration step, so the step is derived from the gain at one undulator period, 165 steps a segment. Bmad's own default for an undulator, a twentieth of a period, gives 3300 steps a segment. At that step a run took 35 minutes on twelve CPU threads and 67 to 85 s on the device, against 8 to 9 s at the derived step. The slice spacing is the whole number `window.n_wavelength` that the input file states ([](#sec-window)).

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-filter-flash -->
:end-before: <!-- end tab-sn-filter-flash -->
```

```{figure} generated/startup-noise/source-filter-flash.png
:name: fig-sn-filter-flash

Power per slice inside 64.5 µrad (circles) and outside it (crosses) against z on the second line, with the filter off and at its derived default, 1024 macroparticles per slice at 15.7 µm cells.
```

The effect of the default is that measured on the first line. The power inside the mode at the exit rises by a sixth, saturation does not move, and the power outside the edge falls by two orders of magnitude, the outside column of [](#tab-sn-filter-flash). The default removes physical emission along with the artifact, as it does on the Benchmark1-SASE line, and more of it. The in-cone startup power falls by just over a quarter, because the edge sits on the physical cone and the sigmoid's fall, 3.2 µrad wide, takes the cone's rim with it. Saturation absorbs it, as it did the smaller loss on the Benchmark1-SASE line, and the bunching at 43 m is a few percent higher with the filter than without. On both lines the mode angle is the larger. The ρ angle's case, where four mode angles fall inside the bandwidth of the interaction, is not measured. It needs $z_R/L_g$ above about 50, a hard X-ray line with a small beam. The default is measured over the angle ratios of [](#tab-sn-filter-four), and the program warns outside 0.3 to 3.

(sn-filter-third)=
### The default on FLASH1

The third line is FLASH1 at DESY, the line that lased at 13.7 nm in 2006, at its published parameters. It has six planar segments of 165 periods at 27.3 mm and 0.47 T, and a 668 MeV beam of 2.5 kA and 1.5 µm normalized emittance through a doublet lattice holding the beta function at 10 m. The lattice, the beam and the sources are [`examples/flash1`](../examples/flash1/README.md). It is planar where the other two lines are helical, so its undulator couples to the resonance through the Bessel factor 0.885 rather than through unity. That factor enters the Pierce parameter and the spontaneous power alike.

Its rms beam size is a hundred microns, so the grid is 128 points over a 1 mm half width at 15.7 µm cells, again the beam's own $\sigma_x/7$. The two angles the default is built from, four mode diffraction angles and the ρ angle, stand in nearly the ratio of the second line ([](#tab-sn-filter-four)). The mode angle is again the larger. The run derives its edge from the beam it loaded rather than from the nominal one, which puts it again beside the central cone of one segment, 78.0 µrad.

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-filter-flash1 -->
:end-before: <!-- end tab-sn-filter-flash1 -->
```

```{figure} generated/startup-noise/source-filter-flash1.png
:name: fig-sn-filter-flash1

Power per slice inside 81 µrad (circles) and outside it (crosses) against z on FLASH1, with the filter off and at its derived default, 1024 macroparticles per slice at 15.7 µm cells.
```

The effect of the default is again the same. The power outside the edge at the exit falls by two orders of magnitude ([](#tab-sn-filter-flash1)). The power inside the mode rises by a third, the bunching at 20.4 m by a tenth, and the saturation point does not move. What it removes with the artifact is again the rim of the physical cone. The in-cone startup power falls by about three tenths, as on the second line, for the same reason: the sigmoid's fall sits on the cone. The fourth line sets the range these ratios cover ([](#tab-sn-filter-four)).

The startup power is the one measurement that does not transfer. On the Benchmark1-SASE line the power within the cut at the end of the first segment equals the spontaneous emission of the beam within that cut, which shows that the load is correct. On FLASH1 the measured power is over two and a half times what the same formula gives ([](#tab-sn-startup-four)). The excess is not the discretization. It is 1.9 to 3.9 times at every cell size from 3.9 to 32 µm and at every load from 1024 to 65536 macroparticles per slice. The one exception is the finest cell with the lightest load, where the wide-angle emission leaking into the cut dominates. The reason is the gain length. FLASH1's first segment is 4.50 m against a power gain length of 0.78 m, nearly six gain lengths, where the Benchmark1-SASE line's first segment is about two and that of the fourth line just over one ([](#tab-sn-startup-four)). The in-cone power grows by a factor of about 80 between the first and second dumps on FLASH1 and by about 3 on the Benchmark1-SASE line over the same ratio in z. By the end of the first FLASH1 segment the radiation has been amplified and is no longer the spontaneous emission alone. A startup measurement needs a dump within the first gain length rather than at the first segment's end.

(sn-range)=
### The default on LCLS, and the range it is measured over

The fourth line is LCLS at SLAC, the line that lased at 1.5 Angstrom in April 2009, at its published parameters. It has thirty-three planar segments of 114 periods at 3.0 cm and 1.25 T, and a 13.6 GeV beam of 3.0 kA and 0.4 mm mrad through a doublet lattice holding the beta function at 30 m over 132 m. The lattice, the beam and the sources are [`examples/lcls`](../examples/lcls/README.md). Its rms beam size is 21.3 µm, within a tenth of the Benchmark1-SASE line's. It therefore tests the default at the transverse scale of the first line and at a gain length two and a half times longer.

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-filter-four -->
:end-before: <!-- end tab-sn-filter-four -->
```

The effect of the default is the same a fourth time, and at the converged load it changes little beside the wide-angle power. At 4096 macroparticles per slice on LCLS it removes a hundred times the wide-angle power while moving the mode power and the bunching by a few percent and the saturation point not at all. Where the load is not converged the filter also removes what the wide-angle emission was taking from the beam. That is the near doubling of the mode power on the Benchmark1-SASE line at 1024 and the rise of a sixth on LCLS at the same count.

(sn-angle-range)=
#### The range of the ratio of the two angles

The two angles are four mode diffraction angles $4\lambda/(2\pi\sigma_x)$ and the ρ angle $\sqrt{2\rho\lambda/\lambda_u}$, and their ratio goes as $1/\sqrt{z_R/L_g}$, which is exact with the one-dimensional gain length (Eq. [](#eq-angle-ratio)). With the gain length of Ming Xie's fit, over the four lines that scaling holds to 5 percent, the four coefficients being 6.45, 6.75, 6.88 and 7.05, with

$$
  \frac{4\lambda/(2\pi\sigma_x)}{\sqrt{2\rho\lambda/\lambda_u}} \;\approx\; \frac{6.8}{\sqrt{z_R/L_g}} ,
$$ (eq-anglerule)

so the mode angle is the larger up to $z_R/L_g \approx 46$. None of the four reaches it, and two of them are lines of a facility at their published focusing. A beam that did would be some ten diffraction-limited emittances wide, which a hard X-ray line is built to avoid. LCLS at 1.5 Angstrom sits lowest and the Benchmark1-SASE line at 0.1 Angstrom, the widest of the four, highest, a factor of two and a half apart ([](#tab-sn-filter-four)). The default is therefore measured over the angle ratios in that table, the range that such lines occupy. The setup warning outside 0.3 to 3 bounds a wider band than any of the four.

(sn-startup-four)=
#### The start-up power inside the cone on the four lines

[](#emission-inside-the-mode) reports that the power inside the cut at the end of the first segment equals the spontaneous emission of the beam inside that cut, which shows that the load is correct. On FLASH1 the measured power is over two and a half times the analytic value instead. The measurement on LCLS determines the reason. The comparison is clean only where the first segment is short in gain lengths. Over the four the measured ratio tracks that length:

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-startup-four -->
:end-before: <!-- end tab-sn-startup-four -->
```

Below about two gain lengths the first dump is still spontaneous emission and the comparison measures the loading. Above about five it measures amplified light, and the excess is the gain and not a defect in the loading. A startup measurement on a line whose gain length is short relative to its first segment needs a dump inside the first gain length rather than at the segment's end.

(sn-tolerance)=
### Where the edge sits inside the protected angle

The four sections above put the edge on the larger of the two derived angles. That places the sigmoid's half-amplitude point on it and passes a quarter of the source intensity there. `run.source_filter_tolerance` names the largest source-intensity loss allowed anywhere inside that angle and moves the edge out until the transmission holds. Its default of 0.75 is the loss that placement implies ([](#sec-source-filter)). The reported split stays on the protected angle whatever the tolerance, so every row below is measured against one acceptance. The sweep is experiment `h` of `tests/scripts/startup_noise.py`.

```{include} generated/startup-noise-measured.md
:start-after: <!-- begin tab-sn-tolerance -->
:end-before: <!-- end tab-sn-tolerance -->
```

The sweep gives three results. The accepted power at the first segment rises with a tighter tolerance on every line, by about a tenth at 0.2 and by a tenth to a fifth at 0.01. The wide-angle power over the same range rises faster, by five or six times at 0.2 and by twenty to thirty times at 0.01. The saturation point does not move on any line at any tolerance. The fitted gain length stays inside 4 percent and the pulse energy inside 4 percent. Over this range and at this load the tolerance reaches the startup seed and leaves the gain alone. The gain in seed saturates as the tolerance tightens, and the increase of the wide-angle power does not.

The sweep does not determine a default. Each row is one seed. The interior mean of a 300-slice window fluctuates by about 25 percent on this page's own measurement. A 2 percent move in pulse energy is therefore inside the noise of one realization, and only the trends that hold across all four lines carry. The fitted gain length comes from the records a decade above the starting power and below saturation, which on the six-segment lines is a handful of element ends. Choosing a default needs paired ensembles over seeds, weighed against the seed saturating while the retained wide-angle power does not. The default stays at 0.75.

(sn-other-remedies)=
### The other remedies

Three remedies remain beside the filter ([](#sn-remedies)), and none has been measured against the power inside the mode. The measurement of the soft filter illustrates the reason for which the coherent source refuses a dark start ([](#sn-filter)).
