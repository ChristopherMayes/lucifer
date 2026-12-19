---
title: The spectral field propagator
short_title: Spectral propagator
tags: [explanation, record]
---

The spectral field propagator, `field.propagator = "spectral"`, advances the radiation field by a Fourier transform of the whole [window](glossary.md#gl-window) in $(x, y, \tau)$, where $\tau$ is the coordinate along the window. Each frequency of the field is then diffracted at its own wavenumber, and the [slippage](glossary.md#gl-slippage) is applied as a continuous [phase ramp](glossary.md#gl-ramp-phase). The [slice propagator](glossary.md#gl-propagator), which is the default and which every [tier](glossary.md#gl-tier) of the [keystone](glossary.md#gl-keystone) uses, diffracts every [slice](glossary.md#gl-slice) at the reference wavenumber and applies the slippage in whole slices. Because the ramp displaces the field by any fraction of a slice, the spectral propagator permits a field that is sampled along $\tau$ more coarsely than the beam, at the spacing `field.n_wavelength`. That coarser field is the principal use of the propagator.

The page has two parts. The first describes the method: the kernel and the ramp ([](#spectral-what-changes)), the planes beyond the head of the window and the [bank](glossary.md#gl-bank) ([](#spectral-bank)), the sampling of the field ([](#spectral-coarse)), the form that the unaveraged mode takes ([](#spectral-unaveraged)), the operations that a step gains ([](#spectral-operations)) and the limits of the propagator ([](#spectral-limits)). It follows from the method and from the constants of the program. Where it depends on a measurement, it states the conclusion in words and refers to the second part. The second part, [](#spectral-measurements), records what was measured, and its numbers belong to the configurations, to the build and to the computer named there. The steps by which a user selects the propagator for a run are given in [](#spectral-when).

(spectral-what-changes)=
## The method

The slice propagator ([](#sec-field), [](#sec-slippage)) holds the field as a stack of transverse grids, one for each slice. Over an integration step of length $\delta z$ it multiplies the transverse Fourier transform of every slice by the paraxial kernel $\exp(-i\,\delta z\, k_\perp^2 / 2k_0)$, in which $k_0 = 2\pi/\lambda_s$ is the one reference wavenumber. The slippage is applied as a rotation of the stack by one slice, which is made whenever the accumulated slippage reaches $0.8$ of a slice, and the plane that leaves the head of the window is stored in the bank.

The spectral propagator, `src/fel_spectral_mod.f90`, transforms the field of the whole window in $x$, $y$ and $\tau$. The coordinate along the window is $\tau = (i - 1)\,\Delta$ for slice $i$, where $\Delta$ is the [slice spacing](glossary.md#gl-slice-spacing), so that $\tau$ increases toward the head. The propagator differs from the slice propagator in two respects.

First, the kernel depends on the frequency. The field is the envelope of the carrier $\exp[i(k_0 z - \omega_0 t)]$. A Fourier component $\exp(i\kappa\tau)$ of the envelope therefore has the frequency $\omega_0 + c\kappa$ and the wavenumber $k(\kappa) = k_0 + \kappa$, and it is advanced by the kernel $\exp(-i\,\delta z\, k_\perp^2 / 2k(\kappa))$. A pulse that is short or chirped contains a range of $\kappa$, and the use of $k_0$ for every component is in error at first order in the relative bandwidth $\delta\omega/\omega$. The kernel is the product of a factor that depends on $(m_x, \kappa)$ and a factor that depends on $(m_y, \kappa)$, where $m_x$ and $m_y$ are the indices of the transverse Fourier components. Its application therefore requires one complex multiplication at each point of the transform.

Second, the slippage is a phase ramp. A displacement of the field toward the head by the length $\delta$ is the multiplication of each component by $\exp(-i\kappa\delta)$, which is exact for any $\delta$. An integration step may therefore slip the field by a fraction of a slice. Under the rotation, by contrast, the field lags the beam by as much as $0.8$ of a slice between two rotations.

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-diagram-slippage -->
:end-before: <!-- end fig-sp-diagram-slippage -->
```

The [push](glossary.md#gl-push), the [deposit](glossary.md#gl-deposit), the [source filter](glossary.md#gl-source-filter) and the averaged equations are the same under both propagators. The operations of a step are made in the order of the slice propagator (`fel_spectral_step`): the kernel is applied over the step, the source of every slice is then deposited, and the slippage is applied last, so that the field and the newly deposited source are displaced together. In a steady state the window is one slice and the transform along $\tau$ is the identity, and the two propagators then differ by rounding alone.

(spectral-bank)=
### The head of the window and the bank

A discrete Fourier transform along $\tau$ is periodic, so that light which the ramp displaces beyond the head of the window would reappear at the tail. For this reason the window is followed along $\tau$ by a [pad](glossary.md#gl-pad) of 16 planes: 4 free planes, and then a sponge of 12 planes in which the field is multiplied, after every application of the ramp, by a weight that decreases toward the end of the pad. The weight of plane $j$ of the sponge is $\cos^2(\pi j/24)$ for $j = 1, \dots, 12$, which is zero on the last plane. Every transform is taken over the window and the pad together. Light that the ramp displaces beyond the head enters the pad, where it diffracts as escaped light does in vacuum, and it is attenuated by the sponge. The field consequently vanishes where the period of the transform closes, and no light reaches the tail.

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-diagram-pad -->
:end-before: <!-- end fig-sp-diagram-pad -->
```

The escaped-field bank ([](#sec-slippage)) receives its planes from the first plane of the pad. The slippage is accumulated from one application of the ramp to the next. Whenever the accumulated slippage reaches the length of one plane, the application of the ramp is divided at that point: the ramp is applied as far as the crossing, the field at the first plane of the pad is evaluated by a direct sum over the Fourier components, and the ramp is then applied over the remainder. The plane so evaluated is stored in the bank as the plane transmitted by a rotation is. Between two crossings the ramp displaces the field by exactly one plane. The bank therefore receives the samples of the field one plane apart, each of them once, and the escaped file and the [pulse](glossary.md#gl-pulse) file are assembled and read as they are under the slice propagator.

One application of the ramp slips the field by at most one plane, and a larger slippage, such as that of an [interlude](glossary.md#gl-interlude), is applied in several such passes. Light in the sponge is consequently multiplied by the weight of every plane in turn, and the product of the first eleven weights is $2.9 \times 10^{-6}$. The light that the sponge removes was stored in the bank when it crossed, so that the sponge removes nothing from the account of the energy. A [dump](glossary.md#gl-dump) contains the window and not the pad. A continuation starts with an empty pad and loses nothing thereby, because every plane that had entered the pad was stored in the bank at its crossing. A backward slippage is refused, as the slice propagator refuses it where the escaped field is kept.

(spectral-coarse)=
### The sampling of the field along $\tau$

The window is the partition of the beam into slices of `window.n_wavelength` wavelengths. Under the slice propagator the field has one plane for each slice, and no other sampling is possible. Under the spectral propagator the field may be sampled at a spacing of `field.n_wavelength` wavelengths, which is a whole multiple of the slice ([](#sec-window)). The justification is the bandwidth of the field. The radiation of a SASE FEL at saturation is confined to a band of a few $\rho$ about the carrier, where $\rho$ is the Pierce parameter, and it is represented by samples at a spacing that is a fraction of the cooperation length $L_c = \lambda_s / 4\pi\rho$. The beam is not band limited in this way, and its slices remain those of the [load](glossary.md#gl-load). The transforms of a step are then taken over the planes of the field, and the push is made over the slices of the beam. A coarser field requires the ramp, because an integration step then slips the field by a fraction of a plane, which the ramp applies exactly and a rotation by whole planes cannot apply.

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-diagram-planes -->
:end-before: <!-- end fig-sp-diagram-planes -->
```

The record of the field holds the window at that spacing (`fel_field_planes`), with one further plane beyond the last slice where the last slice lies between two planes. A slice that lies between two planes takes its field as the linear interpolation of the two along $\tau$, with the weights $1 - w$ and $w$ (`fel_field_sample`). A slice that coincides with a plane takes the field of that plane alone. Where a plane spans one slice, every slice coincides with a plane, and the arithmetic is then that of a field with no sampling of its own, bit for bit. The deposit distributes the source of each slice between the same two planes with the same weights, and the sum on a plane is divided by the number of slices that a plane spans. The deposit is consequently the adjoint of the interpolation with respect to the measure of each grid. The source filter is applied once to the sum on each plane (`fel_spectral_deposit_coarse`).

The rows of the field in the [statistics file](glossary.md#gl-statistics-file) remain on the slices of the beam. The row of a slice is evaluated from the field that the slice takes from its planes, so that every reader and every comparison applies without change. The dumps, the [frames](glossary.md#gl-frame) and the pulse file contain the planes of the field at their own spacing, which `lucifer.field` reads as it reads the spacing of the slices. The bank receives one plane each time the slippage reaches the length of a plane, and the row of the pulse file in the `storage` part of the header counts planes. A field file whose spacing differs from that of the run is refused unless its field is dark. A dark file supplies its transverse grid alone, and the field then starts dark on the planes of the run, so that an input file for SASE whose field file determines the grid runs at any sampling.

Where `field.n_wavelength` is not set, the spacing is derived at setup. It is a tenth of the cooperation length, rounded to a whole number of slices and reduced where necessary so that the window contains at least 8 planes. The Pierce parameter is that of the beam as it was loaded, evaluated from the slice of largest charge, the rms size of the beam and the coupling of the first undulator (`fel_pierce_of_beam`). Because of the rounding, the derived plane spans more than one slice only where the slice is at most a fifteenth of the cooperation length. A value stated in the input file must be a whole multiple of the slice and must leave at least 8 planes in the window. A stated value that is coarser than the slice must also not exceed a quarter of the cooperation length, and the message of the refusal states the cooperation length and that fraction. A stated value equal to the slice is accepted on any line, since on a line whose slice exceeds a quarter of the cooperation length it is the value that the derivation returns.

The two fractions are constants of the program, `fel_field_coop_fraction$` and `fel_field_coop_cliff$`. The sampling theorem requires a spacing smaller than $\pi/\delta\kappa$ for a band of half width $\delta\kappa$, which for a band of a few $\rho k_0$ is of the order of the cooperation length. The linear interpolation between two planes is accurate only at a spacing several times smaller than that limit, and the theory gives no sharp value. The two fractions were therefore chosen by measurement: the pulse energy of a long window changed by about one percent up to a tenth of the cooperation length and decreased by several percent beyond a quarter ([](#spectral-sweep)).

(spectral-keys)=
### The keys and what a run reports

The propagator is selected by `field.propagator`, and the spacing of the planes is stated by `field.n_wavelength`. Both keys are described in [the input reference](input-reference.md#group-fel-wavefront-init). The [header](glossary.md#gl-header) of a run shows `field.propagator` among the settings, marks a derived `field.n_wavelength` with `*`, and states the number of planes of the field and the ratio of the cooperation length to the slice ([](#ug-output)). The statistics file holds the number of planes, the wavelengths in a plane and the slices in a plane in its group `setup/` ([](reading-output.md)).

(spectral-unaveraged)=
## The unaveraged mode

The unaveraged mode ([](#sec-unaveraged)) advances the field over one integration step in [substeps](glossary.md#gl-substep), of which there are `run.unaveraged_steps_per_period` in an undulator period. After each substep every slice is diffracted at $k_0$, and under the slice propagator the record of the field is slipped by rotation after the step. Under the spectral propagator the substeps are unchanged. After them two passes are made once over the window and its pad: the remainder of the kernel (`fel_spectral_correct`) and the ramp (`fel_spectral_slip`). The remainder is the kernel at $k_0 + \kappa$ divided by the kernel at $k_0$,

$$
\exp\left[-\,\frac{i\,\delta z\, k_\perp^2}{2}\left(\frac{1}{k_0 + \kappa} - \frac{1}{k_0}\right)\right].
$$

It commutes with the diffraction of the substeps, since both are multiplications in the transverse Fourier transform. An alternative form, in which the kernel at $k_0 + \kappa$ and the ramp are applied at every substep, was measured and was not adopted ([](#spectral-unaveraged-measured)).

The energy [ledger](glossary.md#gl-ledger) of the mode requires one provision under the ramp. Light that has passed the head of the window and has not yet reached the next crossing is in the pad, and so is light that the dependence of the kernel on $\kappa$ transports beyond the head. Such light is counted neither in the window nor in the bank, and its energy may be as large as that of one plane. It is counted in the bank at the next crossing, so that a ledger which counted the window and the bank alone would show an imbalance although no energy is lost. Under the spectral propagator the column of the ledger for the field therefore includes the planes of the pad, and the column for the escaped light is the energy that the sponge has removed. Both are evaluated from the field before and after the passes of the step. This is permissible because the kernel and the ramp are unitary on the window and the pad together.

(spectral-operations)=
## The operations added to a step

Three operations are added to an integration step. Let $n_f$ be the number of planes of the field in the window, so that the length of the transform along $\tau$ is $n_t = n_f + 16$.

1. The pair of transverse transforms is taken on the 16 planes of the pad as well as on the $n_f$ planes of the window, so that the number of transverse transforms is larger by the factor $1 + 16/n_f$.
2. Two passes along $\tau$ are made in each step, one for the kernel and one for the ramp. A pass gathers every line of the window and its pad along $\tau$, of which there is one for each point of the transverse grid, transforms the line forward and back, and writes it again. The pass of the ramp also applies the sponge and evaluates the direct sum of a plane at each crossing.
3. The slippage of an interlude is applied in passes of at most one plane each, so that an interlude which slips the field by $s$ planes requires $\lceil s \rceil$ passes.

:::{prf:example} The transverse transforms of the pad
:label: ex-spectral-pad
For a window of 32 planes the factor is $1 + 16/32 = 1.5$, so that the pad adds half as many transverse transforms again. For a window of 1000 planes the factor is $1.016$.
:::

The [estimate](glossary.md#gl-estimate) of the run time that the header prints ([](performance.md#perf-estimate)) counts these operations: the planes of the pad in the transverse transforms, at the rate of the field solve, and the passes along $\tau$, two in each step together with those of the interludes, at the rate `fel_cost_tau$` for each point of the transform and for each unit of $\log_2 n_t$. The rate is fitted to the measurement of [](#spectral-cost). Where the field is coarser than the slices the counts are those of the planes and not of the slices, and the estimate decreases with the sampling.

(spectral-limits)=
## Limits

The spectral propagator retains the envelope and its carrier, so that the slowly varying envelope approximation applies to it as it does to the slice propagator. The bandwidth that the window represents is limited by the slice spacing to $\lambda_s / 2\Delta$ of the carrier frequency. A field without an envelope, as in the model of Puffin, requires a propagator of another kind.

The following configurations are refused at setup, each with a message that states the reason.

- `run.fp32_check = "freerun"` without the [device](glossary.md#gl-device). The [twin](glossary.md#gl-twin) retains no slippage, and the window of one slice to which that check applies has neither pad nor ramp, so that the run would test the slice propagator. The lockstep twin is available under the propagator in both modes ([](validation.md#val-fp32-lockstep), [](validation.md#val-unaveraged-fp32)), and with `run.device = "metal"` the device takes the place of the twin ([](validation.md#val-device-spectral), [](validation.md#val-device-unaveraged)).
- A field coarser than the slices together with the CPU twin of the [FP32](glossary.md#gl-fp32) check, whose rows are evaluated slice by slice.
- The coherent source model, whose deposit belongs to the step of the slice propagator (`fel_field_step`).
- Harmonic fields, or `run.dump_reduced`, with a field coarser than the slices. The coarse field is implemented for the fundamental alone, and the reductions of the field are evaluated on the planes of the record and not on the interpolated plane of a slice.
- A backward slippage, because the pad from which the bank is filled is at the head of the window.

(spectral-next)=
A field coarser than the slices is also refused in a line that contains an unaveraged segment. The source of the unaveraged mode resolves structure shorter than a slice, and no deposit onto coarser planes is known that preserves the ledger of the mode. The message names the slice as the value of `field.n_wavelength` to state.

The device implements the propagator ([](validation.md#val-device-spectral)). In each step the device applies the kernel along $\tau$ to the window and its pad in the record that resides on it. The passes of the ramp follow, and at each crossing the first plane of the pad is evaluated and copied to the host for the bank. With a coarse field the push and the deposit use the two planes about a slice with the weights of [](#spectral-coarse). Harmonic fields and two planes of polarization are supported at one plane for each slice. An unaveraged segment runs on the device in the form of [](#spectral-unaveraged): the substeps diffract each slice at $k_0$ on the planes of the window, and the remainder of the kernel and the ramp are then applied once in each step to the record on the device. The energy of the field is evaluated on the device before and after the two passes, for the columns of the ledger that hold the pad and the sponge ([](validation.md#val-device-unaveraged)).

The device imposes two limits of its own. The window and its pad are transformed along $\tau$ as one length in the memory of a thread group, and a window longer than that memory admits is refused with a message that states both lengths. The record is counted against the working set of the device before any memory is allocated, and a record that does not fit is refused with the number of bytes that it requires and the number that the device offers. The row `device` in the `storage` part of the header states the bytes of the record, below those of the pulse file. The largest length on one GPU is recorded in [](validation.md#val-device-spectral), and the GPU time of the transform along $\tau$ in [](performance.md#perf-device-tau).

(spectral-measurements)=
## Measurements

The sections above describe the method and hold for any run. This section records measurements. Every number of its tables and of the captions of its figures is held in one file, `docs/generated/spectral/measured.json`, which the command below writes. `tests/scripts/report_spectral.py` writes the tables and draws the figures from that file, and the keystone runs that script and fails on any difference from the committed tables and captions. The keystone itself tests the propagator in the `spectral` section of the [validation suite](glossary.md#gl-validation-suite) ([](validation.md#val-spectral)).

```
python tests/scripts/spectral_field.py --exe build-release/bin/lucifer \
        --work-dir <dir> --validation-dir <a completed validation pass's work directory> \
        --threads 12 --cost-threads 1,8 --toolchain "<the compiler>" \
        --json docs/generated/spectral/measured.json all
```

The script makes the eight measurements below and writes every number and every curve to the file as each measurement ends. It takes the input files of the tiers, the imported dumps and the Genesis4 references from the work directory of a completed pass of the validation suite, which it reads and does not modify. The test in vacuum requires the program alone. The two FEL cases and the measurement of the sampling take hours on 12 threads, and the timing rows require a computer that is otherwise idle. The record is therefore measured by hand, as [](performance.md) is, and not in the keystone. Each measurement can be made alone by its name, and `--reuse` repeats the analysis of a completed set from its files.

The program refuses the rows of the sampling that are coarser than the slice and beyond a quarter of the cooperation length. Those rows were run with a second build of the program in which `fel_field_coop_cliff$` is raised, which the script is given as `--exe-open`. The first row of each line, one plane for each slice, runs with the standard build. In the record the first rows of `flash1` and `lcls` were measured with the second build and are marked accordingly. The constant affects the refusal alone, so that their numbers are those of the standard build.

The record was measured on the days that the tables state and is kept as measured. A number of the text that is in no table was measured once, with the program of that day, and is kept as it was stated.

```{include} generated/spectral-measured.md
:start-after: <!-- begin tab-sp-provenance -->
:end-before: <!-- end tab-sp-provenance -->
```

(spectral-vacuum)=
### A chirped pulse in vacuum

A Gaussian pulse with a linear chirp, $\exp(-r^2/w_0^2)\exp(-\xi^2/4\sigma^2 + i b\,\xi^2)$, where $\xi$ is the distance from the center of the pulse, is propagated through a pipe of two Rayleigh lengths with no beam, under both propagators, and is compared with the exact solution of the paraxial equation. Each frequency of the pulse is a Gaussian beam with the Rayleigh length $k w_0^2/2$ of its own wavenumber $k$. The exact solution is the superposition of these beams over the analytic spectrum of the pulse, evaluated on a grid in wavenumber eight times finer than that of the window and then at the slices.

```{include} generated/spectral-measured.md
:start-after: <!-- begin tab-sp-vacuum -->
:end-before: <!-- end tab-sp-vacuum -->
```

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-vacuum -->
:end-before: <!-- end fig-sp-vacuum -->
```

The error of the slice propagator in this test has a closed form. Over two Rayleigh lengths the low and the high frequencies of the pulse diffract to different sizes and phases, and the error is of first order in the relative bandwidth and not of second order. The bandwidth of a SASE pulse at saturation is of order $\rho$, so that the effect on the tiers is of that order at most, which the measurement of the next section confirms.

(spectral-null)=
### The two tiers under the spectral propagator

The steady-state tier and the SASE tier of the validation suite ([](validation.md#val-validation-from-one-command)) were run again under `spectral`. Each was compared with Genesis4 at the tolerance of its tier, as `compare_fel.py` compares them, and with the run of the same tier under the slice propagator from the pass of the validation suite, through `lucifer.compare`. The SASE tier is the whole line from a dark start, with 32 slices of 3 wavelengths and 1068 steps of 3 periods. The line slips the field by 3552 wavelengths, which is 1184 slices, so that each step in an undulator slips the field by 0.9963 of a slice and each interlude by a whole number of wavelengths. The tiers run with the source filter off, because Genesis4 is compared without it.

```{include} generated/spectral-measured.md
:start-after: <!-- begin tab-sp-null -->
:end-before: <!-- end tab-sp-null -->
```

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-null -->
:end-before: <!-- end fig-sp-null -->
```

The steady state is reproduced to rounding. The SASE tier, as it runs, is not reproduced within its tolerance. The number in the column for Genesis4 is the largest relative difference of the power, record by record. It is taken at records in which the run under the slice propagator contains no light yet, where the power is bounded below by 1e-9 of the peak. The difference from the run under the slice propagator is caused by the dependence of the kernel on $\kappa$. With that dependence removed by a temporary change of the source, $k(\kappa) = k_0$ for every component, the spectral propagator reproduced the run under the slice propagator to 7e-10 in the power over the 1068 steps. The transform along $\tau$, its order with respect to the deposit, and the slippage are therefore correct. The script does not contain that change.

The source filter, which is on by default ([](#sec-source-filter)), removes most of the difference. The deposit of the particles is white in $\kappa$ up to the Nyquist wavenumber of the slice, which is a sixth of $k_0$ at 3 wavelengths in a slice, and white in $k_\perp$ up to that of the grid. The kernel that depends on the frequency gives a ray at the angle $\theta$ the group delay $\delta z\,\theta^2/2$ in each step, which is 0.2 wavelengths at the corner of the grid. This delay displaces the noise at wide angles backward through the window, whereas the slice propagator leaves the field of every slice in its slice. The components within the gain band have angles near 1e-6 rad and wavenumbers within $\rho$ of $k_0$, for which the delay is 2e-4 wavelengths in a step. With the filter on, the remaining difference is that of the two forms of the slippage, continuous in the one and by whole slices in the other. It increases toward the head of the window, where the most light has arrived by slippage. The chirped seed of [](#spectral-seeded) gives that difference as a few 1e-3 over one segment in which the seed is the only light.

(spectral-bank-measured)=
### The bank

The window of the SASE tier is a flat bunch of 32 slices, and the line slips the field by 1184 slices. Light therefore reaches the head of the window from the first step, and every slice, that at the head included, contains one thirty-second of the noise. The tier was run under both propagators with the escaped field kept and with the source filter off, as the tier runs.

```{include} generated/spectral-measured.md
:start-after: <!-- begin tab-sp-bank -->
:end-before: <!-- end tab-sp-bank -->
```

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-bank -->
:end-before: <!-- end fig-sp-bank -->
```

The pulse check of the validation suite closes the same ledger for a Gaussian pulse in a pipe ([](validation.md#val-spectral)). In that check the ledger closes less closely under the ramp than under the rotation. The kernel that depends on the frequency transports light along $\tau$ across the head of the window, through the group delay of the wide angles, whereas the bank samples the field at the crossings of the ramp alone.

The change of the energy of the beam over the [walk](glossary.md#gl-walk), which is the sum over the slices of the charge of each slice times the change of its mean energy, is far smaller than the energy of the field under either propagator. The averaged equations change the energy of the beam according to the field at the particles, and not according to the incoherent emission that the deposit adds. In a run that starts from noise the energy of the field is therefore not equal to the loss of the beam, and an averaged SASE run provides no test of the conservation of energy. That test is the ledger of the unaveraged mode ([](#sec-unaveraged)).

(spectral-seeded)=
### A chirped seed through Aramis

This measurement is the pulse of the test in vacuum in the presence of gain. The seed is the chirped Gaussian pulse at 1 Å on the grid of the tier, placed 30 slices from the tail of a window of 1280 slices of 3 wavelengths on the [Aramis line](glossary.md#gl-aramis). That window contains the slippage of the line, 1184 slices, so that the seed remains within the beam as far as the exit. The beam is that of the tier, 3000 A and flat over the window, with 1024 particles in each slice. It was written as a dump by a run that tracks a marker alone, and was loaded together with the seed. The relative rms bandwidths are 0.5, 1, 2 and 5 percent, of which 0.53 percent is that of the pulse without chirp. Each was run through the first segment and through the whole line under both propagators with the source filter on. The segment was also run with the same bunch loaded without its shot noise, so that the seed is the only light.

The field of the slice propagator lags that of the ramp by a fraction of a slice. The segment slips the field by 88.67 slices, of which the slice propagator applies 88 by rotation and records the remainder in its field file. Before the difference is taken, the comparison displaces the field of the run under the slice propagator by that remainder along $\tau$, by means of the transform. A chirped field that is displaced by two thirds of a slice differs by the slope of its phase times the displacement, which is no physical difference. The difference of the fields is the largest over the lit slices and four slices on each side, divided by the peak of the run under the spectral propagator, and the column marked raw is the difference over the whole window without the displacement. The wavelength of each slice is obtained from the advance of the phase to the next slice, on the slices whose power exceeds a quarter of the peak, which are the core of the seed.

```{include} generated/spectral-measured.md
:start-after: <!-- begin tab-sp-seeded -->
:end-before: <!-- end tab-sp-seeded -->
```

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-seeded -->
:end-before: <!-- end fig-sp-seeded -->
```

With the seed alone, the difference at small bandwidth is that of the two forms of the slippage and not that of the two kernels. The spectral kernel combined with the rotation by whole slices, a form that the program no longer contains, differed from the slice propagator by 6.5e-4 at 0.53 percent and from the ramp by 2.6e-3. What the beam experiences over the segment is therefore determined by the position of the field relative to it. The part of the difference that increases with the bandwidth is the error of the test in vacuum scaled to this pulse, $0.77 \times B \times L / 2 z_R$, where $B$ is the relative bandwidth, $z_R = 28.3$ m is the Rayleigh length of the waist and $L = 3.99$ m is the length of the segment. With the shot noise of the beam present, the error of the seed is smaller than that of the start-up light, because the two kernels diffract the wide angles of that light differently before the filter and the gain have narrowed it. Through the line, where the seed has traversed the window and the light is at saturation, the propagators differ by a few percent of the peak field, with no trend in the bandwidth.

```{include} generated/spectral-measured.md
:start-after: <!-- begin tab-sp-convergence -->
:end-before: <!-- end tab-sp-convergence -->
```

Through the line, a reduction of the step from three periods to one changes the run of the 2 percent seed by 5.8e-2 of the peak field, which is more than the difference of the propagators, 1.6e-2 to 2.0e-2, at any bandwidth. Over the segment with the shot noise present, the step changes the run by 3.4e-2 and the propagator by 8.3e-2, because the two kernels treat the wide angles of the start-up light differently. Gain guiding holds the mode at the size of the beam through the line, so that the growth of the error of the test in vacuum with the distance in Rayleigh lengths does not accumulate. The error of the bandwidth that the test in vacuum isolates is thus smaller than the difference that the slippage by whole slices produces.

(spectral-chirped)=
### A beam with a chirp of the energy, from noise

The same beam was given a linear chirp of its energy along the window, of 0.25, 0.5 and 1 percent between the tail and the head with the higher energy at the head. It was run from noise through the whole line under both propagators with the source filter on, as was the bunch without chirp. The bunch is that of the dump, with every component of the momentum and the record of the momentum deviation multiplied by the same factor, so that the angles are unchanged. A chirp $\epsilon$ of the energy chirps the resonant wavelength by $-2\epsilon$, so that the wavelength is shorter at the head. The window is 1.28 fs long. A chirp of 1 percent across it displaces the resonance by 1.6 $\rho$ over one cooperation length, which is 52 slices.

```{include} generated/spectral-measured.md
:start-after: <!-- begin tab-sp-chirped -->
:end-before: <!-- end tab-sp-chirped -->
```

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-chirped -->
:end-before: <!-- end fig-sp-chirped -->
```

The output depends on the chirp and does not depend on the propagator. At 0.25 percent the light that slips forward encounters electrons of increasing energy, which is the effect of a taper after saturation, and the energy at the exit increases, in a single spike. At 0.5 and 1 percent the resonance changes over one cooperation length by more than the gain bandwidth, and the energy at the exit decreases. The two propagators agree in each of these numbers. The difference of the fields increases with the chirp, as does the sensitivity of saturated light to any change of the operations: the 2.1e-2 of the run without chirp is the level of the seeded line, and a reduction of the step to a third changes the seeded line by 5.8e-2.

(spectral-sweep)=
### The sampling of the field

Four lines were run from noise under the spectral propagator, each with 1, 2, 5, 10, 20 and 40 slices in a plane, and each was compared with its own run at one slice in a plane. The lines are the beam of the SASE tier over 1280 slices of 3 wavelengths through Aramis, which is the line and the bunch of the seeded case without a seed, and the examples `sase`, `flash1` and `lcls` as they are distributed. The rms width of the spectrum was also evaluated and is no measure of the sampling. At one slice in a plane the Nyquist band of the window is a sixth of $k_0$, and the width is determined by the level of the shot noise across that band, so that it decreases with the band as the plane becomes coarser.

```{include} generated/spectral-measured.md
:start-after: <!-- begin tab-sp-sweep -->
:end-before: <!-- end tab-sp-sweep -->
```

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-sweep -->
:end-before: <!-- end fig-sp-sweep -->
```

The long window through Aramis is the measurement on which the two fractions rest. Its 1280 slices contain enough spikes for the pulse energy to be a mean, and its slices are fine enough for the plane to range from a fiftieth of the cooperation length to most of it. The pulse energy is constant to 1.3 percent up to a tenth of the cooperation length and decreases beyond it. The power at the exit in each slice differs by a few percent of the peak at the first samplings, which is the sensitivity of saturated light. At the derived sampling, 5 slices in a plane, the walk on 12 threads took 198 s where the run at one slice in a plane took 690 s. At the coarsest samplings the push accounts for most of what remains of the walk.

The other three lines agree with that curve where they reach it. FLASH1 and LCLS lose output at the first coarsening. Their slices, of 12 and 68 wavelengths, are already 0.3 and 0.5 of their cooperation lengths, so that the derived sampling is the slice. The window of the example `sase`, of 96 slices, contains two cooperation lengths. Its energy changes by 10 percent in either direction from one sampling to the next, which is the spread of one realization and not a trend, and a short window is for that reason no measure of the sampling.

From that curve the derived sampling was set to a tenth of the cooperation length, `fel_field_coop_fraction$`, and the limit to a quarter, `fel_field_coop_cliff$`. Beyond the limit, which the tables name the cliff, the energy decreases by several percent, and a stated `field.n_wavelength` coarser than the slice is refused. On the window of 32 slices of the SASE tier the derived sampling is reduced to 4 slices in a plane, so that the window contains 9 planes. The `spectral` section of the validation suite compares that run with the run at one slice in a plane, as far as the second undulator ([](validation.md#val-spectral)).

(spectral-unaveraged-measured)=
### The unaveraged mode on a line of both methods

The form of [](#spectral-unaveraged) was measured on a line of both methods: an averaged segment, a pipe, an unaveraged segment, a pipe and an averaged segment, over 200 slices of one wavelength from shot noise, so that the light of the unaveraged segment reaches the last segment. The line was run under both propagators, and the line of the same layout with every segment averaged was run under both as the level of comparison.

```{include} generated/spectral-measured.md
:start-after: <!-- begin tab-sp-unavg -->
:end-before: <!-- end tab-sp-unavg -->
```

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-unavg -->
:end-before: <!-- end fig-sp-unavg -->
```

The two propagators differ in the unaveraged mode by as much as they differ on the averaged line. A second form was measured on the same line and was not adopted: the kernel at $k_0 + \kappa$ and the ramp applied at every substep, so that the whole window is transformed twenty times in one step. It differed from the run under the slice propagator by 1.3e-1 of the peak field and by 0.8 percent of the power at the exit, and from the form above by 1.1e-1. Its walk took 3.5 times as long, 6.4 s where the slice propagator took 1.8 s, and its ledger closed to 2.4e-7. The field has one plane for each slice, so that a ramp by a twentieth of a slice at a time displaces the band-limited interpolant of that sampling. That is the cause of the difference, to which the emission of the mode, white up to the Nyquist wavenumber of the slice, is the most sensitive.

On the window of eight slices of the validation suite, the light in the pad is 12 percent of the field at one step, and it is counted in the bank at the next crossing. A ledger that counts the window and the bank alone therefore shows 1e-2 while no energy is lost, as a seeded window without charge shows, which conserves its energy to 2e-8. With the columns of [](#spectral-unaveraged) the ledger closes as the table states.

(spectral-cost)=
### The run time

The timing rows are those of the SASE tier, in which the window has 32 planes and the pad has 16. An interlude of that line slips the field by as many as 17 slices and is applied in one pass for each slice, which makes 400 passes over the 24 interludes of the line in addition to the 2136 passes of the steps.

```{include} generated/spectral-measured.md
:start-after: <!-- begin tab-sp-cost -->
:end-before: <!-- end tab-sp-cost -->
```

```{include} generated/spectral-measured.md
:start-after: <!-- begin fig-sp-cost -->
:end-before: <!-- end fig-sp-cost -->
```

The rate of the passes along $\tau$ that the estimate of the header uses ([](#spectral-operations)) is the one that the caption of [](#tab-sp-cost) derives. Where the field is coarser than the slices the walk decreases with the sampling, as the last column of [](#tab-sp-sweep) shows.
