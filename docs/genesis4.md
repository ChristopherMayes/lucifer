---
title: Lucifer and Genesis 1.3 Version 4 (Genesis4)
short_title: Genesis4
tags: [reference]
---

Lucifer's averaged physics was transcribed from Genesis4, and the Genesis4 [tiers](glossary.md#gl-tier) compare against it. This page is for a user who knows one code and wants the other. It says what physics the two share, what each has that the other does not, how a setting translates, and how a file moves between them.

This page is checked against Genesis4 release v4.6.16, which is also the reference the comparison tiers run against. This page is the only one that tracks Genesis4, so it is the only one to revisit when Genesis4 changes. Everything else in this documentation describes Lucifer on its own terms.

(g4-shared)=
## Shared physics

These are the same model in both codes, transcribed routine by routine, and the comparison tiers hold them to the [level](glossary.md#gl-level) [](validation.md) records.

| Method | Shared |
|---|---|
| Field solver | The SVEA paraxial wave equation on a transverse grid, split-step with an FFT diffraction kernel and a $+2\cdot$source deposit |
| Averaged FEL step | The wiggle-averaged (KMR) model: transverse push with natural focusing, RK4 advance of the ponderomotive phase and energy, per-particle source deposition |
| Slippage | An exact integer rotation of the field record, one wavelength per undulator period, on a [slice](glossary.md#gl-slice) grid uniform in arrival time |
| Shot noise | Fawley's loading algorithm, here in a weighted generalization, under `beam.shot_noise_method = "first_order"`. The default imposes the noise through the weights |
| Wakes | The Bane and Stupakov numerical resistive-wall impedance, plus geometric and roughness kernels, with Genesis4's exact numerics |
| Space charge | Short-range harmonic and long-range solvers at Genesis4's granularity |
| Distribution import | The `importdistribution` resampling method, transcribed from [`SDDSBeam.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/SDDSBeam.cpp) |
| Spontaneous emission | The same undulator quantum-diffusion form, though Lucifer turns it on with Bmad's own switches (see below) |

(g4-differences)=
## What each code has that the other does not

Lucifer has, and Genesis4 does not:

- **Per-particle weights** throughout, including weighted shot noise and weighted diagnostics. No Genesis4 dump format carries a weight.
- **The unaveraged mode**, integrating the real undulator field with no period averaging and no resonance approximation.
- **Bmad element wakes** applied across the whole time [window](glossary.md#gl-window), and every non-FEL element tracked by Bmad itself: real quadrupoles, chicanes, patches, apertures and collimators.
- **Slice migration**, moving particles between slices when their ponderomotive phase leaves the slice window. With `load_mode = "keep"`, which keeps every real particle at its own weight, migration is what Genesis4's one-to-one tracking and its sorting do ([](#sec-loading), [](#sec-migration)).
- **A lattice**, in Bmad's sense. FEL parameters are element attributes, so one lattice serves tracking, optics and layout.
- **A self-describing statistics file**, described by [](BMAD-STATS-SPEC.md).

Genesis4 has, and Lucifer does not:

- **MPI**, where Lucifer is shared-memory OpenMP over slices.
- **Undulator field errors**, the field-error model of its `&lattice` namelist. A taper is a per-element attribute of the Bmad lattice and needs no model.
- **The ADI field solver**. Lucifer transcribes the FFT solver only, so a comparison run sets `fft_fieldsolver = true`.
- **Its own semianalytic and scan machinery**, none of which is in scope here.

(g4-settings)=
## Translation of the settings

Genesis4 reads namelists and a lattice in a format of its own. Lucifer reads one TOML input file and a Bmad lattice, and the parameters of the undulators are attributes of the lattice. The tables of this section follow the namelists of Genesis4. The [input reference](input-reference.md) defines each key of Lucifer, and a key without a section of its own there is described in the table of its group. The line under a table names the keywords that have no counterpart.

A quantity marked "derived" is determined at setup where the input file does not state it. Genesis4 has a fixed default for each of these quantities.

(g4-setup)=
### `&setup`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `rootname`, `outputdir` | `run.out_root` | The name may contain a directory, which must exist |
| `lattice` | `lattice` | |
| `beamline` | the `use` statement of the lattice | |
| `gamma0` | the `e_tot` of the lattice | The reference energy, which is the total energy in eV in Bmad |
| `lambda0` | `field.lambda0` | [Required](input-reference.md#param-wavefront-lambda0) in Lucifer. The default of Genesis4 is $10^{-10}$ m |
| `delz` | the `ds_step` of each undulator | An undulator of length $L$ has $\mathrm{nint}(L/\texttt{ds\_step})$ steps in both programs, and at least one. Derived ([](#sec-element)). The default of Genesis4 is 0.015 m |
| `seed` | `run.ran_seed` | One seed gives different realizations in the two programs |
| `npart` | `beam.n_particle` | [Macroparticles](glossary.md#gl-macroparticle) per slice, a multiple of the [beamlet](glossary.md#gl-beamlet) size. Derived ([](shot-noise.md#shot-count)). The default of Genesis4 is 8192 |
| `nbins` | `beam.beamlet_size` | The size of a beamlet of the [quiet start](glossary.md#gl-quiet-start). Derived ([](shot-noise.md#shot-size)). The default of Genesis4 is 4 |
| `one4one` | `beam.load_mode = "electrons"` | One particle for each electron ([](electrons-mode.md)) |
| `shotnoise` | `beam.shot_noise` | On by default in Genesis4 and off in Lucifer. The method of Genesis4 is `beam.shot_noise_method = "first_order"`, which is not the default ([](#sec-noise)) |

No counterpart: `beam_global_stat`, `field_global_stat`, `exclude_spatial_output`, `exclude_fft_output`, `exclude_intensity_output`, `exclude_energy_output`, `exclude_aux_output`, `exclude_current_output`, `exclude_twiss_output`, `exclude_field_dump`, `beam_write_slices_from`, `beam_write_slices_to`, `beam_write_slices_inc`, `beam_write_slices_filter`, `write_meta_file`, `semaphore_file_name`, `write_semaphore_file`, `write_semaphore_file_done` and `write_semaphore_file_started`. `run.dump_slice_first` and `run.dump_slice_last` select the slices of the files that `run.dump_at_comb` writes, and of no other file.

(g4-time)=
### `&time`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `slen` | [`window.window_length`](input-reference.md#param-slicing) or `window.n_slice` | Derived from the bunch and the slippage of the line. A bunch file in the sample mode is divided into `beam.resample.n_slice` slices |
| `sample` | `window.n_wavelength` | The [slice spacing](glossary.md#gl-slice-spacing) in wavelengths, an integer in both. Derived. The default of Genesis4 is 1 |
| `time` | the number of slices | A run of one slice is a steady state |

No counterpart: `s0`.

(g4-field)=
### `&field`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `power` | `field.seed_power` | |
| `waist_size` | `field.seed_waist_size` | The radius at which the intensity is $1/e^2$ of its value on the axis, in both |
| `dgrid` | [`field.grid_half_width`](input-reference.md#param-wavefront-grid) | Derived. The default of Genesis4 is 1 mm |
| `ngrid` | `field.grid_n_pts` | Derived, as a power of two. The default of Genesis4 is 151 |
| `harm` | [`field.harmonics`](input-reference.md#param-wavefront-harmonics) | One list names every harmonic. The seed is a field of the fundamental alone |

No counterpart: `lambda`, `phase`, `waist_pos`, `xcenter`, `ycenter`, `xangle`, `yangle`, `nx`, `ny` and `accumulate`. The seed that Lucifer generates is a Gaussian mode at `field.lambda0` on the axis, with its waist at the entrance. Any other field is read from `field.file`.

(g4-beam)=
### `&beam`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `gamma` | the `e_tot` of the lattice | The mean energy of a generated bunch is the reference energy |
| `delgam` | `beam.sig_pz` | The rms relative momentum spread, which differs from $\texttt{delgam}/\gamma_0$ by a fraction of order $1/\gamma_0^2$ |
| `current` | [`beam.current`](input-reference.md#param-beam-current) | A flat current in amperes, and without a window the steady state. The current of a bunch with a length follows from `beam.bunch_charge` and the distribution in $z$ |
| `ex`, `ey` | `beam.a_norm_emit`, `beam.b_norm_emit` | Normalized emittances in both |
| `betax`, `betay`, `alphax`, `alphay` | the Twiss parameters of the lattice | `beta_a`, `beta_b`, `alpha_a` and `alpha_b` of the beginning element or of the closed solution |

No counterpart: `xcenter`, `ycenter`, `pxcenter`, `pycenter`, `bunch`, `bunchphase`, `emod` and `emodphase`. A bunch with a displacement or a modulation is read from a file.

(g4-importdistribution)=
### `&importdistribution`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `file` | `beam.position_file` | The file is in the openPMD-beamphysics format. Genesis4 reads the columns `t`, `p`, `x`, `xp`, `y` and `yp` |
| `charge` | `beam.bunch_charge` | In both, a value of zero retains the charge of the file |
| `slicewidth` | `beam.resample.slice_width` | The length of the sampling window relative to that of the bunch, 0.01 by default in both |
| `settimewindow` | (always) | The slices follow from the length of the bunch, or from `beam.resample.n_slice` |

No counterpart: `match`, `betax`, `alphax`, `betay`, `alphay`, `center`, `gamma0`, `x0`, `y0`, `px0`, `py0`, `eval_start`, `eval_end`, `align`, `align_start` and `align_end`. No transformation is applied to the particles of the file. Genesis4 takes the number of macroparticles per slice and the size of a beamlet from `npart` and `nbins` of [`&setup`](#g4-setup), and Lucifer takes them from `beam.n_particle` and `beam.beamlet_size`. Genesis4 introduces the shot noise in the import whatever the value of `shotnoise`, and Lucifer obeys `beam.shot_noise` ([](#sec-import)).

(g4-import)=
### `&importbeam` and `&importfield`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `&importbeam file` | `beam.file` | An openPMD file, converted as [](#g4-files) describes |
| `&importfield file` | `field.file` | An openPMD file, or a list with one file for each harmonic |
| `&importfield harmonic` | `field.harmonics` | A file is assigned to a harmonic by the photon energy that it states |

No counterpart: `&importbeam time`, `&importfield time`, `&importfield attenuation` and `&importfield offset`. The input file states `field.lambda0` and `window.n_wavelength` for a run from a file, since an openPMD file of the beam states neither.

(g4-efield)=
### `&efield`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `rmax`, `nz`, `nphi`, `ngrid`, `longrange` | the keys of the same names in `[space_charge]` | The defaults are equal |

In Lucifer space charge acts in the elements whose `space_charge_method` is `slice`, and only where `bmad.csr_and_space_charge_on` is true ([](input-reference.md#input-space-charge)).

(g4-sponrad)=
### `&sponrad`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `doLoss` | `bmad.radiation_damping_on` | Off by default in both. The switch of Bmad acts in every element ([](input-reference.md#input-bmad)) |
| `doSpread` | `bmad.radiation_fluctuations_on` | Off by default in both |
| `seed` | `run.ran_seed` | Lucifer has one seed for the run |

(g4-wake)=
### `&wake`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `loss`, `radius`, `roundpipe`, `material`, `conductivity`, `relaxation`, `gap`, `lgap`, `hrough`, `lrough` | the keys of the same names in `[wake]` | The defaults are equal. Genesis4 also accepts a profile for `loss` |
| `output` | `wake.write_kernels` | |

No counterpart: `transient` and `ztrans`. The wakes act in Genesis4 where the namelist is present, and in Lucifer where `wake.on` is true ([](input-reference.md#input-wake)).

(g4-track)=
### `&track`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `zstop` | [`run.track_end`](input-reference.md#param-global-track-start) | An element of the lattice and not a distance. `run.track_start` has no counterpart in Genesis4 |
| `output_step` | [`run.comb_ds_save`](input-reference.md#param-global-comb-ds-save) | A distance in meters and not a number of steps. Every step is recorded by default in both |
| `beam_dump_step`, `field_dump_step` | [`run.dump_at_comb`](input-reference.md#param-global-dump-at-comb) | The beam and the field are written together, at every row of the [statistics file](glossary.md#gl-statistics-file) |
| `field_dump_at_undexit` | [`run.dump_field_at`](input-reference.md#param-global-dump-beam-at) | A list of elements |
| `sort_step` | `run.migrate` | At the end of each element, and off by default ([](#sec-migration)) |
| `fft_fieldsolver` | (always) | Off by default in Genesis4, which then uses the ADI solver |
| `source_filter` | [`run.source_filter`](input-reference.md#param-global-source-filter) | Off by default in Genesis4 and on in Lucifer |
| `xcut`, `ycut` | `run.source_filter_xcut`, `run.source_filter_ycut` | The edge of the filter. Lucifer derives it as an angle, which `run.source_filter_angle` states. The default of Genesis4 is 1 |
| `sigmoid` | `run.source_filter_width` | The width of the filter, 1 by default in Genesis4 and 0.05 in Lucifer |

No counterpart: `s0`, `slen`, `periodic`, `bunchharm`, `exclusive_harmonics`, `dbg_report_lattice` and `dbg_suppress_outfile`. The bunching that Lucifer records is that of the fundamental.

(g4-write)=
### `&write`

| Genesis4 | Lucifer | Note |
|---|---|---|
| `beam` | `run.write_final_beam` | On by default. `run.write_initial` writes the state before the tracking, and `run.dump_beam_at` writes the beam at named elements |
| `field` | (always) | The field at the exit is always written. `run.write_initial` and `run.dump_field_at` act on the field as well |

No counterpart: `stride`.

(g4-lattice)=
### The lattice file

| Genesis4 | Bmad | Note |
|---|---|---|
| `undulator aw` | `b_max` | $a_w$ is an rms value. It is $K = c\,B_{\max}/(k_u m_e c^2/e)$ for a helical undulator and $K/\sqrt2$ for a planar one ([](#sec-element)) |
| `undulator lambdau` | `l_period` | |
| `undulator nwig` | `n_period` | |
| `undulator l` | `l` | Genesis4 replaces the stated value by the product of `nwig` and `lambdau`. In Bmad either `l` or `n_period` is stated |
| `undulator helical` | `field_calc` | `helical_model` or `planar_model` |
| `undulator kx`, `undulator ky` | `kx` | In units of $k_u^2$ the pair of Genesis4 is $-k_x^2$ and $k_x^2 + k_u^2$ for a planar undulator with the `kx` of Bmad, and 0.5 and 0.5 for a helical one, which are the defaults of Genesis4 ([`LatticeParser.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/LatticeParser.cpp#L329-L331)) |
| `undulator ax`, `undulator ay` | `x_offset`, `y_offset` | |
| `quadrupole k1` | `k1` | |
| `quadrupole dx`, `quadrupole dy` | `x_offset`, `y_offset` | |
| `drift l`, `quadrupole l` | `l` | |
| `corrector cx`, `corrector cy` | `hkick`, `vkick` | On an undulator or on a `kicker` element. Genesis4 states the kick in units of $m_e c\,\gamma_0$, and Bmad in units of the reference momentum |
| `corrector l` | `l` | |
| `chicane delay` | the bends of the chicane | The delay follows from the orbit of the bends ([](#sec-phasing)) |
| `chicane l`, `chicane lb`, `chicane ld` | the bends and drifts of the chicane | |
| `phaseshifter phi` | `z_offset` | A displacement $\delta$ of the next undulator shifts the phase by $-2\pi\,\delta/(2\gamma^2\lambda)$ ([](#sec-phasing)) |
| `phaseshifter l` | `l` | The length of the drift |
| `marker dumpfield` | `run.dump_field_at` | A key of the input file, as the three that follow |
| `marker dumpbeam` | `run.dump_beam_at` | |
| `marker sort` | `run.migrate` | |
| `marker stop` | `run.track_end` | |

No counterpart: `undulator gradx`, `undulator grady`, `undulator aw_perp`, `undulator kx_perp`, `undulator ky_perp`, `undulator gradx_perp`, `undulator grady_perp` and `undulator phase_perp`. Genesis4 reads the last six and does not use them. An undulator of Lucifer requires in addition the attribute `fel_method`, which selects the averaged or the unaveraged mode for the element ([](input-reference.md#lattice-attributes)).

(g4-other)=
### The other namelists

The namelist `&lattice` changes parameters of the elements during a run and matches the optics at a position. In Lucifer the lattice file states both, and Bmad computes the optics from it. The namelists that vary a parameter along the window or change the beam and the field between two passes have no counterpart ([](#g4-differences)), and `&stop` and `&simple_handshake` have none.

(g4-conventions)=
## Conventions that differ

- **Energy.** Lucifer reports energy as $E = \gamma m_e c^2$ in eV, which is Bmad's convention. Genesis4's `energy` output is $\gamma$. The comparison scripts convert.
- **`s` and `z`.** In Bmad, `s` is position along the lattice and `z` is the longitudinal phase-space coordinate. The [statistics file](glossary.md#gl-statistics-file) uses both words in exactly that sense. Genesis4 uses `s` for the position within the time window, which is closest to Lucifer's `z_slice`.
- **Units in files.** openPMD's `unitSI` is a factor a reader must apply. The `bmad-stats` file's `@unit` is documentation, and its values are already SI and eV. The two conventions never appear in one file.
- **Field amplitude.** Genesis4 stores an internal field unit. Lucifer stores V/m. Every physical-unit formula here was derived through the identity between the two, taken from [`writeFieldHDF5.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/writeFieldHDF5.cpp#L70).
- **Particle ordering.** Neither code sorts without `one4one`, so final dumps compare particle by particle rather than only statistically.

(g4-files)=
## Moving files between the codes

`tests/scripts/convert_genesis.py` holds all of the format knowledge, in both directions:

```
python3 convert_genesis.py <in> <out>
```

Fields convert both ways. Genesis4 particles convert inward through openPMD-beamphysics, which owns those conversions. The fourth direction, openPMD particles out to a Genesis4 `.par.h5`, is implemented here, since no upstream implementation exists. Genesis4's `&importbeam` reads that file, so this is how Genesis4 restarts from a state Lucifer produced.

A file that is not openPMD is refused, with the conversion command in the message.

(g4-facts)=
## Facts about Genesis4 this work pinned down

The transcription had to establish these properties of Genesis4 by reading its source, and they are recorded here because its documentation does not state them. Each is true of the release named at the top of this page.

- Outside undulators Genesis4 does not subdivide into `delz` steps. Each [interlude](glossary.md#gl-interlude) element is one integration step of the element's full length, since [`Lattice::unrollLattice`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L340) pushes one entry per non-undulator layout segment. The step count over the [Benchmark1-SASE line](glossary.md#gl-aramis) is 12*89 undulator steps + 36 interlude steps = 1104.
- In steady state `slippage` and `phaseshift` are no-ops. [`Control::applySlippage`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Control.cpp#L158-L159) returns immediately when the run is not time dependent, and the phaseshift array is all zero without phase shifter elements.
- Time dependence follows from `&time` or from importing a multi-slice dump. [`readBeamHDF5.cpp:68-77`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/readBeamHDF5.cpp#L68-L77) reconstructs the window from `slicespacing` and `slicecount`, with time on by default, and `nslice = round(slen/(sample*lambda0))` ([`GenTime.cpp:70-71`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Main/GenTime.cpp#L70-L71)).
- The end-of-lattice autophasing is unguarded. The last step always gets `floor(Lz/(2*gamma0^2*lambda)) + 1` wavelengths of slippage, the `+1` included when there is no trailing drift ([`Lattice.cpp:191-193`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/Lattice.cpp#L191-L193)).
- The field record's rotation never appears in Genesis4's outputs. [`writeFieldHDF5.cpp`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/writeFieldHDF5.cpp#L86) and [`DiagField::getValues`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Core/Diagnostic.cpp#L755) both unrotate on the fly, so the per-slice arrays of `.out.h5` and the `.fld.h5` dumps are in time-window order, aligned with the beam-slice indexing.
- A helical undulator defaults to `kx = ky = 0.5` ([`LatticeParser.cpp:329-331`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Lattice/LatticeParser.cpp#L329-L331)), scaled by `ku^2` in the unroll.
- The `&importbeam` / `&importfield` namelists take full filenames and make a shared start possible. `&write` before `&track` produces the dumps.
- Genesis4's internal field unit is `dfl [sqrt(W)] = u * dgrid * eev / (ks * sqrt(vacimp))` ([`writeFieldHDF5.cpp:70`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/IO/writeFieldHDF5.cpp#L70)), with `vacimp = 376.73` truncated and `eev = 510998.95069`, which is Bmad's `m_electron`. Equivalently, `u = E*ks/(sqrt(2)*eev)` holds with E in V/m, and that relation derived Lucifer's physical-unit formulas.
- Releases up to v4.6.14 use `eev = 510999.06` for the electron rest energy, which is 2.14e-7 above the CODATA 2022 value. From v4.6.15 the value is 510998.95069, which is also Bmad's `m_electron`. A comparison against the current release has no electron-mass discrepancy, and one against an older release has this one. The field unit is linear in `eev`, so the difference reaches the field-normalization integrals as 4.28e-7. It loosens the transcription tiers by several percent of their own value without failing any of them. The levels recorded in [](validation.md) belong to a reference that carries the CODATA value.
- From v4.6.15 every stochastic stream is a pure function of the user seed, the global slice index and a per-stream identifier, mixed with the splitmix64 finaliser. A slice's noise therefore no longer depends on which MPI rank owns it. This project contributed that change. Two consequences follow for a comparison. A result is reproducible across rank counts, where before a fixed seed gave different physics at different core counts and the per-slice bunching could differ by 90 per cent. And the realizations differ from every earlier release, because `ShotNoise` is re-keyed per slice instead of drawn continuously, and [`RandomU::set`](https://github.com/svenreiche/Genesis-1.3-Version4/blob/v4.6.16/src/Util/RandomU.cpp#L31), which had an empty body, now re-keys as the surrounding code always intended. A level recorded against an earlier release compares against a different noise realization. It is neither tighter nor looser.
- From v4.6.16 `FieldSolverFFT` propagates the transverse field on the wavenumbers the transform carries at either grid parity. Releases to v4.6.15 built the table as an offset index, which lands on whole multiples of the fundamental only when `ngrid` is odd, so on an even grid every mode was propagated half a wavenumber out and the constant mode at half a wavenumber rather than at zero, with the error growing with the mode. This project contributed that change too. Until it, every comparison against Genesis4 ran an odd grid, and since it they run the power-of-two grids the rest of the tree runs ([](validation.md#val-the-transverse-grid)). A comparison against v4.6.15 or earlier on an even grid measures that defect, 6.4e-5 of the power on a short planar segment at 64 points and 1.4e-3 on the harmonic tier at 256.
- The quad transport is chromatic through per-particle `gammaz` with `foc^2 = k1*gamma0/gammaz`. Bmad's equivalent scaling is `k1*p0/p`. The two differ by ~4e-9 relative at this energy (1 - beta0), far below the path-length-term difference.

Genesis4's truncated impedance constants set the floor of every transcription comparison. Nine of the eleven tiers agree at that floor and not at round-off. [](validation.md) says which tiers those are and what the remaining two cost.
