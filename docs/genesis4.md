---
title: Lucifer and Genesis 1.3 Version 4 (Genesis4)
short_title: Genesis4
tags: [reference]
---

This page is a reference for a user who knows Lucifer or Genesis4 and uses the other. It lists the models that the two programs share, the features that one has and the other does not, the counterpart in Lucifer of each keyword of Genesis4, the conventions that differ, and the conversion of the files. The last section states properties of Genesis4 that affect a comparison.

Every statement about Genesis4 is made of release 4.6.16, which is also the reference of the comparison [tiers](glossary.md#gl-tier) of [](validation.md). When that reference changes, this page is read again against the source of the new release, and so are the links to the source of Genesis4 on the other pages of the manual, which name the same release.

(g4-shared)=
## Shared models

The models of the table were transcribed from Genesis4 routine by routine. The collapsed blocks named "Genesis4 source" on the pages of the right column name the original of each routine and state what differs from it. The levels to which the two programs agree are recorded in [](validation.md#val-validation-from-one-command).

| Model | Common to the two programs | Section |
|---|---|---|
| Field solver | The paraxial wave equation in the slowly varying envelope approximation on a transverse grid, with an FFT diffraction kernel and the source added in each step | [](#sec-field) |
| Averaged step | The equations of motion averaged over the undulator period, with a fourth-order Runge-Kutta advance of the phase and the energy, and the deposit of each particle on the grid | [](#sec-core) |
| Transverse motion | The natural focusing of the undulator, and one step for each element between undulators. Lucifer uses these maps under `run.transport_model = "genesis"` and `run.interlude_model = "genesis"`, and the maps of Bmad by default | [](#sec-transverse) |
| Slippage | The rotation of the field record by whole [slices](glossary.md#gl-slice), with the same schedule along the line | [](#sec-slippage) |
| Harmonics | One field for each harmonic, driven by the phase $h\theta$ | [](#sec-field-set) |
| Shot noise | Fawley's displacement of the phases, which Lucifer uses under `beam.shot_noise_method = "first_order"`. The default method introduces the noise through the weights | [](#sec-noise) |
| [Source filter](glossary.md#gl-source-filter) | A sigmoid that multiplies the transform of the source | [](#sec-source-filter) |
| Chamber wakes | The resistive-wall, geometric and roughness wakes, on the same grids of integration and with the constants of Bmad | [](#sec-wakes) |
| Space charge | The short-range field of each longitudinal harmonic and the long-range field of the [window](glossary.md#gl-window) | [](#sec-spacecharge) |
| Import of a distribution | The resampling of `&importdistribution`, generalized to particles of unequal weight | [](#sec-import) |
| Incoherent radiation | The mean energy loss, and the fit of Genesis4 to the variance of the quantum diffusion | [](#sec-spontaneous) |

(g4-differences)=
## Features of one program alone

Lucifer has the following features, which Genesis4 does not have.

- Each [macroparticle](glossary.md#gl-macroparticle) has a weight of its own, which the noise, the deposit and the diagnostics include ([](#sec-loading)). A particle file of Genesis4 stores one current for each slice and no weights.
- The unaveraged mode integrates the motion through the undulator field with no average over the period ([](#sec-unaveraged)).
- The [spectral propagator](glossary.md#gl-propagator) applies the slippage as a continuous displacement and permits a field coarser than the slices ([](spectral-field.md)).
- The lattice is a Bmad lattice. Bmad tracks the elements between the undulators, among them bends, patches, apertures and collimators ([](#sec-seam)), and the short-range wake of a Bmad element acts across the whole window ([](#sec-seamwake)).
- A `tilt` of an undulator gives the field a second polarization ([](#sec-vector)).
- [Slice migration](glossary.md#gl-migration) is available for any load ([](#sec-migration)). Genesis4 moves particles between slices under `one4one` alone.
- The light that leaves the window is retained, and the whole pulse is written at the exit ([](#sec-stats)).
- The [slice spacing](glossary.md#gl-slice-spacing), the step, the window, the grid and the load are derived from the beam and the undulator where the input file does not state them ([](#sec-window), [](#sec-element)).
- The averaged and the unaveraged step run on an Apple GPU under [`run.device`](input-reference.md#param-global-device) `= "metal"`.
- The [statistics file](glossary.md#gl-statistics-file) describes its own contents ([](BMAD-STATS-SPEC.md)).

Genesis4 has the following features, which Lucifer does not have.

- MPI. Lucifer runs in the threads of one process.
- The ADI field solver, which is the default of Genesis4. A run of Genesis4 that is compared with Lucifer sets `fft_fieldsolver = true`.
- Random errors of the undulator field, the keywords `fielderror` and `orbiterror` of the namelist `&lattice`. A taper requires no such model in either program, and in Lucifer it is an attribute of the elements ([](generated/examples/taper.md)).
- A scan, which is a window of independent slices, under `time = false` in `&time`.
- Beam and field parameters that vary along the window, through the namelists `&profile_const`, `&profile_gauss`, `&profile_polynom`, `&profile_step`, `&profile_file` and `&profile_file_multi`, and lattice parameters given by the sequences `&sequence_const`, `&sequence_polynom`, `&sequence_power`, `&sequence_list`, `&sequence_filelist` and `&sequence_random`.
- Changes of the run between two passes through a line, among them the conversion to a harmonic: `&alter_setup`, `&alter_beam`, `&alter_field`, `&field_manipulator`, `&importtransformation` and `&sort`.
- The transient part of the resistive-wall wake, the transverse gradient of the undulator field and periodic boundaries of the window.
- Diagnostics that are loaded as plugins, `&add_plugin_beamdiag` and `&add_plugin_fielddiag`.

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
| `npart` | `beam.n_particle` | Macroparticles per slice, a multiple of the [beamlet](glossary.md#gl-beamlet) size. Derived ([](shot-noise.md#shot-count)). The default of Genesis4 is 8192 |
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

- **Energy.** Lucifer states the total energy $E = \gamma m_e c^2$ in eV. The `energy` of the output of Genesis4 is $\gamma$ ([](#sec-units)).
- **Field.** Lucifer stores the field in V/m, and Genesis4 stores it in an internal unit ([](#sec-units)).
- **The coordinates `s` and `z`.** In Bmad `s` is the position along the lattice, and `z` is the longitudinal coordinate of the phase space. In Genesis4 `z` is the position along the lattice, and `s` is the position in the time window. The coordinate of the [statistics file](glossary.md#gl-statistics-file) that corresponds to the `s` of Genesis4 is `z_slice`.
- **Units of a file.** The values of an openPMD file are multiplied by its attribute `unitSI`. The values of the statistics file are in the units that its attribute `@unit` names, and no factor is applied to them ([](BMAD-STATS-SPEC.md)).
- **Order of the particles.** Genesis4 without `one4one` and Lucifer without `run.migrate` retain the order of the particles in a slice. The final particle files of two such runs from the same files can therefore be compared particle by particle.

(g4-files)=
## Conversion of files

Lucifer reads and writes openPMD files alone. A particle file or a field file of Genesis4 is refused, and the message states the command of the conversion. The script `tests/scripts/convert_genesis.py` converts in both directions and recognizes the kind of a file from its contents. The following commands are run from the root of the repository.

```bash
python3 tests/scripts/convert_genesis.py to-openpmd run.par.h5 run.beam.h5
python3 tests/scripts/convert_genesis.py to-openpmd run.fld.h5 run.wf.h5
python3 tests/scripts/convert_genesis.py to-genesis run.beam.h5 run.par.h5 --wavelength 1e-10 --sample 3
python3 tests/scripts/convert_genesis.py to-genesis run.wf.h5 run.fld.h5
```

The particles require the two options in the direction to Genesis4, since an openPMD file of the beam does not state the wavelength: `--wavelength` is `lambda0` in meters, and `--sample` is `sample`, 1 by default. The script uses the Python packages openPMD-beamphysics and `lucifer`.

Genesis4 reads the converted particles with `&importbeam`. Its `lambda0` and `sample` must equal those of the file, and two further conditions apply.

- The particles of a slice have equal weights, because the format of Genesis4 stores one current for each slice. Other weights are refused. The default noise of Lucifer gives unequal weights, and `beam.shot_noise_method = "first_order"` gives equal ones.
- The run of Genesis4 sets `nbins = 1`. The converted file states a beamlet size of 1, and Genesis4 refuses a file whose beamlet size differs from its `nbins`.

A bunch that is not divided into slices is passed to Genesis4 by `beam.write_genesis_dist`, which writes a file for `&importdistribution` ([](#sec-import)).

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

The constants `vacimp` and `eps0` are given to fewer digits than those of Bmad. The difference limits the agreement of the two programs, and [](#sec-numerics) states its size for each term. Of the eleven tiers, the seven that use the transcribed models throughout agree to within that difference. Three compare different models, and one compares Lucifer with itself. The note of each tier states the origin of its level ([](#val-levels-tiers)).
