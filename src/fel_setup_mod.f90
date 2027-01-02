!+
! Module fel_setup_mod
!
! Setup of the FEL tracker from its lattice: the hooks and lattice attributes, the parse,
! element recognition with its refusals, the bunch file and the values derived from the
! beam, the harmonics and field-set validation, the collective configuration, the slippage
! and autophasing schedule, geometry breaks and the diagnostics setup.
! fel_setup_lattice needs only the inputs. fel_setup_schedule
! needs the built starting state. Errors return through err_flag, and nothing here
! stops. All terminal output goes through out_io.
!-

module fel_setup_mod

use fel_struct
use fel_io_mod
use beam_mod

implicit none

! The particles of a bunch file in the stretch from which its peak current is taken
! (fel_bunch_peak), and in the sampling window of the electrons mode where
! beam.electrons_window is unset (load_electrons_from_bunch of fel_init_mod). At 1000
! candidates the width of the kernel at beam.electrons_smoothing = 1 is 0.27 of their rms.

integer, parameter :: fel_electrons_candidates$ = 1000

! The derived sampling window of the resampler (fel_sampling_window): the part of the charge
! that it holds where the bunch is densest, and its largest part of the length of the bunch,
! which is the slicewidth of Genesis4. For a Gaussian bunch of 100,000 particles the two are
! nearly the same length. The values were chosen by measurement (docs/validation.md,
! val-sampling-window).

real(rp), parameter :: fel_sampling_charge$ = 0.035_rp
real(rp), parameter :: fel_sampling_length$ = 0.01_rp

! The lattice-attribute registration is process-global and idempotent. It is done once
! and reused by every later run in the same process.

contains

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_setup_lattice (run, err_flag)
!
! Routine to turn the parsed inputs into a recognized lattice. This covers the tracking
! hooks and FEL lattice attributes (registered once per process), the parse, element
! recognition and its refusals (setup_fel_elements), the harmonics validation and the
! field-set allocation. Errors return through err_flag, and nothing here stops.
!
! Input:
!   run       -- fel_run_struct: Run state carrying the input file's inputs and the lattice
!                  file name.
!
! Output:
!   run       -- fel_run_struct: Chamber wake settled (%chamber_wake%on), lattice parsed and
!                  FEL elements recognized (%lat, %gamma0, %is_fel, %und_of, %fel_mode,
!                  %fel_spp, %fel_ramp, %two_pol), bunch file read (%file_beam, %file_peak),
!                  wavelength set (%winit%lambda0, %lambda0_from), field set allocated
!                  (%ffield, %n_harm, %n_banked, %pul_id, %esc_id).
!   err_flag  -- logical: Set True if there is an error. False otherwise.
!-

subroutine fel_setup_lattice (run, err_flag)

type (fel_run_struct), target :: run
logical err_flag

type (lat_struct), pointer :: lat
type (branch_struct), pointer :: branch
type (fel_field_struct), pointer :: ffield(:)
integer, pointer :: fel_mode(:), fel_spp(:)
real(rp), pointer :: fel_ramp(:)
type (fel_und_struct), pointer :: und_of(:)
logical, pointer :: is_fel(:)
character(400) lat_file
character(16) interlude_model
character(1) seed_polarization
logical migrate, reference_run, err, electrons
integer harmonics(9)
integer n_harm, ih, h_max, m_size
character(24) bad_key
character(*), parameter :: r_name = 'fel_setup_lattice'

!

err_flag = .false.
lat => run%lat
lat_file = run%lat_file
interlude_model = run%global%interlude_model
seed_polarization = run%winit%seed_polarization
migrate = run%global%migrate
reference_run = run%global%reference_run
harmonics = run%winit%harmonics

! The FEL tracking mode is a lattice attribute. Its refusals are in setup_fel_elements.
! The refusal of collective effects in the unaveraged mode follows setup, once any_unavg
! is known. interlude_model and transport_model take a name from their set in the key
! table (fel_schema_mod), which refuses any other as the input file is read.

if (run%global%unaveraged_steps_per_period < 10) then
  call out_io (s_error$, r_name, 'UNAVERAGED_STEPS_PER_PERIOD IS BELOW THE CONVERGENCE FLOOR OF 10, GOT: ' // &
               int_str(run%global%unaveraged_steps_per_period))
  err_flag = .true.;  return
endif

! The interlude step cuts an interlude into pieces with Bmad's element_slice_iterator.
! The seam model's own track1_bunch call takes each piece whole. The transcribed Genesis
! interlude is validated by transcription fidelity, and its step is Genesis's own.
! Cutting it would make it something else.

if (run%global%interlude_ds_step > 0 .and. run%global%interlude_model /= 'bmad') then
  call out_io (s_error$, r_name, 'INTERLUDE_DS_STEP CUTS THE SEAM INTERLUDE AND INTERLUDE_MODEL IS "' // &
               trim(run%global%interlude_model) // '".', &
               'THAT MODEL IS A TRANSCRIPTION OF GENESIS''S OWN INTERLUDE, WHOSE STEP IS THE', &
               'ELEMENT. POSSIBLE SOLUTION: INTERLUDE_MODEL = "bmad".')
  err_flag = .true.;  return
endif

if (run%global%unaveraged_ramp_periods < -1) then
  call out_io (s_error$, r_name, 'UNAVERAGED_RAMP_PERIODS MUST BE POSITIVE, 0 (THE DEFAULT OF ' // &
               int_str(fel_ramp_periods_default$) // '), OR THE', &
               'HARD-EDGE SENTINEL -1, GOT: ' // int_str(run%global%unaveraged_ramp_periods))
  err_flag = .true.;  return
endif

! A 0 takes the default here, so a hard edge is only ever the sentinel -1 and never the
! result of leaving the setting at 0. The run records the value it used.

if (run%global%unaveraged_ramp_periods == 0) &
      run%global%unaveraged_ramp_periods = fel_ramp_periods_default$

! A spacing of 0 is derived from the gain in derive_slicing_and_step. A negative one is
! refused here, before anything reads it.

if (run%slicing%n_wavelength < 0) then
  call out_io (s_error$, r_name, 'WINDOW.N_WAVELENGTH MUST BE 0, WHICH DERIVES IT FROM THE GAIN,', &
               'OR A POSITIVE INTEGER, GOT: ' // int_str(run%slicing%n_wavelength))
  err_flag = .true.;  return
endif

! The chamber wake needs nothing of the lattice, so it is settled before anything reads it.

call settle_chamber_wake ()
if (err_flag) return

! Read the lattice and the starting state. The state is a pair of openPMD dumps, or a
! self-generated steady-state condition when both file names are blank. The dumps are how
! the validation suite starts both codes from one state: the reference code's dumps are
! converted to openPMD at the suite's boundary.
!
! An FEL element carries fel_method and its own tracking_method, which is bmad_standard.
! So Bmad's own periodic-wiggler kernel gives it its reference time and its transport
! everywhere outside the FEL walk of this program. The custom hooks below are for a
! wiggler whose tracking_method is custom, which names some other program's tracking.
! Bmad calls through both pointers and jumps through a null one if either is unset. So
! both are supplied, and both track the element as the wiggler it is.

! Both hooks are needed. mat6_calc_method resolves to custom too (auto follows the
! tracking method), and make_mat6 otherwise calls through a null make_mat6_custom_ptr.

track1_custom_ptr => fel_ele_as_wiggler
make_mat6_custom_ptr => fel_mat6_as_wiggler

! err_flag matters. bmad_parser reports attribute errors (EG: a wake on an element type
! that cannot carry one) and returns. Without the check the run continues on a partial
! lattice, and a wake that failed to attach is silently absent.
!
! exit_on_error is cleared first. Otherwise a fatal parse error reaches err_exit, which
! bombs for a traceback and then stops with status zero. A refused lattice then looks
! like a successful run to anything reading exit codes. With the flag cleared,
! bmad_parser returns and the caller decides. Nothing here stops.

global_com%exit_on_error = .false.
call bmad_parser (lat_file, lat, err_flag = err)
if (err) then
  call out_io (s_error$, r_name, 'LATTICE PARSE ERRORS (ABOVE); REFUSING TO RUN ON A PARTIAL LATTICE.')
  err_flag = .true.;  return
endif
branch => lat%branch(0)

! The switches of the [bmad] table are Bmad's own, and a lattice file can set them as well
! (EG: bmad_com[radiation_fluctuations_on] = T). The lattice takes precedence, so a refusal
! that depends on one of them must come after the parse.

if (bmad_com%radiation_fluctuations_on .and. migrate) then
  call out_io (s_error$, r_name, 'BMAD.RADIATION_FLUCTUATIONS_ON AND RUN.MIGRATE ARE BOTH TRUE. THE FLUCTUATIONS', &
               'GIVE ONE KICK TO ALL THE PARTICLES OF A BEAMLET, WHICH PRESERVES THE QUIET START, AND', &
               'MIGRATION SEPARATES THE PARTICLES OF A BEAMLET.', &
               'POSSIBLE SOLUTION: TURN ONE OF THE TWO OFF. THE LATTICE FILE CAN SET THE FIRST, AS', &
               'bmad_com[radiation_fluctuations_on], AND TAKES PRECEDENCE OVER THE INPUT FILE.')
  err_flag = .true.;  return
endif

run%gamma0 = branch%ele(0)%value(e_tot$) / m_electron
call out_io (s_info$, r_name, 'gamma0 = \f0.6\ (from the lattice e_tot).', r_array = [run%gamma0])

call setup_fel_elements ()   ! Needs only the parsed lattice. Sets run%two_pol for the
                             ! beam/field construction below.
if (err_flag) return
is_fel => run%is_fel
fel_mode => run%fel_mode

! The wavelength comes first, since the spacing, the step and the slippage follow from it. The
! bunch file is read before the values that are derived from the beam, and its energy sets the
! wavelength where the input file states none.

call derive_wavelength ()
if (err_flag) return

call read_bunch_file ()
if (err_flag) return

call print_wavelength ()

call derive_grid ()          ! Needs the FEL elements, and runs before any field is built.
if (err_flag) return

call derive_slicing_and_step ()   ! Needs the FEL elements, and runs before the beam is sliced.
if (err_flag) return

call derive_seed_waist ()    ! Needs the FEL elements and the wavelength.
if (err_flag) return

! The field set (manual sec-field-set). Validate the harmonics request. Then
! allocate the set and point the fundamental aliases at entry 1 before any field
! construction, since every construction path builds the fundamental through wf.

n_harm = count(harmonics /= 0)
run%n_harm = n_harm
if (harmonics(1) /= 1) then
  call out_io (s_error$, r_name, 'HARMONICS(1) MUST BE 1 -- THE FUNDAMENTAL ANCHORS THE PHASE,', &
                                 'THE PHI0 ADVANCE AND THE SLIPPAGE SCHEDULE; HARMONIC FIELDS RIDE ON IT.')
  err_flag = .true.;  return
endif
do ih = 2, 9
  if (harmonics(ih) == 0) then
    if (any(harmonics(ih:) /= 0)) then
      call out_io (s_error$, r_name, 'HARMONICS MUST BE A GAP-FREE INCREASING LIST (0 PADDING AT THE END).')
      err_flag = .true.;  return
    endif
    exit
  endif
  if (harmonics(ih) <= harmonics(ih-1)) then
    call out_io (s_error$, r_name, 'HARMONICS MUST BE STRICTLY INCREASING (NO DUPLICATES).')
    err_flag = .true.;  return
  endif
enddo
! The beamlet size (docs/shot-noise.md). On a beamlet of M evenly spaced phases the sum
! of exp(-i h theta) at harmonic h is the conjugate of the sum at M - h, so the bunching
! that grows at a harmonic h appears at M - h as well. The fundamental's appears at
! M - 1 and a harmonic's at M - h, and a field carried at such a harmonic is driven by
! bunching that is not its own. At M = 2 h the harmonic is its own conjugate, and a
! beamlet holds one quadrature of it. Measured on FLASH1, LCLS and a seeded amplifier
! (docs/shot-noise.md): a beamlet under twice the highest carried harmonic gives that
! harmonic from 2 to 3e2 times its power, one of exactly twice gives 1.1 to 1.6 times,
! and one above does not differ from a beamlet of twice the size. A size the input file
! did not set is twice the highest harmonic plus 2, which is 4 for the fundamental
! alone, 8 with the third harmonic and 12 with the fifth. The unaveraged mode carries
! the fundamental alone and takes the same size: over the Aramis line its gain length at
! beamlets of 4 and of 8 is the same to 2 parts in 1e4 at equal beamlets. In the sample
! mode a slice holds beam.n_particle macroparticles in whole
! beamlets, so the size is the smallest divisor of that count at or above the size
! wanted. A size the input file set is honored above twice the highest harmonic and
! refused at or under it, where a harmonic is carried.

h_max = maxval(harmonics)

! In the electrons mode every particle is one electron with its own coordinates
! (manual sec-loading). The load has no beamlets and no imposed noise, so the keys
! that describe them have nothing to set, and a value other than the default in one of
! them is refused. The defaults are not read. Neither is beam.shot_noise, whose two
! values give the same load. A default is accepted where the input states it, since
! <out_root>.resolved.toml states every key.

electrons = (run%bparam%load_mode == 'electrons')
if (electrons) then
  bad_key = ''
  if (.not. run%bparam%quiet_start)               bad_key = 'QUIET_START'
  if (run%bparam%beamlet_size /= 0)               bad_key = 'BEAMLET_SIZE'
  if (run%beam_init%n_particle /= 0)              bad_key = 'N_PARTICLE'
  if (run%bparam%beamlet_min_electrons /= 1)      bad_key = 'BEAMLET_MIN_ELECTRONS'
  if (run%bparam%shot_noise_method /= 'weight')   bad_key = 'SHOT_NOISE_METHOD'
  if (bad_key /= '') then
    call out_io (s_error$, r_name, 'BEAM.' // trim(bad_key) // ' IS SET WITH ' // &
                 'beam.load_mode = "electrons".', 'THAT LOAD HAS ONE PARTICLE FOR EVERY ELECTRON, ' // &
                 'NO BEAMLETS AND NO IMPOSED NOISE.', 'POSSIBLE SOLUTION: REMOVE THE KEY.')
    err_flag = .true.;  return
  endif
  if (run%resample%use_beam_init) then
    call out_io (s_error$, r_name, 'beam.load_mode = "electrons" IS SET WITH beam.resample.use_beam_init,', &
                 'WHICH IS A CHECK ROUTE OF THE SAMPLE MODE.')
    err_flag = .true.;  return
  endif

  ! The beam file of this load holds every electron of the bunch, 68 bytes each, and is
  ! written through a Bmad bunch of 224 bytes a particle. It is written where the input
  ! asks for it.

  if (.not. fel_schema_is_set (run, 'run.write_final_beam')) then
    run%global%write_final_beam = .false.
    call fel_schema_mark (run, 'run.write_final_beam', fel_origin_derived$)
  endif
endif

! The two keys of the draw from a bunch file of macroparticles (load_electrons_from_bunch)
! are read in the electrons mode with a bunch file, and are refused elsewhere.

if ((run%bparam%electrons_window /= 0 .or. run%bparam%electrons_smoothing /= 0) .and. &
    .not. (electrons .and. run%beam_init%position_file /= '')) then
  call out_io (s_error$, r_name, 'BEAM.ELECTRONS_WINDOW OR BEAM.ELECTRONS_SMOOTHING IS SET, AND THE TWO KEYS ARE', &
               'READ ONLY UNDER beam.load_mode = "electrons" WITH beam.position_file.', &
               'POSSIBLE SOLUTION: REMOVE THE KEY.')
  err_flag = .true.;  return
endif

if (run%bparam%beamlet_size == 0 .and. .not. electrons) then
  m_size = 2 * h_max + 2
  if (run%bparam%quiet_start .and. run%bparam%load_mode == 'sample' .and. &
      .not. run%resample%use_beam_init) then
    do
      if (m_size >= run%beam_init%n_particle) exit
      if (mod(run%beam_init%n_particle, m_size) == 0) exit
      m_size = m_size + 1
    enddo
  endif
  run%bparam%beamlet_size = m_size
  run%bparam%beamlet_size_derived = .true.
  call fel_schema_mark (run, 'beam.beamlet_size', fel_origin_derived$)
endif

! The macroparticles in a slice, where the input file states none and the sample mode
! loads a described bunch or a bunch file: fel_beamlets_default$ beamlets of the size
! above (docs/shot-noise.md). The result of a run follows the beamlets in a slice and
! not the macroparticles. The keep mode and the validation route count the particles of
! a bunch in beam.n_particle, and a dump has its own, so none of those is derived.

if (run%beam_init%n_particle == 0 .and. run%bparam%load_mode == 'sample' .and. &
    run%bparam%beam_file == '' .and. .not. run%resample%use_beam_init) then
  run%beam_init%n_particle = fel_beamlets_default$ * run%bparam%beamlet_size
  run%bparam%n_particle_derived = .true.
  call fel_schema_mark (run, 'beam.n_particle', fel_origin_derived$)
endif

! The beamlet at or under twice the highest harmonic. A dump (beam.file) is loaded as it was
! written, so the size in the input file says nothing about it. The beamlet that the shot
! noise requires is checked where the noise is settled (settle_shot_noise of fel_init_mod).

if (run%bparam%quiet_start .and. run%bparam%beam_file == '' .and. h_max > 1 .and. &
    run%bparam%beamlet_size < 2 * h_max + 1 .and. .not. electrons) then
  call out_io (s_error$, r_name, 'BEAM.BEAMLET_SIZE = \i0\ IS NOT ABOVE TWICE THE HIGHEST HARMONIC CARRIED, ' // &
               '\i0\ . THE BUNCHING AT A LOWER', 'HARMONIC WOULD APPEAR AT THAT ONE. ' // &
               'POSSIBLE SOLUTION: SET BEAM.BEAMLET_SIZE TO \i0\ OR MORE, OR LEAVE IT UNSET.', &
               i_array = [run%bparam%beamlet_size, h_max, 2 * h_max + 1])
  err_flag = .true.;  return
endif

if (n_harm > 1 .and. any(fel_mode == unaveraged$ .and. is_fel)) then
  call out_io (s_error$, r_name, 'HARMONIC FIELDS WITH AN UNAVERAGED ELEMENT ARE NOT IMPLEMENTED', &
                                 '(THE UNAVERAGED MODE CARRIES THE FUNDAMENTAL ENVELOPE ONLY; ITS HARMONIC', &
                                 'COUPLINGS ARE VALIDATED THROUGH THE PARTICLE SPECTRA, NOT A CARRIED FIELD).')
  err_flag = .true.;  return
endif
call fel_refuse_two_pol_combinations (run, err_flag)   ! Made again after a field import.
if (err_flag) return

! The source model (manual sec-coherent-source), validated and then stamped onto
! every FEL element. The coherent source carries the fundamental of one polarization. It
! is refused inside the unaveraged mode, which is its independent check (variance
! reduction inside the mode that resolves everything explicitly). Even harmonics are
! invalid in the method itself, since F(z,0) = 0. Odd ones are not yet implemented.

select case (run%global%source_model)
case ('deposit')
case ('coherent')
  if (any(fel_mode == unaveraged$ .and. is_fel)) then
    call out_io (s_error$, r_name, 'SOURCE_MODEL = "coherent" WITH AN UNAVERAGED ELEMENT: THE', &
                                   'UNAVERAGED MODE RESOLVES EVERYTHING EXPLICITLY, SO VARIANCE REDUCTION IS REFUSED.')
    err_flag = .true.;  return
  endif
  if (n_harm > 1) then
    call out_io (s_error$, r_name, 'SOURCE_MODEL = "coherent" WITH HARMONIC FIELDS IS NOT IN V1', &
                                   '(EVEN HARMONICS ARE INVALID IN THE METHOD; ODD ONES ARE A NAMED FOLLOW-ON).')
    err_flag = .true.;  return
  endif
  if (run%winit%seed_power <= 0 .and. run%field_file(1) == '') then

    ! The coherent source understates dark-start startup by about 175x on the reference
    ! configuration (manual sec-coherent-source). Spontaneous, spatially
    ! incoherent emission dominates SASE startup, and the coherent model drops exactly
    ! that. The physical noise of the slice bunch factor (Fawley, <|B|^2> N_lambda = 1)
    ! is present but is not the dominant seed. So a dark start is refused. Seeded runs
    ! are supported.

    call out_io (s_error$, r_name, 'SOURCE_MODEL = "coherent" WITH A DARK START IS REFUSED: THE', &
                 'COHERENT SOURCE DROPS THE SPATIALLY-INCOHERENT SPONTANEOUS EMISSION THAT', &
                 'DOMINATES SASE STARTUP (MEASURED ~175X LOW).', &
                 'POSSIBLE SOLUTION: SEED THE FIELD (SEED_POWER OR FIELD_FILE) OR USE SOURCE_MODEL = "deposit".')
    err_flag = .true.;  return
  endif
  where (is_fel) und_of%source_model = fel_source_coherent$
end select

! The source filter (manual sec-source-filter), validated and stamped onto every
! FEL element the same way. It multiplies the transformed source. The unaveraged mode
! builds no such source (it deposits from the resolved motion), and the coherent source
! has replaced it by an analytic Gaussian with no wide-angle content. Neither case is
! refused. The filter reaches the elements that build a source and does nothing where
! there is none, as transport_model reaches the averaged elements only. The filter is on
! by default, so an input file that asks for the unaveraged mode has not asked for the filter
! and must not be stopped by it. A mixed line filters its averaged elements and leaves
! the unaveraged ones alone, through the per-element filter state. Both cases are
! reported at setup, so a switch that does nothing says so.
!
! Genesis turns its own filter off for a non-positive cut or width, since those are
! divisors and a width of zero has no sigmoid (initSourceFilter, FieldSolverFFT.cpp:158-170).
! Here those are refused. A run that asked for a filter it can have and silently did not
! get it is worse than one that stops.

! The coherent source is turned off ahead of the block below rather than inside it. The
! block arms the per-element filter state, and the edge is derived further down under the
! same switch. So a run that fell through to the arming would filter with no edge set.

if (run%global%source_filter .and. run%global%source_model == 'coherent') then
  call out_io (s_info$, r_name, 'The source filter is off for this run: the coherent source is ' // &
               'an analytic Gaussian and carries no wide-angle content to remove.')
  run%global%source_filter = .false.
endif

if (run%global%source_filter) then
  if (any(fel_mode == unaveraged$ .and. is_fel)) then
    call out_io (s_info$, r_name, 'The source filter reaches the averaged elements only. The ' // &
                 'unaveraged mode deposits from the resolved motion and builds no source to filter.')
  endif
  if (run%global%source_filter_width <= 0) then
    call out_io (s_error$, r_name, 'SOURCE_FILTER_WIDTH MUST BE POSITIVE: \es12.3\ ', &
                 r_array = [run%global%source_filter_width])
    err_flag = .true.;  return
  endif

  ! The tolerance fixes the amplitude the sigmoid has to pass at the angle it protects.
  ! Both ends of its range are singular in the margin (fel_filter_margin). At zero the
  ! logarithm of the tolerance diverges. At one the margin runs to positive infinity and
  ! the edge collapses onto the axis, so a caller testing only the sign of the margin
  ! would accept it. Checked here, before anything takes a logarithm, whether or not the
  ! derived path will use it.

  if (run%global%source_filter_tolerance <= 0 .or. run%global%source_filter_tolerance >= 1) then
    call out_io (s_error$, r_name, 'SOURCE_FILTER_TOLERANCE MUST LIE STRICTLY BETWEEN ' // &
                 '0 AND 1: \es12.3\ ', &
                 'POSSIBLE SOLUTION: LEAVE IT AT 0.75, WHICH PUTS THE EDGE ON THE PROTECTED ANGLE.', &
                 r_array = [run%global%source_filter_tolerance])
    err_flag = .true.;  return
  endif

  ! The width is a fraction of the edge, so the sigmoid on axis is 1/(1 + exp(-1/width)).
  ! Genesis4's own default of 1 puts that at 0.73. That attenuates the coherent source as
  ! much as the wide angles. It halves the physical in-cone startup power and delays
  ! saturation by five to nine metres, with nothing in the output saying so
  ! (manual sec-source-filter). A filter meant to remove wide angles keeps the
  ! axis. So a transmission under 0.99 is refused, with the width that would pass. The
  ! validation-only cuts lift the guard. Placing the edge where Genesis4 places it means
  ! taking its width too, and that comparison is the one use left for the soft sigmoid.

  if (run%global%source_filter_xcut == 0 .and. run%global%source_filter_ycut == 0 .and. &
      1 / (1 + exp(-1 / run%global%source_filter_width)) < 0.99_rp) then
    call out_io (s_error$, r_name, 'SOURCE_FILTER_WIDTH = \es12.3\ LEAVES THE SIGMOID AT ' // &
                 '\f6.3\ ON AXIS, SO THE FILTER ATTENUATES THE COHERENT SOURCE.', &
                 'POSSIBLE SOLUTION: USE SOURCE_FILTER_WIDTH AT OR BELOW \es9.2\ , WHICH KEEPS 0.99.', &
                 r_array = [run%global%source_filter_width, &
                            1 / (1 + exp(-1 / run%global%source_filter_width)), 0.217_rp])
    err_flag = .true.;  return
  endif

  ! The edge is either an angle, which the run may derive, or Genesis4's grid-relative
  ! cuts, which exist so the transcription check can place the edge where Genesis4 does.
  ! Both together have no meaning, so they are refused rather than ranked.

  if (run%global%source_filter_angle /= 0 .and. &
      (run%global%source_filter_xcut /= 0 .or. run%global%source_filter_ycut /= 0)) then
    call out_io (s_error$, r_name, 'SOURCE_FILTER_ANGLE AND SOURCE_FILTER_XCUT OR _YCUT ' // &
                 'ARE BOTH SET. THE CUTS ARE VALIDATION-INTERNAL AND MOVE WITH THE GRID.', &
                 'POSSIBLE SOLUTION: SET THE ANGLE ALONE, OR LEAVE IT UNSET TO DERIVE IT.')
    err_flag = .true.;  return
  endif

  ! A cut of zero passes no angle in its plane, so one cut without the other removes the
  ! whole source.

  if ((run%global%source_filter_xcut == 0) .neqv. (run%global%source_filter_ycut == 0)) then
    bad_key = 'XCUT'
    if (run%global%source_filter_ycut == 0) bad_key = 'YCUT'
    call out_io (s_error$, r_name, 'RUN.SOURCE_FILTER_' // trim(bad_key) // ' IS NOT SET, AND THE OTHER CUT OF ' // &
                 'THE SOURCE FILTER IS.', 'A CUT OF ZERO REMOVES THE WHOLE SOURCE.', &
                 'POSSIBLE SOLUTION: SET BOTH CUTS, OR LEAVE BOTH UNSET TO DERIVE THE EDGE.')
    err_flag = .true.;  return
  endif

  if (run%global%source_filter_angle < 0) then
    call out_io (s_error$, r_name, 'SOURCE_FILTER_ANGLE MUST BE POSITIVE: \es12.3\ ', &
                 r_array = [run%global%source_filter_angle])
    err_flag = .true.;  return
  endif

  where (is_fel .and. fel_mode == averaged$)
    und_of%filter%on = .true.
    und_of%filter%width = run%global%source_filter_width
    und_of%filter%mutate = run%global%source_filter_mutate
  end where
endif

allocate (run%ffield(n_harm))
ffield => run%ffield
do ih = 1, n_harm
  ffield(ih)%harm = harmonics(ih)
enddo
allocate (run%n_banked(n_harm), run%pul_id(n_harm), run%esc_id(n_harm))
run%n_banked = 0
run%pul_id = 0
run%esc_id = 0

!------------------------------------------------------------------------------
contains

!------------------------------------------------------------------------------
!+
! Subroutine setup_fel_elements ()
!
! Routine to recognize FEL segments and derive their FEL parameters from lattice
! attributes, the offsets, Bmad's kx and the kicks among them. An FEL segment is a
! wiggler or undulator tracked by an FEL method, which is Bmad's own meaning for
! program-supplied tracking.
!
! The wiggler sanity assertions are enforced. A wiggler with zero b_max or l_period
! would silently get factor = 0 in Bmad's own kernel (no resonance, no error). A
! fieldmap field_calc gets osc_amplitude without focusing. Both are refused.
!
! Note: The stored k1x and k1y wiggler attributes are *not* read. Their helical sign
! disagrees with the tracking locals.
!-

subroutine setup_fel_elements ()

type (ele_struct), pointer :: w
integer je
real(rp) kw, kk

allocate (run%is_fel(branch%n_ele_track), run%und_of(branch%n_ele_track))
allocate (run%fel_mode(branch%n_ele_track), run%fel_spp(branch%n_ele_track), run%fel_ramp(branch%n_ele_track))
is_fel => run%is_fel;  und_of => run%und_of
fel_mode => run%fel_mode;  fel_spp => run%fel_spp;  fel_ramp => run%fel_ramp
is_fel = .false.
fel_mode = 0;  fel_spp = 0;  fel_ramp = 0

! The mode is the element's fel_method, which Bmad carries as it carries
! space_charge_method. Averaged or Unaveraged names the multiparticle physics, and the
! element's tracking_method still names how one particle crosses it. A wiggler whose
! fel_method is Off is not this program's element and is left to the seam.

do je = 1, branch%n_ele_track
  w => branch%ele(je)
  if (.not. (w%key == wiggler$ .or. w%key == undulator$)) cycle
  select case (nint(w%value(fel_method$)))
  case (averaged$, unaveraged$);  fel_mode(je) = nint(w%value(fel_method$))
  case default;                   cycle
  end select

  fel_spp(je) = run%global%unaveraged_steps_per_period
  fel_ramp(je) = run%global%unaveraged_ramp_periods
  if (fel_ramp(je) == -1) fel_ramp(je) = 0

  ! The wiggler sanity assertions are in fel_assert_wiggler_sane, and this is its one
  ! call. One refusal has a second copy below, that of a tilt on a helical element. A
  ! second copy of any other would hide the removal of the first from the tests of the
  ! refusals.

  call fel_assert_wiggler_sane (w)

  is_fel(je) = .true.
  kw = twopi / w%value(l_period$)

  ! aw (rms, Genesis's convention) from the peak field:
  ! K = c*b_max/(k_u * m_e c^2), exactly and independent of the reference energy.
  ! Helical aw = K, planar aw = K/sqrt(2). The focusing split is Genesis's default by
  ! helicity, scaled by ku^2 as Genesis's unroll does (manual sec-element).

  kk = c_light * w%value(b_max$) / (kw * m_electron)

  und_of(je)%ku = kw
  und_of(je)%helical = (w%field_calc == helical_model$)
  if (und_of(je)%helical) then
    und_of(je)%aw = kk
    und_of(je)%kx = 0.5_rp * kw**2
    und_of(je)%ky = 0.5_rp * kw**2
  else
    und_of(je)%aw = kk / sqrt(2.0_rp)
    und_of(je)%kx = 0
    und_of(je)%ky = kw**2
  endif

  ! The element's offsets, roll-off wavenumber and kicks (manual sec-element).
  ! The offsets are the girder-composed totals, as offset_particle reads them. Bmad's
  ! planar kx gives the field cos(kx x) cosh(ky y) with ky^2 = kx^2 + ku^2, so the
  ! roll-off pair is -kx^2 and kx^2 + ku^2 in Genesis4's form. A helical kx is refused
  ! in fel_assert_wiggler_sane. The kicks are px/p0 and py/p0 over the element: half at
  ! each face in the averaged mode, as track_a_wiggler applies them, and a uniform
  ! field in the unaveraged mode, formed in the walk where the beam's p0 is known.

  und_of(je)%ax = w%value(x_offset_tot$)
  und_of(je)%ay = w%value(y_offset_tot$)
  und_of(je)%offset = (und_of(je)%ax /= 0 .or. und_of(je)%ay /= 0)
  und_of(je)%kyb = kw
  if (w%value(kx$) /= 0) then
    und_of(je)%kxb = w%value(kx$)
    und_of(je)%kyb = sqrt(kw**2 + w%value(kx$)**2)
    und_of(je)%kx = -w%value(kx$)**2
    und_of(je)%ky = kw**2 + w%value(kx$)**2
  endif
  und_of(je)%hkick = w%value(hkick$)
  und_of(je)%vkick = w%value(vkick$)
  und_of(je)%field_general = und_of(je)%offset .or. und_of(je)%kxb /= 0 .or. &
                             und_of(je)%hkick /= 0 .or. und_of(je)%vkick /= 0

  ! Tilt is the wiggle-plane rotation, planar only. A tilted helical element is a no-op
  ! that reads as a mistake, so it is refused. The transcribed-Genesis maps know no tilt,
  ! so a tilt there is refused too. The polarization 2-vector on (Ex, Ey) is
  ! (cos t, sin t) for a planar element and (1, +i)/sqrt(2) for a helical one.

  und_of(je)%tilt = w%value(tilt_tot$)
  if (und_of(je)%tilt /= 0) then
    if (und_of(je)%helical) then
      call out_io (s_error$, r_name, 'TILT ON A HELICAL FEL ELEMENT IS A ROTATION OF A CIRCULARLY', &
                   'SYMMETRIC FIELD -- A NO-OP THAT READS AS A MISTAKE: ' // trim(w%name))
      err_flag = .true.;  return
    endif
    if (run%global%transport_model == 'genesis' .and. fel_mode(je) == averaged$) then
      call out_io (s_error$, r_name, 'THE TRANSCRIBED-GENESIS MAPS KNOW NO TILT, SINCE GENESIS4 HAS', &
                   'NONE. SET TRANSPORT_MODEL = "bmad" TO TILT: ' // trim(w%name))
      err_flag = .true.;  return
    endif
  endif
  und_of(je)%cos_t = cos(und_of(je)%tilt)
  und_of(je)%sin_t = sin(und_of(je)%tilt)
  ! The helical element's light is circular, and its handedness follows from the motion
  ! and the carrier convention. The helical potential a = a0 (cos k_u s, sin k_u s) turns
  ! the transverse velocity counterclockwise along s, the same sense as Bmad's
  ! helical_model field. A component's physical field is Re[-i Ehat_c e^{i Psi}], with the
  ! carrier Psi decreasing in time. So the pair that rotates with the electron is
  ! (1, +i)/sqrt(2): E_eff = conj(pol).E = (Ehat_x - i Ehat_y)/sqrt(2). That is the
  ! co-rotating combination the unaveraged mode's Lorentz force selects on its own.
  ! Note: (1, -i) is the counter-rotating pair. With it, a seed of that handedness drove
  ! the averaged element while the unaveraged one ignored it.

  if (und_of(je)%helical) then
    und_of(je)%pol = [cmplx(1.0_rp, 0.0_rp, rp), cmplx(0.0_rp, 1.0_rp, rp)] / sqrt(2.0_rp)
  else
    und_of(je)%pol = [cmplx(und_of(je)%cos_t, 0.0_rp, rp), cmplx(und_of(je)%sin_t, 0.0_rp, rp)]
  endif
enddo

run%two_pol = seed_polarization == 'y'
do je = 1, branch%n_ele_track
  if (is_fel(je) .and. und_of(je)%sin_t /= 0) run%two_pol = .true.
enddo
if (.not. any(is_fel) .and. .not. reference_run) then
  call out_io (s_error$, r_name, &
               'THE LATTICE HAS NO FEL ELEMENT: NO WIGGLER OR UNDULATOR CARRIES', &
               'fel_method = averaged OR fel_method = unaveraged.', &
               'POSSIBLE SOLUTION: SET fel_method ON EACH UNDULATOR OF THE FEL IN THE LATTICE FILE.', &
               'FOR A RUN WITHOUT FEL, IN WHICH BMAD TRACKS EVERY ELEMENT, SET run.reference_run = true.')
  err_flag = .true.;  return
endif

end subroutine setup_fel_elements

!------------------------------------------------------------------------------
! contains
!+
! Subroutine derive_wavelength ()
!
! Routine to set the wavelength of the fundamental where the input file states none (manual
! sec-window). It is the resonance of the first FEL element at the energy of the lattice,
! which is the energy of a described beam. For a bunch file read_bunch_file replaces it by the
! resonance at the energy of the bunch.
!
! A run that starts from a dump has the wavelength of its field file. The beam file does not
! record one, and a wavelength other than that of the dump rescales every phase.
!
! With no FEL element there is no resonance, and the run is refused. An undulator of no field
! is refused before this, whatever the input states (fel_assert_wiggler_sane).
!-

subroutine derive_wavelength ()

integer je_first

!

if (run%winit%lambda0 > 0) return

if (run%bparam%beam_file /= '') then
  if (run%field_file(1) == '') return        ! fel_init_beam refuses the one file without the other.
  if (.not. file_is_openpmd(run%field_file(1))) then
    call out_io (s_error$, r_name, 'FIELD.LAMBDA0 IS NOT SET, AND THE FIELD FILE THAT WOULD GIVE IT IS NOT', &
                 'openPMD: ' // trim(run%field_file(1)), 'THIS TRACKER READS openPMD ONLY. CONVERT A GENESIS DUMP FIRST:', &
                 '  lucifer/tests/scripts/convert_genesis.py to-openpmd <in.fld.h5> <out.wf.h5>')
    err_flag = .true.;  return
  endif
  call wavefront_read_openpmd_wavelength (run%field_file(1), run%winit%lambda0, err_flag)
  if (err_flag) return
  run%lambda0_from = 'dump'
else
  je_first = first_fel_element ()
  if (je_first == 0) then
    call out_io (s_error$, r_name, 'FIELD.LAMBDA0 IS NOT SET, AND THE LATTICE HAS NO FEL ELEMENT WHOSE RESONANCE', &
                 'WOULD GIVE IT. POSSIBLE SOLUTION: STATE field.lambda0 IN THE INPUT FILE.')
    err_flag = .true.;  return
  endif
  run%winit%lambda0 = fel_resonant_wavelength (run%und_of(je_first), run%gamma0)
  run%lambda0_from = 'lattice'
  run%lambda0_gamma = run%gamma0
endif

call fel_schema_mark (run, 'field.lambda0', fel_origin_derived$)

end subroutine derive_wavelength

!------------------------------------------------------------------------------
! contains
!+
! Subroutine print_wavelength ()
!
! Routine to print a derived wavelength with its origin: the element and the energy. Where the
! FEL elements differ in resonance, as in a taper, the line gives the range of the line.
!-

subroutine print_wavelength ()

real(rp) lam, lam_min, lam_max
integer je, je_first

!

select case (run%lambda0_from)
case ('stated')
  return
case ('dump')
  call out_io (s_info$, r_name, 'Wavelength \es14.7\ m, derived: that of the field file ' // &
               trim(run%field_file(1)) // '.', r_array = [run%winit%lambda0])
  return
end select

je_first = first_fel_element ()
call out_io (s_info$, r_name, 'Wavelength \es14.7\ m, derived: the resonance of ' // &
             trim(branch%ele(je_first)%name) // ' at \es13.6\ eV,', 'the energy of ' // &
             trim(beam_source()) // '. The energy of the lattice is \es13.6\ eV.', &
             r_array = [run%winit%lambda0, run%lambda0_gamma * m_electron, run%gamma0 * m_electron])

lam_min = run%winit%lambda0;  lam_max = run%winit%lambda0
do je = 1, branch%n_ele_track
  if (.not. is_fel(je)) cycle
  lam = fel_resonant_wavelength (run%und_of(je), run%lambda0_gamma)
  lam_min = min(lam_min, lam);  lam_max = max(lam_max, lam)
enddo
if (lam_max - lam_min > 1e-9_rp * lam_max) call out_io (s_info$, r_name, &
             'The resonances of the FEL elements at that energy are from \es14.7\ to \es14.7\ m.', &
             r_array = [lam_min, lam_max])

end subroutine print_wavelength

!------------------------------------------------------------------------------
! contains
!+
! Function first_fel_element () result (je_first)
!
! Routine to return the index of the first FEL element of the lattice, or zero.
!-

function first_fel_element () result (je_first)

integer je_first, je

!

je_first = 0
do je = 1, branch%n_ele_track
  if (.not. run%is_fel(je)) cycle
  je_first = je
  return
enddo

end function first_fel_element

!------------------------------------------------------------------------------
! contains
!+
! Subroutine derive_grid ()
!
! Routine to derive the transverse grid from the beam where the input file states none
! (docs/startup-noise.md, sn-recommendations). The rms beam size is that of
! described_beam_size. The half width is then nine
! beam sizes. The point count is the smallest power of two whose cell, over whichever half
! width is in force, is at most a seventh of one. The power of two gives the same count on
! every backend, so a derived input file runs on the device and on the CPU at one grid. A
! stated value is never overridden, and the other is derived against it.
!
! Note: The two rules divide to 126 cells for every beam, which is 127 points and a grid of
! 128. The quotient in double precision falls on either side of the whole number, so it is
! rounded up less a tolerance of 1e-9. Without the tolerance the recorded count before the
! rounding to a power of two would depend on the last bit of the beam size.
!
! Nothing is derived without a beam size. A run that starts from a dump takes the grid of
! its field file. In any other run the refusal that asks for the grid still asks.
!-

subroutine derive_grid ()

real(rp) sig, dx_want, half
integer n_pts, n_raw

!

if (run%winit%grid_n_pts > 0 .and. run%winit%grid_half_width > 0) return

sig = described_beam_size ()
if (sig <= 0) return

half = run%winit%grid_half_width
if (half <= 0) then
  half = fel_widths_per_sigma$ * sig
  run%winit%grid_half_width = half
  call fel_schema_mark (run, 'field.grid_half_width', fel_origin_derived$)
  call out_io (s_info$, r_name, 'Grid half width \es10.3\ m, derived: \f0.1\ rms beam sizes ' // &
               'of \es10.3\ m.', &
               r_array = [half, fel_widths_per_sigma$, sig])
endif

if (run%winit%grid_n_pts <= 0) then
  dx_want = sig / fel_cells_per_sigma$
  n_raw = ceiling(2 * half / dx_want - 1e-9_rp) + 1
  n_pts = 1
  do while (n_pts < n_raw)
    n_pts = 2 * n_pts
  enddo
  run%winit%grid_n_pts = n_pts
  call fel_schema_mark (run, 'field.grid_n_pts', fel_origin_derived$)
  call fel_record_int ('setup', 'grid_n_pts_unrounded', 'The grid points the derivation asked for, ' // &
        'before the count was rounded up to a power of two.', n_raw)
  call out_io (s_info$, r_name, 'Grid \i0\ points, derived: cells of \es10.3\ m, a beam size ' // &
               'over \f0.1\ , rounded up from \i0\ to a power of two.', &
               'The beam size \es10.3\ m is that of ' // trim(beam_source()) // '.', &
               i_array = [n_pts, n_raw], r_array = [2 * half / (n_pts - 1), fel_cells_per_sigma$, sig])
endif

end subroutine derive_grid

!------------------------------------------------------------------------------
! contains
!+
! Function described_beam_size () result (sig)
!
! Routine to return the rms transverse size of the beam that the input file describes, or
! of the bunch file that it names. It uses the emittances, and the matched Twiss the lattice
! states, averaged over the FEL elements by length, since that is the beta the mode sees.
! The emittances are those the input file states. For a bunch file they are those of the
! stretch where the bunch is densest (fel_bunch_peak), and the keys of the description do
! not act. Where the lattice states no Twiss, the size of a bunch file is that of its
! particles in that stretch. The size is the quadratic
! mean of the two planes, one size for a round description. It is zero where there is
! nothing to derive from, as for a run that loads its beam from a dump.
!
! Output:
!   sig -- real(rp): The rms size [m], or zero.
!-

function described_beam_size () result (sig)

real(rp) sig, eps_a, eps_b, beta_a, beta_b, wt
integer je

!

sig = 0
if (run%gamma0 <= 0 .or. run%bparam%beam_file /= '') return
if (run%beam_init%position_file /= '') then
  sig = run%file_peak%sigma
  eps_a = run%file_peak%a_norm_emit / run%gamma0
  eps_b = run%file_peak%b_norm_emit / run%gamma0
else
  eps_a = run%beam_init%a_norm_emit / run%gamma0
  eps_b = run%beam_init%b_norm_emit / run%gamma0
endif
if (eps_a <= 0 .or. eps_b <= 0) return

! A lattice whose Twiss was never propagated leaves these at zero. The beginning element
! is then the only source.

beta_a = 0;  beta_b = 0;  wt = 0
do je = 1, branch%n_ele_track
  if (.not. is_fel(je)) cycle
  if (branch%ele(je)%a%beta <= 0 .or. branch%ele(je)%b%beta <= 0) cycle
  beta_a = beta_a + branch%ele(je)%value(l$) * branch%ele(je)%a%beta
  beta_b = beta_b + branch%ele(je)%value(l$) * branch%ele(je)%b%beta
  wt = wt + branch%ele(je)%value(l$)
enddo
if (wt > 0) then
  beta_a = beta_a / wt;  beta_b = beta_b / wt
else
  beta_a = branch%ele(0)%a%beta;  beta_b = branch%ele(0)%b%beta
endif
if (beta_a <= 0 .or. beta_b <= 0) return

sig = sqrt(0.5_rp * (eps_a * beta_a + eps_b * beta_b))

end function described_beam_size

!------------------------------------------------------------------------------
! contains
!+
! Function described_pierce () result (rho)
!
! Routine to return the one-dimensional Pierce parameter of the beam that the input file
! describes, or of the bunch file that it names, at the first FEL element, in Genesis's form:
!   rho^3 = (I/I_A) fc^2 / (8 gamma^3 sigma^2 ku^2)
! fc is the undulator's own coupling, which already carries aw. The source filter's edge
! uses the same expression (fel_filter_angles). Here it is not computed from the built beam,
! because the slice spacing must be known before the beam is sliced at it.
!
! The peak current of a bunch file is that of the stretch where the bunch is densest
! (fel_bunch_peak), at the charge of the file or at a stated beam.bunch_charge. For a
! description it is a stated flat current, else the charge over the length of a flat bunch,
! else the Gaussian peak Q c / (sqrt(2 pi) sig_z). A flat bunch is chosen by
! beam.z_distribution as the load chooses it, so that a beam.sig_z beside it has no effect.
! A charge with no length has no current, and fel_init_beam refuses it.
!
! Output:
!   rho -- real(rp): The Pierce parameter, or zero where there is nothing to derive from.
!-

function described_pierce () result (rho)

type (fel_und_struct), pointer :: und
real(rp) rho, sig, cur, fc
integer je_first

!

rho = 0
sig = described_beam_size ()
if (sig <= 0) return

je_first = first_fel_element ()
if (je_first == 0) return
und => run%und_of(je_first)
if (und%ku <= 0) return
fc = fel_und_coupling (und, 1)
if (fc == 0) return

cur = described_current ()
if (cur <= 0) return

rho = ((cur / (4 * pi * m_electron / (mu_0_vac * c_light))) * fc**2 / &
       (8 * run%gamma0**3 * sig**2 * und%ku**2)) ** (1.0_rp / 3.0_rp)

end function described_pierce

!------------------------------------------------------------------------------
! contains
!+
! Function described_current () result (cur)
!
! Routine to return the peak current of the beam [A]: that of the densest stretch of a
! bunch file, the stated beam.current, or the peak of the described bunch. Zero where the
! input file gives none.
!-

function described_current () result (cur)

real(rp) cur, zlen

!

cur = 0
zlen = 0
if (upcase(run%beam_init%distribution_type(3)) == 'GRID') &
                    zlen = run%beam_init%grid(3)%x_max - run%beam_init%grid(3)%x_min

if (run%beam_init%position_file /= '') then
  cur = run%file_peak%current
else if (run%bparam%current > 0) then
  cur = run%bparam%current
else if (zlen > 0) then
  cur = run%beam_init%bunch_charge * c_light / zlen
else if (run%beam_init%sig_z > 0) then
  cur = run%beam_init%bunch_charge * c_light / (sqrt(twopi) * run%beam_init%sig_z)
endif

end function described_current

!------------------------------------------------------------------------------
! contains
!+
! Function described_length () result (sig_z)
!
! Routine to return the rms length [m] of the Gaussian bunch that has the charge and the
! peak current of the beam, Q c / (sqrt(2 pi) I). That is beam.sig_z for a described
! Gaussian bunch, and the length over sqrt(2 pi) for a flat one. fel_bunch_peak evaluates
! the same expression for a bunch file.
!
! Zero where beam.current is stated. Every slice of the window then has that current, so
! that no variation of it is to be resolved.
!-

function described_length () result (sig_z)

real(rp) sig_z, cur

!

sig_z = 0
if (run%beam_init%position_file /= '') then
  sig_z = run%file_peak%sig_z
else if (run%bparam%current <= 0) then
  cur = described_current ()
  if (cur > 0) sig_z = run%beam_init%bunch_charge * c_light / (sqrt(twopi) * cur)
endif

end function described_length

!------------------------------------------------------------------------------
! contains
!+
! Subroutine derive_slicing_and_step ()
!
! Routine to derive the slice spacing and the integration step from the gain where the
! input file states neither (manual sec-window and sec-element).
!
! The spacing is the whole number of wavelengths in a quarter of the cooperation length
! lambda/(4 pi rho). That is four slices per cooperation length, the resolution at which
! FLASH1's pulse energy converged. It is derived only for a time-dependent run, which a
! run from a bunch file is.
!
! The spacing is also at most a quarter of the rms length of the bunch (described_length).
! The current of a bunch shorter than a cooperation length varies within one. At a quarter
! of the cooperation length alone, a seeded bunch of a fifth of that length had twice the
! exit energy of a fine spacing (validation.md, val-short-bunch). The quotient takes the tolerance
! fel_step_tol$, since one that is a whole number to rounding would otherwise lose a
! wavelength to its last bit.
!
! In the steady state the spacing is not a resolution: the one slice is periodic and
! holds the charge of its current over its length, so that none is derived for it.
!
! The step is that of fel_derive_step. A run that starts from a dump has its beam later,
! and fel_init_beam derives its step.
!-

subroutine derive_slicing_and_step ()

real(rp) rho, l_coop, l_res, l_bunch
integer n_wl
logical td, from_file
character(40) what

!

from_file = (run%beam_init%position_file /= '')
rho = described_pierce ()
run%sigma_beam = described_beam_size ()

! The header states the Pierce parameter of the description, and for a beam that is read
! that of the beam as built, beside its peak current (programs/lucifer.f90).

if (.not. from_file) run%rho_1d = rho
td = (from_file .or. run%beam_init%sig_z > 0 .or. &
      run%beam_init%grid(3)%x_max > run%beam_init%grid(3)%x_min .or. &
      run%slicing%window_length > 0 .or. run%slicing%n_slice > 0)

! The spacing is derived for a time-dependent run whose beam gives a Pierce parameter. In
! the steady state the one slice is periodic, so the spacing is not a resolution. A run
! that starts from a dump has the slices of the dump. Both keep a spacing of one
! wavelength, and the spacing is never left unset.

if (run%slicing%n_wavelength == 0) then
  call fel_schema_mark (run, 'window.n_wavelength', fel_origin_derived$)
  if (td .and. rho > 0) then
    l_coop = run%winit%lambda0 / (4 * pi * rho)
    l_res = l_coop;  what = 'cooperation length'
    l_bunch = described_length ()
    if (l_bunch > 0 .and. l_bunch < l_coop) then
      l_res = l_bunch;  what = 'rms length of the bunch'
    endif
    n_wl = max(1, int(0.25_rp * l_res / run%winit%lambda0 + fel_step_tol$))
    run%slicing%n_wavelength = n_wl
    if (l_bunch > 0) then
      call out_io (s_info$, r_name, 'Slice spacing \i0\ wavelengths, derived: a quarter of the ' // &
                   trim(what) // '. The cooperation', &
                   'length is \es10.3\ m at rho = \es10.3\ , and the rms length \es10.3\ m, both of ' // &
                   trim(beam_source()) // '.', &
                   i_array = [n_wl], r_array = [l_coop, rho, l_bunch])
    else
      call out_io (s_info$, r_name, 'Slice spacing \i0\ wavelengths, derived: a quarter of the ' // &
                   'cooperation length \es10.3\ m at rho = \es10.3\ ', 'of ' // trim(beam_source()) // '.', &
                   i_array = [n_wl], r_array = [l_coop, rho])
    endif
  else if (td) then
    run%slicing%n_wavelength = 1
    call out_io (s_info$, r_name, 'Slice spacing 1 wavelength: no Pierce parameter to derive it from.')
  else
    run%slicing%n_wavelength = 1
    call out_io (s_info$, r_name, 'Slice spacing 1 wavelength: the steady state is one periodic ' // &
                 'slice, whose spacing is not a resolution.')
  endif
endif

if (run%bparam%beam_file == '') call fel_derive_step (run, rho, td, beam_source())

end subroutine derive_slicing_and_step

!------------------------------------------------------------------------------
! contains
!+
! Subroutine derive_seed_waist ()
!
! Routine to derive the waist of a seed from the beam and the gain where the input file
! states field.seed_power and no field.seed_waist_size (manual sec-seed).
!
! The seed is a Gaussian mode on the axis with a flat phase. Of the seeds of one power, the
! one that couples most of it to the gain has nearly the size of the guided mode. Where the
! beam is wide and cold, an expansion of its density to r^2 gives that seed:
!   w0^2 = sigma * sqrt(lambda / (pi ku rho))
! The waist is 2^(1/4) times that one. Steady states on five lines, over a factor of 120 in
! the gain length over the Rayleigh length of the beam, have their largest power there
! (validation.md, val-seed-waist). With lambda_u = twopi / ku,
!   w0^2 = (sigma / pi) * sqrt(lambda lambda_u / rho)
! The rms size sigma is that of described_beam_size, and rho that of described_pierce.
!
! Nothing is derived for a run with a field file, since no seed is generated. With no beam
! size or no Pierce parameter there is no guided mode, and the run is refused.
!-

subroutine derive_seed_waist ()

real(rp) sig, rho, w0
integer je_first

!

if (run%winit%seed_power <= 0 .or. run%winit%seed_waist_size > 0 .or. run%field_file(1) /= '') return

sig = described_beam_size ()
rho = described_pierce ()
je_first = first_fel_element ()
if (sig <= 0 .or. rho <= 0) then
  call out_io (s_error$, r_name, 'FIELD.SEED_POWER IS STATED WITHOUT FIELD.SEED_WAIST_SIZE, AND THE WAIST CANNOT BE', &
               'DERIVED: THE RMS BEAM SIZE IS \es10.3\ M AND THE PIERCE PARAMETER \es10.3\ , ZERO WHERE', &
               'THE INPUT GIVES NONE. POSSIBLE SOLUTION: STATE FIELD.SEED_WAIST_SIZE.', r_array = [sig, rho])
  err_flag = .true.;  return
endif

w0 = sqrt(sig * sqrt(2 * run%winit%lambda0 / (pi * run%und_of(je_first)%ku * rho)))
run%winit%seed_waist_size = w0
call fel_schema_mark (run, 'field.seed_waist_size', fel_origin_derived$)
call fel_record_real ('setup', 'seed_waist_size', 'm', 'The waist of the seed that setup derived.', w0)
call out_io (s_info$, r_name, 'Seed waist \es10.3\ m, derived: the waist that couples most power to the guided mode,', &
             '\f0.2\ rms beam sizes of \es10.3\ m at rho = \es10.3\ , both of ' // trim(beam_source()) // '.', &
             r_array = [w0, w0 / sig, sig, rho])

end subroutine derive_seed_waist

!------------------------------------------------------------------------------
! contains
!+
! Function beam_source () result (text)
!
! Routine to name the beam from which the setup derives a value, for its messages.
!-

function beam_source () result (text)

character(440) text

!

text = 'the described beam'
if (run%beam_init%position_file /= '') text = 'the bunch file ' // trim(run%beam_init%position_file)

end function beam_source

!------------------------------------------------------------------------------
! contains
!+
! Subroutine read_bunch_file ()
!
! Routine to read the bunch of beam.position_file, and to find the stretch where it is
! densest where a value is derived from it: the wavelength, the slice spacing, the grid, or
! the step of an FEL element for which the lattice states none. The bunch is kept for the
! loader.
!
! A derived wavelength is the resonance at the mean energy of that stretch. The resonance at
! the energy of the lattice, which derive_wavelength has set, is the least length of the
! stretch until then. The stretch is then found again at the wavelength of the run, so that
! what follows from it is what follows in a run that states that wavelength.
!
! The read draws random numbers for the jitter of the bunch center, which is zero. The
! loader once read the file after it had set the seed, and drew its own numbers after
! those. So the seed is set here for the read, the state after it is kept for the loader,
! and the state before it is restored.
!-

subroutine read_bunch_file ()

type (random_state_struct) state_before
type (bunch_struct), pointer :: bp
real(rp), allocatable :: s(:), w(:), cw(:), u(:,:)
integer(8) t_0, t_1, t_rate
integer je
logical needed

!

if (run%beam_init%position_file == '' .or. run%bparam%beam_file /= '') return

call system_clock (t_0, t_rate)
call ran_default_state (get_state = state_before)
call ran_seed_put (run%global%ran_seed)
allocate (run%file_beam)
call fel_read_bunch (run, run%file_beam, err_flag)
call ran_default_state (get_state = run%file_ran_state)
call ran_default_state (set_state = state_before)
if (err_flag) return

! The stretch. The loaders refuse a file with no live particle or no charge.

needed = (run%slicing%n_wavelength == 0 .or. run%winit%grid_n_pts <= 0 .or. run%winit%grid_half_width <= 0)
do je = 1, branch%n_ele_track
  if (is_fel(je)) needed = (needed .or. fel_step_is_unset(branch%ele(je)))
enddo
bp => run%file_beam%bunch(1)
if ((needed .or. run%lambda0_from == 'lattice') .and. count(bp%particle%state == alive$) > 1) then
  call fel_sort_bunch (bp, sqrt(run%gamma0**2 - 1), s, w, cw, u)
  call fel_bunch_peak (run, s, w, cw, u, run%winit%lambda0, run%file_peak)
  if (run%lambda0_from == 'lattice' .and. run%file_peak%gamma > 0) then
    run%lambda0_gamma = run%file_peak%gamma
    run%winit%lambda0 = fel_resonant_wavelength (run%und_of(first_fel_element()), run%lambda0_gamma)
    run%lambda0_from = 'file'
    call fel_bunch_peak (run, s, w, cw, u, run%winit%lambda0, run%file_peak)
  endif
endif
call system_clock (t_1)
run%file_read_time = real(t_1 - t_0, rp) / t_rate

if (run%file_peak%found) call out_io (s_info$, r_name, &
      'The bunch file is densest over \es10.3\ m, with \i0\ particles: \es10.3\ A, normalized', &
      'emittances \es10.3\ and \es10.3\ m rad.', i_array = [run%file_peak%n_particle], &
      r_array = [run%file_peak%length, run%file_peak%current, run%file_peak%a_norm_emit, run%file_peak%b_norm_emit])

end subroutine read_bunch_file

!------------------------------------------------------------------------------
! contains
!+
! Subroutine settle_chamber_wake ()
!
! Routine to decide whether the chamber wake acts, and to refuse one whose chamber the input
! file does not describe (manual sec-wakes).
!
! wake.on is on by default. It is turned off where no contribution acts, which are the
! uniform loss, the resistive wall, the gap and the roughness. A contribution that is stated
! as zero does not act, and a run with every one at zero is the run without a wake. A stated
! wake.on = false is kept with any other key.
!
! A wake.on = true, or a key that describes the chamber, with no contribution stated is a
! wake that the input file asks for and does not give. It is refused. So is a wall, a gap or a
! roughness with no radius, and a gap or a roughness with no period. Nothing else in the
! input gives these lengths.
!-

subroutine settle_chamber_wake ()

type (fel_chamber_wake_init_struct), pointer :: cw
character(16), parameter :: contributions(5) = [character(16) :: 'loss', 'conductivity', &
                                                                  'material', 'gap', 'hrough']
character(16), parameter :: others(7) = [character(16) :: 'on', 'radius', 'relaxation', &
                                                   'roundpipe', 'lgap', 'lrough', 'write_kernels']
character(16) asked, what
logical wall, none_stated
integer i

!

cw => run%chamber_wake
if (.not. cw%on) return

wall = (cw%conductivity > 0 .or. cw%material /= '')

if (.not. (cw%loss /= 0 .or. wall .or. cw%gap > 0 .or. cw%hrough > 0)) then
  none_stated = .true.
  do i = 1, size(contributions)
    if (fel_schema_is_set (run, 'wake.' // trim(contributions(i)))) none_stated = .false.
  enddo

  asked = ''
  do i = size(others), 1, -1
    if (fel_schema_is_set (run, 'wake.' // trim(others(i)))) asked = others(i)
  enddo

  if (asked /= '' .and. none_stated) then
    call out_io (s_error$, r_name, 'WAKE.' // trim(upcase(asked)) // ' IS STATED WITHOUT A CONTRIBUTION TO THE ' // &
                 'CHAMBER WAKE.', &
                 'POSSIBLE SOLUTION: STATE WAKE.MATERIAL OR WAKE.CONDUCTIVITY FOR THE RESISTIVE WALL, WAKE.GAP', &
                 'FOR THE GEOMETRIC WAKE, WAKE.HROUGH FOR THE ROUGHNESS OR WAKE.LOSS FOR A UNIFORM RATE, OR', &
                 'REMOVE THE TABLE [wake].')
    err_flag = .true.;  return
  endif

  cw%on = .false.
  if (.not. none_stated) call fel_schema_mark (run, 'wake.on', fel_origin_derived$)
  return
endif

! The lengths that describe the chamber. Each missing one has its own message.

if (cw%radius == 0) then
  what = ''
  if (cw%hrough > 0) what = 'A ROUGHNESS'
  if (cw%gap > 0)    what = 'A GAP'
  if (wall)          what = 'A RESISTIVE WALL'
  if (what /= '') then
    call out_io (s_error$, r_name, 'THE CHAMBER WAKE HAS ' // trim(what) // ' AND NO WAKE.RADIUS.', &
                 'POSSIBLE SOLUTION: STATE WAKE.RADIUS, THE RADIUS OF A ROUND CHAMBER OR THE HALF GAP OF A FLAT ONE.')
    err_flag = .true.
  endif
endif

if (cw%gap > 0 .and. cw%lgap == 0) then
  call out_io (s_error$, r_name, 'WAKE.GAP IS STATED WITHOUT WAKE.LGAP.', &
               'POSSIBLE SOLUTION: STATE WAKE.LGAP, THE DISTANCE FROM ONE GAP OF THE CHAMBER TO THE NEXT.')
  err_flag = .true.
endif

if (cw%hrough > 0 .and. cw%lrough == 0) then
  call out_io (s_error$, r_name, 'WAKE.HROUGH IS STATED WITHOUT WAKE.LROUGH.', &
               'POSSIBLE SOLUTION: STATE WAKE.LROUGH, THE PERIOD OF THE ROUGHNESS ALONG THE CHAMBER.')
  err_flag = .true.
endif

if (err_flag) return

if (.not. fel_schema_is_set (run, 'wake.on')) then
  call fel_schema_mark (run, 'wake.on', fel_origin_derived$)
  call out_io (s_info$, r_name, 'Chamber wake on, derived: the input states a contribution to it.')
endif

end subroutine settle_chamber_wake

end subroutine fel_setup_lattice

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_resonant_wavelength (und, gamma) result (wavelength)
!
! Routine to return the resonant wavelength of an undulator on its axis,
!   lambda_u (1 + aw^2) / (2 gamma^2)
! with the rms parameter aw, for a helical and a planar undulator alike.
!
! Input:
!   und        -- fel_und_struct: The FEL element, with %ku and %aw.
!   gamma      -- real(rp): Lorentz factor of the electrons.
!
! Output:
!   wavelength -- real(rp): Wavelength [m].
!-

function fel_resonant_wavelength (und, gamma) result (wavelength)

type (fel_und_struct) und
real(rp) gamma, wavelength

!

wavelength = twopi / und%ku * (1 + und%aw**2) / (2 * gamma**2)

end function fel_resonant_wavelength

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_noise_default_text (run) result (text)
!
! Routine to return the sentence that a refusal adds where the shot noise that it is about
! was not asked for. beam.shot_noise is on by default, so such a refusal can meet an input
! file that does not state the key.
!
! Input:
!   run  -- fel_run_struct: The run state after reading.
!
! Output:
!   text -- character(80): The sentence with a leading blank. Blank if the key was stated or
!             no noise is imposed.
!-

function fel_noise_default_text (run) result (text)

type (fel_run_struct) run
character(80) text

!

text = ''
if (run%bparam%load_mode == 'electrons' .or. .not. run%bparam%shot_noise) return
if (.not. fel_schema_is_set(run, 'beam.shot_noise')) &
      text = ' beam.shot_noise IS NOT STATED, AND IT IS ON BY DEFAULT.'

end function fel_noise_default_text

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_step_is_unset (ele) result (is_unset)
!
! Routine to return whether the lattice states no integration step for an undulator.
!
! Bmad's bookkeeper gives any wiggler with a period a step of l_period/20 when the lattice
! states neither ds_step nor num_steps, and fills num_steps from it. That step is the only
! mark it leaves, so that a lattice that states l_period/20 is taken as one that states none.
!
! Input:
!   ele      -- ele_struct: An FEL element.
!
! Output:
!   is_unset -- logical: True if the step is l_period/20.
!-

function fel_step_is_unset (ele) result (is_unset)

type (ele_struct) ele
logical is_unset

!

is_unset = (ele%value(l_period$) > 0 .and. ele%value(ds_step$) == ele%value(l_period$) / 20)

end function fel_step_is_unset

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_derive_step (run, rho, td, source)
!
! Routine to derive the integration step of every FEL element for which the lattice states
! none (manual sec-element).
!
! The step is at most a twentieth of the one-dimensional gain length
! lambda_u/(4 pi sqrt(3) rho), rounded down to whole periods and at least one. The element
! takes the fewest equal steps that are no longer than that. Its own step is therefore a
! whole number of periods only where the longest step divides the element. It replaces the
! step of Bmad's bookkeeper (fel_step_is_unset), which resolves the wiggle the averaged
! model has already averaged over. Any other stated step is kept.
!
! In a time-dependent run the derived step is also at most the step whose slippage
! is run.step_slip_max slices, in whole periods and at least one. A field slice is coupled
! to one beam slice for a step and then moved by the step's slippage. A step that slips it
! r slices lets it meet one beam slice in r, and a start from noise is r times too strong
! (check_step_slip of fel_setup). The gain alone knows nothing of a spacing that the input file
! states: one wavelength per slice on a line whose gain length is 1.3 m gave a step of four
! periods. run%step_from says what set the step of the first FEL element.
!
! With no Pierce parameter the step of Bmad's bookkeeper remains, with a warning.
!
! Note: A derived step exceeds a bound in one case, where one period exceeds it. A single
! period is the least step, and check_step_slip then refuses the run if the beam has noise.
!
! Each count is taken with the tolerance fel_step_tol$, since a quotient that is a whole
! number in exact arithmetic can fall on either side of it.
!
! Input:
!   run    -- fel_run_struct: The run after its FEL elements are set up (%is_fel, %und_of), with
!               the slice spacing settled (%slicing%n_wavelength).
!   rho    -- real(rp): The Pierce parameter of the beam, zero where there is none.
!   td     -- logical: Is the run time-dependent?
!   source -- character(*): The beam that rho is of, for the messages.
!
! Output:
!   run    -- fel_run_struct: The steps set (%lat), and %step_from.
!-

subroutine fel_derive_step (run, rho, td, source)

type (fel_run_struct), target :: run
type (branch_struct), pointer :: branch
type (ele_struct), pointer :: ele
real(rp) rho, l_1d, step, step_longest, l_per, slip_per
integer je, je_first, n_step, n_done, n_per, n_per_slip, n_bounded, n_unset
logical td
character(*) source
character(8) from
character(*), parameter :: r_name = 'fel_derive_step'

!

branch => run%lat%branch(0)
l_1d = 0;  step_longest = 0
n_done = 0;  n_bounded = 0;  n_unset = 0;  je_first = 0
do je = 1, branch%n_ele_track
  if (.not. run%is_fel(je)) cycle
  if (je_first == 0) je_first = je
  ele => branch%ele(je)
  if (.not. fel_step_is_unset(ele)) cycle
  if (rho <= 0) then
    n_unset = n_unset + 1
    if (je == je_first) run%step_from = 'bmad'
    cycle
  endif

  l_per = ele%value(l_period$)
  l_1d = twopi / (run%und_of(je)%ku * 4 * pi * sqrt(3.0_rp) * rho)
  n_per = max(1, int(l_1d / 20 / l_per))
  from = 'gain'

  ! The periods whose slippage is step_slip_max slices. slip_per is the slippage of one
  ! period in wavelengths, which is 1 at resonance.

  if (td .and. run%global%step_slip_max > 0 .and. run%gamma0 > 0) then
    slip_per = l_per * (1 + run%und_of(je)%aw**2) / (2 * run%gamma0**2 * run%winit%lambda0)
    n_per_slip = max(1, floor(run%global%step_slip_max * run%slicing%n_wavelength / slip_per + fel_step_tol$))
    if (n_per_slip < n_per) then
      n_per = n_per_slip
      n_bounded = n_bounded + 1
      from = 'slice'
    endif
  endif
  if (je == je_first) run%step_from = from

  step = n_per * l_per
  n_step = max(1, ceiling(ele%value(l$) / step - fel_step_tol$))
  ele%value(num_steps$) = n_step
  ele%value(ds_step$) = ele%value(l$) / n_step
  step_longest = max(step_longest, ele%value(ds_step$))
  n_done = n_done + 1
enddo

if (n_unset > 0) then
  call out_io (s_warn$, r_name, 'The lattice states no ds_step for \i0\ FEL element(s), and ' // trim(source) // &
               ' gives no Pierce', 'parameter to derive one from. The step is Bmad''s, a twentieth of a period.', &
               i_array = [n_unset])
elseif (n_done > 0 .and. n_bounded == 0) then
  call out_io (s_info$, r_name, 'Integration step \es10.3\ m on \i0\ element(s), derived: a ' // &
               'twentieth of the gain length \es10.3\ m, in whole periods, fitted to the element.', &
               'The gain length is that of ' // trim(source) // '.', &
               i_array = [n_done], r_array = [step_longest, l_1d])
elseif (n_done > 0) then
  call out_io (s_info$, r_name, 'Integration step \es10.3\ m on \i0\ element(s), derived. On \i0\ of ' // &
               'them the slippage of \f0.2\ slice(s) is the bound, in whole periods, and on the rest', &
               'a twentieth of the gain length \es10.3\ m. The step is fitted to the element.', &
               'The gain length is that of ' // trim(source) // '.', &
               i_array = [n_done, n_bounded], r_array = [step_longest, run%global%step_slip_max, l_1d])
endif

end subroutine fel_derive_step

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_bunch_from_beam_init (run, beam_b, err_flag)
!
! Routine to give the one bunch every slicing path starts from: the bunch of
! beam.position_file, which fel_setup_lattice has read, or one that Bmad's
! init_beam_distribution generates from the beam_init description. The two sources meet
! here, so the loaders never ask which one they have.
!
! Input:
!   run      -- fel_run_struct: The run after fel_setup_lattice.
!
! Output:
!   run      -- fel_run_struct: %file_beam deallocated, since beam_b has its bunch.
!   beam_b   -- beam_struct: The bunch, %bunch(1).
!   err_flag -- logical: Set True if there is an error. False otherwise.
!-

subroutine fel_bunch_from_beam_init (run, beam_b, err_flag)

type (fel_run_struct), target :: run
type (beam_struct), target :: beam_b
logical err_flag

!

err_flag = .false.
if (allocated(run%file_beam)) then
  call move_alloc (run%file_beam%bunch, beam_b%bunch)
  deallocate (run%file_beam)
  call ran_default_state (set_state = run%file_ran_state)
  return
endif
call fel_read_bunch (run, beam_b, err_flag)

end subroutine fel_bunch_from_beam_init

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_read_bunch (run, beam_b, err_flag)
!
! Routine to read the bunch of beam.position_file, in openPMD or in Bmad's own ASCII, or to
! generate one from the beam_init description where the key is blank. Bmad's
! init_beam_distribution does both.
!
! Input:
!   run      -- fel_run_struct: The run after the lattice is parsed (%lat, %beam_init).
!
! Output:
!   beam_b   -- beam_struct: The bunch, %bunch(1).
!   err_flag -- logical: Set True if there is an error. False otherwise.
!-

subroutine fel_read_bunch (run, beam_b, err_flag)

type (fel_run_struct), target :: run
type (beam_struct), target :: beam_b
type (beam_init_struct), pointer :: beam_init
logical err_flag
integer n_save
character(*), parameter :: r_name = 'fel_read_bunch'

!

err_flag = .false.
beam_init => run%beam_init
if (beam_init%position_file == '' .and. beam_init%n_particle < 1) then
  call out_io (s_error$, r_name, 'BEAM.N_PARTICLE MUST BE POSITIVE.')
  err_flag = .true.;  return
endif

! Check where a bunch file was written before it is read, ahead of every slicing path.
! A frame of one slice reaches this path. The patch-count refusal below catches a
! windowed dump, and a steady-state frame has the single patch that refusal lets by.

if (beam_init%position_file /= '') then
  call fel_assert_not_interior_frame (beam_init%position_file, 'BEAM.POSITION_FILE', err_flag)
  if (err_flag) return
endif

! Bmad's file read keeps only the first beam.n_particle particles when it is set.
! Here the count means the macroparticles per slice. So the read sees zero and takes the
! whole file.

n_save = beam_init%n_particle
if (beam_init%position_file /= '') beam_init%n_particle = 0
beam_init%n_bunch = 1
call init_beam_distribution (run%lat%branch(0)%ele(0), run%lat%param, beam_init, beam_b, err_flag)
beam_init%n_particle = n_save
if (err_flag) return

! A file Bmad reads as several bunches is this tracker's own beam dump. It has one
! particle patch per slice, each slice's time counted from its own start. Read as a
! bunch, its slices would collapse onto one another. The dump path is beam.file.

if (size(beam_b%bunch) > 1) then
  call out_io (s_error$, r_name, 'THE FILE HOLDS \i0\ PARTICLE PATCHES, WHICH IS A BEAM DUMP IN SLICES', &
                                 'AND NOT A BUNCH. LOAD IT WITH beam.file, NOT beam.position_file.', &
                                 'FILE: ' // trim(beam_init%position_file), i_array = [size(beam_b%bunch)])
  err_flag = .true.;  return
endif

if (beam_init%position_file /= '') then
  call out_io (s_info$, r_name, 'Read \i0\ particles from: ' // trim(beam_init%position_file), &
               i_array = [size(beam_b%bunch(1)%particle)])
else
  call out_io (s_info$, r_name, 'Generated \i0\ particles from beam_init.', &
               i_array = [size(beam_b%bunch(1)%particle)])
endif

end subroutine fel_read_bunch

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_sort_bunch (bunch, p0_mc, s, w, cw, u)
!
! Routine to give the live particles of a bunch in the order of their position in the window,
! s = z/beta = -c (t - t_ref), with the five other coordinates as a slice stores them. The
! position increases toward the head, so the first particle is the latest to arrive.
!
! Input:
!   bunch   -- bunch_struct: The bunch.
!   p0_mc   -- real(rp): The reference momentum over m c.
!
! Output:
!   s(:)    -- real(rp), allocatable: Positions [m], ascending from the tail.
!   w(:)    -- real(rp), allocatable: Charges [C].
!   cw(0:)  -- real(rp), allocatable: Cumulative charge [C]. cw(0) is zero.
!   u(5,:)  -- real(rp), allocatable: x, px, y, py and pz, the momenta over p0_mc.
!-

subroutine fel_sort_bunch (bunch, p0_mc, s, w, cw, u)

type (bunch_struct), target :: bunch
type (coord_struct), pointer :: cp
real(rp), allocatable :: s(:), w(:), cw(:), u(:,:), s_in(:)
real(rp) p0_mc, p_mc
integer, allocatable :: indx(:), ix_live(:)
integer m, i, ip

!

m = count(bunch%particle%state == alive$)
allocate (s_in(m), indx(m), ix_live(m), s(m), w(m), cw(0:m), u(5,m))
i = 0
do ip = 1, size(bunch%particle)
  cp => bunch%particle(ip)
  if (cp%state /= alive$) cycle
  i = i + 1
  ix_live(i) = ip
  p_mc = (1 + cp%vec(6)) * cp%p0c / m_electron
  s_in(i) = cp%vec(5) * sqrt(p_mc**2 + 1) / p_mc
enddo
call indexer (s_in, indx)
cw(0) = 0
do i = 1, m
  cp => bunch%particle(ix_live(indx(i)))
  p_mc = (1 + cp%vec(6)) * cp%p0c / m_electron
  s(i) = s_in(indx(i))
  w(i) = cp%charge
  cw(i) = cw(i-1) + w(i)
  u(1,i) = cp%vec(1);  u(2,i) = cp%vec(2) * cp%p0c / (m_electron * p0_mc)
  u(3,i) = cp%vec(3);  u(4,i) = cp%vec(4) * cp%p0c / (m_electron * p0_mc)
  u(5,i) = (p_mc - p0_mc) / p0_mc
enddo

end subroutine fel_sort_bunch

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_bunch_peak (run, s, w, cw, u, length_min, peak)
!
! Routine to find the stretch of a bunch file in which the bunch is densest, and its
! current, mean energy, size and emittances.
!
! The length of the stretch is the shortest that holds fel_electrons_candidates$ particles,
! and at least length_min. It is found as the shortest distance from a particle to the one
! that number after it. The stretch is the one of that length with the most charge. Its
! current and size give the one-dimensional Pierce parameter in the form of
! fel_pierce_of_beam, and from it the cooperation length. Where that is the shorter, the
! current of the stretch is a mean below the peak of the bunch. The stretch is then
! shortened to the cooperation length and evaluated again, in three passes at most.
!
! Input:
!   run        -- fel_run_struct: The run after its FEL elements are set up.
!   s(:), w(:), cw(0:), u(5,:) -- real(rp): The particles in order (fel_sort_bunch).
!   length_min -- real(rp): The least length of the stretch [m].
!
! Output:
!   peak       -- fel_bunch_peak_struct: The stretch.
!-

subroutine fel_bunch_peak (run, s, w, cw, u, length_min, peak)

type (fel_run_struct), target :: run
type (fel_bunch_peak_struct) peak
type (fel_und_struct), pointer :: und
real(rp) s(:), w(:), cw(0:), u(:,:), length_min
real(rp) len_s, cur, fc, wsum, xm, ym, p0_mc
integer m, i, je, je_first, pass, lo, hi

!

peak = fel_bunch_peak_struct()
m = size(s)
p0_mc = sqrt(run%gamma0**2 - 1)

peak%length_n = s(m) - s(1)
do i = 1, m - fel_electrons_candidates$
  peak%length_n = min(peak%length_n, s(i + fel_electrons_candidates$) - s(i))
enddo
peak%length_n = max(peak%length_n, length_min)

je_first = 0
do je = 1, run%lat%branch(0)%n_ele_track
  if (run%is_fel(je)) then
    je_first = je
    exit
  endif
enddo

len_s = peak%length_n
do pass = 1, 3
  lo = 1;  hi = 1;  cur = 0;  peak%ix_center = 1
  do i = 1, m
    do while (s(lo) < s(i) - 0.5_rp * len_s)
      lo = lo + 1
    enddo
    do while (hi < m)
      if (s(hi+1) > s(i) + 0.5_rp * len_s) exit
      hi = hi + 1
    enddo
    if (cw(hi) - cw(lo-1) > cur) then
      cur = cw(hi) - cw(lo-1);  peak%ix_center = i
    endif
  enddo
  call fel_window_bounds (s, s(peak%ix_center), len_s, lo, hi)
  wsum = cw(hi) - cw(lo-1)
  if (wsum <= 0) return
  peak%length = len_s
  peak%n_particle = hi - lo + 1
  peak%current = wsum * c_light / len_s
  peak%sig_z = cw(m) * c_light / (sqrt(twopi) * peak%current)
  peak%gamma = sum(w(lo:hi) * sqrt((p0_mc * (1 + u(5,lo:hi)))**2 + 1)) / wsum
  xm = sum(w(lo:hi) * u(1,lo:hi)) / wsum
  ym = sum(w(lo:hi) * u(3,lo:hi)) / wsum
  peak%sigma = sqrt(0.5_rp * (sum(w(lo:hi) * (u(1,lo:hi) - xm)**2) + &
                              sum(w(lo:hi) * (u(3,lo:hi) - ym)**2)) / wsum)
  peak%a_norm_emit = plane_emit (1)
  peak%b_norm_emit = plane_emit (3)
  peak%found = (peak%sigma > 0)

  if (je_first == 0 .or. peak%sigma <= 0) exit
  und => run%und_of(je_first)
  fc = fel_und_coupling (und, 1)
  if (und%ku <= 0 .or. fc == 0) exit
  peak%rho = ((peak%current / (4 * pi * m_electron / (mu_0_vac * c_light))) * fc**2 / &
              (8 * run%gamma0**3 * peak%sigma**2 * und%ku**2)) ** (1.0_rp / 3.0_rp)
  peak%l_coop = run%winit%lambda0 / (4 * pi * peak%rho)
  if (max(peak%l_coop, length_min) >= len_s) exit
  len_s = max(peak%l_coop, length_min)
enddo

!------------------------------------------------------------------------------
contains

! The normalized emittance of the coordinate k and its momentum over the stretch.

function plane_emit (k) result (emit)

real(rp) emit, q_m, p_m, qq, pp, qp
integer k

q_m = sum(w(lo:hi) * u(k,lo:hi)) / wsum
p_m = sum(w(lo:hi) * u(k+1,lo:hi)) / wsum
qq = sum(w(lo:hi) * (u(k,lo:hi) - q_m)**2) / wsum
pp = sum(w(lo:hi) * (u(k+1,lo:hi) - p_m)**2) / wsum
qp = sum(w(lo:hi) * (u(k,lo:hi) - q_m) * (u(k+1,lo:hi) - p_m)) / wsum
emit = sqrt(max(qq * pp - qp**2, 0.0_rp)) * sqrt(run%gamma0**2 - 1)

end function plane_emit

end subroutine fel_bunch_peak

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_window_bounds (s, s_c, win, lo, hi)
!
! Routine to find the particles strictly inside the window of length win about s_c. They
! are lo to hi, and hi = lo - 1 where there is none.
!
! Input:
!   s(:) -- real(rp): Positions in the window [m], ascending.
!   s_c  -- real(rp): Center of the window [m].
!   win  -- real(rp): Its length [m].
!
! Output:
!   lo   -- integer: The first particle inside.
!   hi   -- integer: The last particle inside.
!-

subroutine fel_window_bounds (s, s_c, win, lo, hi)

real(rp) s(:), s_c, win
integer lo, hi, a, b, mid

! lo is the first particle after s_c - win/2, by bisection.

a = 1;  b = size(s) + 1
do while (a < b)
  mid = (a + b) / 2
  if (s(mid) > s_c - 0.5_rp * win) then
    b = mid
  else
    a = mid + 1
  endif
enddo
lo = a

! hi is the last particle before s_c + win/2.

a = lo - 1;  b = size(s)
do while (a < b)
  mid = (a + b + 1) / 2
  if (s(mid) < s_c + 0.5_rp * win) then
    a = mid
  else
    b = mid - 1
  endif
enddo
hi = a

end subroutine fel_window_bounds

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_sampling_window (s, cw, spacing, win, n_particle)
!
! Routine to return the sampling window of the resampler where the input file states none: the
! shortest length that holds fel_sampling_charge$ of the charge, which is that length where
! the bunch is densest, at most fel_sampling_length$ of the length of the bunch, and at least
! one slice.
!
! Genesis4 takes the second length alone. A long tail of little charge lengthens it without
! lengthening the dense part, and the chirp of the dense part over such a window is loaded as
! energy spread. The first length does not depend on a tail. A window shorter than a slice
! leaves the particles between the windows of two slices out of the load.
!
! Input:
!   s(:)       -- real(rp): Positions in the window [m], ascending.
!   cw(0:)     -- real(rp): Cumulative charge [C]. cw(0) is zero.
!   spacing    -- real(rp): Slice spacing [m].
!
! Output:
!   win        -- real(rp): The length of the window [m].
!   n_particle -- integer: The particles in a window of that length where it holds the most.
!-

subroutine fel_sampling_window (s, cw, spacing, win, n_particle)

real(rp) s(:), cw(0:), spacing, win, q_min
integer n_particle, m, lo, hi

! The shortest stretch from a particle to a later one that holds the charge.

m = size(s)
win = fel_sampling_length$ * (s(m) - s(1))
q_min = fel_sampling_charge$ * cw(m)
lo = 1
do hi = 1, m
  do while (cw(hi) - cw(lo) >= q_min)
    lo = lo + 1
  enddo
  if (cw(hi) - cw(lo-1) >= q_min) win = min(win, s(hi) - s(lo))
enddo
win = max(win, spacing)

!

n_particle = 0
lo = 1
do hi = 1, m
  do while (s(hi) - s(lo) >= win)
    lo = lo + 1
  enddo
  n_particle = max(n_particle, hi - lo + 1)
enddo

end subroutine fel_sampling_window

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_pierce_of_beam (run) result (rho)
!
! Routine to return the one-dimensional Pierce parameter of the beam as built, at the
! first FEL element, in Genesis's form rho^3 = (I/I_A) fc^2 / (8 gamma^3 sigma^2 ku^2):
! the current of the slice with the most charge, its rms size sqrt((<x^2> + <y^2>)/2)
! about the slice's centroid, and the first undulator's coupling. Where the description's
! form (described_pierce in fel_setup_lattice) serves the slicing before the beam exists,
! this serves what is settled after it, the field's sampling (fel_init_wavefront), for a
! loaded beam as for a described one.
!
! Input:
!   run -- fel_run_struct: The run, after fel_init_beam.
!
! Output:
!   rho -- real(rp): The Pierce parameter, or zero where there is nothing to derive from.
!-

function fel_pierce_of_beam (run) result (rho)

type (fel_run_struct), target :: run
type (fel_beam_struct), pointer :: fbeam
type (fel_slice_struct), pointer :: sl
type (fel_und_struct), pointer :: und
real(rp) rho, cur, q, qmax, sig, fc, xm, ym, wsum, p_mc, gamma
integer is, is_peak, je, je_first, ip

!

rho = 0
fbeam => run%fbeam
if (.not. allocated(fbeam%slice)) return
if (fbeam%slice_spacing <= 0) return

je_first = 0
do je = 1, run%lat%branch(0)%n_ele_track
  if (run%is_fel(je)) then
    je_first = je
    exit
  endif
enddo
if (je_first == 0) return
und => run%und_of(je_first)
if (und%ku <= 0) return
fc = fel_und_coupling (und, 1)
if (fc == 0) return

qmax = 0;  is_peak = 0
do is = 1, size(fbeam%slice)
  sl => fbeam%slice(is)
  if (sl%n == 0) cycle
  q = sum(sl%weight(1:sl%n))
  if (q > qmax) then
    qmax = q;  is_peak = is
  endif
enddo
if (is_peak == 0) return
cur = qmax * c_light / fbeam%slice_spacing

sl => fbeam%slice(is_peak)
wsum = sum(sl%weight(1:sl%n))
xm = sum(sl%weight(1:sl%n) * sl%x(1:sl%n)) / wsum
ym = sum(sl%weight(1:sl%n) * sl%y(1:sl%n)) / wsum
sig = sqrt(0.5_rp * (sum(sl%weight(1:sl%n) * (sl%x(1:sl%n) - xm)**2) + &
                     sum(sl%weight(1:sl%n) * (sl%y(1:sl%n) - ym)**2)) / wsum)
if (sig <= 0) return

p_mc = fel_p0_mc(fbeam)
gamma = sqrt(p_mc**2 + 1)
rho = ((cur / (4 * pi * m_electron / (mu_0_vac * c_light))) * fc**2 / &
       (8 * gamma**3 * sig**2 * und%ku**2)) ** (1.0_rp / 3.0_rp)

end function fel_pierce_of_beam

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_setup_slippage (run, gamma0_ref, lambda, ele_slip, light_corr, slip_und, slip_int, slip_chic,
!                                err_flag, und_slip)
!
! Routine to sum the slippage the walk applies over the line, in fundamental
! wavelengths. Two callers take this one sum: fel_setup_schedule, which gives the walk
! its rotations at each element's last step, and fel_init_beam, which gives a derived
! window this much headroom ahead of the bunch. So the window holds what the schedule
! slips, and the two cannot disagree.
!
! Three terms (manual sec-slippage, sec-window, sec-phasing):
!   Undulator steps. Each FEL element slips l (1 + aw^2) / (2 gamma0_ref^2 lambda), which
!     the walk applies step by step as dz (1 + aw^2) / (2 gamma0_ref^2 lambda). At
!     resonance that is one wavelength per period. Returned as slip_und, per element
!     in und_slip, and not in ele_slip.
!   Interludes. Drift autophasing: interludes accumulate Lz, and the last interlude
!     before each undulator gets floor(Lz/(2*gamma0^2*lambda)) + 1 wavelengths
!     (Lattice.cpp:171-174, guarded there by Lz > 0). The end-of-lattice fixup
!     (Lattice.cpp:191-193) is unguarded in Genesis. The last element always gets
!     floor(Lz/(2*gamma0^2*lambda)) + 1, which is +1 even with no trailing interlude at
!     all ("autophasing is applied in case for [a] second, succeeding run"). Transcribed
!     as is. Omitting that +1 leaves the field record one rotation short at the very
!     end. Their sum is slip_int.
!   Chicanes. A break whose elements bend the reference gets floor(delay/lambda) of its
!     arc over its chord (setup_break_geometry), and its light-path correction. Their
!     sum is slip_chic.
! ele_slip holds the interlude and chicane rotations at the element whose last step
! applies them. The line's total is slip_und + sum(ele_slip).
!
! Input:
!   run           -- fel_run_struct: Run state after fel_setup_lattice (%lat, %is_fel, %und_of).
!   gamma0_ref    -- real(rp): The walk's reference gamma, fel_gamma0 of the beam.
!   lambda        -- real(rp): The fundamental wavelength [m].
!
! Output:
!   ele_slip(:)   -- real(rp): Rotations at each element's last step [wavelengths], sized
!                      to the branch's tracked elements.
!   light_corr(:) -- real(rp): Chord-vs-arc correction on a break's last element [m].
!   slip_und      -- real(rp): The undulator steps' slippage [wavelengths].
!   slip_int      -- integer: The interludes' rotations, the end of the lattice included.
!   slip_chic     -- integer: The chicanes' rotations.
!   err_flag      -- logical: Set True on a refusal: a geometry element inside a
!                      genesis-model interlude, or a break that is not a closed bump.
!   und_slip(:)   -- real(rp), optional: Each FEL element's undulator steps' slippage
!                      [wavelengths], zero elsewhere, sized as ele_slip. Its sum is slip_und.
!-

subroutine fel_setup_slippage (run, gamma0_ref, lambda, ele_slip, light_corr, slip_und, slip_int, &
                               slip_chic, err_flag, und_slip)

type (fel_run_struct), target :: run
type (branch_struct), pointer :: branch
type (ele_struct), pointer :: ele
real(rp) gamma0_ref, lambda, slip_und, Lz, s_ele
real(rp) ele_slip(:), light_corr(:)
real(rp), optional :: und_slip(:)
integer slip_int, slip_chic, ie, prev_ie, n_rot
logical err_flag
character(16) interlude_model
character(*), parameter :: r_name = 'fel_setup_slippage'

!

err_flag = .false.
branch => run%lat%branch(0)
interlude_model = run%global%interlude_model
ele_slip = 0
light_corr = 0
if (present(und_slip)) und_slip = 0
slip_und = 0;  slip_int = 0;  slip_chic = 0
Lz = 0
prev_ie = 0

do ie = 1, branch%n_ele_track
  ele => branch%ele(ie)
  if (ele%value(l$) == 0) cycle
  if (run%is_fel(ie)) then
    s_ele = ele%value(l$) * (1 + run%und_of(ie)%aw**2) / (2 * gamma0_ref**2 * lambda)
    slip_und = slip_und + s_ele
    if (present(und_slip)) und_slip(ie) = s_ele
    if (Lz > 0 .and. prev_ie > 0) then
      n_rot = floor(Lz / (2 * gamma0_ref**2 * lambda)) + 1
      ele_slip(prev_ie) = ele_slip(prev_ie) + n_rot
      slip_int = slip_int + n_rot
    endif
    Lz = 0
  else
    Lz = Lz + ele%value(l$)
  endif
  prev_ie = ie
enddo
if (prev_ie > 0) then
  n_rot = floor(Lz / (2 * gamma0_ref**2 * lambda)) + 1
  ele_slip(prev_ie) = ele_slip(prev_ie) + n_rot
  slip_int = slip_int + n_rot
endif

call setup_break_geometry ()   ! Chicane breaks: chord vs arc from ele%floor, the
                               ! delay's rotations, the light-path correction, and
                               ! the closed-bump and genesis-model refusals.

!------------------------------------------------------------------------------
contains

!+
! Subroutine setup_break_geometry ()
!
! Routine to set up chicane breaks (manual sec-phasing). A break whose elements
! bend the reference (sbends, patches) detours the beam while the radiation goes
! straight. The light's path is the chord between the flanking undulator faces, from
! ele%floor. It is never the reference arc on which vec(5) is defined. The arc-minus-chord
! delay is charged as whole-wavelength window rotations on the break's last element
! (Genesis's chicane semantics: "always autophasing"). That element also takes the
! light-path drift correction. Absolute mode adds the delay's carrier phase in the walk.
! Only a closed bump keeps the light on the next undulator's axis, and anything else is
! refused. So is any geometry element under the genesis-model interludes, since
! Genesis's drift and quad set cannot represent it.
!-

subroutine setup_break_geometry ()

real(rp) arc
integer i0, ie_g, last_in_break
logical geom

!

i0 = 0                    ! Break start: exit face of the last FEL element (0 = origin).
arc = 0;  geom = .false.;  last_in_break = 0

do ie_g = 1, branch%n_ele_track
  ele => branch%ele(ie_g)
  if (run%is_fel(ie_g)) then
    if (geom .and. last_in_break > 0) then
      call close_geometry_break (i0, last_in_break, arc)
      if (err_flag) return
    endif
    i0 = ie_g;  arc = 0;  geom = .false.;  last_in_break = 0
  elseif (ele%value(l$) /= 0 .or. ele%key == patch$) then
    arc = arc + ele%value(l$)
    last_in_break = ie_g
    if (ele%key == sbend$ .or. ele%key == patch$) then
      geom = .true.
      if (interlude_model == 'genesis') then
        call out_io (s_error$, r_name, 'GEOMETRY ELEMENT ' // trim(ele%name) // ' (A BEND OR PATCH) INSIDE A', &
                     'GENESIS-MODEL INTERLUDE: GENESIS''S DRIFT/QUAD SET CANNOT REPRESENT IT.', &
                     'POSSIBLE SOLUTION: USE INTERLUDE_MODEL = "bmad" (THE SEAM TRACKS IT EXACTLY).')
        err_flag = .true.;  return
      endif
    endif
  endif
enddo
! A trailing geometry break (no following undulator) needs no phasing: there is no
! next segment to phase against.

end subroutine setup_break_geometry

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine close_geometry_break (ib0, iblast, arc)
!
! Routine to close one geometry break: the chord, the closed-bump refusal, the delay's
! rotations and the light-path correction (see setup_break_geometry's header).
!-

subroutine close_geometry_break (ib0, iblast, arc)

type (ele_struct), pointer :: e1, e2
real(rp) arc, chord, dvec(3), axis(3), delay_geo, tol
integer ib0, iblast

!

e1 => branch%ele(ib0)         ! Exit face of the upstream FEL element (or the origin).
e2 => branch%ele(iblast)      ! Exit face of the break's last element = the entry face
                              ! of the next FEL element.
dvec = e2%floor%r - e1%floor%r
chord = norm2(dvec)
axis = e1%floor%w(:,3)
tol = 1e-9_rp * max(1.0_rp, chord)

if (abs(e2%floor%theta - e1%floor%theta) > 1e-9_rp .or. abs(e2%floor%phi - e1%floor%phi) > 1e-9_rp .or. &
    abs(e2%floor%psi - e1%floor%psi) > 1e-9_rp .or. norm2(dvec - chord * axis) > tol) then
  call out_io (s_error$, r_name, 'THE BREAK ENDING AT ' // trim(branch%ele(iblast)%name) // ' BENDS THE REFERENCE', &
               'AND IS NOT A CLOSED BUMP: THE RADIATION WOULD LEAVE THE NEXT UNDULATOR''S AXIS.', &
               'ONLY CLOSED-BUMP CHICANES ARE MODELED; CLOSE THE GEOMETRY OR STRAIGHTEN THE LINE.')
  err_flag = .true.;  return
endif

delay_geo = arc - chord
n_rot = floor(delay_geo / lambda)
ele_slip(iblast) = ele_slip(iblast) + n_rot
slip_chic = slip_chic + n_rot
light_corr(iblast) = delay_geo

end subroutine close_geometry_break

end subroutine fel_setup_slippage

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_setup_schedule (run, err_flag)
!
! Routine to build everything that needs both the lattice and the built starting state:
! the collective configuration and wake kernels, the wake-window and unaveraged-collective
! refusals, the slippage and autophasing schedule, the geometry breaks (chicanes), and the
! diagnostics setup (dump locators and the exact record and element-end counts). Errors
! return through err_flag, and nothing here stops.
!
! Input:
!   run       -- fel_run_struct: Run state after fel_setup_lattice, fel_init_beam and
!                  fel_init_wavefront (the schedule needs the built beam and field).
!
! Output:
!   run       -- fel_run_struct: Collective configuration (%coll), slippage/autophasing schedule
!                  (%ele_slip, %fel_zoff, %light_corr, %phase_rate, %gamma0_ref), tracking window
!                  (%i_start, %i_end) and diagnostics (%stats, dump locators, record counts) set.
!   err_flag  -- logical: Set True if there is an error. False otherwise.
!-

subroutine fel_setup_schedule (run, err_flag)

type (fel_run_struct), target :: run
logical err_flag

type (lat_struct), pointer :: lat
type (branch_struct), pointer :: branch
type (ele_struct), pointer :: ele, wake_src
type (fel_field_struct), pointer :: ffield(:)
type (fel_beam_struct), pointer :: fbeam
type (wavefront_struct), pointer :: wf
type (fel_collective_struct), pointer :: coll
type (fel_stats_struct), pointer :: stats
integer, pointer :: fel_mode(:)
real(rp), pointer :: ele_slip(:), fel_zoff(:), light_corr(:)
logical, pointer :: is_fel(:), dump_beam_here(:), dump_field_here(:)
character(400) out_root
character(16) interlude_model
character(60) dump_beam_at(40), dump_field_at(40)
logical wake_on, sc_longrange, timerun, two_pol, err
real(rp) sc_rmax, wake_loss, wake_radius, wake_conductivity, wake_relaxation
real(rp) wake_gap, wake_lgap, wake_hrough, wake_lrough
logical wake_roundpipe
character(8) wake_material
integer sc_ngrid, sc_nz, sc_nphi, n_sc, n_ask
real(rp) gamma0_ref, phase_rate, Lz
integer nslice, n_harm, ie, ih, je, prev_ie, nrec_stats, nend_stats
integer harmonics(9)
character(*), parameter :: r_name = 'fel_setup_schedule'

!

err_flag = .false.
lat => run%lat
branch => lat%branch(0)
ffield => run%ffield
fbeam => run%fbeam
wf => run%ffield(1)%wf
coll => run%coll
stats => run%stats
fel_mode => run%fel_mode
is_fel => run%is_fel
out_root = run%global%out_root
interlude_model = run%global%interlude_model
dump_beam_at = run%global%dump_beam_at
dump_field_at = run%global%dump_field_at
harmonics = run%winit%harmonics
nslice = run%nslice
n_harm = run%n_harm
two_pol = run%two_pol
wake_on = run%chamber_wake%on
wake_loss = run%chamber_wake%loss
wake_radius = run%chamber_wake%radius
wake_conductivity = run%chamber_wake%conductivity
wake_relaxation = run%chamber_wake%relaxation
wake_roundpipe = run%chamber_wake%roundpipe
wake_material = run%chamber_wake%material
wake_gap = run%chamber_wake%gap
wake_lgap = run%chamber_wake%lgap
wake_hrough = run%chamber_wake%hrough
wake_lrough = run%chamber_wake%lrough
sc_rmax = run%space_charge%rmax
sc_ngrid = run%space_charge%ngrid
sc_nz = run%space_charge%nz
sc_nphi = run%space_charge%nphi
sc_longrange = run%space_charge%longrange

! Each collective family names its implementation, wake.model and space_charge.model. One
! value, genesis, is in each set today, and the key table refuses any other as the input
! file is read, so an unknown one is never treated as the transcribed solver.

! The solver's grid is checked where it is stated rather than where it is used. Each of
! these describes a solve that cannot run. Unchecked, it runs anyway and returns an exact
! zero with nothing said. A radial grid of one point has no width between its points. An
! azimuthal range whose upper bound is below its lower one iterates over no modes. An input file
! that asks for space charge and gets none is the failure this refuses.

if (sc_ngrid < 2) then
  call out_io (s_error$, r_name, 'SPACE_CHARGE.NGRID IS THE RADIAL GRID''S POINT COUNT AND NEEDS AT ' // &
               'LEAST 2, GOT: ' // int_str(sc_ngrid), &
               'ONE POINT LEAVES NO WIDTH BETWEEN POINTS, AND THE SOLVE RETURNS ZERO.')
  err_flag = .true.;  return
endif

if (sc_nphi < 0) then
  call out_io (s_error$, r_name, 'SPACE_CHARGE.NPHI IS THE HIGHEST AZIMUTHAL MODE AND CANNOT BE ' // &
               'NEGATIVE, GOT: ' // int_str(sc_nphi), &
               'THE MODES RUN FROM -NPHI TO NPHI, WHICH IS NO MODES AT ALL BELOW ZERO, ' // &
               'AND THE SOLVE RETURNS ZERO.')
  err_flag = .true.;  return
endif

if (sc_nz < 0) then
  call out_io (s_error$, r_name, 'SPACE_CHARGE.NZ IS THE LONGITUDINAL HARMONIC COUNT AND CANNOT BE ' // &
               'NEGATIVE, GOT: ' // int_str(sc_nz), 'ZERO DISABLES THE SHORT-RANGE SOLVE.')
  err_flag = .true.;  return
endif

if (sc_rmax < 0) then
  call out_io (s_error$, r_name, 'SPACE_CHARGE.RMAX IS A RADIAL EXTENT AND CANNOT BE NEGATIVE, GOT: ' // &
               real_str(sc_rmax, 6), 'ZERO LETS THE SLICE''S OWN EXTENT SET THE SCALE.')
  err_flag = .true.;  return
endif

! The solver's numbers are run-level. Whether it runs in a given element is that
! element's own space_charge_method, resolved into run%sc_here below. Nothing here
! decides, so a stats file cannot record a configuration the run did not use.

coll%efield%rmax = sc_rmax
coll%efield%ngrid = sc_ngrid
coll%efield%nz = sc_nz
coll%efield%nphi = sc_nphi
coll%efield%longrange = sc_longrange
coll%efield%model = run%space_charge%model
coll%efield%active = .false.    ! Set per element by the walk, from run%sc_here.

if (sc_nz < 1 .and. .not. sc_longrange .and. bmad_com%csr_and_space_charge_on) then
  ! Neither term is configured, so slice would compute an exact zero at full cost. The
  ! input file says two things at once, and the useful answer is which one it meant. This
  ! applies only when the master switch is on. With it off, a lattice that carries slice
  ! for its own reasons is run without space charge on purpose. Demanding numbers for a
  ! solver that will not run would then serve no one.
  do je = 1, branch%n_ele_track
    if (branch%ele(je)%space_charge_method /= slice$) cycle
    call out_io (s_error$, r_name, &
                 'SPACE_CHARGE_METHOD = SLICE IS SET ON ELEMENT ' // trim(branch%ele(je)%name) // ',', &
                 'BUT NEITHER SPACE-CHARGE TERM IS CONFIGURED: SET SPACE_CHARGE.NZ >= 1 FOR THE', &
                 'SHORT-RANGE HARMONICS, SPACE_CHARGE.LONGRANGE = T FOR THE LONG-RANGE TERM, OR BOTH.')
    err_flag = .true.;  return
  enddo
endif

! Per element, the attribute says whether and Bmad's master switch says whether at all.
! An FEL element refuses the methods whose solvers need a field this walk does not have.

allocate (run%sc_here(branch%n_ele_track))
run%sc_here = .false.
n_sc = 0

do je = 1, branch%n_ele_track

  ! A Bmad-seam interlude tracks one slice's bunch at a time through track1_bunch. Its own
  ! space-charge and CSR paths want the centroid orbit of the whole beam, which this walk
  ! does not carry. Bmad then prints that the centroid must be supplied and returns the
  ! bunch untracked with no error flag set. So a drift carrying the attribute would lose
  ! its transport while the run reported success. The slice-binned solve runs inside FEL
  ! elements and in the transcribed Genesis interlude, which applies it itself. So the
  ! combination is refused.

  if (.not. run%is_fel(je) .and. bmad_com%csr_and_space_charge_on .and. &
      run%global%interlude_model == 'bmad') then
    if (branch%ele(je)%space_charge_method /= off$ .or. branch%ele(je)%csr_method /= off$) then
      call out_io (s_error$, r_name, 'SPACE_CHARGE_METHOD OR CSR_METHOD IS SET ON ' // &
                   trim(branch%ele(je)%name) // ', WHICH IS NOT AN FEL ELEMENT.', &
                   'THE SLICE-BINNED SOLVE RUNS INSIDE FEL ELEMENTS AND THE TRANSCRIBED GENESIS', &
                   'INTERLUDE ONLY. THE BMAD SEAM TRACKS ONE SLICE AT A TIME THROUGH TRACK1_BUNCH, WHOSE', &
                   'OWN SPACE-CHARGE AND CSR PATHS NEED A CENTROID ORBIT THIS WALK DOES NOT CARRY, AND', &
                   'BMAD WOULD RETURN THE BUNCH UNTRACKED. SET THE METHOD ON THE FEL ELEMENTS ONLY, OR', &
                   'TURN BMAD.CSR_AND_SPACE_CHARGE_ON OFF.')
      err_flag = .true.;  return
    endif
  endif

  select case (branch%ele(je)%space_charge_method)
  case (off$)
    cycle
  case (slice$)
    run%sc_here(je) = bmad_com%csr_and_space_charge_on
    if (run%sc_here(je)) n_sc = n_sc + 1
  case default
    if (run%is_fel(je)) then
      call out_io (s_error$, r_name, 'SPACE_CHARGE_METHOD ON AN FEL ELEMENT MUST BE OFF OR SLICE.', &
                   'THE SLICE-BINNED SOLVE IS THE ONE THIS WALK HAS, SINCE THE FEL SLICES ARE ITS', &
                   'BINS. GOT ' // trim(space_charge_method_name(branch%ele(je)%space_charge_method)) // &
                   ' ON: ' // trim(branch%ele(je)%name))
      err_flag = .true.;  return
    endif
  end select
enddo

! Reported rather than refused. The master switch exists to disable space charge across a
! lattice without editing it. So the combination is legitimate, and only silence is not.

if (.not. bmad_com%csr_and_space_charge_on) then
  n_ask = count(branch%ele(1:branch%n_ele_track)%space_charge_method == slice$)
  if (n_ask > 0) then
    call out_io (s_info$, r_name, &
                 'Note: \i0\ element(s) set space_charge_method = slice, but ' // &
                 'bmad.csr_and_space_charge_on', 'is false, so no space charge runs ' // &
                 'anywhere. That combination is how a lattice runs without it.', &
                 i_array = [n_ask])
  endif
endif

if (n_sc > 0 .and. interlude_model == 'bmad') then
  call out_io (s_info$, r_name, 'Note: inside the Bmad seam, space charge is Bmad''s own, from the', &
               'same element attribute. This solver acts in FEL elements and genesis-model interludes.')
endif

coll%wake%on = wake_on
coll%wake%loss = wake_loss
coll%wake%radius = wake_radius
coll%wake%conductivity = wake_conductivity
coll%wake%relaxation = wake_relaxation
coll%wake%roundpipe = wake_roundpipe
coll%wake%material = wake_material
coll%wake%gap = wake_gap
coll%wake%lgap = wake_lgap
coll%wake%hrough = wake_hrough
coll%wake%lrough = wake_lrough

if (wake_on) then
  call fel_wake_init (coll%wake, nslice, nint(fbeam%slice_spacing / fbeam%wavelength), &
                      fbeam%wavelength, err)
  if (err) then
    err_flag = .true.;  return
  endif
  call fel_wake_update (coll%wake, fbeam)
  open (newunit = run%iu_wake, file = trim(out_root) // '.wake.txt', action = 'write')
  call fel_write_wake_block (run, 0.0_rp)

  ! The single-particle kernels, written for cross-validation. The same physical wake fed
  ! to Bmad's z_long machinery must reproduce the convolution of these kernels.
  ! Note: The s = 0 entries carry the Bane self-slice half factor (fel_wake_init halves
  ! them). A plain W(z) table wants the unhalved value.

  if (run%chamber_wake%write_kernels /= '') then
    block
      integer iu_k, i_k
      open (newunit = iu_k, file = trim(run%chamber_wake%write_kernels), action = 'write')
      write (iu_k, '(a)') '# s [m]   wakeres   wakegeo   wakerou   [eV/(m electron)]; s=0 rows are HALVED (Bane self-slice)'
      do i_k = 1, coll%wake%ns
        write (iu_k, '(4es24.15e3)') coll%wake%ds * (i_k-1), coll%wake%wakeres(i_k), &
                                     coll%wake%wakegeo(i_k), coll%wake%wakerou(i_k)
      enddo
      close (iu_k)
      call out_io (s_info$, r_name, 'Wrote wake kernels: ' // trim(run%chamber_wake%write_kernels))
    end block
  endif
endif

! The source filter's edge (manual sec-source-filter). The angle is the setting,
! and the grid-relative cut is what the kernel builds from. So the conversion happens
! here, where the beam that sets the angle and the grid that receives it both exist.

if (any(is_fel)) then
  block
    real(rp) th_mode, th_rho, th, th_p, margin, ang_per_xcut, ratio
    character(24) origin
    integer ie_first

    ! Genesis normalizes the shifted grid index by ngrid. So its x = 1 is the index ngrid
    ! itself, twice the Nyquist index, and xcut = 1 places the sigmoid's edge at the angle
    ! lambda/dx, off the grid. An edge at the angle theta is therefore xcut = theta dx /
    ! lambda. Note: lambda/(4 dx) per unit xcut puts every edge four times wider than its
    ! name. On the generated path the grid comes from the input, the numbers the field was
    ! built from, and the conversion holds for every member of the field set. A field read
    ! from field.file has the file's grid, whatever the input file states or leaves at zero. So
    ! the conversion is taken from the field itself. Taken from the input file it would be zero
    ! when the input file states no grid. Every cutoff would then be infinite, and the filter
    ! would pass every mode while the header named the angle asked for.

    ie_first = findloc(is_fel, .true., dim = 1)
    if (run%field_file(1) /= '') then
      ang_per_xcut = fbeam%wavelength / run%ffield(1)%wf%dx
    else
      ang_per_xcut = fbeam%wavelength * (run%winit%grid_n_pts - 1) / (2 * run%winit%grid_half_width)
    endif

    call fel_filter_angles (fbeam, run%und_of(ie_first), fbeam%wavelength, th_mode, th_rho)

    ! The angle the stats split reports, whether or not the filter is on. It separates the
    ! mode from the wide-angle emission of the point beamlets. A run wants to see that
    ! separation most when it is not filtering.

    run%split_angle = max(th_mode, th_rho)
    run%split_origin = 'the mode angle'
    if (th_rho > th_mode) run%split_origin = 'the rho angle'
    if (run%global%source_filter_angle > 0) then
      run%split_angle = run%global%source_filter_angle
      run%split_origin = 'set by the input file'
    endif

    if (.not. run%global%source_filter) then
      continue
    else if (run%global%source_filter_xcut /= 0) then     ! Both are set, or setup has refused.
      where (is_fel)
        run%und_of%filter%xcut = run%global%source_filter_xcut
        run%und_of%filter%ycut = run%global%source_filter_ycut
        run%und_of%filter%angle = 0
      end where
      call fel_record_str ('setup', 'filter_edge_from', 'What placed the source filter''s edge: the ' // &
            'tolerance, a stated angle or stated cuts.', 'cuts')
      call out_io (s_info$, r_name, 'Source filter: edge from xcut and ycut, ' // &
                   'validation-internal, at \es10.3\ rad on this grid.', &
                   'The cuts place the edge directly, so source_filter_tolerance is bypassed.', &
                   r_array = [run%global%source_filter_xcut * ang_per_xcut])

    else
      if (run%global%source_filter_angle > 0) then
        th = run%global%source_filter_angle
        origin = 'set by the input file'
      else if (max(th_mode, th_rho) <= 0) then
        call out_io (s_error$, r_name, 'SOURCE_FILTER IS ON AND ITS ANGLE CANNOT BE ' // &
                     'DERIVED: THE BEAM HAS NO TRANSVERSE SIZE OR NO CURRENT.', &
                     'POSSIBLE SOLUTION: SET SOURCE_FILTER_ANGLE.')
        err_flag = .true.;  return
      else

        ! The larger of the two angles is the one protected, since cutting into the mode
        ! loses real radiation while leaving artifact in only weakens the filter. Where the
        ! edge then goes is a separate question, and the tolerance answers it. The
        ! sigmoid's half-amplitude point on the protected angle passes a quarter of the
        ! intensity there. That filter takes three quarters of the source at the angle it
        ! was told to keep. So the edge is moved out until the transmission across that
        ! angle is what the tolerance allows.

        th_p = max(th_mode, th_rho)
        margin = fel_filter_margin (run%global%source_filter_tolerance, &
                                    run%global%source_filter_width)
        if (margin <= 0) then
          call out_io (s_error$, r_name, 'SOURCE_FILTER_WIDTH = \es12.3\ IS TOO LARGE FOR ' // &
                       'SOURCE_FILTER_TOLERANCE = \es12.3\ : NO EDGE HOLDS THAT TRANSMISSION.', &
                       'POSSIBLE SOLUTION: USE SOURCE_FILTER_WIDTH BELOW \es9.2\ , OR RAISE THE TOLERANCE.', &
                       r_array = [run%global%source_filter_width, &
                                  run%global%source_filter_tolerance, &
                                  run%global%source_filter_width / (1 - margin)])
          err_flag = .true.;  return
        endif
        th = th_p / margin
        origin = run%split_origin
      endif

      ! The ratio of the two angles goes as 1/sqrt(z_R/L_g). The default holds over ratios
      ! of 1.14 to 1.86 on four machines (docs/startup-noise.md). A ratio outside 0.3 to 3
      ! is far from that range and draws a warning.

      run%filter_edge = th
      ratio = 0
      if (th_rho > 0) ratio = th_mode / th_rho
      call fel_record_real ('setup', 'filter_mode_angle', 'rad', 'The source filter''s mode angle.', th_mode)
      call fel_record_real ('setup', 'filter_rho_angle', 'rad', 'The source filter''s rho angle.', th_rho)
      call out_io (s_info$, r_name, 'Source filter: mode angle \es10.3\ rad, ' // &
                   'rho angle \es10.3\ rad, ratio \f8.2\ .', &
                   r_array = [th_mode, th_rho, ratio])
      if (run%global%source_filter_angle > 0) then
        call fel_record_str ('setup', 'filter_edge_from', 'What placed the source filter''s edge: the ' // &
              'tolerance, a stated angle or stated cuts.', 'angle')
        call out_io (s_info$, r_name, 'Edge at \es12.5\ rad, set by the input file, so ' // &
                     'source_filter_tolerance is bypassed. Sigmoid on axis \f7.4\ .', &
                     r_array = [th, 1 / (1 + exp(-1 / run%global%source_filter_width))])
      else
        call fel_record_str ('setup', 'filter_edge_from', 'What placed the source filter''s edge: the ' // &
              'tolerance, a stated angle or stated cuts.', 'tolerance')
        call fel_record_real ('setup', 'filter_protected_angle', 'rad', 'The angle inside which the source ' // &
              'filter holds its loss to run.source_filter_tolerance.', th_p)
        call out_io (s_info$, r_name, 'Protected angle \es12.5\ rad, ' // trim(origin) // &
                     '. Tolerance \f7.4\ puts the edge at \es12.5\ rad. Sigmoid on axis \f7.4\ .', &
                     r_array = [th_p, run%global%source_filter_tolerance, th, &
                                1 / (1 + exp(-1 / run%global%source_filter_width))])
      endif
      if (ratio > 0 .and. (ratio < 0.3_rp .or. ratio > 3.0_rp)) then
        call out_io (s_warn$, r_name, 'The ratio of the two filter angles is outside 0.3 to 3. ' // &
                     'The default was measured over ratios of 1.14 to 1.86 on four machines.', &
                     'Check the power inside the edge against the total before trusting the run.')
      endif

      where (is_fel)
        run%und_of%filter%xcut = th / ang_per_xcut
        run%und_of%filter%ycut = th / ang_per_xcut
        run%und_of%filter%angle = th
      end where
    endif
  end block
endif

! More than one slice means a time-dependent run with slippage active. One slice is the
! steady state and fel_apply_slippage is a no-op.

timerun = (nslice > 1)
do ih = 1, n_harm       ! Same values for every field: one window, lockstep rotation
                        ! in fundamental-wavelength units (Genesis's one Control::sample).
                        ! A plane of the record is the field's own sampling, the beam's
                        ! slice under the slice propagator (fel_init_wavefront).
  ffield(ih)%slip%timerun = timerun
  ffield(ih)%slip%sample = ffield(ih)%n_wavelength
enddo
run%gamma0_ref = fel_gamma0(fbeam)
gamma0_ref = run%gamma0_ref

call check_wake_window ()
if (err_flag) return
run%any_unavg = any(fel_mode == unaveraged$ .and. is_fel)

! The collective terms are not wired into the unaveraged step (manual
! sec-unaveraged). A mixed line would apply them in some segments and silently drop
! them in others. So the combination is refused.

if (run%any_unavg .and. (wake_on .or. sc_nz >= 1 .or. sc_longrange)) then
  call out_io (s_error$, r_name, 'WAKES/SPACE CHARGE ARE NOT WIRED INTO THE UNAVERAGED MODE', &
                                 'POSSIBLE SOLUTION: TURN THEM OFF.')
  err_flag = .true.;  return
endif

! The spectral propagator (fel_spectral_mod, docs/spectral-field.md) is the averaged
! mode's field half, on the CPU in double precision and on the device in single
! (fel_device_mod), and the unaveraged mode's on the CPU (fel_unavg_step). The coherent
! source carries a deposit of its own, which it does not reach, so it is refused with
! the reason, and so is the field coarser than the slices in the unaveraged mode. The
! FP32 check's lockstep twin takes the kernel pass in single precision beside the FP64
! one, on the CPU (fel_spectral_twin_close) or with the device in the twin's role. Its
! rows are read slice by slice, so a field coarser than the slices is refused with it.
! Freerun carries the twin's field across steps and the twin keeps no slip, and a
! one-slice window, the one freerun covers, carries no pad and no ramp, so freerun under
! the propagator would measure the slice propagator and is refused instead.

call fel_spectral_setup (run%spectral, run%winit%propagator)
if (run%spectral%on) then
  if (run%any_unavg .and. run%ffield(1)%n_per > 1) then
    call out_io (s_error$, r_name, 'FIELD.N_WAVELENGTH = \i0\ IS COARSER THAN THE WINDOW''S SLICE OF \i0\ WAVELENGTHS,', &
                                   'WHICH THE UNAVERAGED MODE DOES NOT COVER: ITS SOURCE RESOLVES STRUCTURE BELOW A SLICE.', &
                                   'POSSIBLE SOLUTION: FIELD.N_WAVELENGTH = \i0\, THE SLICE.', &
                                   i_array = [run%ffield(1)%n_wavelength, fbeam%n_wavelength, fbeam%n_wavelength])
    err_flag = .true.;  return
  endif
  if (run%global%fp32_check == 'freerun' .and. run%global%device == 'off') then
    call out_io (s_error$, r_name, 'FIELD.PROPAGATOR = "spectral" DOES NOT COVER FP32_CHECK = "freerun" WITHOUT THE DEVICE.', &
                                   'THE TWIN KEEPS NO SLIP, AND A ONE-SLICE WINDOW CARRIES NO PAD AND NO RAMP,', &
                                   'SO THE RUN WOULD MEASURE THE SLICE PROPAGATOR.', &
                                   'POSSIBLE SOLUTION: FP32_CHECK = "lockstep".')
    err_flag = .true.;  return
  endif
  if (run%global%fp32_check /= 'off' .and. run%global%device == 'off' .and. run%ffield(1)%n_per > 1) then
    call out_io (s_error$, r_name, 'FIELD.N_WAVELENGTH = \i0\ IS COARSER THAN THE WINDOW''S SLICE OF \i0\ WAVELENGTHS,', &
                                   'WHICH THE FP32 CHECK''S CPU TWIN DOES NOT COVER: ITS ROWS ARE READ SLICE BY SLICE.', &
                                   'POSSIBLE SOLUTION: FIELD.N_WAVELENGTH = \i0\, THE SLICE.', &
                                   i_array = [run%ffield(1)%n_wavelength, fbeam%n_wavelength, fbeam%n_wavelength])
    err_flag = .true.;  return
  endif
  if (run%global%source_model == 'coherent') then
    call out_io (s_error$, r_name, 'FIELD.PROPAGATOR = "spectral" DOES NOT COVER THE COHERENT SOURCE MODEL,', &
                                   'WHOSE DEPOSIT IS fel_field_step''S OWN.')
    err_flag = .true.;  return
  endif

  ! A field coarser than the beam's slices (fel_field_sample) is carried for the
  ! fundamental alone, and the field reductions, which are taken plane by plane of the
  ! record, are not taken on the slice's interpolated plane.

  if (ffield(1)%n_per > 1) then
    if (n_harm > 1) then
      call out_io (s_error$, r_name, 'FIELD.N_WAVELENGTH = \i0\ ABOVE WINDOW.N_WAVELENGTH = \i0\ DOES NOT', &
                   'COVER HARMONIC FIELDS: THE COARSE FIELD IS CARRIED FOR THE FUNDAMENTAL ALONE.', &
                   'POSSIBLE SOLUTION: FIELD.N_WAVELENGTH = WINDOW.N_WAVELENGTH, OR THE FUNDAMENTAL ALONE.', &
                   i_array = [ffield(1)%n_wavelength, fbeam%n_wavelength])
      err_flag = .true.;  return
    endif
    if (run%global%dump_reduced) then
      call out_io (s_error$, r_name, 'RUN.DUMP_REDUCED IS NOT CARRIED UNDER A FIELD COARSER THAN THE BEAM''S SLICES,', &
                   'FIELD.N_WAVELENGTH = \i0\ ABOVE WINDOW.N_WAVELENGTH = \i0\ .', &
                   i_array = [ffield(1)%n_wavelength, fbeam%n_wavelength])
      err_flag = .true.;  return
    endif
  endif
endif


! The rest of the schedule: the rotations the walk applies at each element's last step,
! from the one sum a derived window's headroom also takes (fel_setup_slippage), and the
! off-phase knob.

allocate (run%ele_slip(branch%n_ele_track), run%und_slip(branch%n_ele_track))
allocate (run%fel_zoff(branch%n_ele_track), run%light_corr(branch%n_ele_track))
ele_slip => run%ele_slip;  fel_zoff => run%fel_zoff;  light_corr => run%light_corr
fel_zoff = 0
phase_rate = twopi / (2 * gamma0_ref**2 * wf%wavelength)
run%phase_rate = phase_rate
call fel_setup_slippage (run, gamma0_ref, wf%wavelength, ele_slip, light_corr, &
                         run%slip_und, run%slip_int, run%slip_chic, err_flag, run%und_slip)
if (err_flag) return

! The slippage of one step against the spacing of the field's planes.

call check_step_slip ()
if (err_flag) return

! The spectral propagator's pad beyond the window's head, sized for the window and
! allocated dark on every member (fel_spectral_size, fel_spectral_mod).

if (run%spectral%on) then
  call fel_spectral_size (run%spectral, run%nfield)
  if (run%spectral%n_pad > 0) then
    block
      integer ih_s, n_grid_s(3)
      do ih_s = 1, n_harm
        n_grid_s = wavefront_shape(ffield(ih_s)%wf)
        allocate (ffield(ih_s)%pad(n_grid_s(1), n_grid_s(2), run%spectral%n_pad))
        ffield(ih_s)%pad = 0
        if (allocated(ffield(ih_s)%wf%Ey)) then
          allocate (ffield(ih_s)%pad_y(n_grid_s(1), n_grid_s(2), run%spectral%n_pad))
          ffield(ih_s)%pad_y = 0
        endif
      enddo
    end block
  endif
endif
Lz = 0
prev_ie = 0

do ie = 1, branch%n_ele_track
  ele => branch%ele(ie)
  if (ele%value(l$) == 0) cycle
  if (is_fel(ie)) then

    ! The off-phase knob (manual sec-phasing): the wiggler's own z_offset, standard
    ! Bmad misalignment (girder-composed _tot form). It is anchored at the nominal
    ! position. The entry phase shifts by the displaced upstream break, and the exit
    ! unshifts for the displaced downstream one, so everything downstream stays anchored.
    ! The knob must fit inside its breaks. A z_offset that walks the element out of its
    ! gap changes the geometry and is refused.

    fel_zoff(ie) = ele%value(z_offset_tot$)
    if (fel_zoff(ie) /= 0 .and. prev_ie > 0 .and. abs(fel_zoff(ie)) >= Lz .and. Lz > 0) then
      call out_io (s_error$, r_name, 'THE Z_OFFSET OF FEL ELEMENT ' // trim(ele%name), &
                   '(\es10.2\ m) EXCEEDS ITS UPSTREAM BREAK (\es10.2\ m).', r_array = [fel_zoff(ie), Lz])
      err_flag = .true.;  return
    endif
    if (fel_zoff(ie) /= 0 .and. prev_ie == 0) then
      call out_io (s_error$, r_name, 'THE Z_OFFSET KNOB ON THE FIRST ELEMENT ' // trim(ele%name), &
                   'HAS NO UPSTREAM BREAK TO DISPLACE INTO; GIVE THE LATTICE A LEADING BREAK.')
      err_flag = .true.;  return
    endif
    Lz = 0
  else
    Lz = Lz + ele%value(l$)
  endif
  prev_ie = ie
enddo

! Diagnostics file, one row per slice per record at Genesis's record positions, slices in
! time-window order.

! The tracking window: run.track_start and track_end, with Tao's names and the role of
! Genesis's zstop. It is resolved through Bmad's own locator. The schedule above was
! built on the full lattice, so a windowed run composes exactly with the full one. The
! walk covers [i_start, i_end], and no end-of-lattice fixup moves.

run%i_start = 1
run%i_end = branch%n_ele_track
if (run%global%track_start /= '') then
  call resolve_window_ele (run%global%track_start, 'track_start', run%i_start)
  if (err_flag) return
endif
if (run%global%track_end /= '') then
  call resolve_window_ele (run%global%track_end, 'track_end', run%i_end)
  if (err_flag) return
endif
if (run%i_start > run%i_end) then
  call out_io (s_error$, r_name, 'TRACK_START (ELEMENT \i0\ ) IS PAST TRACK_END (ELEMENT \i0\ ).', &
               i_array = [run%i_start, run%i_end])
  err_flag = .true.;  return
endif

! A continuation starts where its checkpoint stopped. The checkpoint names the element the
! run had completed and the position. The window must open at the element after it, at
! that position. Opened earlier, the walk repeats what the frames already hold, a wake
! kick or a segment's conversions among it. Opened later, it omits them. The two frames
! agreed on the position when they were read, so the beam's is the one checked.

if (run%global%continuation) then
  if (.not. run%ckpt%loaded) then
    call out_io (s_error$, r_name, 'CONTINUATION WITHOUT A CHECKPOINT READ. PLEASE REPORT THIS!')
    err_flag = .true.;  return
  endif
  if (abs(branch%ele(run%i_start - 1)%s - run%ckpt%s) > 1.0e-9_rp .or. &
      trim(branch%ele(run%i_start - 1)%name) /= trim(run%ckpt%ele_name)) then
    call out_io (s_error$, r_name, 'THE CONTINUATION POINT DOES NOT FOLLOW THE CHECKPOINT. THE CHECKPOINT WAS WRITTEN', &
         'AT s = \es16.8\ m AFTER ELEMENT ' // trim(run%ckpt%ele_name) // ' (INDEX \i0\ ), AND THE WALK OPENS', &
         'AT s = \es16.8\ m AFTER ELEMENT ' // trim(branch%ele(run%i_start - 1)%name) // ' (INDEX \i0\ ).', &
         'POSSIBLE SOLUTION: SET track_start TO THE ELEMENT RIGHT AFTER THE CHECKPOINT''S.', &
         r_array = [run%ckpt%s, branch%ele(run%i_start - 1)%s], i_array = [run%ckpt%ix_ele, run%i_start - 1])
    err_flag = .true.;  return
  endif
endif

! The slices a frame carries. The default pair is the whole window. -1 as the last reads
! as the last slice, so a range needs one convention and not two. The dumps a run
! restarts from are whole whatever this says. So the range is refused only against the
! window it is a range of.

run%dump_is1 = run%global%dump_slice_first
run%dump_is2 = run%global%dump_slice_last
if (run%dump_is2 == -1) run%dump_is2 = run%nslice
if (run%dump_is1 < 1 .or. run%dump_is2 > run%nslice) then
  call out_io (s_error$, r_name, 'DUMP_SLICE_FIRST \i0\ AND DUMP_SLICE_LAST \i0\ ARE NOT ' // &
               'INSIDE THE WINDOW OF \i0\ SLICES.', &
               i_array = [run%dump_is1, run%dump_is2, run%nslice])
  err_flag = .true.;  return
endif
if (run%dump_is1 > run%dump_is2) then
  call out_io (s_error$, r_name, 'DUMP_SLICE_FIRST \i0\ IS PAST DUMP_SLICE_LAST \i0\ .', &
               i_array = [run%dump_is1, run%dump_is2])
  err_flag = .true.;  return
endif

call setup_diagnostics ()
if (err_flag) return

! The FP32 lockstep instrument. It carries a twin for each advance, so a lattice of
! either mode or of both is instrumented, each segment by the twin that mirrors it. The
! unaveraged twin covers that mode's particle path, where its reformulations live, and
! adds a field row of its own. docs/validation.md records both.
!
! Freerun compounds a single-precision state across steps, and the unaveraged twin does
! not carry one. So that combination is refused rather than reported as a lockstep.

if (run%global%fp32_check == 'freerun' .and. run%any_unavg) then
  call out_io (s_error$, r_name, 'FP32_CHECK = "freerun" DOES NOT COVER THE UNAVERAGED MODE.', &
               'THE UNAVERAGED TWIN IS A LOCKSTEP: IT IS REBUILT FROM THE FP64 STATE EVERY', &
               'RECORD STEP AND CARRIES NOTHING ACROSS THEM. USE FP32_CHECK = "lockstep".')
  err_flag = .true.;  return
endif
call fel_fp32_setup (run%fp32, run%global%fp32_check, run%global%fp32_mutate, run%nslice, &
                     fel_p0_mc(fbeam) / fel_gamma0(fbeam) * fbeam%slice_spacing, trim(out_root), err_flag)
if (err_flag) return

! The plans of the transverse transform on the field's grid, made here on every thread
! so that the header and the stats file name the plan the run uses. Under
! fft_plan = 'wisdom' a plan the wisdom file made is named 'wisdom_file', and a grid that
! neither the recorded text nor the file holds, or an FFTW that does not
! accept the text, is planned by 'estimate'. The key then takes that value, marked as
! derived, and the header writes a warning line.

call wavefront_fft2_plan_threads (size(wf%Ex, 1), size(wf%Ex, 2), err_flag)
if (err_flag) return
if (wavefront_fft2_plan_made() /= run%global%fft_plan) then
  run%fft_plan_fallback = (wavefront_fft2_plan_made() == 'estimate')
  run%global%fft_plan = wavefront_fft2_plan_made()
  call fel_schema_mark (run, 'run.fft_plan', fel_origin_derived$)
  call wavefront_fft2_set_plan (trim(run%global%fft_plan), err_flag)
  if (err_flag) return
endif
call fel_record_str ('setup', 'fft_plan', 'How the plans of the transverse transform were made: wisdom, ' // &
      'the measured plan the source records, wisdom_file, the measured plan a wisdom file records, ' // &
      'estimate or measure.', trim(run%global%fft_plan))

! The escaped file is the bank's own, and a run without the bank has none to keep.

if (run%global%write_escaped .and. .not. run%global%keep_escaped_field) then
  call out_io (s_error$, r_name, 'WRITE_ESCAPED = T KEEPS THE ESCAPED FILE OF THE BANK,', &
               'AND KEEP_ESCAPED_FIELD = F TURNS THE BANK OFF.', &
               'POSSIBLE SOLUTION: SET KEEP_ESCAPED_FIELD = T, OR DROP WRITE_ESCAPED.')
  err_flag = .true.;  return
endif

! The device backend. The name is checked first, so a misspelt one is refused as a name
! before any message below quotes it. Everything its kernels do not cover is refused here. An
! unsupported configuration stops the run and never takes the CPU path instead. Element
! wakes are refused at the element, since only the walk sees them. The grid refusal,
! naming the nearest supported size, comes back from the backend itself. The field set
! is covered whole: every harmonic member and both polarization planes run on the device.
! Their combination is refused above for the CPU and the device alike. Slice migration
! needs no kernel. It runs on the host at an element's last step after the walk reads
! the beam back (do_migrate). The next element re-uploads into a rectangle grown to the
! new largest fill. The chamber wake is covered: the push adds each slice's decrement
! of gamma (fel_device_set_wake), and between undulators the host applies it.

if (.not. fel_device_known(run%global%device)) then
  err_flag = .true.;  return
endif
if (run%global%device /= '' .and. run%global%device /= 'off') then
  if (run%global%source_model == 'coherent') then
    call out_io (s_error$, r_name, 'DEVICE = "' // trim(run%global%device) // '" DOES NOT COVER THE COHERENT SOURCE MODEL.')
    err_flag = .true.;  return
  endif
  if (run%global%source_filter_mutate) then
    call out_io (s_error$, r_name, 'DEVICE = "' // trim(run%global%device) // &
                 '" DOES NOT COVER SOURCE_FILTER_MUTATE, WHICH IS THE CPU CHECK''S OWN HOOK.')
    err_flag = .true.;  return
  endif
  if (any(run%sc_here)) then
    call out_io (s_error$, r_name, 'DEVICE = "' // trim(run%global%device) // '" DOES NOT COVER SPACE CHARGE.')
    err_flag = .true.;  return
  endif
  if (bmad_com%radiation_damping_on .or. bmad_com%radiation_fluctuations_on) then
    call out_io (s_error$, r_name, 'DEVICE = "' // trim(run%global%device) // '" DOES NOT COVER SPONTANEOUS RADIATION.')
    err_flag = .true.;  return
  endif
  ! The bank is on by default. Under the slice propagator a device run drops it unless
  ! the input asked for it, and the escaped energy is still summed from the slice the
  ! device reads back. Asking for the escaped file asks for the bank. Under the spectral
  ! propagator the bank runs on the device, fed by the planes its slip passes read at the
  ! pad's first slot (fel_spectral_device_slip).
  if (.not. run%spectral%on) then
    if (run%global%keep_escaped_field .and. (run%bank_set .or. run%global%write_escaped)) then
      call out_io (s_error$, r_name, 'DEVICE = "' // trim(run%global%device) // &
                   '" DOES NOT COVER THE ESCAPED-FIELD BANK UNDER FIELD.PROPAGATOR = "slices".', &
                   'POSSIBLE SOLUTION: FIELD.PROPAGATOR = "spectral", WHICH BANKS ON THE DEVICE.')
      err_flag = .true.;  return
    elseif (run%global%keep_escaped_field) then
      call out_io (s_info$, r_name, 'DEVICE = "' // trim(run%global%device) // &
                   '" DOES NOT COVER THE ESCAPED-FIELD BANK UNDER FIELD.PROPAGATOR = "slices", SO THIS RUN KEEPS NONE.', &
                   'THE STATS FILE STILL RECORDS ESCAPED_ENERGY AND PULSE_ENERGY.')
      run%global%keep_escaped_field = .false.
      call fel_schema_mark (run, 'run.keep_escaped_field', fel_origin_derived$)
    endif
  endif
  if (run%global%transport_model /= 'bmad') then
    call out_io (s_error$, r_name, 'DEVICE = "' // trim(run%global%device) // '" CARRIES THE BMAD TRANSVERSE MAPS ONLY;', &
                                   'TRANSPORT_MODEL = "' // trim(run%global%transport_model) // '" IS VALIDATION-INTERNAL.')
    err_flag = .true.;  return
  endif
  block
    integer ngrid_dev(3)
    ngrid_dev = wavefront_shape(run%ffield(1)%wf)
    call fel_device_setup (run%dev, run%global%device, fbeam, ngrid_dev(1), &
                           run%ffield(1)%slip%sample, run%ffield(1:run%n_harm)%harm, &
                           merge(2, 1, run%two_pol), size(run%ffield(1)%wf%Ex, 3), &
                           run%spectral%n_free, run%spectral%n_sponge, run%spectral%on, run%fp32%iu, &
                           run%global%device_timing, run%global%device_dep_mutate, err_flag)
  end block
  if (err_flag) return
endif

!------------------------------------------------------------------------------
contains

!------------------------------------------------------------------------------
!+
! Subroutine check_step_slip ()
!
! Routine to hold the slippage of one integration step to run.step_slip_max planes of the
! field, in a run of more than one slice whose beam carries noise.
!
! The walk couples a field plane to the beam slices under it for one step and then moves
! the field by the step's slippage, dz (1 + aw^2) / (2 gamma0^2 lambda) wavelengths. Where
! that is r planes, a plane meets the beam of one plane in r and passes the rest. The
! window is then r sets of planes that exchange no light. Each set is a valid run at r
! times the spacing, but its slices carry the shot noise of 1/r of the electrons that the
! spacing holds, so the start-up power is r times too large. Measured on examples/sase at
! r of 2 and 3: 2.01 and 2.99 times the pulse energy at the end of the first undulator
! (docs/validation.md, val-step-slip). A quiet load with no shot noise has no noise to
! count too often and is accepted, with a line of the header's warnings.
!
! run%step_slip is set to the largest r of the FEL elements, 0 in a run of one slice. The
! comparison is fel_step_slip_over, which accepts every step that derive_slicing_and_step
! derives at the bound.
!-

subroutine check_step_slip ()

type (ele_struct), pointer :: ele_c
real(rp) slip_m, r, r_max, plane
integer ie_c, ie_max, n_step_min
logical noisy

!

run%step_slip = 0
if (nslice < 2) return

plane = real(max(1, ffield(1)%n_per), rp) * nint(fbeam%slice_spacing / fbeam%wavelength)
r_max = 0;  ie_max = 0
do ie_c = 1, branch%n_ele_track
  if (.not. is_fel(ie_c)) cycle
  ele_c => branch%ele(ie_c)
  slip_m = (1 + run%und_of(ie_c)%aw**2) / (2 * gamma0_ref**2 * wf%wavelength)
  r = slip_m * ele_c%value(l$) / max(1, nint(ele_c%value(num_steps$))) / plane
  if (r > r_max) then
    r_max = r;  ie_max = ie_c
  endif
enddo
run%step_slip = r_max

if (ie_max == 0) return
if (.not. fel_step_slip_over(run)) return

noisy = run%bparam%shot_noise .or. .not. run%bparam%quiet_start .or. run%bparam%beam_file /= '' .or. &
        run%bparam%load_mode == 'electrons'
if (.not. noisy) return

! The fewest whole steps of the element that the bound accepts, and their length.

ele_c => branch%ele(ie_max)
slip_m = (1 + run%und_of(ie_max)%aw**2) / (2 * gamma0_ref**2 * wf%wavelength)
n_step_min = ceiling(slip_m * ele_c%value(l$) / (run%global%step_slip_max * plane) - fel_step_tol$)
call out_io (s_error$, r_name, 'THE INTEGRATION STEP OF ' // trim(ele_c%name) // &
             ' SLIPS THE FIELD BY \f0.2\ PLANES, ABOVE run.step_slip_max = \f0.2\ .', &
             'A PLANE OF THE FIELD THEN MEETS THE BEAM OF ONE PLANE IN THAT MANY, AND A START FROM', &
             'NOISE IS TOO STRONG BY THE SAME FACTOR.' // trim(fel_noise_default_text(run)), &
             'POSSIBLE SOLUTION: ds_step AT OR BELOW \es11.4\ m ON THE ELEMENT, OR window.n_wavelength', &
             'AT OR ABOVE \i0\ . run.step_slip_max = 0 ACCEPTS THE STEP AS IT IS.', &
             r_array = [r_max, run%global%step_slip_max, ele_c%value(l$) / n_step_min], &
             i_array = [ceiling(r_max * nint(fbeam%slice_spacing / fbeam%wavelength) / &
                                run%global%step_slip_max - fel_step_tol$)])
err_flag = .true.

end subroutine check_step_slip

!------------------------------------------------------------------------------
!+
! Subroutine resolve_window_ele (locator, which, ix)
!
! Routine to resolve one tracking-window locator to a single tracked-element index,
! refused when it matches nothing or more than one element.
!-

subroutine resolve_window_ele (locator, which, ix)

type (ele_pointer_struct), allocatable :: eles(:)
character(*) locator, which
integer ix, n_loc
logical lerr

call lat_ele_locator (locator, lat, eles, n_loc, lerr)
if (lerr .or. n_loc == 0) then
  call out_io (s_error$, r_name, upcase(trim(which)) // ' MATCHES NO ELEMENT: ' // trim(locator))
  err_flag = .true.;  return
endif
if (n_loc > 1) then
  call out_io (s_error$, r_name, upcase(trim(which)) // ' MATCHES MORE THAN ONE ELEMENT: ' // trim(locator))
  err_flag = .true.;  return
endif
if (eles(1)%ele%ix_ele < 1 .or. eles(1)%ele%ix_ele > branch%n_ele_track) then
  call out_io (s_error$, r_name, upcase(trim(which)) // ' IS NOT A TRACKED ELEMENT: ' // trim(locator))
  err_flag = .true.;  return
endif
ix = eles(1)%ele%ix_ele

end subroutine resolve_window_ele

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine check_wake_window ()
!
! Routine to check the Bmad element wakes against the time window. Element sr wakes act
! across the whole window (manual sec-seamwake). All slices concatenate into one
! bunch in global window coordinates, and Bmad's wake machinery applies unmodified.
! The checks:
!   lr (multi-bunch) wakes are not supported.
!   A pseudomode wake whose z_max is shorter than the window would have Bmad kill the
!     bunch mid-run.
!   A z_long table narrower than the window would overflow its binning grid.
! This runs after the beam is built, since the window length is the subject.
! setup_fel_elements runs before it, since two_pol must precede the field.
!-

subroutine check_wake_window ()

type (ele_struct), pointer :: w
integer je

do je = 1, branch%n_ele_track
  w => pointer_to_wake_ele(branch%ele(je))
  if (.not. associated(w)) cycle
  if (allocated(w%wake%lr%mode)) then
    if (size(w%wake%lr%mode) > 0) then
      call out_io (s_error$, r_name, 'LR (MULTI-BUNCH) WAKES ARE NOT SUPPORTED;', &
                   'REMOVE THEM FROM: ' // trim(w%name))
      err_flag = .true.;  return
    endif
  endif
  if (w%wake%sr%z_max > 0 .and. size(fbeam%slice) * fbeam%slice_spacing > w%wake%sr%z_max) then
    call out_io (s_error$, r_name, 'THE TIME WINDOW IS LONGER THAN THIS ELEMENT''S SR WAKE', &
                 'Z_MAX CAN HANDLE: ' // trim(w%name))
    err_flag = .true.;  return
  endif
  if (w%wake%sr%z_long%dz > 0 .and. &
      size(fbeam%slice) * fbeam%slice_spacing > w%wake%sr%z_long%z0) then
    call out_io (s_error$, r_name, 'THE TIME WINDOW IS LONGER THAN THIS ELEMENT''S Z_LONG', &
                 'WAKE TABLE EXTENT Z0: ' // trim(w%name))
    err_flag = .true.;  return
  endif
enddo

end subroutine check_wake_window

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine setup_diagnostics ()
!
! Routine to set up the diagnostics (manual sec-stats). The dump-at lists are
! resolved through Bmad's own lat_ele_locator, which gives class::name syntax. The exact
! record and element-end counts are precomputed by replaying the walk's skip rule, so the
! stats arrays are sized once and never grown. An entry matching nothing is refused.
!-

subroutine setup_diagnostics ()

type (ele_pointer_struct), allocatable :: eles(:)
integer i, j, n_loc, nstep_r, istep_r, npiece_r
real(rp) comb_r, z_r, z_last_r, dz_r, z0_r
logical derr

!

allocate (run%dump_beam_here(0:branch%n_ele_track), run%dump_field_here(0:branch%n_ele_track))
dump_beam_here => run%dump_beam_here;  dump_field_here => run%dump_field_here
dump_beam_here = .false.;  dump_field_here = .false.

do i = 1, size(dump_beam_at)
  if (dump_beam_at(i) == '') cycle
  call lat_ele_locator (dump_beam_at(i), lat, eles, n_loc, derr)
  if (derr .or. n_loc == 0) then
    call out_io (s_error$, r_name, 'DUMP_BEAM_AT ENTRY MATCHES NO ELEMENT: ' // trim(dump_beam_at(i)))
    err_flag = .true.;  return
  endif
  do j = 1, n_loc
    if (eles(j)%ele%ix_ele >= 1 .and. eles(j)%ele%ix_ele <= branch%n_ele_track) &
                            dump_beam_here(eles(j)%ele%ix_ele) = .true.
  enddo
enddo

do i = 1, size(dump_field_at)
  if (dump_field_at(i) == '') cycle
  call lat_ele_locator (dump_field_at(i), lat, eles, n_loc, derr)
  if (derr .or. n_loc == 0) then
    call out_io (s_error$, r_name, 'DUMP_FIELD_AT ENTRY MATCHES NO ELEMENT: ' // trim(dump_field_at(i)))
    err_flag = .true.;  return
  endif
  do j = 1, n_loc
    if (eles(j)%ele%ix_ele >= 1 .and. eles(j)%ele%ix_ele <= branch%n_ele_track) &
                            dump_field_here(eles(j)%ele%ix_ele) = .true.
  enddo
enddo

! The record count replays the walk's skip rule, its window, its z arithmetic and the
! comb rule (fel_comb_take). So the stats arrays are sized exactly in every mode, and are
! never grown or padded.

comb_r = run%global%comb_ds_save
z_r = branch%ele(run%i_start - 1)%s
z_last_r = -1e30_rp
nrec_stats = 0
nend_stats = 0
run%n_int_piece = 0
run%n_int_ele = 0
if (fel_comb_take(comb_r, z_r, z_last_r, .false.)) nrec_stats = nrec_stats + 1
do i = run%i_start, run%i_end
  ele => branch%ele(i)
  wake_src => fel_interlude_wake (ele)
  if (fel_element_inert (ele, wake_src)) cycle
  nend_stats = nend_stats + 1
  if (is_fel(i)) then
    nstep_r = max(1, nint(ele%value(num_steps$)))
    dz_r = ele%value(l$) / nstep_r
    do istep_r = 1, nstep_r
      z_r = z_r + dz_r
      if (fel_comb_take(comb_r, z_r, z_last_r, istep_r == nstep_r)) nrec_stats = nrec_stats + 1
    enddo
  else

    ! The interlude pieces come from fel_interlude_pieces, which the walk reads too. An
    ! element short-range wake refuses the cut in the walk, so it refuses here. The z
    ! arithmetic is the walk's own in both branches, so the two reach the same positions
    ! bit for bit.

    npiece_r = 1
    if (.not. associated(wake_src)) npiece_r = &
                     fel_interlude_pieces(run%global%interlude_ds_step, ele%value(l$))
    run%n_int_piece = run%n_int_piece + npiece_r
    if (npiece_r > 1) run%n_int_ele = run%n_int_ele + 1
    if (npiece_r == 1) then
      z_r = z_r + ele%value(l$)
      if (fel_comb_take(comb_r, z_r, z_last_r, .true.)) nrec_stats = nrec_stats + 1
    else
      z0_r = z_r
      dz_r = ele%value(l$) / npiece_r
      do istep_r = 1, npiece_r
        z_r = z0_r + istep_r * dz_r
        if (fel_comb_take(comb_r, z_r, z_last_r, istep_r == npiece_r)) nrec_stats = nrec_stats + 1
      enddo
    endif
  endif
enddo

run%nrec_stats = nrec_stats;  run%nend_stats = nend_stats
call fel_stats_init (stats, nrec_stats, nend_stats, nslice, fbeam%p0c, two_pol, harmonics(2:n_harm))
stats%split_angle = run%split_angle

! The field's reduced projections, where the run asked for them. One entry per member and
! plane, named as the recorder fills them.

if (run%global%dump_reduced) then
  block
    character(12), allocatable :: rname(:)
    integer nred, k, ih, ngrid(3)
    nred = n_harm * merge(2, 1, two_pol)
    allocate (rname(nred))
    k = 0
    do ih = 1, n_harm
      k = k + 1
      write (rname(k), '(a, i0, a)') 'h', harmonics(ih), '_x'
      if (two_pol) then
        k = k + 1
        write (rname(k), '(a, i0, a)') 'h', harmonics(ih), '_y'
      endif
    enddo
    ! The grid is the built wavefront's and not the input file's: a derived grid or one read
    ! from a field file is what the projections are summed over.
    ngrid = wavefront_shape(run%ffield(1)%wf)
    call fel_stats_reduced_init (stats, ngrid(1), ngrid(2), rname)
  end block
endif
allocate (run%bdiag_arr(nslice), run%fpow_arr(nslice), run%fonax_arr(nslice))

end subroutine setup_diagnostics

end subroutine fel_setup_schedule

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_device_known (device_req) result (is_known)
!
! Routine to check run.device against the names in its set in the key table
! (fel_schema_mod), and refuse any other, listing them. The input file's value is refused
! there as it is read. This covers a program that sets the component itself.
! fel_setup_schedule calls it before it checks the configuration against the device, so a
! misspelt name is refused as a name and no message quotes it as a device.
!
! Input:
!   device_req -- character(*): run.device.
!
! Output:
!   is_known   -- logical: True if the name is one this tree knows.
!-

function fel_device_known (device_req) result (is_known)

type (fel_key_struct) key
character(*) device_req
logical is_known
character(*), parameter :: r_name = 'fel_device_known'

!

key = fel_schema_key('run.device')
is_known = fel_schema_allows(key, device_req)
if (.not. is_known) call out_io (s_error$, r_name, 'UNRECOGNIZED DEVICE: "' // trim(device_req) // '".', &
                                 'THE DEVICES ARE ' // fel_schema_values_text(key) // '.')

end function fel_device_known

end module fel_setup_mod
