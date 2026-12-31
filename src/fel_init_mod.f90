!+
! Module fel_init_mod
!
! The starting state of a run. fel_init_beam reads an openPMD dump of slices, or loads a
! beam_init bunch by load_mode: sampled, kept, or as single electrons, which are drawn from
! the description or from the particles of a bunch file. fel_init_wavefront reads an openPMD
! wavefront or generates the Gaussian seed, and adds the harmonic entries.
! Errors return through err_flag, and nothing here stops.
!-

module fel_init_mod

use fel_struct
use fel_io_mod
use fel_setup_mod
use beam_mod

implicit none

! The particles of a bunch file that the sampling window of the electrons mode holds where
! beam.electrons_window is unset (load_electrons_from_bunch). At 1000 candidates the width
! of the kernel at beam.electrons_smoothing = 1 is 0.27 of their rms.

integer, parameter :: fel_electrons_candidates$ = 1000

contains

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_init_beam (run, err_flag)
!
! Routine to build the beam. It reads an openPMD particle dump of slices (beam.file), or
! loads a beam_init bunch by load_mode (manual sec-loading). In the sample mode a
! described bunch takes the analytic generator. A file, beam.position_file, takes
! the resampler of fel_import_mod. In the keep mode every particle of the bunch stays as
! a beamlet of copies. In the electrons mode every electron of a described bunch is one
! particle (load_electrons). The electrons of a bunch file of macroparticles are drawn
! from it (load_electrons_from_bunch), and a bunch file of single electrons is kept as it is.
! The routine applies the beam-side check instruments
! (split_weights, swap_beam_xy) and sets run%nslice. One seed (run.ran_seed) governs
! generation, resampling and noise. Errors return through err_flag, and nothing here stops.
!
! Input:
!   run       -- fel_run_struct: Run state after fel_setup_lattice (needs %gamma0, %lat and
!                  the parsed beam inputs).
!
! Output:
!   run       -- fel_run_struct: Beam built (%fbeam, %nslice).
!   err_flag  -- logical: Set True if there is an error. False otherwise.
!-

subroutine fel_init_beam (run, err_flag)

type (fel_run_struct), target :: run
logical err_flag

type (lat_struct), pointer :: lat
type (branch_struct), pointer :: branch
type (fel_beam_struct), pointer :: fbeam
type (beam_init_struct), pointer :: beam_init
type (fel_resample_param_struct) resample
character(400) beam_file, write_genesis_dist, write_openpmd_file
character(16) load_mode
character(400) out_root
character(400) field_file(9)
logical quiet_start, shot_noise, gen_test_weights, resample_split_weights, skip_empty
logical split_weights, swap_beam_xy, err, electrons
type (fel_weight_draw_struct) weight_draw
integer beamlet_size, ran_seed, is, noise_method
real(rp) beamlet_min_electrons
real(rp) gamma0, lambda0, window_length, seed_power, seed_waist_size, grid_half_width
integer n_win
integer window_sample, grid_n_pts, npart_gen
real(rp) delgam_gen, tw_beta_x, tw_alpha_x, tw_beta_y, tw_alpha_y
character(*), parameter :: r_name = 'fel_init_beam'

!

err_flag = .false.
lat => run%lat
branch => lat%branch(0)
fbeam => run%fbeam
beam_init => run%beam_init
resample = run%resample
gamma0 = run%gamma0
beam_file = run%bparam%beam_file
write_genesis_dist = run%bparam%write_genesis_dist
write_openpmd_file = run%bparam%write_openpmd_file
load_mode = run%bparam%load_mode
quiet_start = run%bparam%quiet_start
beamlet_size = run%bparam%beamlet_size

! How the noise is imposed (docs/shot-noise.md).

noise_method = fel_noise_weight$
if (run%bparam%shot_noise_method == 'first_order') noise_method = fel_noise_first_order$

! Fewer beamlets in a slice of little charge is a rule about the kicks, so it acts only
! where a kick is imposed on beamlets this loader makes. The weight load counts electrons
! into every slice's beamlets, and a slice of few electrons loads few of them with no rule.

beamlet_min_electrons = 0
if (run%bparam%shot_noise .and. run%bparam%quiet_start .and. noise_method /= fel_noise_weight$) &
      beamlet_min_electrons = run%bparam%beamlet_min_electrons

! A slice with no charge is loaded with no particles in the sample mode, whatever the
! noise. beam.beamlet_min_electrons = 0 gives every slice the input file's count, and
! such a slice then has particles of zero weight.

skip_empty = run%bparam%beamlet_min_electrons > 0
shot_noise = run%bparam%shot_noise
gen_test_weights = run%bparam%gen_test_weights
resample_split_weights = run%bparam%resample_split_weights
split_weights = run%bparam%split_weights
swap_beam_xy = run%bparam%swap_beam_xy
ran_seed = run%global%ran_seed
out_root = run%global%out_root

! The electrons mode has one particle for every electron, each with its own phase, and
! no beamlets. The noise is the load's own and none is imposed. fel_setup_lattice has
! refused an input that set the keys of the beamlets or of the imposed noise.

electrons = (load_mode == 'electrons')
if (electrons) then
  quiet_start = .false.
  shot_noise = .false.
  beamlet_size = 1
endif
field_file = run%field_file
lambda0 = run%winit%lambda0
window_length = run%slicing%window_length
window_sample = run%slicing%n_wavelength

! A slice count states the window as well as a length does. Genesis input files use one or the
! other. Both together would have to be reconciled, so an input file giving both is refused.

if (run%slicing%n_slice > 0) then
  if (window_length > 0) then
    call out_io (s_error$, r_name, 'WINDOW.WINDOW_LENGTH AND WINDOW.N_SLICE BOTH STATE THE', &
                                   'WINDOW. GIVE ONE.')
    err_flag = .true.;  return
  endif
  window_length = run%slicing%n_slice * window_sample * lambda0
endif

! A flat current is Genesis's &beam current. The bunch's z structure is then not used.
! With no window it is the steady state of one slice. beam.current and
! beam.bunch_charge are two ways to say the same thing, so both is refused.

if (run%bparam%current > 0 .and. beam_init%bunch_charge > 0) then
  call out_io (s_error$, r_name, 'BEAM.CURRENT AND BEAM.BUNCH_CHARGE BOTH SET THE CHARGE.', &
                                 'GIVE ONE.')
  err_flag = .true.;  return
endif
grid_n_pts = run%winit%grid_n_pts
grid_half_width = run%winit%grid_half_width
seed_power = run%winit%seed_power
seed_waist_size = run%winit%seed_waist_size

! There is one reference energy and the lattice holds it: gamma0 = e_tot/m_e c^2 from
! the lattice header. It is never an input key.
! Note: A gamma0 input key once existed for symmetry with Genesis input files. A hand-rounded
! value disagreed with the lattice e_tot at 1.4e-9. The FEL physics then ran on one
! reference while Bmad's momenta were normalized by the other. The p0c check in the
! seam stopped the run mid-tracking.

if ((beam_file == '') .neqv. (field_file(1) == '')) then
  call out_io (s_error$, r_name, 'GIVE BOTH BEAM_FILE AND FIELD_FILE, OR NEITHER (TO GENERATE).')
  err_flag = .true.;  return
endif
if (run%global%continuation .and. beam_file == '') then
  call out_io (s_error$, r_name, 'run.continuation NEEDS beam.file AND field.file,', &
                                 'THE CHECKPOINT PAIR THE RUN CONTINUES FROM.')
  err_flag = .true.;  return
endif
if (field_file(1) == '' .and. any(field_file(2:) /= '')) then
  call out_io (s_error$, r_name, 'HARMONIC FIELD FILES NEED THE FUNDAMENTAL IN FIELD_FILE(1).')
  err_flag = .true.;  return
endif
if (beam_file /= '' .and. (beam_init%position_file /= '' .or. resample%use_beam_init)) then
  call out_io (s_error$, r_name, 'A BEAM ALREADY IN SLICES (beam.file) AND A BUNCH TO SLICE', &
                                 '(beam.position_file) ARE MUTUALLY EXCLUSIVE.')
  err_flag = .true.;  return
endif

! A charge is a current only over a length. A described bunch with a charge and no
! length, beam.sig_z = 0 and no GRID extent, is refused under every load. A steady state
! and a flat current are stated by beam.current.

if (beam_file == '' .and. beam_init%position_file == '' .and. beam_init%bunch_charge > 0 .and. &
    beam_init%sig_z <= 0 .and. upcase(beam_init%distribution_type(3)) /= 'GRID') then
  call out_io (s_error$, r_name, 'BEAM.BUNCH_CHARGE IS SET FOR A BUNCH WITH NO LENGTH: BEAM.SIG_Z = 0 AND NO', &
               'GRID EXTENT. A CHARGE WITH NO LENGTH HAS NO CURRENT.', &
               'POSSIBLE SOLUTION: STATE BEAM.CURRENT FOR A STEADY STATE OR A FLAT CURRENT,', &
               'OR GIVE THE BUNCH A LENGTH.')
  err_flag = .true.;  return
endif

if (beam_file /= '') then

  ! Check where the file was written, or what it lacks, before its format. A frame from
  ! inside a device is refused for where it was taken, whatever its layout. A
  ! continuation is refused for a missing checkpoint. So neither is told to convert a
  ! Genesis dump.

  if (run%global%continuation) then
    call fel_assert_checkpoint_present (beam_file, err)
  else
    call fel_assert_not_interior_frame (beam_file, 'BEAM_FILE', err)
  endif
  if (err) then
    err_flag = .true.;  return
  endif

  if (.not. file_is_openpmd(beam_file)) then
    call out_io (s_error$, r_name, 'BEAM FILE IS NOT openPMD: ' // trim(beam_file), &
                 'THIS TRACKER READS openPMD ONLY. CONVERT A GENESIS DUMP FIRST:', &
                 '  lucifer/tests/scripts/convert_genesis.py to-openpmd <in.par.h5> <out.beam.h5>')
    err_flag = .true.;  return
  endif

  ! An openPMD beam file carries the slice partition and not the radiation it was sliced
  ! on, so the input file states the window. A missing lambda0 is refused and not defaulted.
  ! A wrong wavelength rescales every phase in the run.
  if (lambda0 <= 0) then
    call out_io (s_error$, r_name, 'READING A BEAM DUMP NEEDS LAMBDA0 > 0.', &
                 'AN openPMD BEAM FILE CARRIES THE SLICE PARTITION AND NOT THE RADIATION', &
                 'IT WAS SLICED ON, SO THE INPUT FILE MUST STATE lambda0 AND window.n_wavelength.', &
                 'FILE: ' // trim(beam_file))
    err_flag = .true.;  return
  endif

  ! window_length states a window, so the file must match it. Without one, the file's
  ! own patch count is the window. That is the usual restart.
  n_win = -1
  if (window_length > 0 .and. window_sample > 0) &
                              n_win = nint(window_length / (window_sample * lambda0))
  call fel_read_openpmd_beam (fbeam, beam_file, gamma0, n_win, lambda0, &
                              window_sample * lambda0, branch%ele(0), err, &
                              continuation = run%global%continuation, ckpt = run%ckpt)
  if (err) then
    err_flag = .true.;  return
  endif
elseif (load_mode == 'keep' .or. (electrons .and. beam_init%position_file /= '')) then
  call keep_initial_state ()
  if (err_flag) return
elseif (beam_init%position_file /= '' .or. resample%use_beam_init) then
  call import_initial_state ()
  if (err_flag) return
else
  call generate_initial_state ()
  if (err_flag) return
endif

if (split_weights) call do_split_weights (fbeam)
run%nslice = size(fbeam%slice)

! Every load path ends here, and the labels are handed out once for all of them. A beam
! read from a dump keeps the labels the file carried. So a restart follows the same
! particles as the run before it.

call fel_assign_ids (fbeam)

! Check instrument (check_two_polarization.py's rotation identity): swap the beam's
! transverse planes after generation, (x,px) <-> (y,py).

if (swap_beam_xy) then
  do is = 1, run%nslice
    call swap_arrays (fbeam%slice(is)%x, fbeam%slice(is)%y)
    call swap_arrays (fbeam%slice(is)%px, fbeam%slice(is)%py)
  enddo
endif

!------------------------------------------------------------------------------
contains

!------------------------------------------------------------------------------
!+
! Subroutine generate_initial_state ()
!
! Routine to generate the beam from the beam_init description. This is the sample mode
! with no file (manual sec-loading). The transverse planes are matched Gaussians
! on the lattice Twiss, and the per-slice current is derived. With the quiet start the
! particles are beamlets on a uniform ponderomotive phase grid. Without it they are
! independent particles. Shot noise is imposed where asked.
!-

subroutine generate_initial_state ()

type (fel_slice_struct), pointer :: sl
integer, allocatable :: keep_w(:)
integer n_keep_w
real(rp) p0_mc, ks_l, eg_x, eg_y, u, v, x, xp, y, yp, gam, p_mc, beta, pz, theta0
real(rp) w_part, wsum, w2sum, n_lambda, n_eff
real(rp), allocatable :: theta_work(:), beta_work(:), cur_gen(:)
real(rp) nl_min, nl_max, neff_min, neff_max, floor_max, floor_nl
real(rp) spacing_gen, zlen_gen, s_i, q_slice, zbunch_gen, slip_gen, s_und, f_cover
real(rp), allocatable :: eslip(:), lcorr(:)
integer ncenter_gen, n_head_gen, s_int, s_chic
logical serr
type (fel_noise_tally_struct) tally
integer ib, im, ip, mbase, is_g, nslice_gen, rule, rule_seen, n_group_w, mb_s, n_s
integer, allocatable :: group_w(:)
logical flat_z
real(rp), parameter :: cover_tol = 1e-9_rp    ! Rounding of a length counted in slices.
character(*), parameter :: r_name = 'generate_initial_state'

!

if (lambda0 <= 0) then
  call out_io (s_error$, r_name, 'GENERATION NEEDS LAMBDA0 > 0 (REQUIRED BY DECISION; NOT DEFAULTED', &
                                 'FROM THE LATTICE RESONANCE -- THE FIRST UNDULATOR MAY BE OFF).')
  err_flag = .true.;  return
endif

call check_beam_init_contract ()

npart_gen = beam_init%n_particle
if (electrons) then
  ! The count of a slice is drawn from its charge (load_electrons).
elseif (npart_gen < 1 .or. beamlet_size < 1 .or. (quiet_start .and. mod(npart_gen, beamlet_size) /= 0)) then
  call out_io (s_error$, r_name, 'BEAM.N_PARTICLE (MACROPARTICLES PER SLICE HERE) MUST BE A', &
                                 'POSITIVE MULTIPLE OF BEAMLET_SIZE.')
  err_flag = .true.;  return
endif
if (beam_init%a_norm_emit <= 0 .or. beam_init%b_norm_emit <= 0) then
  call out_io (s_error$, r_name, 'BEAM.A_NORM_EMIT AND %B_NORM_EMIT MUST BE POSITIVE.')
  err_flag = .true.;  return
endif
if (beam_init%bunch_charge <= 0 .and. run%bparam%current <= 0) then
  call out_io (s_error$, r_name, 'THE CHARGE IS UNSTATED: SET BEAM.BUNCH_CHARGE FOR A BUNCH', &
                                 'WITH A Z STRUCTURE, OR BEAM.CURRENT FOR A FLAT ONE.')
  err_flag = .true.;  return
endif

! The Twiss comes from the lattice's beginning element, as e_tot does and as
! init_beam_distribution does on the import path. A lattice with none is refused.

tw_beta_x = branch%ele(0)%a%beta;  tw_alpha_x = branch%ele(0)%a%alpha
tw_beta_y = branch%ele(0)%b%beta;  tw_alpha_y = branch%ele(0)%b%alpha
if (tw_beta_x <= 0 .or. tw_beta_y <= 0) then
  call out_io (s_error$, r_name, 'THE LATTICE CARRIES NO BEGINNING TWISS (BEGINNING[BETA_A], ETC.);', &
                                 'THE GENERATED QUIET START IS MATCHED TO THE LATTICE, SO THE LATTICE MUST SAY.')
  err_flag = .true.;  return
endif
if (beam_init%sig_pz < 0 .or. seed_power < 0 .or. grid_n_pts < 3 .or. grid_half_width <= 0 .or. &
    window_sample < 1) then
  call out_io (s_error$, r_name, 'CHECK BEAM.SIG_PZ, SEED_POWER, GRID_N_PTS, GRID_HALF_WIDTH,', &
                                 'WINDOW.N_WAVELENGTH.')
  err_flag = .true.;  return
endif
if (seed_power > 0 .and. seed_waist_size <= 0) then
  call out_io (s_error$, r_name, 'SEED_WAIST_SIZE MUST BE POSITIVE WHEN SEED_POWER > 0.')
  err_flag = .true.;  return
endif

! The window and the per-slice current derive from the beam_init description
! (manual sec-loading). One bulk bunch is evaluated analytically at the slice
! centers. The default window holds every particle of the described bunch, and the
! line's slippage ahead of its head. So radiation that slips forward has somewhere to go
! before it leaves.
!
! A Gaussian has no last particle. Its extent is the length beyond which a slice would
! hold less than one electron. This rule scales with the charge, where a fixed number of
! sigmas does not. A flat bunch takes its grid's extent, in as many slices as contain it.
!
! window_length or n_slice overrides all of it, with a warning when it clips the bunch.
! A bunch with no length, sig_z = 0 and no grid extent, has the flat current of
! beam.current: the steady state of one slice, or a stated window at that current.

! beam.z_distribution takes RAN_GAUSS, a Gaussian bunch, or GRID, flat as Bmad's uniform,
! in any case. The key table refuses any other name as the input file is read.

flat_z = .false.
select case (upcase(beam_init%distribution_type(3)))
case ('', 'RAN_GAUSS')
case ('GRID')
  flat_z = .true.
end select

spacing_gen = window_sample * lambda0

if (flat_z) then
  zlen_gen = beam_init%grid(3)%x_max - beam_init%grid(3)%x_min
  if (zlen_gen <= 0) then
    call out_io (s_error$, r_name, 'A GRID (FLAT) Z-PLANE NEEDS BEAM.Z_MIN < %X_MAX.')
    err_flag = .true.;  return
  endif
elseif (beam_init%sig_z > 0) then

  ! The charge in a slice at s is Q spacing exp(-s^2/2 sig_z^2) / (sqrt(2 pi) sig_z).
  ! The length that holds every electron is where that falls to one electron's worth.
  ! A bunch too weak to put one electron in its peak slice has no such length. It gets
  ! eight sigmas.

  q_slice = beam_init%bunch_charge * spacing_gen / (sqrt(twopi) * beam_init%sig_z * e_charge)
  if (q_slice > 1) then
    zlen_gen = 2 * beam_init%sig_z * sqrt(2 * log(q_slice))
  else
    zlen_gen = 8 * beam_init%sig_z
  endif
else
  zlen_gen = 0                            ! No length: the current is beam.current.
endif

! A derived window holds the line's slippage ahead of the window head, which is its
! high-index end (manual sec-window), from the sum the walk's schedule takes
! (fel_setup_slippage), with the reference gamma the schedule uses. The record rotates
! one slice per n_wavelength wavelengths once 0.8 of a slice has accumulated, so
! nint(S / n_wavelength) slices never fall short of the rotations S wavelengths produce.
! A stated window sets its own headroom and gets none added.

p0_mc = sqrt(gamma0**2 - 1)
fbeam%p0c = p0_mc * m_electron
zbunch_gen = zlen_gen
slip_gen = 0
n_head_gen = 0
if (zlen_gen > 0 .and. window_length <= 0 .and. run%slicing%n_slice <= 0) then
  allocate (eslip(run%lat%branch(0)%n_ele_track), lcorr(run%lat%branch(0)%n_ele_track))
  call fel_setup_slippage (run, fel_gamma0(fbeam), lambda0, eslip, lcorr, s_und, s_int, s_chic, serr)
  if (serr) then
    err_flag = .true.;  return
  endif
  slip_gen = s_und + sum(eslip)
  n_head_gen = nint(slip_gen / window_sample)
endif
run%slip_headroom = slip_gen
run%n_headroom = n_head_gen

if (window_length > 0) then
  if (window_length < zlen_gen .and. run%bparam%current <= 0) then
    call out_io (s_warn$, r_name, 'window_length = \es10.3\ m CLIPS the described bunch (\es10.3\ m).', &
                 r_array = [window_length, zlen_gen])
  endif
  nslice_gen = max(1, nint(window_length / spacing_gen))
elseif (flat_z .and. run%bparam%current <= 0) then
  nslice_gen = max(1, ceiling(zbunch_gen / spacing_gen - cover_tol)) + n_head_gen
else
  nslice_gen = max(1, nint(zbunch_gen / spacing_gen)) + n_head_gen
endif

if (shot_noise .and. nslice_gen < 2) then
  call out_io (s_error$, r_name, 'SHOTNOISE NEEDS A TIME-DEPENDENT WINDOW, THE SAME RULE AS GENESIS.')
  err_flag = .true.;  return
endif
if (electrons .and. nslice_gen < 2) then
  call out_io (s_error$, r_name, 'beam.load_mode = "electrons" NEEDS A TIME-DEPENDENT WINDOW.', &
               'ONE PERIODIC SLICE OF ELECTRONS IS A BUNCH TRAIN AND NOT A BUNCH.')
  err_flag = .true.;  return
endif

mbase = npart_gen / beamlet_size
if (gen_test_weights .and. mod(mbase, 2) /= 0) then
  call out_io (s_error$, r_name, 'GEN_TEST_WEIGHTS NEEDS AN EVEN NUMBER OF BEAMLETS.')
  err_flag = .true.;  return
endif

delgam_gen = (p0_mc**2 / gamma0) * beam_init%sig_pz    ! beta0*p0_mc*sig_pz.

fbeam%phi0 = 0
fbeam%wavelength = lambda0
fbeam%slice_spacing = spacing_gen
fbeam%n_wavelength = window_sample
fbeam%s0 = 0
fbeam%beamlet_size = beamlet_size
fbeam%one4one = .false.

if (allocated(fbeam%slice)) deallocate(fbeam%slice)
allocate (fbeam%slice(nslice_gen), cur_gen(nslice_gen))

! The derived per-slice current. Where the input file states beam.current, that is used.
! It needs no z description and is Genesis's &beam current. Otherwise it comes from the
! bunch:
!   Flat:         I = Q*c/extent, times the fraction of the slice inside the extent.
!   Gaussian:     The profile at the slice centers, bunch centered in the window.

ncenter_gen = nslice_gen - n_head_gen   ! A derived window: the bunch low, the headroom at the head.
                                        ! A stated window centers the bunch it is given.

if (run%bparam%current > 0) then
  cur_gen = run%bparam%current
elseif (flat_z) then

  ! The slice at each end of the bunch has the charge of the part of it that the bunch
  ! covers, so that the currents sum to the charge of the bunch for any length. That
  ! charge is spread over the whole slice. A slice covered to within rounding has the full
  ! current to the last bit.

  cur_gen = 0
  do is_g = 1, nslice_gen
    s_i = (is_g - 1) * spacing_gen - (ncenter_gen - 1) * spacing_gen / 2
    f_cover = (min(s_i + spacing_gen / 2,  zbunch_gen / 2) - &
               max(s_i - spacing_gen / 2, -zbunch_gen / 2)) / spacing_gen
    if (f_cover < cover_tol) cycle
    if (f_cover > 1 - cover_tol) f_cover = 1
    cur_gen(is_g) = f_cover * (beam_init%bunch_charge * c_light / zbunch_gen)
  enddo
else
  do is_g = 1, nslice_gen
    s_i = (is_g - 1) * spacing_gen - (ncenter_gen - 1) * spacing_gen / 2
    cur_gen(is_g) = beam_init%bunch_charge * c_light / (sqrt(twopi) * beam_init%sig_z) * &
                    exp(-s_i**2 / (2 * beam_init%sig_z**2))
  enddo
endif

if (electrons) then
  call load_electrons (cur_gen, nslice_gen, p0_mc)
  return
endif

call ran_seed_put (ran_seed)

! The weight load counts the window's electrons once, so the loaded charge is the charge
! of these currents exactly.

call fel_weight_start (weight_draw, sum(cur_gen) * fbeam%slice_spacing / c_light, .false.)

ks_l = twopi / lambda0
eg_x = beam_init%a_norm_emit / p0_mc  ! Normalized emittance to geometric.
eg_y = beam_init%b_norm_emit / p0_mc

allocate (theta_work(npart_gen), beta_work(npart_gen))
rule_seen = 0
nl_min = huge(1.0_rp); nl_max = 0; neff_min = huge(1.0_rp); neff_max = 0; floor_max = 0

do is_g = 1, nslice_gen
  sl => fbeam%slice(is_g)

  ! The slice's beamlets, mb_s, and its particles, n_s. They are the input file's counts
  ! unless the slice holds too few electrons for them (fel_beamlet_count). The weight
  ! follows, so the slice's charge is the same either way.

  mb_s = mbase
  if (quiet_start) mb_s = fel_beamlet_count (cur_gen(is_g) * fbeam%slice_spacing / (c_light * e_charge), &
                                             mbase, beamlet_min_electrons)
  n_s = merge(mb_s * beamlet_size, npart_gen, quiet_start)

  ! A slice with no charge has no particles, with the noise or without it, unless
  ! beam.beamlet_min_electrons = 0 asks for one count in every slice.

  if (skip_empty .and. cur_gen(is_g) <= 0) n_s = 0
  if (n_s == 0) then
    call fel_slice_reallocate (sl, 1)
    sl%n = 0
    sl%m_ind = 1
    nl_min = 0
    cycle
  endif

  call fel_slice_reallocate (sl, n_s)
  sl%n = n_s
  w_part = cur_gen(is_g) * fbeam%slice_spacing / (c_light * n_s)

  ! Quiet start: mbase base samples, each replicated at beamlet_size equally spaced
  ! ponderomotive phases. theta0 is spread on a uniform grid within one beamlet spacing.
  ! So bunching harmonics below beamlet_size vanish to roundoff. Weights and coordinates
  ! follow the Genesis chart's map: z = beta*theta/ks with phi0 = 0, and
  ! weight = I*slice_spacing/(c*npart). theta and beta are held in work arrays so the
  ! noise can kick the phases before the z conversion.

  ! Without the quiet start there are no beamlets. Every particle draws its own five
  ! coordinates and its own phase. The load then has macroparticle noise at every
  ! harmonic, as a real bunch does. mbase then counts particles and not beamlets.

  ip = 0
  do ib = 1, merge(mb_s, npart_gen, quiet_start)
    call ran_gauss (u);  call ran_gauss (v)
    x  = sqrt(eg_x * tw_beta_x) * u
    xp = sqrt(eg_x / tw_beta_x) * (v - tw_alpha_x * u)
    call ran_gauss (u);  call ran_gauss (v)
    y  = sqrt(eg_y * tw_beta_y) * u
    yp = sqrt(eg_y / tw_beta_y) * (v - tw_alpha_y * u)

    call ran_gauss (u)
    gam = gamma0 + delgam_gen * u
    p_mc = sqrt(gam**2 - 1)
    beta = p_mc / gam
    pz = (p_mc - p0_mc) / p0_mc

    if (quiet_start) then

      theta0 = (ib - 0.5_rp) * twopi / (beamlet_size * mb_s)
      do im = 0, beamlet_size - 1
        ip = ip + 1
        theta_work(ip) = theta0 + im * twopi / beamlet_size
        beta_work(ip) = beta
        sl%x(ip) = x;   sl%px(ip) = xp
        sl%y(ip) = y;   sl%py(ip) = yp
        sl%pz(ip) = pz
        sl%weight(ip) = w_part
      enddo
    else
      call ran_uniform (u)
      ip = ip + 1
      theta_work(ip) = twopi * window_sample * u
      beta_work(ip) = beta
      sl%x(ip) = x;   sl%px(ip) = xp
      sl%y(ip) = y;   sl%py(ip) = yp
      sl%pz(ip) = pz
      sl%weight(ip) = w_part
    endif
  enddo

  ! A slice of several wavelengths holds the charge of all of them, so its macroparticles
  ! stand over all its periods, on one even grid (fel_slice_fill). The phases above are
  ! those of a slice of one wavelength, which is as it was.

  if (quiet_start .and. window_sample > 1) call fel_slice_fill (mb_s, beamlet_size, window_sample, theta_work)

  ! Check knob, and not a physics input: alternate beamlet weights 0.25x/1.75x. The
  ! charge is preserved, and the weight is uniform within each beamlet so the quiet
  ! cancellation is untouched. This exercises every weighted-noise path. A slice-uniform
  ! electron count used where the beamlet's charge belongs would mis-set <|b|^2> by 56
  ! percent ((0.25^2 + 1.75^2)/2 = 1.56). The beamlets are weighted in pairs, so a slice
  ! with an odd count leaves its last beamlet at the mean weight.

  if (gen_test_weights) then
    do ib = 1, 2 * (mb_s / 2)
      sl%weight((ib-1)*beamlet_size+1 : ib*beamlet_size) = &
              sl%weight((ib-1)*beamlet_size+1 : ib*beamlet_size) * (1 + 0.75_rp * (-1)**ib)
    enddo
  endif

  ! Noise bookkeeping per slice (manual sec-noise): real electrons
  ! N_lambda = charge/e, and effective macroparticle number N_eff = (sum w)^2/sum w^2.

  wsum = sum(sl%weight(1:n_s))
  w2sum = sum(sl%weight(1:n_s)**2)
  n_lambda = wsum / e_charge
  n_eff = wsum**2 / w2sum
  nl_min = min(nl_min, n_lambda);  nl_max = max(nl_max, n_lambda)
  neff_min = min(neff_min, n_eff); neff_max = max(neff_max, n_eff)

  ! Zero-current slices (Gaussian tails, outside a flat extent) carry no noise. This is
  ! Genesis's zero-current skip, shared with the import.

  if (shot_noise .and. wsum > 0) then

    ! fel_impose_noise, shared by every loader, finds the quiet floor and imposes the
    ! noise. The groups here are beamlets, so fel_fawley_noise runs. Its draw order is
    ! two ran_uniform per harmonic per beamlet, which the recorded levels assume.

    call fel_impose_noise (sl, theta_work, n_s, quiet_start, beamlet_size, grid_half_width, &
                           grid_n_pts, is_g, noise_method, weight_draw, tally, rule, floor_nl, err_flag)
    if (err_flag) return
    rule_seen = max(rule_seen, rule)
    floor_max = max(floor_max, floor_nl)
    if (mb_s < mbase) tally%n_slice_thin = tally%n_slice_thin + 1

    ! Under the weight load a beamlet none of whose copies drew an electron is not loaded.

    if (noise_method == fel_noise_weight$) then
      call fel_loaded_beamlets (sl%weight, n_s, beamlet_size, keep_w, n_keep_w)
      if (n_keep_w < n_s) then
        sl%x(1:n_keep_w) = sl%x(keep_w(1:n_keep_w));    sl%px(1:n_keep_w) = sl%px(keep_w(1:n_keep_w))
        sl%y(1:n_keep_w) = sl%y(keep_w(1:n_keep_w));    sl%py(1:n_keep_w) = sl%py(keep_w(1:n_keep_w))
        sl%pz(1:n_keep_w) = sl%pz(keep_w(1:n_keep_w));  sl%weight(1:n_keep_w) = sl%weight(keep_w(1:n_keep_w))
        theta_work(1:n_keep_w) = theta_work(keep_w(1:n_keep_w))
        beta_work(1:n_keep_w) = beta_work(keep_w(1:n_keep_w))
        n_s = n_keep_w
        sl%n = n_s
        tally%n_slice_thin = tally%n_slice_thin + 1
      endif
      if (n_s == 0) then
        sl%m_ind = 1
        cycle
      endif
    endif
  endif

  ! The slice's independent transverse samples: the beamlets, or every particle alone.

  if (quiet_start) then
    sl%m_ind = fel_m_ind (sl, beamlet_groups(n_s, beamlet_size), n_s / beamlet_size)
  else
    call fel_transverse_groups (sl, group_w, n_group_w)
    sl%m_ind = fel_m_ind (sl, group_w, n_group_w)
  endif

  ! To the stored chart: z = beta*theta/ks with phi0 = 0, beta of the base sample.

  do ip = 1, n_s
    sl%z(ip) = beta_work(ip) * theta_work(ip) / ks_l
  enddo
enddo

deallocate (theta_work, beta_work)

if (shot_noise) then
  if (quiet_start) then
    call fel_report_noise (rule_seen, floor_max, tally, beamlet_min_electrons)
  else
    call fel_report_noise (rule_seen, floor_max, tally)
  endif
  call out_io (s_info$, r_name, '  N_lambda per slice: \es10.3\ to \es10.3\ ', &
               '  N_eff per slice:    \es10.3\ to \es10.3\ ', &
               r_array = [nl_min, nl_max, neff_min, neff_max])
endif

end subroutine generate_initial_state

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine load_electrons (cur, n_slice_e, p0_mc)
!
! Routine for load_mode = "electrons" from a described bunch (manual sec-loading).
! Every electron of the bunch is one particle. The charge of the window is counted as the
! nearest whole number of electrons, as the weight load counts it (fel_weight_start), and
! each particle has the window's charge over that number, which is e to one part in twice
! the count. The loaded charge is then the window's exactly.
!
! The counts of the slices are one multinomial draw, taken in order from the program's
! random stream: a slice takes a binomial share of the electrons not yet given, by its
! share of the charge not yet loaded. An electron then draws its four transverse
! coordinates from the matched Gaussian, its energy from the Gaussian of beam.sig_pz and
! its phase evenly over the wavelengths of its slice. No two electrons share a coordinate,
! so the bunching of a slice of N electrons has the mean square 1/N at every harmonic,
! and nothing is imposed.
!
! Each slice draws from a random state of its own, seeded on the run's seed and the
! slice's index. The slices are filled in threads, and the load is the same at any thread
! count.
!
! Input:
!   cur(:)    -- real(rp): The current of each slice [A].
!   n_slice_e -- integer: Slices.
!   p0_mc     -- real(rp): Reference momentum p0/(m_e c).
!-

subroutine load_electrons (cur, n_slice_e, p0_mc)

type (fel_slice_struct), pointer :: sl
type (random_state_struct), allocatable :: state(:)
type (random_state_struct) state_saved
real(rp) cur(:), p0_mc
real(rp), allocatable :: n_e(:)
real(rp) q_total, q_unit, q_left, q_slice, n_left, n_total, ks_l, eg_x, eg_y, delgam
real(rp) u, v, gam, p_mc
integer n_slice_e, is_e, ip, n_s, seed_now
character(*), parameter :: r_name = 'load_electrons'

!

q_total = sum(cur) * fbeam%slice_spacing / c_light
if (q_total <= 0) then
  call out_io (s_error$, r_name, 'THE WINDOW HOLDS NO CHARGE.')
  err_flag = .true.;  return
endif
n_total = max(1.0_rp, anint(q_total / e_charge))
q_unit = q_total / n_total

! The random state of each slice. ran_seed_put seeds the state of this thread, which is
! then copied. The seed in force is read back, since run.ran_seed = 0 takes one from the
! clock. The program's own stream is put back for the counts.

call ran_seed_put (ran_seed)
call ran_seed_get (seed_now)
allocate (state(n_slice_e), n_e(n_slice_e))
do is_e = 1, n_slice_e
  call ran_seed_put (slice_seed(seed_now, is_e))
  call ran_default_state (get_state = state(is_e))
enddo
call ran_seed_put (seed_now)

! One Gaussian number is drawn here so that the tables of the converter are made before
! the threads start.

state_saved = state(1)
call ran_gauss (u, state_saved)

! The counts. The last slice with charge takes what is left.

n_left = n_total
q_left = q_total
do is_e = 1, n_slice_e
  q_slice = cur(is_e) * fbeam%slice_spacing / c_light
  if (q_slice <= 0 .or. n_left <= 0) then
    n_e(is_e) = 0
  elseif (q_left - q_slice <= 1e-12_rp * q_total) then
    n_e(is_e) = n_left
  else
    n_e(is_e) = fel_ran_binomial (n_left, q_slice / q_left)
  endif
  n_left = n_left - n_e(is_e)
  q_left = q_left - q_slice
enddo

! A slice's arrays are indexed by a default integer.

if (maxval(n_e) > 0.9_rp * huge(1)) then
  call out_io (s_error$, r_name, 'A SLICE WOULD HOLD \es10.3\ ELECTRONS, MORE THAN A SLICE CAN INDEX.', &
               'POSSIBLE SOLUTION: A SMALLER window.n_wavelength.', r_array = [maxval(n_e)])
  err_flag = .true.;  return
endif

ks_l = twopi / lambda0
eg_x = beam_init%a_norm_emit / p0_mc
eg_y = beam_init%b_norm_emit / p0_mc
delgam = (p0_mc**2 / gamma0) * beam_init%sig_pz

! The fill. A slice is allocated with room for the particles that migrate into it, so
! that the first arrival does not copy the slice.

!$omp parallel do schedule(dynamic) default(shared) private(is_e, sl, n_s, ip, u, v, gam, p_mc)
do is_e = 1, n_slice_e
  sl => fbeam%slice(is_e)
  n_s = nint(n_e(is_e))
  call fel_slice_reallocate (sl, n_s + n_s / 16 + 16)
  sl%n = n_s
  sl%m_ind = max(1, n_s)
  do ip = 1, n_s
    call ran_gauss (u, state(is_e));  call ran_gauss (v, state(is_e))
    sl%x(ip)  = sqrt(eg_x * tw_beta_x) * u
    sl%px(ip) = sqrt(eg_x / tw_beta_x) * (v - tw_alpha_x * u)
    call ran_gauss (u, state(is_e));  call ran_gauss (v, state(is_e))
    sl%y(ip)  = sqrt(eg_y * tw_beta_y) * u
    sl%py(ip) = sqrt(eg_y / tw_beta_y) * (v - tw_alpha_y * u)
    call ran_gauss (u, state(is_e))
    gam = gamma0 + delgam * u
    p_mc = sqrt(gam**2 - 1)
    sl%pz(ip) = (p_mc - p0_mc) / p0_mc

    ! To the stored chart: z = beta theta / ks with phi0 = 0.

    call ran_uniform (u, state(is_e))
    sl%z(ip) = (p_mc / gam) * (twopi * window_sample * u) / ks_l
    sl%weight(ip) = q_unit
  enddo
enddo
!$omp end parallel do

fbeam%beamlet_size = 1
fbeam%one4one = .true.

call out_io (s_info$, r_name, 'Loaded \es14.7\ electrons, one particle each, in \i0\ slices.', &
             '  Electrons per slice: \es10.3\ to \es10.3\ ', &
             r_array = [n_total, minval(n_e), maxval(n_e)], i_array = [n_slice_e])

end subroutine load_electrons

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine load_electrons_from_bunch (bp)
!
! Routine for load_mode = "electrons" from a bunch file whose particles are macroparticles
! (manual sec-loading, docs/electrons-mode.md). The file supplies a distribution, and
! every electron of the bunch is drawn from it as one particle. The method is the
! smoothed bootstrap with the variance correction of B. W. Silverman, "Density Estimation
! for Statistics and Data Analysis" (1986), section 6.4.1, taken slice by slice.
!
! The candidates of a slice are the particles of the file whose arrival time is within
! half a sampling window of the slice's center. The charge of a slice is in proportion to
! the charge of its candidates, and the counts of the slices are one multinomial draw with
! the charge of the bunch held, as load_electrons draws them.
!
! An electron takes a candidate with probability in proportion to its charge. Its five
! coordinates x, px, y, py and pz are
!   u = m + b t + c (r + h L g) / sqrt(1 + h^2).
! r is the candidate's residual about a weighted linear fit of each coordinate of the
! candidates against the arrival time, b is the slope of that fit and t is the arrival
! time of the electron from the center of its slice, which its phase gives. m is the mean
! of the slice, from the value a of that fit at the slice's center. The value of a line
! fitted over a window of length W is the mean of the coordinate over the window. Where
! the mean of the coordinate along the bunch is f, with the second derivative f'', the
! value a is f + f'' W^2 / 24, and the mean over a slice of length d is
! f + f'' d^2 / 24. The amplitude of a modulation of wavenumber k is multiplied by
! sin(k W / 2) / (k W / 2) in the one and by sin(k d / 2) / (k d / 2) in the other. The
! second difference of a over the windows centered one window length before and after the
! slice, a_hi - 2 a + a_lo, is f'' W^2 to the same order, so
!   m = a - (1 - d^2 / W^2) (a_hi - 2 a + a_lo) / 24
! is the mean over the slice with an error of the fourth order: the amplitude of m over
! that of the mean over the slice is 1 - (1 - d^2 / W^2) (9 - d^2 / W^2) (k W)^4 / 1920.
! For a window of one slice a is the mean over the slice and m = a. The standard error of
! m is at most 1.085 times that of a. A fit of the second degree over the window removes
! the same term with 1.5 times the standard error of a, and lowered the gain of a bunch
! with no such variation. The difference is not removed where a neighboring window holds
! fewer than three particles.
!
! L is the Cholesky factor of the weighted covariance S of the residuals, g is
! five unit Gaussian numbers and h is the width of the kernel. The fit takes the mean and
! the slope from the n candidates, which leaves the covariance of the residuals low by
! (n - 2) / n in the mean. The term b t gives a slice of length d the covariance
! b b^T d^2 / 12, which is that of the variation of the mean along the slice with, in the
! mean, the part q / n of the covariance of the residuals from the statistical error of b,
! where q = d^2 / (12 var), var being the variance of the arrival times of the candidates,
! and q = d^2 / W^2 for a window filled evenly. c^2 = (n - q) / (n - 2) removes both, so
! that the covariance of the electrons of a slice, c^2 S + b b^T d^2 / 12 for any h, is in
! the mean that of the bunch over the slice. The linear fit keeps a correlation with the
! arrival time, an energy chirp among them, out of the spread of the slice beyond its own
! length: without it the chirp across the window would be loaded as energy spread. Where
! q > n / 2, the candidates lie within a small part of the slice and do not determine the
! slope over it. The term b t is then left out, and c^2 = n / (n - 2).
!
! h is Silverman's rule for one coordinate, (4 / (3 n))^(1/5) for n candidates, times
! beam.electrons_smoothing. n is the candidates' effective number, (sum w)^2 / sum w^2.
! The rule for five coordinates, of the power -1/9, is 0.44 at 1000 candidates and rounds
! the edges of a profile that is not Gaussian. A width from the distance to a neighbor
! gave a Gaussian a kurtosis of 3.3.
!
! beam.electrons_smoothing is 0 by default, so that h = 0 and an electron has the residual
! of a candidate. The kernel has the covariance S of all the candidates of the window.
! Where the candidates are a core of covariance S_c with a halo, and S = q S_c, an
! electron that takes a candidate of the core is drawn from the covariance
! S_c (1 + q h^2) / (1 + h^2), which exceeds that of the core for q > 1. The Gaussian
! numbers are drawn at h = 0 as well, so that a seed takes the same candidates and the
! same phases at every width.
!
! The sampling window is beam.electrons_window. Unset, it is the shortest length that holds
! fel_electrons_candidates$ particles of the file, which is that length where the bunch is
! densest, and at most the cooperation length there, since the radiation slips a
! cooperation length in a gain length and averages the beam over it. It is at least one
! slice. A longer window averages the current of the densest part of the bunch over more
! than its particles require. The median over the particles of the length that holds the
! number is set by the long part of a bunch whose current has a narrow maximum, and a
! window of that length lowers the maximum. A file with fewer particles than that in a
! cooperation length, or in all, is loaded with a warning that states the number. A stated
! window shorter than a slice is refused, since the particles between the windows of two
! slices would enter no draw.
!
! An electron's phase is uniform over the wavelengths of its slice. Each slice draws from a
! random state of its own, as in load_electrons, and the slices are filled in threads.
! The candidate of an electron is found by a search of the cumulative charge, of a number
! of steps that grows as the logarithm of the candidates.
!
! Note: Genesis4 under one4one sets a slice's count to round(I lambda sample / e), with no
! draw, and enlarges the candidates with addParticles, which searches every candidate for
! every new particle (SDDSBeam::init). The counts here are drawn.
!
! Input:
!   bp -- bunch_struct: The bunch of the file.
!-

subroutine load_electrons_from_bunch (bp)

type (bunch_struct), target :: bp
type (coord_struct), pointer :: cp
type (fel_slice_struct), pointer :: sl
type (fel_und_struct), pointer :: und
type (random_state_struct), allocatable :: state(:)
type (random_state_struct) state_saved
real(rp), allocatable :: s(:), w(:), cw(:), u(:,:), s_in(:), n_e(:), q_win(:)
real(rp) p0_mc, ks_l, spacing_k, smin, ttotal, offset, s_first, s_c, win, win_n, len_s, l_coop, rho
real(rp) q_in, q_total, q_unit, q_left, q_slice, n_left, n_total, cur, sig, fc, wsum, xm, ym
real(rp) m_c(5), m_lo(5), m_hi(5), m_s(5), slope(5), slope_in(5), chol(5,5), g(5), kick(5), r(5)
real(rp) n_eff, grow, h, h_peak
real(rp) shrink, uu, pick
real(rp) p_mc, gam
integer, allocatable :: indx(:), ix_live(:), i_lo(:), i_hi(:)
integer m, nslice_k, ip, i, j, k, is_e, n_s, lo, hi, mid, seed_now, je, je_first, j_peak, n_out, n_peak, pass
logical derived, fit_lo, fit_hi
character(*), parameter :: r_name = 'load_electrons_from_bunch'

! The live particles in the order of their arrival time, tau = -z/beta, with the five
! coordinates as a slice stores them.

m = count(bp%particle%state == alive$)
allocate (s_in(m), indx(m), ix_live(m), s(m), w(m), cw(0:m), u(5,m))
p0_mc = sqrt(gamma0**2 - 1)
ks_l = twopi / lambda0
i = 0
do ip = 1, size(bp%particle)
  cp => bp%particle(ip)
  if (cp%state /= alive$) cycle
  i = i + 1
  ix_live(i) = ip
  p_mc = (1 + cp%vec(6)) * cp%p0c / m_electron
  s_in(i) = -cp%vec(5) * sqrt(p_mc**2 + 1) / p_mc
enddo
call indexer (s_in, indx)
cw(0) = 0
do i = 1, m
  cp => bp%particle(ix_live(indx(i)))
  p_mc = (1 + cp%vec(6)) * cp%p0c / m_electron
  s(i) = s_in(indx(i))
  w(i) = cp%charge
  cw(i) = cw(i-1) + w(i)
  u(1,i) = cp%vec(1);  u(2,i) = cp%vec(2) * cp%p0c / (m_electron * p0_mc)
  u(3,i) = cp%vec(3);  u(4,i) = cp%vec(4) * cp%p0c / (m_electron * p0_mc)
  u(5,i) = (p_mc - p0_mc) / p0_mc
enddo
deallocate (s_in, indx, ix_live)

! The slices, as the keep mode places them: the extent of the bunch from its earliest
! particle, or the stated window with the bunch centered in it.

smin = s(1)
ttotal = s(m) - smin
spacing_k = window_sample * lambda0
if (run%slicing%n_slice > 0) then
  nslice_k = run%slicing%n_slice
elseif (window_length > 0) then
  nslice_k = max(1, nint(window_length / spacing_k))
else
  nslice_k = max(1, ceiling(ttotal / spacing_k - 1e-9_rp))
endif
offset = (nslice_k * spacing_k - ttotal) / 2
if (run%slicing%n_slice <= 0 .and. window_length <= 0) offset = 0
s_first = smin - offset

! The sampling window. The length that holds the target number of particles is the
! shortest distance from a particle to the one that number after it.

derived = (run%bparam%electrons_window <= 0)
win = run%bparam%electrons_window

! A stated window shorter than a slice would leave the particles between the windows of
! two slices out of every draw. The tolerance admits a window stated as one slice.

if (.not. derived .and. win < spacing_k * (1 - 1e-9_rp)) then
  call out_io (s_error$, r_name, 'BEAM.ELECTRONS_WINDOW = \es10.3\ M IS SHORTER THAN A SLICE, \es10.3\ M,', &
               'AND THE PARTICLES OF THE FILE BETWEEN THE WINDOWS OF TWO SLICES WOULD ENTER NO DRAW.', &
               'POSSIBLE SOLUTION: STATE A LENGTH OF AT LEAST ONE SLICE, OR REMOVE THE KEY.', &
               r_array = [win, spacing_k])
  err_flag = .true.;  return
endif
l_coop = 0;  rho = 0;  n_peak = 0;  win_n = 0
if (derived) then
  win_n = ttotal
  do i = 1, m - fel_electrons_candidates$
    win_n = min(win_n, s(i + fel_electrons_candidates$) - s(i))
  enddo
  win_n = max(win_n, spacing_k)

  ! The stretch of that length with the most charge gives the current and the beam size
  ! of the one-dimensional Pierce parameter, in the form of fel_pierce_of_beam. Where the
  ! cooperation length is the shorter, the current of the stretch is a mean below the peak
  ! of the bunch. The stretch is then shortened to the cooperation length and the two are
  ! evaluated again, in three passes at most.

  je_first = 0
  do je = 1, branch%n_ele_track
    if (run%is_fel(je)) then
      je_first = je
      exit
    endif
  enddo

  len_s = win_n
  do pass = 1, 3
    lo = 1;  hi = 1;  cur = 0;  j_peak = 1
    do i = 1, m
      do while (s(lo) < s(i) - 0.5_rp * len_s)
        lo = lo + 1
      enddo
      do while (hi < m)
        if (s(hi+1) > s(i) + 0.5_rp * len_s) exit
        hi = hi + 1
      enddo
      if (cw(hi) - cw(lo-1) > cur) then
        cur = cw(hi) - cw(lo-1);  j_peak = i
      endif
    enddo
    call window_bounds (s, s(j_peak), len_s, lo, hi)
    wsum = cw(hi) - cw(lo-1)
    cur = wsum * c_light / len_s
    xm = sum(w(lo:hi) * u(1,lo:hi)) / wsum
    ym = sum(w(lo:hi) * u(3,lo:hi)) / wsum
    sig = sqrt(0.5_rp * (sum(w(lo:hi) * (u(1,lo:hi) - xm)**2) + sum(w(lo:hi) * (u(3,lo:hi) - ym)**2)) / wsum)

    if (je_first == 0 .or. sig <= 0) exit
    und => run%und_of(je_first)
    fc = fel_und_coupling (und, 1)
    if (und%ku <= 0 .or. fc == 0) exit
    rho = ((cur / (4 * pi * m_electron / (mu_0_vac * c_light))) * fc**2 / &
           (8 * gamma0**3 * sig**2 * und%ku**2)) ** (1.0_rp / 3.0_rp)
    l_coop = lambda0 / (4 * pi * rho)
    if (max(l_coop, spacing_k) >= len_s) exit
    len_s = max(l_coop, spacing_k)
  enddo

  win = win_n
  if (l_coop > 0) win = min(win_n, max(l_coop, spacing_k))
  run%bparam%electrons_window = win
  call fel_schema_mark (run, 'beam.electrons_window', fel_origin_derived$)
  call window_bounds (s, s(j_peak), win, lo, hi)
  n_peak = hi - lo + 1
  if (win < win_n) then
    call out_io (s_warn$, r_name, 'The bunch file holds \i0\ particles in the cooperation length ' // &
                 '\es10.3\ m at rho = \es10.3\ ,', 'where the bunch is densest. The distribution of a slice ' // &
                 'is drawn from that many, and a sampling window', 'of \i0\ particles would be \es10.3\ m long.', &
                 i_array = [n_peak, fel_electrons_candidates$], r_array = [l_coop, rho, win_n])
  elseif (m <= fel_electrons_candidates$) then
    call out_io (s_warn$, r_name, 'The bunch file holds \i0\ particles, fewer than the \i0\ of a sampling window.', &
                 'The window is the length of the bunch, \es10.3\ m, and the distribution of a slice is drawn', &
                 'from the particles within it.', &
                 i_array = [m, fel_electrons_candidates$], r_array = [win])
  endif
endif

! The candidates of each slice, strictly inside the window about the slice's center, and
! their charge.

allocate (i_lo(nslice_k), i_hi(nslice_k), q_win(nslice_k), n_e(nslice_k))
do is_e = 1, nslice_k
  call window_bounds (s, s_first + (is_e - 0.5_rp) * spacing_k, win, i_lo(is_e), i_hi(is_e))
  q_win(is_e) = cw(i_hi(is_e)) - cw(i_lo(is_e) - 1)
enddo

! The charge of the load is that of the particles inside the slices. A stated window may
! leave particles out, which are counted in a warning as the keep mode counts them.

call window_bounds (s, s_first + 0.5_rp * nslice_k * spacing_k, nslice_k * spacing_k * (1 + 1e-12_rp), lo, hi)
q_in = cw(hi) - cw(lo-1)
n_out = m - (hi - lo + 1)
if (run%slicing%n_slice <= 0 .and. window_length <= 0) then
  q_in = cw(m);  n_out = 0
endif
if (n_out > 0) then
  call out_io (s_warn$, r_name, '\i0\ particles fall outside the stated window, and their charge is not loaded.', &
               i_array = [n_out])
endif
q_total = sum(q_win)
if (q_in <= 0 .or. q_total <= 0) then
  call out_io (s_error$, r_name, 'THE WINDOW HOLDS NO CHARGE.')
  err_flag = .true.;  return
endif
n_total = max(1.0_rp, anint(q_in / e_charge))
q_unit = q_in / n_total

! The random state of each slice and the counts, as in load_electrons.

call ran_seed_put (ran_seed)
call ran_seed_get (seed_now)
allocate (state(nslice_k))
do is_e = 1, nslice_k
  call ran_seed_put (slice_seed(seed_now, is_e))
  call ran_default_state (get_state = state(is_e))
enddo
call ran_seed_put (seed_now)
state_saved = state(1)
call ran_gauss (uu, state_saved)

n_left = n_total
q_left = q_total
do is_e = 1, nslice_k
  q_slice = q_win(is_e)
  if (q_slice <= 0 .or. n_left <= 0) then
    n_e(is_e) = 0
  elseif (q_left - q_slice <= 1e-12_rp * q_total) then
    n_e(is_e) = n_left
  else
    n_e(is_e) = fel_ran_binomial (n_left, q_slice / q_left)
  endif
  n_left = n_left - n_e(is_e)
  q_left = q_left - q_slice
enddo

if (maxval(n_e) > 0.9_rp * huge(1)) then
  call out_io (s_error$, r_name, 'A SLICE WOULD HOLD \es10.3\ ELECTRONS, MORE THAN A SLICE CAN INDEX.', &
               'POSSIBLE SOLUTION: A SMALLER window.n_wavelength.', r_array = [maxval(n_e)])
  err_flag = .true.;  return
endif

! The beam container.

fbeam%p0c = p0_mc * m_electron
fbeam%phi0 = 0
fbeam%wavelength = lambda0
fbeam%slice_spacing = spacing_k
fbeam%n_wavelength = window_sample
fbeam%s0 = 0
fbeam%beamlet_size = 1
fbeam%one4one = .true.
if (allocated(fbeam%slice)) deallocate (fbeam%slice)
allocate (fbeam%slice(nslice_k))

! The fill. The width of the kernel at the slice with the most charge is kept for the
! report.

h_peak = 0
j_peak = maxloc(q_win, 1)

!$omp parallel do schedule(dynamic) default(shared) &
!$omp     private(is_e, sl, n_s, ip, lo, hi, mid, j, k, s_c, m_c, m_lo, m_hi, m_s, fit_lo, fit_hi, slope, &
!$omp             slope_in, chol, n_eff, grow, h, shrink, uu, pick, g, kick, r, p_mc, gam)
do is_e = 1, nslice_k
  sl => fbeam%slice(is_e)
  n_s = nint(n_e(is_e))
  call fel_slice_reallocate (sl, n_s + n_s / 16 + 16)
  sl%n = n_s
  sl%m_ind = max(1, n_s)
  if (n_s == 0) cycle

  s_c = s_first + (is_e - 0.5_rp) * spacing_k
  call window_moments (s, w, u, i_lo(is_e), i_hi(is_e), s_c, spacing_k, m_c, slope, slope_in, chol, &
                       n_eff, grow)

  ! The mean of the slice: the value of the line at the center, which is the mean over the
  ! window, less the part of its second difference over the windows one window length
  ! before and after by which the mean over the window exceeds the mean over the slice.

  m_s = m_c
  if (win > spacing_k) then
    call window_bounds (s, s_c - win, win, lo, hi)
    call window_mean (s, w, u, lo, hi, s_c - win, m_lo, fit_lo)
    call window_bounds (s, s_c + win, win, lo, hi)
    call window_mean (s, w, u, lo, hi, s_c + win, m_hi, fit_hi)
    if (fit_lo .and. fit_hi .and. i_hi(is_e) - i_lo(is_e) >= 2) &
      m_s = m_c - (1 - (spacing_k / win)**2) * (m_hi - 2 * m_c + m_lo) / 24
  endif

  h = run%bparam%electrons_smoothing * (4 / (3 * n_eff)) ** 0.2_rp
  shrink = grow / sqrt(1 + h**2)
  if (is_e == j_peak) h_peak = h

  do ip = 1, n_s

    ! The candidate: the first whose cumulative charge passes the number drawn.

    call ran_uniform (uu, state(is_e))
    pick = cw(i_lo(is_e) - 1) + uu * q_win(is_e)
    lo = i_lo(is_e);  hi = i_hi(is_e)
    do while (lo < hi)
      mid = (lo + hi) / 2
      if (cw(mid) > pick) then
        hi = mid
      else
        lo = mid + 1
      endif
    enddo
    j = lo

    do k = 1, 5
      call ran_gauss (g(k), state(is_e))
      r(k) = u(k,j) - m_c(k) - slope(k) * (s(j) - s_c)
    enddo
    do k = 1, 5
      kick(k) = sum(chol(k,1:k) * g(1:k))
    enddo

    ! The phase, uniform over the slice, places the electron at the arrival time
    ! (uu - 1/2) spacing_k from the center, and the line gives the mean there.

    call ran_uniform (uu, state(is_e))
    r = m_s + slope_in * (uu - 0.5_rp) * spacing_k + (r + h * kick) * shrink

    sl%x(ip) = r(1);  sl%px(ip) = r(2)
    sl%y(ip) = r(3);  sl%py(ip) = r(4)
    sl%pz(ip) = r(5)

    ! To the stored chart: z = beta theta / ks with phi0 = 0.

    p_mc = (1 + r(5)) * p0_mc
    gam = sqrt(p_mc**2 + 1)
    sl%z(ip) = (p_mc / gam) * (twopi * window_sample * uu) / ks_l
    sl%weight(ip) = q_unit
  enddo
enddo
!$omp end parallel do

call out_io (s_info$, r_name, &
             'Drew \es14.7\ electrons, one particle each, from the \i0\ particles of the bunch file,', &
             '  in \i0\ slices. Electrons per slice: \es10.3\ to \es10.3\ ', &
             r_array = [n_total, minval(n_e), maxval(n_e)], i_array = [m, nslice_k])
if (.not. derived) then
  call out_io (s_info$, r_name, '  Sampling window \es10.3\ m, stated.', r_array = [win])
elseif (win <= spacing_k) then
  call out_io (s_info$, r_name, '  Sampling window \es10.3\ m, derived: one slice.', r_array = [win])
elseif (win < win_n) then
  call out_io (s_info$, r_name, '  Sampling window \es10.3\ m, derived: the cooperation length.', r_array = [win])
elseif (m <= fel_electrons_candidates$) then
  call out_io (s_info$, r_name, '  Sampling window \es10.3\ m, derived: the length of the bunch.', r_array = [win])
else
  call out_io (s_info$, r_name, &
               '  Sampling window \es10.3\ m, derived: the shortest length that holds \i0\ particles of the file.', &
               r_array = [win], i_array = [fel_electrons_candidates$])
endif
if (h_peak > 0) then
  call out_io (s_info$, r_name, &
               '  Kernel width \f0.3\ of the rms of the \i0\ candidates of the slice with the most charge.', &
               r_array = [h_peak], i_array = [i_hi(j_peak) - i_lo(j_peak) + 1])
else
  call out_io (s_info$, r_name, &
               '  No kernel. The slice with the most charge has \i0\ candidates.', &
               i_array = [i_hi(j_peak) - i_lo(j_peak) + 1])
endif
run%electrons_n_cand = i_hi(j_peak) - i_lo(j_peak) + 1
run%electrons_kernel = h_peak

call write_load_record (nslice_k)

end subroutine load_electrons_from_bunch

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine window_bounds (s, s_c, win, lo, hi)
!
! Routine to find the particles strictly inside the window of length win about s_c, for
! load_electrons_from_bunch. s is in ascending order. The particles are lo to hi, and
! hi = lo - 1 where there is none.
!-

subroutine window_bounds (s, s_c, win, lo, hi)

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

end subroutine window_bounds

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine window_mean (s, w, u, lo, hi, s_c, m_c, fitted)
!
! Routine to give the value m_c at s_c of the weighted straight line that fits each of the
! five coordinates u of the particles lo to hi against the arrival time s, for
! load_electrons_from_bunch. fitted is false, and m_c is zero, for fewer than three
! particles or for particles at one arrival time.
!-

subroutine window_mean (s, w, u, lo, hi, s_c, m_c, fitted)

real(rp) s(:), w(:), u(:,:), s_c, m_c(5)
real(rp) w0, s_m, u_m(5), var_s, cov_s(5), ds
integer lo, hi, i, k
logical fitted

!

m_c = 0
fitted = .false.
if (hi - lo < 2) return

w0 = sum(w(lo:hi))
s_m = sum(w(lo:hi) * s(lo:hi)) / w0
do k = 1, 5
  u_m(k) = sum(w(lo:hi) * u(k,lo:hi)) / w0
enddo

var_s = 0;  cov_s = 0
do i = lo, hi
  ds = s(i) - s_m
  var_s = var_s + w(i) * ds**2
  cov_s = cov_s + w(i) * ds * (u(:,i) - u_m)
enddo
if (var_s <= 0) return

m_c = u_m + (cov_s / var_s) * (s_c - s_m)
fitted = .true.

end subroutine window_mean

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine window_moments (s, w, u, lo, hi, s_c, len_slice, m_c, slope, slope_in, chol, n_eff, grow)
!
! Routine to give the moments of the candidates lo to hi of a slice whose center is s_c
! and whose length is len_slice, for load_electrons_from_bunch. Each of the five
! coordinates u is fitted by a weighted straight line in the arrival time s. m_c is the
! fit at s_c and slope its slope, which is zero for fewer than three candidates. chol is
! the lower Cholesky factor of the weighted covariance of the residuals about the fit,
! with a row of zeros for a coordinate that has no spread of its own. n_eff is
! (sum w)^2 / sum w^2.
!
! slope_in is the slope that the electrons of the slice take along the slice. The
! statistical error of the slope gives the slice, in the mean, the part q / n_eff of the
! covariance of the residuals, with q = len_slice^2 / (12 var_s) for the weighted variance
! var_s of the arrival times of the candidates. slope_in is slope where q <= n_eff / 2,
! and zero where the candidates do not determine the slope over the slice.
!
! The fit takes n_fit parameters of each coordinate from the candidates, the mean and, where
! it is fitted, the slope, so the covariance of the residuals is low by (n_eff - n_fit) / n_eff
! in the mean. grow is the factor on a residual and on chol that removes this and the part
! q / n_eff: sqrt((n_eff - q) / max(n_eff - n_fit, 1)), with q = 0 where slope_in is zero.
!-

subroutine window_moments (s, w, u, lo, hi, s_c, len_slice, m_c, slope, slope_in, chol, n_eff, grow)

real(rp) s(:), w(:), u(:,:), s_c, len_slice, m_c(5), slope(5), slope_in(5), chol(5,5), n_eff, grow
real(rp) w0, s_m, u_m(5), var_s, cov_s(5), cov(5,5), ds, du(5), d, q
integer lo, hi, i, k, l, n_fit

!

w0 = sum(w(lo:hi))
n_eff = w0**2 / sum(w(lo:hi)**2)
s_m = sum(w(lo:hi) * s(lo:hi)) / w0
do k = 1, 5
  u_m(k) = sum(w(lo:hi) * u(k,lo:hi)) / w0
enddo

var_s = 0;  cov_s = 0;  cov = 0
do i = lo, hi
  ds = s(i) - s_m
  du = u(:,i) - u_m
  var_s = var_s + w(i) * ds**2
  cov_s = cov_s + w(i) * ds * du
  do k = 1, 5
    cov(k,1:k) = cov(k,1:k) + w(i) * du(k) * du(1:k)
  enddo
enddo
var_s = var_s / w0;  cov_s = cov_s / w0;  cov = cov / w0

! The covariance of the residuals is that of the coordinates less what the line explains.

slope = 0;  slope_in = 0;  n_fit = 1;  q = 0
if (hi - lo >= 2 .and. var_s > 0) then
  slope = cov_s / var_s
  n_fit = 2
  if (len_slice**2 <= 6 * n_eff * var_s) then
    slope_in = slope
    q = len_slice**2 / (12 * var_s)
  endif
endif
do k = 1, 5
  cov(k,1:k) = cov(k,1:k) - slope(k) * slope(1:k) * var_s
enddo
m_c = u_m + slope * (s_c - s_m)
grow = sqrt((n_eff - q) / max(n_eff - n_fit, 1.0_rp))

! The factor, row by row. A pivot at the rounding error of its variance is a coordinate
! with no spread left, and its row and column are zero.

chol = 0
do k = 1, 5
  do l = 1, k
    d = cov(k,l) - sum(chol(k,1:l-1) * chol(l,1:l-1))
    if (l == k) then
      if (d > 1e-12_rp * cov(k,k)) chol(k,k) = sqrt(d)
    elseif (chol(l,l) > 0) then
      chol(k,l) = d / chol(l,l)
    endif
  enddo
enddo

end subroutine window_moments

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function slice_seed (seed, ix_slice) result (seed_s)
!
! Routine to give the seed of one slice's random state in the electrons mode. The seeds
! of the slices of a run are distinct, and they are positive, since a seed of zero is
! taken from the clock.
!-

function slice_seed (seed, ix_slice) result (seed_s)

integer seed, ix_slice, seed_s
integer(8) mix

!

mix = int(abs(seed), 8) * 1000003_8 + int(ix_slice, 8) * 7919_8 + 12345_8
seed_s = 1 + int(mod(mix, 2147483629_8))

end function slice_seed

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine check_beam_init_contract ()
!
! Routine to check the beam_init contract. The quiet-start generator honors the
! beam_init fields in the table of docs/input-reference.md. Every other field that is set
! is refused. A standard structure that silently dropped fields would be worse than a
! custom one.
!
! The import path is exempt, since init_beam_distribution honors everything Bmad honors.
! renorm_center, renorm_sigma, random_engine and n_bunch = 0 or 1 are generation details
! with no analytic counterpart. They are accepted at their defaults only.
!-

subroutine check_beam_init_contract ()

character(60) bad
character(*), parameter :: r_name = 'check_beam_init_contract'

!

bad = ''
if (beam_init%position_file /= '')                          bad = 'position_file'
if (beam_init%a_emit /= 0 .or. beam_init%b_emit /= 0)       bad = 'a_emit/b_emit (use a_norm_emit/b_norm_emit)'
if (beam_init%dPz_dz /= 0)                                  bad = 'dPz_dz'
if (any(beam_init%center /= 0))                             bad = 'center'
if (any(beam_init%spin /= 0))                               bad = 'spin'
if (any(beam_init%center_jitter /= 0))                      bad = 'center_jitter'
if (any(beam_init%emit_jitter /= 0))                        bad = 'emit_jitter'
if (beam_init%sig_z_jitter /= 0)                            bad = 'sig_z_jitter'
if (beam_init%sig_pz_jitter /= 0)                           bad = 'sig_pz_jitter'
if (beam_init%t_offset /= 0)                                bad = 't_offset'
if (beam_init%dt_bunch /= 0)                                bad = 'dt_bunch'
if (beam_init%n_bunch > 1)                                  bad = 'n_bunch'
if (beam_init%ix_turn /= 0)                                 bad = 'ix_turn'
if (beam_init%full_6D_coupling_calc)                        bad = 'full_6D_coupling_calc'
if (beam_init%use_particle_start)                           bad = 'use_particle_start'
if (beam_init%use_t_coords)                                 bad = 'use_t_coords'
if (beam_init%file_name /= '')                              bad = 'file_name'
if (beam_init%random_engine /= '' .and. beam_init%random_engine /= 'pseudo') bad = 'random_engine'
if (beam_init%random_gauss_converter /= '' .and. beam_init%random_gauss_converter /= 'ziggurat') &
                                                            bad = 'random_gauss_converter'
if (beam_init%random_sigma_cutoff /= -1)                    bad = 'random_sigma_cutoff'
if (beam_init%species /= '' .and. beam_init%species /= 'electron') bad = 'species (electron only)'
if (trim(beam_init%distribution_type(1)) /= '' .and. trim(beam_init%distribution_type(1)) /= 'RAN_GAUSS' &
    .and. trim(beam_init%distribution_type(1)) /= 'ran_gauss') bad = 'distribution_type(1) (transverse: RAN_GAUSS only)'
if (trim(beam_init%distribution_type(2)) /= '' .and. trim(beam_init%distribution_type(2)) /= 'RAN_GAUSS' &
    .and. trim(beam_init%distribution_type(2)) /= 'ran_gauss') bad = 'distribution_type(2) (transverse: RAN_GAUSS only)'

if (bad /= '') then
  call out_io (s_error$, r_name, 'BEAM.' // trim(bad) // ' IS SET BUT NOT HONORED BY THE', &
                                 'QUIET-START GENERATOR, WHICH TAKES THE BEAM KEYS OF THE INPUT REFERENCE AND NO OTHER.', &
                                 'REFUSING RATHER THAN SILENTLY IGNORING IT.')
  err_flag = .true.;  return
endif

end subroutine check_beam_init_contract

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine import_initial_state ()
!
! Routine for the sample mode from a bunch (manual sec-import). The bunch_struct
! is read from the openPMD-beamphysics file beam.position_file. On the check route
! beam.resample.use_beam_init it is generated from beam_init instead. It is resampled into FEL
! slices by the transcribed Genesis importdistribution method. fel_import_mod documents
! the algorithm and its provenance. The RNG-free outputs the exactness checks read are
! written at full precision.
!-

subroutine import_initial_state ()

type (beam_struct), target :: beam_b
type (bunch_struct), pointer :: bp
real(rp) moments(11)
integer is_g, iu_i
logical err_i
character(*), parameter :: r_name = 'import_initial_state'

!

if (lambda0 <= 0) then
  call out_io (s_error$, r_name, 'IMPORT NEEDS LAMBDA0 > 0.')
  err_flag = .true.;  return
endif
if (window_sample < 1) then
  call out_io (s_error$, r_name, 'WINDOW.N_WAVELENGTH IS \i0\ WHERE THE BEAM IS BUILT.', &
               'fel_setup_lattice SETS IT, SO IT MUST RUN BEFORE fel_init_beam.', i_array = [window_sample])
  err_flag = .true.;  return
endif

! One seed governs the whole import: the bunch generation, the resampler's draws and
! the shot noise. Seeding after generation would import a different bunch on every run.
! The split-weight and thread-determinism checks would then fail on what looks like
! resampler noise.

call ran_seed_put (ran_seed)

call fel_bunch_from_beam_init (beam_b, err_i)
if (err_i) then
  err_flag = .true.;  return
endif

bp => beam_b%bunch(1)

! Check knob: coincident split-weight copies before anything downstream sees the bunch.
! The current profile (weighted sums) and the analysis moments (unweighted, over
! coincident copies) must then be bit-identical to the unsplit run.

if (resample_split_weights) call split_bunch_weights (bp)

if (write_genesis_dist /= '') then
  call fel_write_genesis4_distribution (bp, write_genesis_dist, err_i)
  if (err_i) then
    err_flag = .true.;  return
  endif
  call out_io (s_info$, r_name, 'Wrote Genesis distribution file: ' // trim(write_genesis_dist))
endif

if (write_openpmd_file /= '') then
  call hdf5_write_beam (write_openpmd_file, beam_b%bunch(1:1), .false., err_i, lat)
  if (err_i) then
    err_flag = .true.;  return
  endif
  call out_io (s_info$, r_name, 'Wrote openPMD-beamphysics file: ' // trim(write_openpmd_file))
endif

! On the normal path the per-slice count after copies is beam.n_particle, and the
! copies are beamlet_size. The generator reads the same two numbers. The resample
! block's own counts are for its check route, beam.resample.use_beam_init, where the bunch's
! particle count is beam.n_particle.

if (.not. resample%use_beam_init) then
  if (beam_init%n_particle < 1) then
    call out_io (s_error$, r_name, 'BEAM.N_PARTICLE, THE MACROPARTICLES PER SLICE AFTER COPIES,', &
                                   'MUST BE POSITIVE.')
    err_flag = .true.;  return
  endif
  resample%n_particle_per_slice = beam_init%n_particle
  resample%beamlet_size = beamlet_size
endif
resample%beamlet_min_electrons = beamlet_min_electrons
resample%skip_empty = skip_empty
resample%noise_method = noise_method

call fel_import_bunch (bp, gamma0, lambda0, window_sample * lambda0, resample, quiet_start, shot_noise, &
                       grid_half_width, grid_n_pts, fbeam, err_i, moments)
if (err_i) then
  err_flag = .true.;  return
endif
call out_io (s_info$, r_name, 'Imported into \i0\ slices of \i0\ particles.', &
             i_array = [size(fbeam%slice), maxval(fbeam%slice%n)])

! The RNG-free outputs the exactness checks read (the analysis moments and the
! per-slice current profile) go to a file and not stdout. stdout is for humans, and
! nslice current lines are not (docs/printout.md). Full precision, one row per slice.
! The file is written at import time because load_only stops before tracking.

open (newunit = iu_i, file = trim(out_root) // '.import.txt', action = 'write')
write (iu_i, '(a)') '# The distribution import, at full precision. Machine-readable; stdout is not.'
write (iu_i, '(a, i0, a, i0)') '# nslice = ', size(fbeam%slice), '   npart_per_slice = ', resample%n_particle_per_slice
write (iu_i, '(a)') '# moments: gavg xavg pxavg yavg pyavg ex ey bx by ax ay'
write (iu_i, '(a, 11es24.15e3)') 'moments', moments
write (iu_i, '(a)') '#  slice            current [A]'
do is_g = 1, size(fbeam%slice)
  write (iu_i, '(a, i0, a, es24.15e3)') 'current ', is_g, ' ', &
        c_light * sum(fbeam%slice(is_g)%weight(1:fbeam%slice(is_g)%n)) / fbeam%slice_spacing
enddo
close (iu_i)
call out_io (s_info$, r_name, 'Wrote ' // trim(out_root) // '.import.txt (moments and the current profile).')

end subroutine import_initial_state

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_bunch_from_beam_init (beam_b, err_i)
!
! Routine to make the one bunch every slicing path starts from.
! Bmad's init_beam_distribution reads beam.position_file when it is set (openPMD or
! Bmad's own ASCII). Otherwise it generates from the beam_init description. The two
! sources meet here, so the loaders never ask which one they have.
!-

subroutine fel_bunch_from_beam_init (beam_b, err_i)

type (beam_struct), target :: beam_b
logical err_i
integer n_save
character(*), parameter :: r_name = 'fel_bunch_from_beam_init'

!

err_i = .false.
if (beam_init%position_file == '' .and. beam_init%n_particle < 1) then
  call out_io (s_error$, r_name, 'BEAM.N_PARTICLE MUST BE POSITIVE.')
  err_i = .true.;  return
endif

! Check where a bunch file was written before it is read, ahead of every slicing path.
! A frame of one slice reaches this path. The patch-count refusal below catches a
! windowed dump, and a steady-state frame has the single patch that refusal lets by.

if (beam_init%position_file /= '') then
  call fel_assert_not_interior_frame (beam_init%position_file, 'BEAM.POSITION_FILE', err_i)
  if (err_i) return
endif

! Bmad's file read keeps only the first beam.n_particle particles when it is set.
! Here the count means the macroparticles per slice. So the read sees zero and takes the
! whole file.

n_save = beam_init%n_particle
if (beam_init%position_file /= '') beam_init%n_particle = 0
beam_init%n_bunch = 1
call init_beam_distribution (branch%ele(0), lat%param, beam_init, beam_b, err_i)
beam_init%n_particle = n_save
if (err_i) return

! A file Bmad reads as several bunches is this tracker's own beam dump. It has one
! particle patch per slice, each slice's time counted from its own start. Read as a
! bunch, its slices would collapse onto one another. The dump path is beam.file.

if (size(beam_b%bunch) > 1) then
  call out_io (s_error$, r_name, 'THE FILE HOLDS \i0\ PARTICLE PATCHES, WHICH IS A BEAM DUMP IN SLICES', &
                                 'AND NOT A BUNCH. LOAD IT WITH beam.file, NOT beam.position_file.', &
                                 'FILE: ' // trim(beam_init%position_file), i_array = [size(beam_b%bunch)])
  err_i = .true.;  return
endif

if (beam_init%position_file /= '') then
  call out_io (s_info$, r_name, 'Read \i0\ particles from: ' // trim(beam_init%position_file), &
               i_array = [size(beam_b%bunch(1)%particle)])
else
  call out_io (s_info$, r_name, 'Generated \i0\ particles from beam_init.', &
               i_array = [size(beam_b%bunch(1)%particle)])
endif

end subroutine fel_bunch_from_beam_init

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine keep_initial_state ()
!
! Routine for load_mode = "keep". Every live particle of the bunch stays, binned by its
! arrival time into the slices. A slice's charge is what fell into it. For a generated
! bunch with no length, beam.current states the charge of its one slice, the current
! times the slice spacing over c_light.
!
! With the quiet start each particle becomes a beamlet of beamlet_size copies at
! weight/beamlet_size. The copies share its five other coordinates. Copy j of a particle
! of phase theta0 stands at
!   2 pi floor(theta0 / 2 pi) + mod(theta0 + 2 pi j / beamlet_size, 2 pi).
! The copies are evenly spaced over the wavelength that holds the particle. So the load
! is quiet at every harmonic below beamlet_size, and the bunch's moments are the
! particles'. Without the quiet start each particle keeps its phase and its weight. No
! random number is drawn before the shot noise, so the same bunch loads the same way
! every time.
!
! Note: The copies were once placed at theta0 + 2 pi j / beamlet_size with no wrap. A copy
! of a particle in the last wavelength of its slice was then stored beyond the end of the
! slice. The averaged step is periodic in the phase and did not distinguish it. With
! run.migrate on, the first call of fel_migrate_slices moved such a copy to the next
! slice, and a beamlet in two slices is quiet in neither. No copy is now stored outside
! its slice, and migration separates a beamlet by drift alone, as in the sample mode.
!
! The window follows the bunch: ceiling(extent / spacing) slices from the earliest
! particle. Where the input file states window.n_slice or window.window_length, that is the
! window, with the bunch centered and the particles outside counted in a warning.
!-

subroutine keep_initial_state ()

type (beam_struct), target :: beam_b
type (bunch_struct), pointer :: bp
type (coord_struct), pointer :: cp
type (fel_slice_struct), pointer :: sl
real(rp), allocatable :: s_k(:)
real(rp) p0_mc, p_mc, gam, beta_p, ks_l, spacing_k, smin, ttotal, offset, theta0, theta, theta_end, w_copy
real(rp) floor_max, wsum, q_sum, q_lo, q_hi, q_save
integer, allocatable :: isl(:), nfill(:), group_w(:)
type (fel_noise_tally_struct) tally
integer nalive, nslice_k, ncopy, ip, i, is_g, im, n_out, rule_seen, n_group_w
logical err_i
character(*), parameter :: r_name = 'keep_initial_state'

!

if (lambda0 <= 0) then
  call out_io (s_error$, r_name, 'LOADING NEEDS LAMBDA0 > 0.')
  err_flag = .true.;  return
endif
if (window_sample < 1) then
  call out_io (s_error$, r_name, 'WINDOW.N_WAVELENGTH IS \i0\ WHERE THE BEAM IS BUILT.', &
               'fel_setup_lattice SETS IT, SO IT MUST RUN BEFORE fel_init_beam.', i_array = [window_sample])
  err_flag = .true.;  return
endif
if (beamlet_size < 1) then
  call out_io (s_error$, r_name, 'BEAMLET_SIZE MUST BE POSITIVE.')
  err_flag = .true.;  return
endif

! One seed for the bunch and the noise, as on the sample path.

call ran_seed_put (ran_seed)

! beam.current states the steady state of a kept bunch: the one slice of a bunch with
! no length holds Q = I * spacing / c_light. A bunch with a length, a bunch from a file
! and a window of several slices have the current of the particles, and the key is
! refused there.

q_save = beam_init%bunch_charge
if (run%bparam%current > 0) then
  if (beam_init%position_file /= '' .or. beam_init%sig_z > 0 .or. &
      upcase(beam_init%distribution_type(3)) == 'GRID' .or. &
      window_length > 1.5_rp * window_sample * lambda0) then
    call out_io (s_error$, r_name, 'BEAM.CURRENT IS SET WITH beam.load_mode = "keep" FOR A BUNCH WITH A LENGTH,', &
                 'FROM A FILE OR IN A WINDOW OF SEVERAL SLICES. A KEPT BUNCH HAS THE CURRENT OF ITS', &
                 'PARTICLES, AND THE KEY STATES ONLY ITS STEADY STATE.', &
                 'POSSIBLE SOLUTION: STATE BEAM.BUNCH_CHARGE IN PLACE OF BEAM.CURRENT.')
    err_flag = .true.;  return
  endif
  beam_init%bunch_charge = run%bparam%current * window_sample * lambda0 / c_light
endif

call fel_bunch_from_beam_init (beam_b, err_i)
beam_init%bunch_charge = q_save
if (err_i) then
  err_flag = .true.;  return
endif
bp => beam_b%bunch(1)

if (resample_split_weights) call split_bunch_weights (bp)

if (write_openpmd_file /= '') then
  call hdf5_write_beam (write_openpmd_file, beam_b%bunch(1:1), .false., err_i, lat)
  if (err_i) then
    err_flag = .true.;  return
  endif
  call out_io (s_info$, r_name, 'Wrote openPMD-beamphysics file: ' // trim(write_openpmd_file))
endif

! Arrival time as a length, tau = -z/beta, from the earliest particle (the import's chart).

nalive = count(bp%particle%state == alive$)
if (nalive < 1) then
  call out_io (s_error$, r_name, 'BUNCH HAS NO LIVE PARTICLES.')
  err_flag = .true.;  return
endif
if (sum(bp%particle%charge, mask = bp%particle%state == alive$) <= 0) then
  call out_io (s_error$, r_name, 'BUNCH HAS ZERO TOTAL CHARGE; NOTHING WOULD LASE.', &
    'AN openPMD FILE WITHOUT CHARGE DATA, OR AN UNSET beam.bunch_charge, LOADS DARK.')
  err_flag = .true.;  return
endif

! In the electrons mode a bunch file each of whose particles is one electron is kept as it
! is: equal charges, whose sum is as many electrons as there are particles. The electrons
! of any other file are drawn from it.

if (electrons) then
  q_sum = sum(bp%particle%charge, mask = bp%particle%state == alive$)
  q_lo = minval(bp%particle%charge, mask = bp%particle%state == alive$)
  q_hi = maxval(bp%particle%charge, mask = bp%particle%state == alive$)
  if (q_hi - q_lo > 1e-9_rp * q_hi .or. nint(q_sum / e_charge, 8) /= int(nalive, 8)) then
    call load_electrons_from_bunch (bp)
    return
  endif
  if (run%bparam%electrons_window /= 0 .or. run%bparam%electrons_smoothing /= 0) then
    call out_io (s_error$, r_name, 'BEAM.ELECTRONS_WINDOW OR BEAM.ELECTRONS_SMOOTHING IS SET, AND EACH PARTICLE', &
                 'OF THE BUNCH FILE IS ONE ELECTRON, SO THAT THE FILE IS KEPT AS IT IS AND NO ELECTRON', &
                 'IS DRAWN.', &
                 'POSSIBLE SOLUTION: REMOVE THE KEY.')
    err_flag = .true.;  return
  endif
endif

allocate (s_k(size(bp%particle)), isl(size(bp%particle)))
s_k = 0
do ip = 1, size(bp%particle)
  cp => bp%particle(ip)
  if (cp%state /= alive$) cycle
  p_mc = (1 + cp%vec(6)) * cp%p0c / m_electron
  gam = sqrt(p_mc**2 + 1)
  s_k(ip) = -cp%vec(5) * gam / p_mc
enddo
smin = minval(s_k, mask = bp%particle%state == alive$)
ttotal = maxval(s_k, mask = bp%particle%state == alive$) - smin

spacing_k = window_sample * lambda0
if (run%slicing%n_slice > 0) then
  nslice_k = run%slicing%n_slice
elseif (window_length > 0) then
  nslice_k = max(1, nint(window_length / spacing_k))
else
  ! The bunch's own extent, with no slippage added. A loaded window is data from the run
  ! or code that wrote the dump. Widening it would put the beam in a different window
  ! from the one a comparison starts in. A continuation that wants headroom states it.
  ! The described bunch, which this program sizes itself, does get the slippage.
  nslice_k = max(1, ceiling(ttotal / spacing_k - 1e-9_rp))
endif
offset = (nslice_k * spacing_k - ttotal) / 2       ! The bunch centered in a stated window.
if (run%slicing%n_slice <= 0 .and. window_length <= 0) offset = 0

if (shot_noise .and. nslice_k < 2) then
  call out_io (s_error$, r_name, 'SHOT_NOISE NEEDS A TIME-DEPENDENT WINDOW, THE SAME RULE AS GENESIS.')
  err_flag = .true.;  return
endif

! Bin. A particle outside a stated window is dropped and counted.

allocate (nfill(nslice_k))
nfill = 0;  n_out = 0
do ip = 1, size(bp%particle)
  isl(ip) = 0
  if (bp%particle(ip)%state /= alive$) cycle
  is_g = floor((s_k(ip) - smin + offset) / spacing_k) + 1
  if (is_g < 1 .or. is_g > nslice_k) then
    if (is_g == nslice_k + 1 .and. s_k(ip) - smin + offset <= nslice_k * spacing_k) then
      is_g = nslice_k                                  ! The last particle sits on the edge.
    else
      n_out = n_out + 1;  cycle
    endif
  endif
  isl(ip) = is_g
  nfill(is_g) = nfill(is_g) + 1
enddo
if (n_out > 0) then
  call out_io (s_warn$, r_name, '\i0\ particles fall outside the stated window and are dropped.', &
               i_array = [n_out])
endif

! The beam container and the slices, each sized by what fell into it.

ncopy = merge(beamlet_size, 1, quiet_start)
p0_mc = sqrt(gamma0**2 - 1)
ks_l = twopi / lambda0
fbeam%p0c = p0_mc * m_electron
fbeam%phi0 = 0
fbeam%wavelength = lambda0
fbeam%slice_spacing = spacing_k
fbeam%n_wavelength = window_sample
fbeam%s0 = 0
fbeam%beamlet_size = ncopy
fbeam%one4one = electrons
if (allocated(fbeam%slice)) deallocate (fbeam%slice)
allocate (fbeam%slice(nslice_k))
do is_g = 1, nslice_k
  sl => fbeam%slice(is_g)
  call fel_slice_reallocate (sl, max(1, nfill(is_g) * ncopy))
  sl%n = 0
enddo

! Fill. theta0 is the particle's own phase inside its slice. The copies stand at
! theta0 + 2 pi m / beamlet_size, less 2 pi where that is past the end of the wavelength
! that holds theta0. z = beta theta / ks is the stored chart.
! The transverse momenta are exact: Px / (m c) over p0_mc, where Bmad's vec(2) is Px / P0.
! The resampler carries Genesis's gamma x' instead, for transcription fidelity.

do ip = 1, size(bp%particle)
  if (isl(ip) == 0) cycle
  cp => bp%particle(ip)
  sl => fbeam%slice(isl(ip))
  p_mc = (1 + cp%vec(6)) * cp%p0c / m_electron
  gam = sqrt(p_mc**2 + 1)
  beta_p = p_mc / gam

  ! The particle's own phase in its slice, which is window_sample periods long.

  theta0 = modulo(ks_l * (s_k(ip) - smin + offset - (isl(ip) - 1) * spacing_k), twopi * window_sample)
  theta_end = twopi * min(floor(theta0 / twopi) + 1, window_sample)
  w_copy = cp%charge / ncopy
  do im = 0, ncopy - 1
    theta = theta0 + im * twopi / ncopy
    if (theta >= theta_end) theta = theta - twopi
    i = sl%n + 1
    sl%n = i
    sl%x(i) = cp%vec(1);  sl%px(i) = cp%vec(2) * cp%p0c / (m_electron * p0_mc)
    sl%y(i) = cp%vec(3);  sl%py(i) = cp%vec(4) * cp%p0c / (m_electron * p0_mc)
    sl%pz(i) = (p_mc - p0_mc) / p0_mc
    sl%z(i) = beta_p * theta / ks_l
    sl%weight(i) = w_copy
  enddo
enddo

! Noise per slice on the groups the load has, then the independent-sample count.
! The noise routine gets the input file's beamlet_size, since that sets the harmonics resolved
! and the floor swept. This holds whether or not the load made beamlets of that size.

rule_seen = 0;  floor_max = 0
call fel_weight_start (weight_draw, 0.0_rp, .true.)
do is_g = 1, nslice_k
  sl => fbeam%slice(is_g)
  if (sl%n == 0) then
    sl%m_ind = 1
    cycle
  endif
  wsum = sum(sl%weight(1:sl%n))
  if (shot_noise .and. wsum > 0) then
    call keep_impose_on_slice (sl, is_g, p0_mc, ks_l, beamlet_size, tally, rule_seen, floor_max)
    if (err_flag) return
  endif
  if (quiet_start) then
    sl%m_ind = fel_m_ind (sl, beamlet_groups(sl%n, ncopy), sl%n / ncopy)
  elseif (electrons) then
    sl%m_ind = sl%n                       ! Every electron is a sample of its own.
  else
    call fel_transverse_groups (sl, group_w, n_group_w)
    sl%m_ind = fel_m_ind (sl, group_w, n_group_w)
  endif
enddo

if (shot_noise) call fel_report_noise (rule_seen, floor_max, tally)

call out_io (s_info$, r_name, 'Kept \i0\ particles as \i0\ macroparticles in \i0\ slices.', &
             i_array = [nalive - n_out, sum(nfill) * ncopy, nslice_k])

call write_load_record (nslice_k)

end subroutine keep_initial_state

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine keep_impose_on_slice (sl, is_g, p0_mc, ks_l, nbins, tally, rule_seen, floor_max)
!
! Routine to impose the shot noise on one kept slice. The phases come back out of the
! stored z chart, and the noise is imposed on the groups the load has. The phases then
! go back in with the same beta per particle. The chart is z = beta theta / ks, so the
! round trip is exact to roundoff.
!-

subroutine keep_impose_on_slice (sl, is_g, p0_mc, ks_l, nbins, tally, rule_seen, floor_max)

type (fel_slice_struct) sl
type (fel_noise_tally_struct) tally
real(rp) p0_mc, ks_l, floor_max
integer is_g, nbins, rule_seen

real(rp), allocatable :: theta_k(:), beta_k(:)
real(rp) floor_nl, pm
integer k, rule

!

allocate (theta_k(sl%n), beta_k(sl%n))
do k = 1, sl%n
  pm = (1 + sl%pz(k)) * p0_mc
  beta_k(k) = pm / sqrt(pm**2 + 1)
  theta_k(k) = sl%z(k) * ks_l / beta_k(k)
enddo
call fel_impose_noise (sl, theta_k, sl%n, quiet_start, nbins, grid_half_width, grid_n_pts, &
                       is_g, noise_method, weight_draw, tally, rule, floor_nl, err_flag)
if (err_flag) return
rule_seen = max(rule_seen, rule)
floor_max = max(floor_max, floor_nl)
do k = 1, sl%n
  sl%z(k) = beta_k(k) * theta_k(k) / ks_l
enddo

end subroutine keep_impose_on_slice

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine split_bunch_weights (bp)
!
! Routine for a check knob. Every particle of the bunch becomes two coincident copies,
! with a third and two thirds of its charge, before anything downstream sees it. Every
! weighted sum, and in keep mode every moment, must then be bit-identical to the unsplit
! run.
!-

subroutine split_bunch_weights (bp)

type (bunch_struct), pointer :: bp
integer n0, ip_g

!

n0 = size(bp%particle)
call reallocate_bunch (bp, 2*n0, save = .true.)
do ip_g = 1, n0
  bp%particle(n0+ip_g) = bp%particle(ip_g)
  bp%particle(n0+ip_g)%charge = 2 * bp%particle(ip_g)%charge / 3
  bp%particle(ip_g)%charge = bp%particle(ip_g)%charge / 3
enddo

end subroutine split_bunch_weights

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine write_load_record (nslice_k)
!
! Routine to write the RNG-free outputs the exactness checks read: the per-slice current
! and the slice moments of the load. Full precision, one row per slice, in the same file
! the sample path writes. It runs at load time because load_only stops before tracking.
!-

subroutine write_load_record (nslice_k)

integer nslice_k
type (fel_slice_struct), pointer :: sl
real(rp) w, m(5)
integer iu_i, is_g, k

!

open (newunit = iu_i, file = trim(out_root) // '.import.txt', action = 'write')
write (iu_i, '(a)') '# The load, at full precision. Machine-readable; stdout is not.'
write (iu_i, '(a, i0)') '# nslice = ', nslice_k
write (iu_i, '(a)') '#  slice   current [A]   n   <x> <px> <y> <py> <pz> (charge weighted)'
do is_g = 1, nslice_k
  sl => fbeam%slice(is_g)
  w = sum(sl%weight(1:sl%n))
  m = 0
  if (w > 0) then
    do k = 1, sl%n
      m = m + sl%weight(k) * [sl%x(k), sl%px(k), sl%y(k), sl%py(k), sl%pz(k)]
    enddo
    m = m / w
  endif
  write (iu_i, '(a, i0, a, es24.15e3, a, i0, 5es24.15e3)') 'slice ', is_g, ' ', &
        c_light * w / fbeam%slice_spacing, ' ', sl%n, m
enddo
close (iu_i)
call out_io (s_info$, r_name, 'Wrote ' // trim(out_root) // '.import.txt (the current profile and slice moments).')

end subroutine write_load_record

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine do_split_weights (beam)
!
! Routine to replace each particle by two coincident copies with weights w/3 and 2w/3.
! All first copies come first, then all second copies. This keeps the original storage
! order, so the RK4 arithmetic per copy is identical to the unsplit run.
!-

subroutine do_split_weights (beam)

type (fel_beam_struct), target :: beam
type (fel_slice_struct), pointer :: sp
integer is, ip, n0

do is = 1, size(beam%slice)
  sp => beam%slice(is)
  n0 = sp%n
  call fel_slice_reallocate (sp, 2*n0)
  do ip = 1, n0
    sp%x(n0+ip) = sp%x(ip);  sp%px(n0+ip) = sp%px(ip)
    sp%y(n0+ip) = sp%y(ip);  sp%py(n0+ip) = sp%py(ip)
    sp%z(n0+ip) = sp%z(ip);  sp%pz(n0+ip) = sp%pz(ip)
    sp%weight(n0+ip) = 2 * sp%weight(ip) / 3
    sp%weight(ip) = sp%weight(ip) / 3
  enddo
  sp%n = 2*n0
enddo

end subroutine do_split_weights

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine swap_arrays (a, b)
!
! Routine to swap the contents of the two arrays a and b.
!-

subroutine swap_arrays (a, b)

real(rp) a(:), b(:), tmp(size(a))

tmp = a;  a = b;  b = tmp

end subroutine swap_arrays

end subroutine fel_init_beam

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_init_wavefront (run, err_flag)
!
! Routine to build the field set. The fundamental is read from field.file(1), an openPMD
! EXT_Wavefront, or the Gaussian seed is generated (seed_power = 0 is a dark start).
! The harmonic entries are initialized on the fundamental's grid. Any of them may be
! filled from openPMD imports matched by photon energy. The beam and field windows are
! checked for consistency. Errors return through err_flag, and nothing here stops.
!
! Note: The beam must be built first (fel_init_beam).
!
! Input:
!   run       -- fel_run_struct: Run state after fel_setup_lattice and fel_init_beam (needs
!                  %fbeam, %nslice, %two_pol, %n_harm and the parsed field inputs).
!
! Output:
!   run       -- fel_run_struct: Field set filled (%ffield(:)%wf, %ks).
!   err_flag  -- logical: Set True if there is an error. False otherwise.
!-

subroutine fel_init_wavefront (run, err_flag)

type (fel_run_struct), target :: run
logical err_flag

type (fel_field_struct), pointer :: ffield(:)
type (fel_beam_struct), pointer :: fbeam
type (wavefront_struct), pointer :: wf
character(400) field_file(9)
character(1) seed_polarization
logical two_pol, err
integer n_harm, nslice, ih, is, n_per, n_per_max, nfield
real(rp) lambda0, seed_power, seed_waist_size, grid_half_width
integer grid_n_pts
character(*), parameter :: r_name = 'fel_init_wavefront'

!

err_flag = .false.
ffield => run%ffield
fbeam => run%fbeam
wf => run%ffield(1)%wf
field_file = run%field_file
two_pol = run%two_pol
n_harm = run%n_harm
nslice = run%nslice

! The field's plane along tau, field.n_wavelength (fel_field_sample): the window's
! slice under the slice propagator, and under the spectral one a stated whole multiple
! of it, below the cliff when it is coarser than the slice, or one derived from the
! built beam's rho. Then the planes over
! the window (fel_field_planes). A derived sampling is cut so the window keeps
! fel_field_planes_min$ planes, a stated one below that is refused, and the steady
! state's one slice is one plane.

call settle_field_sampling ()
if (err_flag) return
n_per = max(1, run%winit%n_wavelength / max(1, fbeam%n_wavelength))
if (nslice == 1) n_per = 1
if (nslice > 1 .and. n_per > 1) then
  n_per_max = max(1, (nslice - 1) / (fel_field_planes_min$ - 1))
  if (n_per > n_per_max) then
    if (run%field_sampling_derived) then
      n_per = n_per_max
      call out_io (s_info$, r_name, 'Field sampling cut to \i0\ wavelengths, \i0\ slices a plane, so the ' // &
                   'window of \i0\ slices keeps \i0\ planes.', &
                   i_array = [n_per * fbeam%n_wavelength, n_per, nslice, fel_field_planes(nslice, n_per)])
    else
      call out_io (s_error$, r_name, 'FIELD.N_WAVELENGTH = \i0\ LEAVES THE WINDOW OF \i0\ SLICES FEWER THAN', &
                   '\i0\ FIELD PLANES. POSSIBLE SOLUTION: AT MOST \i0\ WAVELENGTHS, OR LEAVE IT UNSET.', &
                   i_array = [run%winit%n_wavelength, nslice, fel_field_planes_min$, n_per_max * fbeam%n_wavelength])
      err_flag = .true.;  return
    endif
  endif
endif
run%winit%n_wavelength = n_per * fbeam%n_wavelength
nfield = fel_field_planes(nslice, n_per)
run%nfield = nfield
do ih = 1, n_harm
  ffield(ih)%n_wavelength = n_per * fbeam%n_wavelength
  ffield(ih)%n_per = n_per
enddo
seed_polarization = run%winit%seed_polarization
lambda0 = run%winit%lambda0
seed_power = run%winit%seed_power
seed_waist_size = run%winit%seed_waist_size
grid_n_pts = run%winit%grid_n_pts
grid_half_width = run%winit%grid_half_width

if (field_file(1) /= '') then
  if (.not. file_is_openpmd(field_file(1))) then
    call out_io (s_error$, r_name, 'FIELD FILE IS NOT openPMD: ' // trim(field_file(1)), &
                 'THIS TRACKER READS openPMD ONLY. CONVERT A GENESIS DUMP FIRST:', &
                 '  lucifer/tests/scripts/convert_genesis.py to-openpmd <in.fld.h5> <out.wf.h5>')
    err_flag = .true.;  return
  endif
  call fel_read_openpmd_into_field (run, field_file(1), 1, err)
  if (err) then
    err_flag = .true.;  return
  endif

  ! The file decides its own planes. run%two_pol is set at lattice setup from the seed's
  ! polarization and the elements' tilts, which is what a generated field needs. An input file
  ! that imports its field states no seed, so the seed cannot decide.
  ! Note: A file carrying Ey once left two_pol false. The stats and the device then
  ! allocated one plane, and the first record wrote past it.

  if (allocated(wf%Ey) .and. .not. two_pol) then
    two_pol = .true.
    run%two_pol = .true.
    call out_io (s_info$, r_name, 'The field file carries both polarization planes, so the run tracks two.')
    call fel_refuse_two_pol_combinations (run, err)
    if (err) then
      err_flag = .true.;  return
    endif
  endif
  if (two_pol .and. .not. allocated(wf%Ey)) then
    allocate (wf%Ey(size(wf%Ex,1), size(wf%Ex,2), size(wf%Ex,3)))
    wf%Ey = 0
  endif
else
  call generate_seed_field (nfield)
  if (err_flag) return
endif

! Harmonic fields start dark on the fundamental's grid and window, at its wavelength / h.
! An openPMD import (field.file entries 2+) fills the entry whose photon energy it
! carries. Its grid must match the fundamental's, by the same one-window rule the
! fundamental import obeys.

do ih = 2, n_harm
  call wavefront_init (ffield(ih)%wf, size(wf%Ex,1), size(wf%Ex,2), size(wf%Ex,3), &
                       wf%dx, wf%dy, wf%dz, wf%wavelength / ffield(ih)%harm, 'x', wf%s_position)
enddo

do is = 2, 9
  if (field_file(is) == '') cycle
  if (.not. file_is_openpmd(field_file(is))) then
    call out_io (s_error$, r_name, 'HARMONIC FIELD FILES MUST BE openPMD EXT_WAVEFRONT', &
                 '(THE GENESIS FORMAT CARRIES NO PHOTON ENERGY TO MATCH ON): ' // trim(field_file(is)))
    err_flag = .true.;  return
  endif
  call fel_import_harmonic_field (run, field_file(is), err)
  if (err) then
    err_flag = .true.;  return
  endif
enddo

run%ks = twopi / wf%wavelength

! The beam and field must describe the same time window: the field's planes over the
! beam's slices (fel_field_planes), at the same wavelength. Checked, never assumed.

if (size(wf%Ex, 3) /= nfield) then
  call out_io (s_error$, r_name, 'BEAM HAS \i0\ SLICES, WHICH NEED \i0\ FIELD PLANES, BUT THE FIELD HAS \i0\ ', &
               i_array = [nslice, nfield, size(wf%Ex, 3)])
  err_flag = .true.;  return
endif
if (abs(wf%wavelength - fbeam%wavelength) > 1e-12_rp * fbeam%wavelength) then
  call out_io (s_error$, r_name, 'BEAM AND FIELD DISAGREE ON THE WAVELENGTH: \2es20.12\ ', &
               r_array = [fbeam%wavelength, wf%wavelength])
  err_flag = .true.;  return
endif

!------------------------------------------------------------------------------
contains

!------------------------------------------------------------------------------
!+
! Subroutine settle_field_sampling ()
!
! Routine to settle field.n_wavelength (fel_field_sample, docs/spectral-field.md).
! Under the slice propagator it is the window's slice and nothing else, since that
! propagator holds one plane a slice. Under the spectral propagator a stated value is a
! whole multiple of the slice, held below the cliff the sweep found,
! fel_field_coop_cliff$ of the cooperation length lambda/(4 pi rho), when it is coarser
! than the slice, since a stated slice is what the derivation returns on a line whose
! slice is above the cliff. An unstated one
! is derived as fel_field_coop_fraction$ of the cooperation length in whole slices from
! the built beam's rho (fel_pierce_of_beam), described or loaded, and is the slice where
! there is no rho or one slice.
!-

subroutine settle_field_sampling ()

real(rp) rho, l_coop, want
integer n_wl, n_fld

!

n_wl = max(1, fbeam%n_wavelength)
run%field_sampling_derived = .false.

if (run%winit%propagator /= 'spectral') then
  if (run%winit%n_wavelength == 0) then
    run%winit%n_wavelength = n_wl
  elseif (run%winit%n_wavelength /= n_wl) then
    call out_io (s_error$, r_name, 'FIELD.N_WAVELENGTH = \i0\ UNDER FIELD.PROPAGATOR = "slices" MUST EQUAL', &
                 'WINDOW.N_WAVELENGTH = \i0\, SINCE THE SLICE PROPAGATOR HOLDS ONE PLANE A SLICE.', &
                 'POSSIBLE SOLUTION: FIELD.PROPAGATOR = "spectral", OR LEAVE FIELD.N_WAVELENGTH UNSET.', &
                 i_array = [run%winit%n_wavelength, n_wl])
    err_flag = .true.
  endif
  return
endif

rho = 0
if (nslice > 1) rho = fel_pierce_of_beam (run)
l_coop = 0
if (rho > 0) l_coop = fbeam%wavelength / (4 * pi * rho)

if (run%winit%n_wavelength == 0) then
  if (rho > 0) then
    want = fel_field_coop_fraction$ * l_coop / fbeam%wavelength
    n_fld = n_wl * max(1, nint(want / n_wl))
    run%winit%n_wavelength = n_fld
    run%field_sampling_derived = .true.
    call fel_schema_mark (run, 'field.n_wavelength', fel_origin_derived$)
    call out_io (s_info$, r_name, 'Field sampling \i0\ wavelengths, \i0\ slices a plane, derived: ' // &
                 '\f0.2\ of the cooperation length \es10.3\ m at rho = \es10.3\ , in whole slices.', &
                 i_array = [n_fld, n_fld / n_wl], r_array = [fel_field_coop_fraction$, l_coop, rho])
  else
    run%winit%n_wavelength = n_wl
    if (nslice > 1) call out_io (s_info$, r_name, 'Field sampling the window''s slice, \i0\ wavelengths: ' // &
                                 'nothing to derive a coarser one from.', i_array = [n_wl])
  endif
  return
endif

if (mod(run%winit%n_wavelength, n_wl) /= 0) then
  call out_io (s_error$, r_name, 'FIELD.N_WAVELENGTH = \i0\ IS NOT A WHOLE MULTIPLE OF WINDOW.N_WAVELENGTH = \i0\ .', &
               'A FIELD PLANE SPANS WHOLE BEAM SLICES (fel_field_sample).', &
               i_array = [run%winit%n_wavelength, n_wl])
  err_flag = .true.
  return
endif
! The cliff bounds a field coarser than the beam's slices. A stated value equal to the
! window's slice is one plane a slice, which is what the derived path returns on a line
! whose slice is itself above the cliff, so it runs at the slice as the derived one does,
! and the line says where the slice sits.

if (rho > 0) then
  if (run%winit%n_wavelength * fbeam%wavelength > fel_field_coop_cliff$ * l_coop) then
    if (run%winit%n_wavelength == n_wl) then
      call out_io (s_info$, r_name, 'Field sampling the window''s slice, \i0\ wavelengths, stated: the slice is ' // &
                   '\f0.2\ of the cooperation length \es10.3\ m at rho = \es10.3\ ,', &
                   'above the \f0.2\ a coarser field is refused at, so the field is sampled at the slice.', &
                   i_array = [n_wl], &
                   r_array = [n_wl * fbeam%wavelength / l_coop, l_coop, rho, fel_field_coop_cliff$])
    else
      call out_io (s_error$, r_name, 'FIELD.N_WAVELENGTH = \i0\ WAVELENGTHS IS ABOVE \f0.2\ OF THE COOPERATION', &
                   'LENGTH \es10.3\ m AT rho = \es10.3\ , ABOVE WHICH THE OUTPUT DEPENDS ON THE SAMPLING.', &
                   'POSSIBLE SOLUTION: A SMALLER FIELD.N_WAVELENGTH, OR LEAVE IT UNSET.', &
                   i_array = [run%winit%n_wavelength], r_array = [fel_field_coop_cliff$, l_coop, rho])
      err_flag = .true.
      return
    endif
  endif
endif

end subroutine settle_field_sampling

!------------------------------------------------------------------------------
!+
! Subroutine generate_seed_field (nslice_f)
!
! Routine to generate the seed field: a Gaussian seed at its waist in every slice.
!   E = E0*exp(-r^2/w0^2), intensity 1/e^2 radius w0, integrating to seed_power.
! seed_power = 0 is a dark start. The grid follows Genesis's dgrid: ngrid points
! spanning +-dgrid, dx = 2*dgrid/(ngrid-1), center on axis. The built-in generator and
! the distribution import share this. Both make their own beam and bring no field.
!-

subroutine generate_seed_field (nslice_f)

integer nslice_f, ix, iy, is_g
real(rp) dx_grid, e0, xg, yg

!

if (grid_n_pts < 3 .or. grid_half_width <= 0) then
  call out_io (s_error$, r_name, 'CHECK GRID_N_PTS AND GRID_HALF_WIDTH.')
  err_flag = .true.;  return
endif
if (seed_power > 0 .and. seed_waist_size <= 0) then
  call out_io (s_error$, r_name, 'SEED_WAIST_SIZE MUST BE POSITIVE WHEN SEED_POWER > 0.')
  err_flag = .true.;  return
endif

dx_grid = 2 * grid_half_width / (grid_n_pts - 1)
call wavefront_init (wf, grid_n_pts, grid_n_pts, nslice_f, dx_grid, dx_grid, &
                     n_per * fbeam%slice_spacing, lambda0, 'x', 0.0_rp)

if (two_pol .and. .not. allocated(wf%Ey)) then
  allocate (wf%Ey(grid_n_pts, grid_n_pts, nslice_f))
  wf%Ey = 0
endif

if (seed_power > 0 .and. seed_polarization == 'y') then
  e0 = sqrt(4 * (mu_0_vac * c_light) * seed_power / (pi * seed_waist_size**2))
  do iy = 1, grid_n_pts
    yg = (iy - 1) * dx_grid - grid_half_width
    do ix = 1, grid_n_pts
      xg = (ix - 1) * dx_grid - grid_half_width
      wf%Ey(ix, iy, 1) = e0 * exp(-(xg**2 + yg**2) / seed_waist_size**2)
    enddo
  enddo
  do is_g = 2, nslice_f
    wf%Ey(:, :, is_g) = wf%Ey(:, :, 1)
  enddo
elseif (seed_power > 0) then
  e0 = sqrt(4 * (mu_0_vac * c_light) * seed_power / (pi * seed_waist_size**2))
  do iy = 1, grid_n_pts
    yg = (iy - 1) * dx_grid - grid_half_width
    do ix = 1, grid_n_pts
      xg = (ix - 1) * dx_grid - grid_half_width
      wf%Ex(ix, iy, 1) = e0 * exp(-(xg**2 + yg**2) / seed_waist_size**2)
    enddo
  enddo
  do is_g = 2, nslice_f
    wf%Ex(:, :, is_g) = wf%Ex(:, :, 1)
  enddo
endif

end subroutine generate_seed_field

end subroutine fel_init_wavefront

end module fel_init_mod
