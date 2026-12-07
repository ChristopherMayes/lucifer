!+
! Module fel_beam_mod
!
! Packed particle representation for FEL tracking, with its openPMD particle dump I/O,
! its conversion to and from Bmad's coord_struct at element boundaries, and the
! per-slice beam diagnostics.
!
! The coordinates are Bmad's. Each slice carries structure-of-arrays copies of
! coord_struct%vec(1:6) plus a weight:
!
!   x, y      [m]
!   px, py    transverse momentum over the reference momentum, P_xy/p0
!   z         -beta*c*(t - t_ref)  [m], the Bmad longitudinal coordinate
!   pz        (p - p0)/p0
!   weight    macroparticle charge [C], mapping to coord_struct%charge
!
! So conversion at an element boundary is a plain copy. (z, pz) is the conjugate pair of
! Bmad's s-based Hamiltonian. The normalization reference is stored once, as p0c [eV], as
! in Bmad. It is checked against each element's p0c at conversion. The quantities Genesis
! works in are derived and never stored: p0/(m_e c) from fel_p0_mc and the reference
! gamma from fel_gamma0. Genesis carries its reference gamma, gammaref, as an independent
! run parameter, and importing a dump defines p0c from it. Deriving gamma back from p0c
! reproduces gammaref to about 1 ulp. That is far below the 8e-7 constants floor of any
! Genesis comparison.
!
! The ponderomotive phase is derived and not stored. Genesis's per-particle theta is the
! sum of a common reference advance and a particle-specific lag. The common advance is
! the undulator's ku term plus the drift slippage term ks/(2 gamma0^2). It is one scalar
! per beam, phi0, kept by the tracker. The particle part is the Bmad z:
!
!   theta_j = phi0 - ks * tau_j,     tau_j = -z_j / beta_j = c*(t_j - t_ref)
!
! This reference-offset split is safe in FP32 and removes the theta-wrap hazard. z does
! not wrap, so there is no theta-wrap and slice-index update to get wrong at slice
! migration. The slice index is derived from z when needed.
! Note: A single precision GPU struct still needs z re-referenced per slice, since the
! phase needs about 1e-6 rad across about 1e5 wavelengths of bunch. That choice belongs
! to the device struct.
!
! Weights are carried throughout. Every reduction here and in fel_track_mod is weighted.
! The slice current is I = c * sum(w) / slice_spacing, and N_eff = (sum w)^2 / sum w^2 is
! a per-slice diagnostic. A uniform-weight beam reproduces Genesis.
!
! The arrays are packed because the FEL step advances every particle every internal
! step, and coord_struct is about 224 bytes against the 56 needed. coord_struct appears
! only at element boundaries. The arrays are allocated to a capacity that may exceed the
! fill count n. So slice migration can move particles without reallocating each step
! (manual sec-migration).
!-

module fel_beam_mod

use bmad
use hdf5_interface
use fel_h5_mod
use fel_record_mod
!$ use omp_lib

implicit none

! All physical constants come from sim_utils (m_electron, c_light, mu_0_vac). Genesis
! carries its own values. EG: an impedance of free space truncated to 376.73 where
! mu_0_vac*c_light is 376.7303... The transcription was first validated with Genesis's
! values (docs/validation.md). With Bmad's constants the relative difference
! against Genesis is about 8e-7, and that is the floor of any comparison.

!+
! Struct fel_slice_struct
!
! One beam slice in packed structure-of-arrays form, Bmad coordinates plus weight.
! Live particles are 1:n. The arrays may be larger.
!-

type fel_slice_struct
  real(rp), allocatable :: x(:)        ! [m]
  real(rp), allocatable :: px(:)       ! P_x/p0
  real(rp), allocatable :: y(:)        ! [m]
  real(rp), allocatable :: py(:)       ! P_y/p0
  real(rp), allocatable :: z(:)        ! -beta*c*(t - t_ref) [m]
  real(rp), allocatable :: pz(:)       ! (p - p0)/p0
  real(rp), allocatable :: weight(:)   ! Macroparticle charge [C]
  ! A label that follows the macroparticle. It is unique over the window and unchanged by
  ! migration, so a frame series can be read as trajectories (docs/reading-output.md).
  ! Written as openPMD's id record through coord_struct%ix_user. It is an 8-byte
  ! integer, since a beam of single electrons passes 2^31 - 1 particles above 344 pC.
  integer(8), allocatable :: id(:)
  integer :: n = 0                     ! Fill count.
  ! Independent transverse samples at load: (sum_g W_g)^2 / sum_g W_g^2 over the groups
  ! of particles that share transverse coordinates. This is the beamlet count for uniform
  ! beamlets, and N_eff for a load with no copies. The coherent source sizes its
  ! Gaussianity test by it. It is counted at load. Migration moves particles between
  ! slices and does not update it, which that use tolerates.
  real(rp) :: m_ind = 1
end type

!+
! Struct fel_beam_struct
!
! The whole beam: slices, the normalization reference, the common phase, and the dump
! metadata.
!-

type fel_beam_struct
  type (fel_slice_struct), allocatable :: slice(:)
  real(rp) :: p0c = 0              ! Reference momentum times c [eV]. The single stored
                                   !   reference. Derive p0/(m_e c) and the reference gamma
                                   !   with fel_p0_mc and fel_gamma0.
  real(rp) :: phi0 = 0             ! Common ponderomotive reference phase [rad].
  real(rp) :: wavelength = 0       ! Radiation wavelength [m]. From the input file: no dump carries it.
  real(rp) :: slice_spacing = 0    ! Longitudinal slice spacing [m]. From the input file likewise.
  integer :: n_wavelength = 1      ! Wavelengths per slice: slice_spacing / wavelength as an
                                   !   integer. Slippage rotates the slice ring by one index
                                   !   per n_wavelength undulator periods, which needs a whole
                                   !   number. Carried, since the quotient of the two reals
                                   !   can miss 12 in the last bit.
  real(rp) :: s0 = 0               ! Start of the time window [m].
  integer :: beamlet_size = 0      ! Beamlet size at generation. Carried for dump round trips.
  logical :: one4one = .false.     ! Genesis one4one flag. Carried for dump round trips.
  logical :: quiver_in_px = .false. ! Momentum convention (manual sec-unaveraged).
                                   !   False: stored px excludes the undulator quiver. This
                                   !   is the averaged chart, and the only convention the
                                   !   averaged code accepts. True: the unaveraged tracker
                                   !   is mid-region and px is the full kinetic momentum.
                                   !   Checked at region edges, since a hard-edge handoff
                                   !   injects K/gamma of spurious px.
end type

!+
! Struct fel_noise_tally_struct
!
! What a load's shot noise amounts to, summed over the slices fel_impose_noise has seen
! (docs/shot-noise.md). A group of N electrons loads R(N) of its shot-noise power
! (fel_shot_ratio), so a slice loads sum_g N_g R(N_g) against its own N_lambda. The low
! sums are over the slices that hold one electron or more and have a group under one.
! A slice that holds less than one electron in all is counted apart, since no load of
! it has a physical level.
!-

type fel_noise_tally_struct
  real(rp) :: n_electron = 0       ! Electrons in the slices that carry noise.
  real(rp) :: power = 0            ! sum_g N_g R(N_g) over them, at the fundamental.
  real(rp) :: n_electron_low = 0   ! Electrons in the slices with a group under one electron.
  real(rp) :: power_low = 0        ! sum_g N_g R(N_g) over those slices.
  integer :: n_slice = 0           ! Slices that carry noise.
  integer :: n_slice_low = 0       ! Slices of one electron or more with a group under one.
  integer :: n_slice_sub = 0       ! Slices that hold less than one electron in all.
  integer :: n_slice_thin = 0      ! Slices loaded with fewer beamlets than the input file's count.
  integer :: n_beamlet_min = huge(1)  ! Fewest beamlets in a slice that carries noise.
  integer :: method = 1            ! How the noise was imposed, fel_noise_first_order$ or fel_noise_weight$.
  real(rp) :: n_counted = 0        ! Electrons counted into weights by the weight load.
  real(rp) :: q_unit = 0           ! The charge of one of them in the sample mode [C].
end type

!+
! Struct fel_migrate_work_struct
!
! What fel_migrate_slices holds for one slice during a call: the particles that leave it,
! the replay of the serial scan, and the particles copied out on their way.
!-

type fel_migrate_work_struct
  integer :: n_mover = 0                    ! Particles that leave the slice.
  integer :: n_fill = 0                     ! Vacated places that take a replacement.
  integer :: n_left = 0                     ! Fill count once they have left, with the arrivals from below.
  integer, allocatable :: pos(:)            ! Their positions in the slice, ascending.
  integer, allocatable :: dest(:)           ! Destination slice of each. 0: dropped off the window.
  integer, allocatable :: order(:)          ! The order they leave in, as indices into pos.
  integer, allocatable :: hole(:)           ! A vacated place.
  integer, allocatable :: from(:)           ! The place its replacement is taken from.
  integer, allocatable :: place_below(:)    ! Place of each particle received from below.
  integer, allocatable :: place(:)          ! Place of each leaving particle in its destination.
  real(rp), allocatable :: x(:), px(:), y(:), py(:), z(:), pz(:), weight(:)   ! Copied out, in leaving order.
  real(rp), allocatable :: theta(:)         ! Phase of each when it left [rad].
  integer(8), allocatable :: id(:)
end type

! How the shot noise is imposed, beam.shot_noise_method (docs/shot-noise.md): through the
! weights, or by a kick of the phases sized to first order.

integer, parameter :: fel_noise_first_order$ = 1, fel_noise_weight$ = 2

!+
! Struct fel_weight_draw_struct
!
! The state of the weight load's draw as it goes from slice to slice (fel_weight_noise).
! In the sample mode the bunch's electrons are counted once, n_left of them not yet given
! to a slice, and each slice takes a binomial share of what is left, so the counts of all
! the slices sum to the bunch's exactly. In the keep mode every group holds its own
! charge and nothing is carried between slices.
!-

type fel_weight_draw_struct
  real(rp) :: q_unit = 0     ! The charge of one counted electron [C].
  real(rp) :: n_left = 0     ! Counted electrons not yet given to a slice.
  real(rp) :: q_left = 0     ! Mean charge of the slices not yet loaded [C].
  real(rp) :: q_total = 0    ! The bunch's charge [C].
  logical :: kept = .false.  ! Keep mode: each group holds its own charge.
end type

! This program's metadata sits under the root group lucifer, in a subgroup named for its
! role (fel_private_group): frame for where a frame was taken (fel_frame_attributes),
! field for the slippage residual (fel_write_slippage_residual), and checkpoint for the
! replay state (fel_write_checkpoint_group). openPMD puts everything it governs under
! basePath. So a reader following the standard never looks here, and the file root keeps
! only the standard's declarations. A file is a checkpoint only when lucifer/checkpoint
! exists with this string. The lucifer group itself is on every frame and field file.
! A continuation requires the string exactly and refuses any other.

character(*), parameter :: fel_private_root$ = 'lucifer'
character(*), parameter :: fel_checkpoint_format$ = 'lucifer-checkpoint 2.0'
character(*), parameter :: fel_frame_format$ = 'lucifer-frames 3.0'

!+
! Struct fel_checkpoint_struct
!
! Where a checkpoint was written. fel_read_openpmd_beam reads it from the checkpoint
! group in continuation mode. The field file and the tracking window are checked against
! it (fel_read_openpmd_into_field, fel_setup_schedule).
!-

type fel_checkpoint_struct
  logical :: loaded = .false.          ! A checkpoint group was read.
  real(rp) :: s = 0                    ! Position both frames were written at [m].
  integer :: ix_ele = -1               ! Index of the element the checkpoint completed.
  character(40) :: ele_name = ''       ! That element's name.
end type

!+
! Struct fel_slice_diag_struct
!
! Per-slice beam diagnostics at one output position: the quantities of Genesis's
! DiagBeam::calc, weighted, under Bmad-style names and normalizations. mean_ and sigma_
! follow the convention of wavefront_transverse_moments. gamma is the Lorentz factor.
! Bmad's 'energy' is the total energy in eV, which none of these are. Each entry notes
! the Genesis output dataset it compares against.
!
! This struct is the Genesis-comparison instrument. It holds only quantities a Genesis
! output can check. Production moment diagnostics (mean vector, sigma matrix,
! emittances) go through Bmad's bunch_params_struct, where calc_bunch_params owns the
! definitions.
!-

type fel_slice_diag_struct
  real(rp) :: mean_energy = 0      ! Weighted <E> = <gamma>*m_e c^2 [eV], Bmad's
                                   !   convention (energy means eV). Genesis 'energy'
                                   !   is <gamma>. Divide by m_electron to compare.
  real(rp) :: sigma_energy = 0     ! rms energy spread [eV]. Genesis 'energyspread'
                                   !   is the same in units of gamma.
  real(rp) :: bunching = 0         ! |sum w e^{i theta}| / sum w. Genesis 'bunching'.
  real(rp) :: bunching_phase = 0   ! arg(sum w e^{i theta}). Genesis 'bunchingphase'.
  real(rp) :: mean_x = 0, mean_y = 0    ! Weighted centroid [m]. Genesis 'xposition', 'yposition'.
  real(rp) :: sigma_x = 0, sigma_y = 0  ! Weighted rms size [m]. Genesis 'xsize', 'ysize'.
  real(rp) :: mean_px = 0, mean_py = 0  ! Weighted <P_x/p0>, <P_y/p0>, Bmad normalization.
                                        !   Genesis 'pxposition' is this times p0/(m_e c).
  real(rp) :: n_eff = 0            ! (sum w)^2 / sum w^2 (no Genesis counterpart).
  real(rp) :: current = 0          ! c * sum(w) / slice_spacing [A]. Genesis 'current'.
end type

contains

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_gamma_of (p0_mc, pz) result (gamma)
!
! Routine to return a particle's Lorentz factor, derived from the stored momentum
! coordinates. Exact algebra: gamma = sqrt(P^2 + 1) with P = p0_mc * (1 + pz) the total
! momentum over m_e c.
!
! Input:
!   p0_mc   -- real(rp): Reference momentum p0/(m_e c). See fel_p0_mc.
!   pz      -- real(rp): Bmad pz = (p - p0)/p0.
!
! Output:
!   gamma   -- real(rp): Lorentz factor.
!-

elemental function fel_gamma_of (p0_mc, pz) result (gamma)
real(rp), intent(in) :: p0_mc, pz
real(rp) gamma
gamma = sqrt((p0_mc * (1 + pz))**2 + 1)
end function

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_beta_of (p0_mc, pz) result (beta)
!
! Routine to return a particle's velocity beta, derived from the stored momentum
! coordinates. Exact algebra: beta = P/gamma = P/sqrt(P^2 + 1) with P = p0_mc * (1 + pz)
! the total momentum over m_e c. The trajectory time follows as tau = -z/beta, which is
! c*(t - t_ref) in meters.
!
! Input:
!   p0_mc   -- real(rp): Reference momentum p0/(m_e c). See fel_p0_mc.
!   pz      -- real(rp): Bmad pz = (p - p0)/p0.
!
! Output:
!   beta    -- real(rp): Velocity over c.
!-

elemental function fel_beta_of (p0_mc, pz) result (beta)
real(rp), intent(in) :: p0_mc, pz
real(rp) beta, p_mc
p_mc = p0_mc * (1 + pz)
beta = p_mc / sqrt(p_mc**2 + 1)
end function

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_p0_mc (beam) result (p0_mc)
!
! Routine to return the dimensionless reference momentum p0/(m_e c) = p0c/m_electron,
! derived from the beam's one stored reference p0c. Bmad px times this is Genesis px.
! Hoist this out of particle loops. It is one division and need not be done per
! particle.
!
! Input:
!   beam    -- fel_beam_struct: The beam.
!
! Output:
!   p0_mc   -- real(rp): Reference momentum over m_e c.
!-

elemental function fel_p0_mc (beam) result (p0_mc)
type (fel_beam_struct), intent(in) :: beam
real(rp) p0_mc
p0_mc = beam%p0c / m_electron
end function

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_gamma0 (beam) result (gamma0)
!
! Routine to return the gamma of the reference momentum (Genesis's gammaref), derived
! from the beam's one stored reference p0c. Hoist this out of particle loops. It is one
! sqrt and need not be done per particle.
!
! Input:
!   beam    -- fel_beam_struct: The beam.
!
! Output:
!   gamma0  -- real(rp): Reference Lorentz factor sqrt((p0c/m_electron)^2 + 1).
!-

elemental function fel_gamma0 (beam) result (gamma0)
type (fel_beam_struct), intent(in) :: beam
real(rp) gamma0
gamma0 = sqrt((beam%p0c / m_electron)**2 + 1)
end function

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_assert_averaged_chart (beam, where_str, err_flag)
!
! Routine to refuse a beam whose stored px still carries the undulator quiver. That
! happens when the unaveraged tracker leaves its region without restoring the averaged
! convention. Every averaged-physics or seam entry point calls this. A hard-edge handoff
! injects spurious transverse momentum of order K/gamma, comparable to the beam
! divergence. Downstream it shows as unexplained emittance growth (manual
! sec-unaveraged).
!
! Input:
!   beam        -- fel_beam_struct: The beam whose chart flag is checked.
!   where_str   -- character(*): Caller identification for the error message.
!
! Output:
!   err_flag    -- logical: Set True if the beam is in the quiver chart, False otherwise.
!-

subroutine fel_assert_averaged_chart (beam, where_str, err_flag)

type (fel_beam_struct) beam
character(*) where_str
logical err_flag
character(*), parameter :: r_name = 'fel_assert_averaged_chart'

!

err_flag = .false.
if (.not. beam%quiver_in_px) return

err_flag = .true.
call out_io (s_error$, r_name, 'BEAM px STILL CARRIES THE UNDULATOR QUIVER (quiver_in_px IS SET):', &
        'THE UNAVERAGED TRACKER DID NOT HAND BACK THE AVERAGED CONVENTION AT A RAMP END.', &
        'AVERAGED PHYSICS AND THE SEAM REFUSE THIS CHART. AT: ' // trim(where_str))

end subroutine fel_assert_averaged_chart

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_theta (beam, sl, ip, ks) result (theta)
!
! Routine to return the ponderomotive phase of particle ip: theta = phi0 - ks*tau with
! tau = -z/beta. See the module header for the reference-offset split.
!
! Input:
!   beam    -- fel_beam_struct: The beam (for phi0 and the reference momentum).
!   sl      -- fel_slice_struct: Slice holding the particle.
!   ip      -- integer: Particle index within the slice.
!   ks      -- real(rp): Radiation wavenumber twopi/wavelength [1/m].
!
! Output:
!   theta   -- real(rp): Ponderomotive phase [rad].
!-

function fel_theta (beam, sl, ip, ks) result (theta)

type (fel_beam_struct) beam
type (fel_slice_struct) sl
integer ip
real(rp) ks, theta, beta

!

beta = fel_beta_of(fel_p0_mc(beam), sl%pz(ip))
theta = beam%phi0 + ks * sl%z(ip) / beta      ! phi0 - ks*(-z/beta)

end function fel_theta

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_read_openpmd_beam (beam, file_name, gamma0, n_slice, wavelength, spacing,
!                                                    ele, err_flag, continuation, ckpt)
!
! Routine to read an openPMD-beamphysics particle file written by fel_write_openpmd_beam
! back into a packed beam, weights included. This is the inverse of that routine: one
! particlePatch per slice, in window order, empty patches included.
!
! n_slice is the window the input file asked for, and the file must agree. A dump carries one
! patch per slice. So a different patch count means the input file and the file describe
! different runs, and the run is refused. Pass -1 when the input file states no window, the
! usual case for a restart, and the file's patch count defines it. A bunch that is not a
! sliced window belongs on the bunch path (beam.position_file). That path slices it
! by load_mode instead of assuming a slicing the bunch does not carry.
!
! Neither beamlet_size nor one4one is read. one4one says every macroparticle carries one
! electron, so the weights decide it.
!
! The reference phase starts at zero, and each particle's z is the folded lag the file's
! time gives back. This is an initialization: a fresh run from the standard records. A
! continuation instead asks for the state the run had: phi0 and every z from the file's
! checkpoint group (fel_write_checkpoint_group). A continuation refuses a file without a
! complete group that agrees with the records, since a fallback to the fold would hide
! the loss the group exists to close. The caller states the mode. It is never inferred
! from the file.
!
! Input:
!   file_name    -- character(*): File to read.
!   gamma0       -- real(rp): Reference gamma for the run, from the lattice.
!   n_slice      -- integer: Slices the input file's window has, or -1 to take the file's.
!   wavelength   -- real(rp): Radiation wavelength [m], from the input file.
!   spacing      -- real(rp): Slice spacing [m], from the input file.
!   ele          -- ele_struct: Element to convert the coordinates against.
!   continuation -- logical, optional: Rebuild phi0 and z from the checkpoint group,
!                     refusing a file that has no complete one? Default is False, an
!                     initialization, which ignores the group and says so when it is there.
!
! Output:
!   beam        -- fel_beam_struct: Beam read from the file.
!   err_flag    -- logical: Set True on error, False otherwise.
!   ckpt        -- fel_checkpoint_struct, optional: Where the checkpoint was written, for a
!                    continuation. Left as it was for an initialization.
!-

subroutine fel_read_openpmd_beam (beam, file_name, gamma0, n_slice, wavelength, spacing, ele, err_flag, &
                                  continuation, ckpt)

type (fel_beam_struct), target :: beam
type (fel_slice_struct), pointer :: sl
type (ele_struct) ele
type (beam_struct) beam_b
type (fel_checkpoint_struct), optional :: ckpt
integer(hid_t) f_id, g_id                    ! The checkpoint group's file, for the helpers below.
integer is, ip, np, nb, n_slice, n_win
real(rp) gamma0, q_file, wavelength, spacing, t0_ref, t0_p
logical err_flag, err
logical, optional :: continuation
character(*) file_name
character(*), parameter :: r_name = 'fel_read_openpmd_beam'

!

err_flag = .true.

if (gamma0 <= 1) then
  call out_io (s_error$, r_name, 'gamma0 MUST EXCEED 1. GOT: \es12.4\ ', r_array = [gamma0])
  return
endif

! p0c is the one stored reference. phi0 starts at zero here, with the particle lag in z.
! A continuation replaces both from the checkpoint group once the slices are built. The
! wavelength and spacing are the input file's, since a dump carries the beam and not the run's
! parameters.

beam%p0c = sqrt(gamma0**2 - 1) * m_electron
beam%phi0 = 0
beam%wavelength = wavelength
beam%slice_spacing = spacing
beam%n_wavelength = fel_n_wavelength(spacing, wavelength, err)
if (err) return
beam%beamlet_size = 0        ! No dump format carries it. Each slice counts its own.
beam%s0 = 0

call hdf5_read_beam (file_name, beam_b, err, ele)
if (err) return

nb = size(beam_b%bunch)
n_win = nb
if (n_slice > 0) n_win = n_slice

if (nb /= n_win) then
  call out_io (s_error$, r_name, &
      'FILE HAS \i0\ PARTICLE PATCHES BUT THE INPUT FILE ASKED FOR \i0\ SLICES.', &
      'FILE: ' // trim(file_name), &
      'A DUMP CARRIES ONE PATCH PER SLICE, SO THE INPUT FILE AND THE FILE DESCRIBE DIFFERENT RUNS.', &
      i_array = [nb, n_win])
  return
endif

if (allocated(beam%slice)) deallocate(beam%slice)
allocate (beam%slice(n_win))

do is = 1, n_win
  np = size(beam_b%bunch(is)%particle)
  call fel_slice_reallocate (beam%slice(is), np)
  beam%slice(is)%n = np
  if (np == 0) cycle

  ! A patch is one slice, so its particles share one placement. The file's timeOffset is
  ! the reference time plus the slice's own offset. The lag it does not contain is the
  ! time record, which vec(5) came back from. A patch whose placements disagree puts
  ! particles from different slices in one slice. Averaging them would move charge along
  ! the bunch without notice.

  t0_ref = beam_b%bunch(is)%particle(1)%t + &
           beam_b%bunch(is)%particle(1)%vec(5) / (beam_b%bunch(is)%particle(1)%beta * c_light)
  do ip = 1, np
    t0_p = beam_b%bunch(is)%particle(ip)%t + &
           beam_b%bunch(is)%particle(ip)%vec(5) / (beam_b%bunch(is)%particle(ip)%beta * c_light)
    ! The scale is one slice step in time, which is what the placement distinguishes. The
    ! offset itself cannot be the scale: a single-slice window places its one slice at zero.

    if (abs(t0_p - t0_ref) > 1e-6_rp * spacing / c_light) then
      call out_io (s_error$, r_name, 'PARTICLE \i0\ OF SLICE \i0\ CARRIES A DIFFERENT ' // &
                   'TIMEOFFSET FROM THE FIRST OF ITS PATCH.', &
                   'FILE: ' // trim(file_name), &
                   'A PATCH IS ONE SLICE AND ITS PARTICLES SHARE ONE PLACEMENT IN THE BUNCH.', &
                   i_array = [ip, is])
      return
    endif
  enddo

  call fel_bunch_to_slice (beam_b%bunch(is), ele, beam%slice(is), err)
  if (err) return
enddo

! The replay state. A continuation rebuilds the split the run had, phi0 and each
! particle's z, from the group lucifer/checkpoint. The group is checked against the
! records beside it before anything is taken from it: the format string, every member,
! the partition, the order of the ids, and each coordinate against the folded time it
! was written from. A group attached to the wrong particles passes every structural
! check, and the last check is for that case.

call read_checkpoint_group (err)
if (err) return

! one4one: every weight is one electron charge.

beam%one4one = .true.
do is = 1, n_win
  sl => beam%slice(is)
  if (sl%n == 0) cycle
  if (any(abs(sl%weight(1:sl%n) - e_charge) > 1e-9_rp * e_charge)) beam%one4one = .false.
enddo

q_file = 0
do is = 1, n_win
  sl => beam%slice(is)
  if (sl%n > 0) q_file = q_file + sum(sl%weight(1:sl%n))
enddo

if (q_file <= 0) then
  call out_io (s_error$, r_name, 'FILE CARRIES NO CHARGE: ' // trim(file_name), &
               'EVERY WEIGHT IS ZERO, SO THE BEAM WOULD TRACK AND RADIATE NOTHING.')
  return
endif

! No dump format says how the slices were loaded. So each slice counts its independent
! transverse samples from its own coordinates. Copies made by a loader share theirs to
! the bit, and nothing else does.

! Each slice sorts its own particles and writes its own count, so the slices are counted
! in parallel. On a file of 528 slices of 8192 particles the count was three fifths of
! the time to read the beam.

block
  integer, allocatable :: group(:)
  integer n_group
  !$OMP PARALLEL DO private(sl, group, n_group) schedule(dynamic)
  do is = 1, n_win
    sl => beam%slice(is)
    call fel_transverse_groups (sl, group, n_group)
    sl%m_ind = fel_m_ind (sl, group, n_group)
  enddo
  !$OMP END PARALLEL DO
end block

err_flag = .false.

!------------------------------------------------------------------------------
! The checkpoint group, read after the slices are built from the records.

contains

subroutine read_checkpoint_group (gerr)

type (hdf5_info_struct) info
real(rp) phi0_c, s_c, p0_mc, dz_fold, worst, tol
real(rp), allocatable :: zz(:)
integer, allocatable :: ids(:), counts(:)
integer is, ip, k, n, ix_c, h5_err
logical gerr, err, exists, cont
character(60) fmt_str
character(40) name_c

! The fold's rounding sets the scale a coordinate is checked against. The folded lag is
! z + beta phi0 lambda/2pi, near 1e-8 m on the check lines. Its trip through the time
! record and back is good to 1e-16 of itself. So the round trip moves a coordinate by
! 1e-24 m, and a permuted coordinate moves by a fraction of a wavelength. A billionth of
! a wavelength is four orders above the first and eight below the second.

gerr = .true.
cont = logic_option(.false., continuation)
tol = 1.0e-9_rp * wavelength

call hdf5_open_file (file_name, 'READ', f_id, err, .false.)
if (err) return
g_id = fel_private_group (f_id, 'checkpoint', .false., err)
if (err) then
  call h5fclose_f (f_id, h5_err)
  return
endif
exists = (g_id >= 0)

if (.not. cont) then
  if (exists) then
    call out_io (s_info$, r_name, 'The beam file carries a checkpoint group, ignored: ' // &
         'run.continuation is off, so the run starts from the standard records with phi0 at zero.')
    call H5Gclose_f (g_id, h5_err)
  endif
  call h5fclose_f (f_id, h5_err)
  gerr = .false.
  return
endif

if (.not. exists) then
  call h5fclose_f (f_id, h5_err)
  call fel_say_no_checkpoint (file_name, r_name)
  return
endif

! Every member, before any value is used.

if (member_missing('checkpointFormat', .true.) .or. member_missing('phi0', .true.) .or. &
    member_missing('sPosition', .true.) .or. member_missing('elementIndex', .true.) .or. &
    member_missing('elementName', .true.) .or. member_missing('sliceCount', .false.) .or. &
    member_missing('id', .false.) .or. member_missing('z', .false.)) then
  call close_both ();  return
endif

fmt_str = ''          ! The reads fill the characters they have and leave the rest.
name_c = ''
call hdf5_read_attribute_string (g_id, 'checkpointFormat', fmt_str, err, .true.)
if (err) then
  call close_both ();  return
endif
if (trim(fmt_str) /= fel_checkpoint_format$) then
  call close_both ()
  call printable (fmt_str)
  call out_io (s_error$, r_name, 'CHECKPOINT VERSION NOT KNOWN TO THIS TRACKER: "' // trim(fmt_str) // '".', &
       'THIS TRACKER READS "' // fel_checkpoint_format$ // '". THE FILE: ' // trim(file_name))
  return
endif

! The partition: one count per slice, the same counts the records' patches gave.

n = sum(beam%slice(:)%n)
info = hdf5_object_info (g_id, 'sliceCount', err, .true.)
if (err .or. info%data_dim(1) /= n_win) then
  call close_both ()
  call out_io (s_error$, r_name, 'CHECKPOINT PARTITION DOES NOT MATCH THE RECORDS: sliceCount HAS \i0\ ' // &
       'ENTRIES AND THE FILE \i0\ PATCHES.', 'THE FILE: ' // trim(file_name), &
       i_array = [int(info%data_dim(1)), n_win])
  return
endif
allocate (counts(n_win), ids(n), zz(n))
call hdf5_read_dataset_int (g_id, 'sliceCount', counts, err)
if (err) then
  call close_both ();  return
endif
if (any(counts /= beam%slice(:)%n)) then
  call close_both ()
  is = first_mismatch(counts)
  call out_io (s_error$, r_name, 'CHECKPOINT PARTITION DOES NOT MATCH THE RECORDS: SLICE \i0\ HOLDS \i0\ ' // &
       'PARTICLES IN THE GROUP AND \i0\ IN THE PATCHES.', 'THE FILE: ' // trim(file_name), &
       i_array = [is, counts(is), beam%slice(is)%n])
  return
endif

info = hdf5_object_info (g_id, 'id', err, .true.)
if (.not. err .and. info%data_dim(1) == n) info = hdf5_object_info (g_id, 'z', err, .true.)
if (err .or. info%data_dim(1) /= n) then
  call close_both ()
  call out_io (s_error$, r_name, 'CHECKPOINT PARTITION DOES NOT MATCH THE RECORDS: id OR z HAS \i0\ ' // &
       'ENTRIES AND THE RECORDS \i0\ PARTICLES.', 'THE FILE: ' // trim(file_name), &
       i_array = [int(info%data_dim(1)), n])
  return
endif
call hdf5_read_dataset_int (g_id, 'id', ids, err)
if (.not. err) call hdf5_read_dataset_real (g_id, 'z', zz, err)
if (.not. err) call hdf5_read_attribute_real (g_id, 'phi0', phi0_c, err, .true.)
if (.not. err) call hdf5_read_attribute_real (g_id, 'sPosition', s_c, err, .true.)
if (.not. err) call hdf5_read_attribute_int (g_id, 'elementIndex', ix_c, err, .true.)
if (.not. err) call hdf5_read_attribute_string (g_id, 'elementName', name_c, err, .true.)
call close_both ()
if (err) return

! The order, then the coordinates against the fold they were written through.

p0_mc = fel_p0_mc(beam)
k = 0
worst = 0
do is = 1, n_win
  sl => beam%slice(is)
  do ip = 1, sl%n
    k = k + 1
    if (ids(k) /= sl%id(ip)) then
      call out_io (s_error$, r_name, 'CHECKPOINT ORDER DOES NOT MATCH THE RECORDS: ' // &
           'PARTICLE \i0\ OF SLICE \i0\ IS id \i0\ IN THE GROUP AND \i0\ IN THE RECORDS.', &
           'THE FILE: ' // trim(file_name), &
           i_array = [ip, is, ids(k), int(sl%id(ip))])
      return
    endif
    dz_fold = fel_beta_of(p0_mc, sl%pz(ip)) * phi0_c * wavelength / twopi
    worst = max(worst, abs(sl%z(ip) - (zz(k) + dz_fold)))
  enddo
enddo
if (worst > tol) then
  call out_io (s_error$, r_name, 'CHECKPOINT COORDINATES DISAGREE WITH THE RECORDS: A z IN THE GROUP, ' // &
       'FOLDED WITH THE GROUP''S phi0, IS \es10.2\ m FROM THE RECORD''S,', &
       'AGAINST \es10.2\ m ALLOWED FOR THE FOLD''S ROUNDING.', &
       'THE FILE: ' // trim(file_name), r_array = [worst, tol])
  return
endif

! The group is shown to be this beam's, so take it.

beam%phi0 = phi0_c
k = 0
do is = 1, n_win
  sl => beam%slice(is)
  sl%z(1:sl%n) = zz(k+1:k+sl%n)
  k = k + sl%n
enddo
if (present(ckpt)) then
  ckpt%loaded = .true.
  ckpt%s = s_c
  ckpt%ix_ele = ix_c
  ckpt%ele_name = name_c
endif
call out_io (s_info$, r_name, 'The beam file carries a checkpoint at s = \es14.6\ m after element ' // &
     trim(name_c) // ': phi0 = \es14.6\ rad and every z restored, the fold agreeing to \es9.2\ m.', &
     r_array = [s_c, phi0_c, worst])
gerr = .false.

end subroutine read_checkpoint_group

!------------------------------------------------------------------------------

function member_missing (name, is_attr) result (missing)
type (hdf5_info_struct) minfo
logical missing, is_attr, merr
character(*) name
if (is_attr) then
  minfo = hdf5_attribute_info (g_id, name, merr, .false.)
  missing = merr
else
  missing = .not. hdf5_exists (g_id, name, merr, .false.)
endif
if (missing) call out_io (s_error$, r_name, 'CHECKPOINT MEMBER MISSING: ' // name // '. THE GROUP IS ' // &
                          'INCOMPLETE AND NOTHING IS TAKEN FROM IT. THE FILE: ' // trim(file_name))
end function member_missing

!------------------------------------------------------------------------------

function first_mismatch (counts) result (is_m)
integer counts(:), is_m
do is_m = 1, size(counts)
  if (counts(is_m) /= beam%slice(is_m)%n) return
enddo
end function first_mismatch

!------------------------------------------------------------------------------

subroutine close_both ()
integer c_err
call H5Gclose_f (g_id, c_err)
call h5fclose_f (f_id, c_err)
end subroutine close_both

!------------------------------------------------------------------------------
! A string read from a file another writer made can carry bytes that are not text, EG a
! variable-length attribute read through the fixed-length path. The message shows them
! as question marks rather than as raw bytes.

subroutine printable (str)
integer i, ic
character(*) str
do i = 1, len(str)
  ic = iachar(str(i:i))
  if (ic < 32 .or. ic > 126) str(i:i) = '?'
enddo
end subroutine printable

end subroutine fel_read_openpmd_beam

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_assert_not_interior_frame (file_name, which, err_flag)
!
! Routine to refuse a beam file written inside an undulator as a run's initial beam. A
! frame taken there holds the coordinates the selected tracking method produced, an
! ordinary particle record (docs/reading-output.md). A run cannot start from it. The
! averaged map would take the frame as an entrance and give it the K/gamma a hard-edge
! handoff injects. The unaveraged mode would need the segment position and the ramp
! state, which no file holds.
!
! The test is where the frame was taken, and never what its momenta look like. It is the
! same for a frame either method wrote.
!
! A frame of an FEL element records sElement and elementLength (fel_frame_attributes). A
! file carrying neither is an external bunch, a frame from a break, or an ordinary dump,
! and loads as before. Their absence is that assumption and not proof of a boundary.
!
! Note: An element's faces are the device's, since a superimposed element cannot cut an
! undulator this tracker tracks (fel_assert_wiggler_sane). A device tracked in pieces
! would need the writer to stamp the boundary, rather than this reader to infer it.
!
! A continuation is a different question, answered where it is asked. It needs a
! checkpoint, and refuses a frame that carries none wherever the frame was taken.
!
! Input:
!   file_name -- character(*): The file the input file names.
!   which     -- character(*): The input naming it, for the message.
!
! Output:
!   err_flag  -- logical: Set True if the file was written inside a device, False otherwise.
!-

subroutine fel_assert_not_interior_frame (file_name, which, err_flag)

type (hdf5_info_struct) info
integer(hid_t) f_id, g_id
integer h5_err
real(rp) s_ele, l_ele
logical err_flag, err
character(*) file_name, which
character(40) name_ele
character(*), parameter :: r_name = 'fel_assert_not_interior_frame'
! A length no lattice resolves, the same one the checkpoint's eligibility uses. The walk
! reaches an element's end by accumulation and can miss it in the last bit.
real(rp), parameter :: tol = 1.0e-9_rp

!

err_flag = .false.
call hdf5_open_file (file_name, 'READ', f_id, err, .false.)
if (err) return                      ! Not a file this reader opens. Others say so.

g_id = fel_private_group (f_id, 'frame', .false., err)
if (err .or. g_id < 0) then          ! No frame group: an external bunch, which loads as before.
  call h5fclose_f (f_id, h5_err)
  return
endif

info = hdf5_attribute_info (g_id, 'sElement', err, .false.)
if (err) then                        ! No device on the frame, so nothing to place it in.
  call H5Gclose_f (g_id, h5_err)
  call h5fclose_f (f_id, h5_err)
  return
endif

name_ele = ''
call hdf5_read_attribute_real (g_id, 'sElement', s_ele, err, .true.)
if (.not. err) call hdf5_read_attribute_real (g_id, 'elementLength', l_ele, err, .true.)
if (.not. err) call hdf5_read_attribute_string (g_id, 'elementName', name_ele, err, .false.)
call H5Gclose_f (g_id, h5_err)
call h5fclose_f (f_id, h5_err)
if (err) return

if (s_ele <= tol .or. s_ele >= l_ele - tol) return     ! A face, which is a place to start.

err_flag = .true.
call out_io (s_error$, r_name, trim(which) // ' NAMES A FRAME WRITTEN INSIDE AN UNDULATOR,', &
      'WHICH IS NOT A PLACE A RUN STARTS: ' // trim(file_name), &
      'IT SITS \es12.4\ m INTO ' // trim(name_ele) // ', A DEVICE \es12.4\ m LONG. ITS RECORDS', &
      'ARE THE COORDINATES THE TRACKER HELD THERE. WHAT A RUN WOULD NEED BESIDE THEM IS THE', &
      'SEGMENT''S OWN STATE, WHERE IN THE DEVICE THE BEAM SITS AND WHAT THE FIELD''S RAMP IS', &
      'DOING THERE, AND NO FILE HOLDS IT.', &
      'POSSIBLE SOLUTION: START FROM A FRAME AT AN ELEMENT BOUNDARY, OR FROM A DUMP.', &
      r_array = [s_ele, l_ele])

end subroutine fel_assert_not_interior_frame

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_assert_checkpoint_present (file_name, err_flag)
!
! Routine to refuse a continuation from a file with no checkpoint group, before anything
! else is asked of the file. fel_read_openpmd_beam makes the same refusal once the
! records are read. This one comes first, so a file that is not an openPMD beam at all is
! refused for the checkpoint it lacks. Otherwise it would be told to convert a Genesis
! dump.
!
! Input:
!   file_name -- character(*): The file the input file names as beam.file.
!
! Output:
!   err_flag  -- logical: Set True if the file opens and holds no checkpoint group.
!-

subroutine fel_assert_checkpoint_present (file_name, err_flag)

integer(hid_t) f_id, g_id
integer h5_err
logical err_flag, err, exists
character(*) file_name
character(*), parameter :: r_name = 'fel_assert_checkpoint_present'

!

err_flag = .false.
call hdf5_open_file (file_name, 'READ', f_id, err, .false.)
if (err) return                      ! Not a file this reader opens. Others say so.
g_id = fel_private_group (f_id, 'checkpoint', .false., err)
exists = (g_id >= 0)
if (exists) call H5Gclose_f (g_id, h5_err)
call h5fclose_f (f_id, h5_err)
if (exists) return
err_flag = .true.
call fel_say_no_checkpoint (file_name, r_name)

end subroutine fel_assert_checkpoint_present

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_say_no_checkpoint (file_name, r_name)
!
! Routine to print the one message for a continuation from a file with no checkpoint
! group. Both places that find one call it (fel_assert_checkpoint_present,
! fel_read_openpmd_beam).
!-

subroutine fel_say_no_checkpoint (file_name, r_name)

character(*) file_name, r_name

!

call out_io (s_error$, r_name, 'CONTINUATION FROM A BEAM FILE WITH NO CHECKPOINT GROUP: ' // &
     trim(file_name), &
     'A CHECKPOINT IS WRITTEN AT AN ELEMENT BOUNDARY OUTSIDE EVERY UNDULATOR OR AT THE PHYSICAL END', &
     'OF ONE. A FRAME FROM INSIDE AN ELEMENT, FROM A SLICED ENDPOINT INSIDE AN UNDULATOR, OR FROM', &
     'BEFORE THE GROUP EXISTED IS NOT ONE, AND NOTHING IS TAKEN FROM IT.')

end subroutine fel_say_no_checkpoint

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_write_openpmd_beam (beam, ele, file_name, err_flag, is1, is2, kinetic_ok, s_pos)
!
! Routine to write a packed beam as an openPMD-beamphysics particle file, one bunch per
! slice through Bmad's hdf5_write_beam. Unlike a Genesis dump the file carries the
! per-particle weight, as openPMD's macro-charge. So a weighted beam survives the round
! trip.
!
! Each slice is one openPMD particlePatch, in window order, so an empty slice is a
! zero-count patch and not a gap. The patch count is the window. Nothing else about the
! window is written: the wavelength, spacing and beamlet size belong to the input file, and
! one4one follows from the weights.
!
! The reference phase is folded into each particle's time coordinate (fold_phi0 in
! fel_slice_to_bunch). So the file states the whole ponderomotive phase, and a reader
! that restarts phi0 at zero gets the state back exactly. Read the header of
! fel_slice_to_bunch before changing this call.
!
! Input:
!   beam        -- fel_beam_struct: Beam to write.
!   ele         -- ele_struct: Element the beam sits at, for the coord_struct conversion.
!   file_name   -- character(*): File to create.
!   is1, is2    -- integer, optional: The slice range to write. Default is the whole window.
!   kinetic_ok  -- logical, optional: Accept a frame from inside an unaveraged segment,
!                    whose px is the kinetic momentum and not the averaged tracker's? The
!                    beam is then written and not refused. Default is False.
!   s_pos       -- real(rp), optional: Where along ele the beam sits, for a frame taken
!                    inside an element (fel_slice_to_bunch). Default is the upstream end.
!
! Output:
!   err_flag    -- logical: Set True on error, False otherwise.
!-

subroutine fel_write_openpmd_beam (beam, ele, file_name, err_flag, is1, is2, kinetic_ok, s_pos)

type (fel_beam_struct), target :: beam
type (ele_struct) ele
type (beam_struct) beam_b
real(rp), optional :: s_pos
integer is, nb, nslice, i1, i2
integer, optional :: is1, is2
logical err_flag, err
logical, optional :: kinetic_ok
character(*) file_name
character(*), parameter :: r_name = 'fel_write_openpmd_beam'

!

err_flag = .true.
nslice = size(beam%slice)

! The file is written through Bmad's bunch, whose particles are indexed by a default
! integer and whose ix_user holds the label.

if (sum(int(beam%slice(:)%n, 8)) > huge(1)) then
  call out_io (s_error$, r_name, 'A BEAM OF ' // fel_int8_str(sum(int(beam%slice(:)%n, 8))) // &
               ' PARTICLES IS NOT WRITTEN: ' // trim(file_name), &
               'A BEAM FILE HOLDS AT MOST ' // int_str(huge(1)) // ' PARTICLES.')
  return
endif

! The slices to write. Only a frame series carries a range of the window. Then the patch
! count is the range's length, and the file says which range it is.

i1 = integer_option(1, is1)
i2 = integer_option(nslice, is2)

if (sum(beam%slice(i1:i2)%n) == 0) then
  call out_io (s_error$, r_name, 'BEAM HAS NO PARTICLES IN ANY SLICE; NOTHING TO WRITE.', &
               'FILE: ' // trim(file_name))
  return
endif

! Every slice becomes a patch, empty ones included. The patch count is the window, or the
! range asked for.

call reallocate_beam (beam_b, i2 - i1 + 1)

do is = i1, i2
  call fel_slice_to_bunch (beam, beam%slice(is), ele, beam_b%bunch(is - i1 + 1), err, &
                           fold_phi0 = .true., ix_slice = is, kinetic_ok = kinetic_ok, &
                           s_pos = s_pos)
  if (err) return
enddo
nb = i2 - i1 + 1

! One patch per slice, in window order. Nothing else about the window is written.

call hdf5_write_beam (file_name, beam_b%bunch(1:nb), .false., err, as_patches = .true.)
if (err) return

err_flag = .false.

end subroutine fel_write_openpmd_beam

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_write_checkpoint_group (file_name, s_ckpt, ix_done, ele_name, err_flag, beam)
!
! Routine to add the group lucifer/checkpoint to a beam or field frame written at an
! eligible boundary (fel_checkpoint_eligible). The group is the tracker's replay state.
! It sits beside the standard openPMD records and changes none of them. Its attributes
! say where the frame was taken: sPosition, and the elementIndex and elementName of the
! element the run had completed. checkpointFormat names this layout. With beam present
! the group also carries the reference phase phi0 and the count of every slice. Per
! particle, in the records' order, it carries the id and the longitudinal coordinate z
! as the tracker holds it, copied and not recomputed.
!
! The standard records fold phi0 into each particle's time (fel_slice_to_bunch). That is
! exact for a reader of the file and not for a continuation of the run. The fold rebuilds
! an equal phase at another magnitude. So the deposit phase of a high-gain segment
! differs by phi0 times the machine epsilon, and the gain amplifies that to 6.5e-8
! (docs/validation.md). A continuation reads phi0 and z from here instead, and holds the
! split the run had to the bit.
!
! Input:
!   file_name -- character(*): The frame, already written and closed.
!   s_ckpt    -- real(rp): The boundary's position [m].
!   ix_done   -- integer: Index of the element the run had completed there.
!   ele_name  -- character(*): That element's name.
!   beam      -- fel_beam_struct, optional: The beam, for a beam frame. Omitted for a
!                  field frame, whose group carries the position alone.
!
! Output:
!   err_flag  -- logical: Set True if the group could not be written. False otherwise.
!-

subroutine fel_write_checkpoint_group (file_name, s_ckpt, ix_done, ele_name, err_flag, beam)

type (fel_beam_struct), optional, target :: beam
type (fel_slice_struct), pointer :: sl
integer(hid_t) f_id, g_id
real(rp) s_ckpt
real(rp), allocatable :: zz(:)
integer ix_done, is, ip, n, h5_err
integer, allocatable :: ids(:), counts(:)
logical err_flag, err, bad
character(*) file_name, ele_name

!

err_flag = .true.
call hdf5_open_file (file_name, 'APPEND', f_id, err);  if (err) return
g_id = fel_private_group (f_id, 'checkpoint', .true., err)
if (err) then
  call h5fclose_f (f_id, h5_err)
  return
endif

bad = .false.
call hdf5_write_attribute_string (g_id, 'checkpointFormat', fel_checkpoint_format$, err);  bad = bad .or. err
call hdf5_write_attribute_real (g_id, 'sPosition', s_ckpt, err);                            bad = bad .or. err
call hdf5_write_attribute_int (g_id, 'elementIndex', ix_done, err);                         bad = bad .or. err
call hdf5_write_attribute_string (g_id, 'elementName', trim(ele_name), err);                bad = bad .or. err

! The particles in the records' order, slice by slice. So a reader checks the ids
! against the records before it takes a coordinate.

if (present(beam)) then
  n = sum(beam%slice(:)%n)
  allocate (zz(n), ids(n), counts(size(beam%slice)))
  ip = 0
  do is = 1, size(beam%slice)
    sl => beam%slice(is)
    counts(is) = sl%n
    zz(ip+1:ip+sl%n) = sl%z(1:sl%n)
    ids(ip+1:ip+sl%n) = sl%id(1:sl%n)
    ip = ip + sl%n
  enddo
  call hdf5_write_attribute_real (g_id, 'phi0', beam%phi0, err);  bad = bad .or. err
  call fel_h5_int (g_id, 'sliceCount', '1', 'particles per slice', &
        'Particles in each slice of the window, in window order: the records'' patches.', '', counts, bad)
  call fel_h5_int (g_id, 'id', '1', 'particle id', &
        'The particle labels in the records'' order, which z follows.', '', ids, bad)
  call fel_h5_real (g_id, 'z', 'm', 'longitudinal coordinate', &
        'Each particle''s z as the tracker holds it, -beta c (t - t_ref), before the phi0 fold.', &
        '', zz, bad)
endif

call H5Gclose_f (g_id, h5_err)
call h5fclose_f (f_id, h5_err)
err_flag = bad

end subroutine fel_write_checkpoint_group

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_private_group (f_id, sub, create, err_flag) result (g_id)
!
! Routine to open a subgroup of this program's root group lucifer, the place for every
! attribute and dataset openPMD has no name for: frame, field or checkpoint. The standard
! puts all it governs under basePath. So a reader following it never looks here, and the
! root of a file keeps only the standard's declarations. The caller decides what an
! absent subgroup means. A file is a checkpoint when checkpoint exists with its format
! string, and an external bunch has no frame group at all.
!
! Input:
!   f_id     -- integer(hid_t): The open file.
!   sub      -- character(*): The subgroup: 'frame', 'field' or 'checkpoint'.
!   create   -- logical: If True, lucifer and the subgroup are created where absent. If
!                 False, an absent subgroup returns g_id = -1 with err_flag False.
!
! Output:
!   g_id     -- integer(hid_t): The subgroup, which the caller closes. -1 if absent or on error.
!   err_flag -- logical: Set True on an HDF5 error. False otherwise, an absent subgroup included.
!-

function fel_private_group (f_id, sub, create, err_flag) result (g_id)

integer(hid_t) f_id, g_id, l_id
integer h5_err
logical create, err_flag, err
character(*) sub

!

g_id = -1
err_flag = .false.

if (hdf5_exists(f_id, fel_private_root$, err, .false.)) then
  l_id = hdf5_open_group (f_id, fel_private_root$, err, .true.)
  if (err) then
    err_flag = .true.
    return
  endif
elseif (create) then
  call H5Gcreate_f (f_id, fel_private_root$, l_id, h5_err)
  if (h5_err < 0) then
    err_flag = .true.
    return
  endif
else
  return
endif

if (hdf5_exists(l_id, sub, err, .false.)) then
  g_id = hdf5_open_group (l_id, sub, err, .true.)
  err_flag = err
elseif (create) then
  call H5Gcreate_f (l_id, sub, g_id, h5_err)
  err_flag = (h5_err < 0)
endif
if (err_flag) g_id = -1

call H5Gclose_f (l_id, h5_err)

end function fel_private_group

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_assign_ids (beam)
!
! Routine to label every macroparticle that has no label yet, in window order.
!
! A label follows its macroparticle for the rest of the run. Migration carries it to the
! next slice and the dumps write it. So a frame series reads as trajectories rather than
! as snapshots. A beam read from a dump keeps the labels it carries. Anything the loader
! adds beside them (a split-weight copy, a resampled beamlet) is numbered after the
! largest label in the file. Labels are unique over the window and have no other meaning.
!
! Input:
!   beam -- fel_beam_struct: The loaded beam.
!
! Output:
!   beam -- fel_beam_struct: With every slice's id set.
!-

subroutine fel_assign_ids (beam)

type (fel_beam_struct), target :: beam
type (fel_slice_struct), pointer :: sl
integer(8) next
integer is, ip

!

next = 0
do is = 1, size(beam%slice)
  sl => beam%slice(is)
  if (sl%n > 0) next = max(next, maxval(sl%id(1:sl%n)))
enddo

do is = 1, size(beam%slice)
  sl => beam%slice(is)
  do ip = 1, sl%n
    if (sl%id(ip) > 0) cycle
    next = next + 1
    sl%id(ip) = next
  enddo
enddo

end subroutine fel_assign_ids

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_slice_reallocate (sl, capacity)
!
! Routine to allocate a slice's arrays to at least the given capacity. Existing live
! particles 1:n are preserved. The fill count n is not changed.
!
! Input:
!   sl        -- fel_slice_struct: Slice to size.
!   capacity  -- integer: Minimum array capacity wanted.
!
! Output:
!   sl        -- fel_slice_struct: Slice with arrays of at least the given size.
!-

subroutine fel_slice_reallocate (sl, capacity)

type (fel_slice_struct) sl
integer(8), allocatable :: id(:)
integer capacity, n_old

!

if (allocated(sl%x)) then
  if (size(sl%x) >= capacity) return
  call re_allocate (sl%x, capacity)
  call re_allocate (sl%px, capacity)
  call re_allocate (sl%y, capacity)
  call re_allocate (sl%py, capacity)
  call re_allocate (sl%z, capacity)
  call re_allocate (sl%pz, capacity)
  call re_allocate (sl%weight, capacity)

  ! The labels by hand, since re_allocate has no 8-byte integer. A new place has no label.

  n_old = size(sl%id)
  allocate (id(capacity))
  id(1:n_old) = sl%id
  id(n_old+1:) = -1
  call move_alloc (id, sl%id)
else
  allocate (sl%x(capacity), sl%px(capacity), sl%y(capacity), sl%py(capacity), &
            sl%z(capacity), sl%pz(capacity), sl%weight(capacity), sl%id(capacity))
  sl%id = -1
endif

end subroutine fel_slice_reallocate

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fawley_noise (theta, weight, n, beamlet_size, n_clamp)
!
! Routine to impose Fawley-style shot noise on a quiet-loaded slice. Transcribed from
! Genesis's ShotNoise::applyShotNoise and generalized to per-particle weights.
!
! Each beamlet's amplitude draws on its *real* electron count, the beamlet's charge over
! e. For uniform weights this is Genesis's slice-uniform ne/mpart. It makes
! <|b(h)|^2> = 1/N_lambda exact for any cross-beamlet weight distribution
! (manual sec-noise). Kicks accumulate from the unperturbed phases, as Genesis's
! work array does: two ran_uniform draws per (harmonic, beamlet), in Genesis's loop
! order. The built-in loader and the distribution import share this routine, so the two
! stay one implementation.
!
! Note: Weights must be uniform within a beamlet, since the quiet cancellation is per
! beamlet. The first particle's weight speaks for its beamlet.
!
! Note: Genesis's silent nbl < 1 clamp is kept, and counted into n_clamp for the caller
! to report.
!
! Input:
!   theta(:)    -- real(rp): Quiet-loaded ponderomotive phases [rad], beamlet-contiguous.
!   weight(:)   -- real(rp): Macroparticle charges [C], uniform within each beamlet.
!   n            -- integer: Number of particles in the slice (a multiple of beamlet_size).
!   beamlet_size -- integer: Beamlet size.
!   n_clamp      -- integer: Running count of nbl < 1 clamps, accumulated across calls.
!
! Output:
!   theta(:)    -- real(rp): Phases with the noise kicks added.
!   n_clamp     -- integer: Incremented once per clamped (harmonic, beamlet) draw.
!-

subroutine fel_fawley_noise (theta, weight, n, beamlet_size, n_clamp)

real(rp) theta(:), weight(:)
integer n, beamlet_size, n_clamp

real(rp), allocatable :: kick(:)
real(rp) nbl, u, phi, an
integer nharm, mbase, ih, ib, im, ip

!

nharm = (beamlet_size - 1) / 2
mbase = n / beamlet_size

allocate (kick(n))
kick = 0

do ih = 0, nharm - 1
  do ib = 1, mbase
    nbl = beamlet_size * weight((ib-1)*beamlet_size + 1) / e_charge
    if (nbl < 1) then
      nbl = 1
      n_clamp = n_clamp + 1
    endif
    call ran_uniform (u)
    phi = twopi * u
    call ran_uniform (u)
    an = sqrt(-log(u) / nbl) * 2 / real(ih+1, rp)
    if (an > twopi) an = mod(an, twopi)
    do im = 1, beamlet_size
      ip = (ib-1)*beamlet_size + im
      kick(ip) = kick(ip) - an * sin(theta(ip) * (ih+1) + phi)
    enddo
  enddo
enddo

theta(1:n) = theta(1:n) + kick(1:n)

end subroutine fel_fawley_noise

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_group_noise (theta, weight, n, group, n_group, nharm, n_clamp)
!
! Routine to impose physical shot noise on a load whose groups are not contiguous
! beamlets (manual sec-noise). The algorithm is that of fel_fawley_noise. For
! each harmonic and each group, one amplitude is drawn on the group's real electron
! count, and one phase. Every member's phase is shifted by it. Only how the members are
! found differs. fel_fawley_noise is kept for the beamlets the loader makes, since the
! recorded validation levels depend on its draw order (docs/validation.md).
!
! Input:
!   theta(:)   -- real(rp): Ponderomotive phases.
!   weight(:)  -- real(rp): Macroparticle charges [C].
!   n          -- integer: Particle count.
!   group(:)   -- integer: Group index of each particle, 1..n_group.
!   n_group    -- integer: Group count.
!   nharm      -- integer: Harmonics imposed, 1..nharm.
!
! Output:
!   theta(:)   -- real(rp): Phases with the noise imposed.
!   n_clamp    -- integer: Incremented per group whose electron count was under one.
!-

subroutine fel_group_noise (theta, weight, n, group, n_group, nharm, n_clamp)

real(rp) theta(:), weight(:)
integer n, group(:), n_group, nharm, n_clamp

real(rp), allocatable :: kick(:), wgroup(:), an(:), phi(:)
real(rp) u, nbl
integer ih, ig, ip

!

allocate (kick(n), wgroup(n_group), an(n_group), phi(n_group))
kick = 0
wgroup = 0
do ip = 1, n
  wgroup(group(ip)) = wgroup(group(ip)) + weight(ip)
enddo

! Draws first, in Genesis's order: harmonic outer, group inner, phase then amplitude.
! Then one pass over the particles per harmonic. For contiguous beamlets the draws are
! those of fel_fawley_noise, applied through an index instead of a stride.

do ih = 0, nharm - 1
  do ig = 1, n_group
    nbl = wgroup(ig) / e_charge
    if (nbl < 1) then
      nbl = 1
      n_clamp = n_clamp + 1
    endif
    call ran_uniform (u)
    phi(ig) = twopi * u
    call ran_uniform (u)
    an(ig) = sqrt(-log(u) / nbl) * 2 / real(ih+1, rp)
    if (an(ig) > twopi) an(ig) = mod(an(ig), twopi)
  enddo
  do ip = 1, n
    kick(ip) = kick(ip) - an(group(ip)) * sin(theta(ip) * (ih+1) + phi(group(ip)))
  enddo
enddo

theta(1:n) = theta(1:n) + kick(1:n)

end subroutine fel_group_noise

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function beamlet_groups (n, beamlet_size) result (group)
!
! Routine to label contiguous beamlets: particle ip belongs to group (ip-1)/beamlet_size + 1.
!
! Input:
!   n            -- integer: Particle count, a multiple of beamlet_size.
!   beamlet_size -- integer: Copies per beamlet.
!
! Output:
!   group(:)     -- integer, allocatable: Group index of each particle.
!-

function beamlet_groups (n, beamlet_size) result (group)

integer n, beamlet_size
integer, allocatable :: group(:)
integer ip

!

allocate (group(n))
do ip = 1, n
  group(ip) = (ip - 1) / max(1, beamlet_size) + 1
enddo

end function beamlet_groups

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_impose_noise (sl, theta, n, quiet_start, beamlet_size, grid_half_width, grid_n_pts,
!                              islice, method, draw, tally, rule, floor_n_lambda, err_flag)
!
! Routine to impose physical shot noise on one slice's load, whatever made it
! (manual sec-noise). Two things happen in order.
!
! First the floor is computed: max over h of |b(h)|^2 times N_lambda. This is the load's
! own bunching against the physical level, swept over every harmonic the beamlets are
! declared to resolve. A load whose floor is not far below one cannot carry imposed
! noise. The two would add, and the startup level would be silently wrong. So such a
! load is refused, with the value in the message. The threshold is a hundredth of the
! target.
!
! Then the groups over which independent phasors are drawn are found, by the first rule
! that applies:
!   1. The beamlets, when this loader made them (quiet_start).
!   2. Particles that share their transverse coordinates to the bit, as copies from any
!      loader do.
!   3. The occupants of a deposit cell of the field grid, the finest structure the source
!      term can see.
! The beamlet case calls fel_fawley_noise, whose draws the recorded levels depend on. The
! others call fel_group_noise, which draws in the same order through an index.
!
! Input:
!   sl              -- fel_slice_struct: The slice, for its coordinates and weights.
!   theta(:)        -- real(rp): The load's ponderomotive phases.
!   n               -- integer: Particle count.
!   quiet_start     -- logical: This loader made contiguous beamlets of beamlet_size.
!   beamlet_size    -- integer: Copies per beamlet. Also sets the harmonics resolved.
!   grid_half_width -- real(rp): The field grid's half width [m], for the cell rule.
!   grid_n_pts      -- integer: The field grid's points per side, for the cell rule.
!   islice          -- integer: Slice index, for the message.
!   method          -- integer: beam.shot_noise_method: fel_noise_weight$ or
!                       fel_noise_first_order$.
!   draw            -- fel_weight_draw_struct: The weight load's state, from
!                       fel_weight_start. Not read by the kicks.
!
! Output:
!   sl              -- fel_slice_struct: Under the weight load, the weights are the counts
!                       drawn. The phases are not moved.
!   draw            -- fel_weight_draw_struct: With the slice's share taken.
!   theta(:)        -- real(rp): Phases with the noise imposed.
!   tally           -- fel_noise_tally_struct: The slice's electrons and the noise power
!                       its groups load are added to the running sums.
!   rule            -- integer: Which grouping was used: 1 beamlets, 2 copies, 3 cells.
!   floor_n_lambda  -- real(rp): The floor times N_lambda, for the caller's report.
!   err_flag        -- logical: Set True if the load is too loud to carry noise.
!-

subroutine fel_impose_noise (sl, theta, n, quiet_start, beamlet_size, grid_half_width, grid_n_pts, &
                             islice, method, draw, tally, rule, floor_n_lambda, err_flag)

type (fel_slice_struct) sl
type (fel_noise_tally_struct) tally
type (fel_weight_draw_struct) draw
real(rp) theta(:), grid_half_width, floor_n_lambda
integer n, beamlet_size, grid_n_pts, islice, method, n_clamp, rule
logical quiet_start, err_flag

integer, allocatable :: group(:)
real(rp) wsum, n_lambda, floor_b2, dx
integer n_group, ip, ix, iy, nharm
character(*), parameter :: r_name = 'fel_impose_noise'

!

err_flag = .true.
rule = 0
floor_n_lambda = 0
wsum = sum(sl%weight(1:n))
if (n < 1 .or. wsum <= 0) then
  err_flag = .false.
  return
endif
n_lambda = wsum / e_charge

floor_b2 = fel_quiet_floor (theta, sl%weight, n, max(1, beamlet_size - 1))
floor_n_lambda = floor_b2 * n_lambda
if (floor_b2 > 0.01_rp / n_lambda) then
  call out_io (s_error$, r_name, 'SLICE \i0\ : THE LOAD IS NOT QUIET ENOUGH TO CARRY SHOT NOISE:', &
               'MAX_H |B(H)|^2 * N_LAMBDA = \es10.2\ AGAINST THE PHYSICAL LEVEL OF 1. IMPOSING', &
               'NOISE ON IT WOULD COUNT THE NOISE TWICE.', &
               'POSSIBLE SOLUTION: quiet_start = true LETS THE LOADER QUIETEN IT FIRST, OR shot_noise = false', &
               'TAKES THE BEAM WITH THE NOISE IT ALREADY CARRIES.', &
               i_array = [islice], r_array = [floor_n_lambda])
  return
endif

nharm = max(1, (beamlet_size - 1) / 2)
n_clamp = 0

! The weight load counts electrons into the weights of the beamlets this loader made, and
! leaves the phases where the quiet start put them.

if (method == fel_noise_weight$) then
  if (.not. quiet_start .or. mod(n, max(1, beamlet_size)) /= 0) then
    call out_io (s_error$, r_name, 'SLICE \i0\ : beam.shot_noise_method = "weight" COUNTS ELECTRONS INTO THE', &
                 'WEIGHTS OF THE BEAMLETS THE LOADER MAKES, AND THIS LOAD HAS NONE.', &
                 'POSSIBLE SOLUTION: quiet_start = true, OR shot_noise_method = "first_order".', i_array = [islice])
    return
  endif
  rule = 1
  call fel_weight_noise (draw, sl%weight, n, beamlet_size, tally)
  err_flag = .false.
  return
endif

if (quiet_start .and. mod(n, max(1, beamlet_size)) == 0) then
  rule = 1
  call fel_fawley_noise (theta(1:n), sl%weight(1:n), n, beamlet_size, n_clamp)
  call fel_tally_noise (tally, sl%weight, n, beamlet_groups(n, beamlet_size), n / beamlet_size, nharm)
  err_flag = .false.
  return
endif

call fel_transverse_groups (sl, group, n_group)
if (n_group < n) then
  rule = 2
else

  ! No copies anywhere: group by deposit cell. The source term is deposited per cell, so a
  ! phasor per cell is the finest grain the field can distinguish.

  rule = 3
  dx = 2 * grid_half_width / max(1, grid_n_pts - 1)
  do ip = 1, n
    ix = max(0, min(grid_n_pts - 1, int((sl%x(ip) + grid_half_width) / dx)))
    iy = max(0, min(grid_n_pts - 1, int((sl%y(ip) + grid_half_width) / dx)))
    group(ip) = iy * grid_n_pts + ix + 1
  enddo
  call compress_groups (group, n, n_group)
endif

call fel_group_noise (theta, sl%weight, n, group, n_group, nharm, n_clamp)
call fel_tally_noise (tally, sl%weight, n, group, n_group, nharm)
err_flag = .false.

!------------------------------------------------------------------------------
contains

!+
! Subroutine compress_groups (group, n, n_group)
!
! Routine to renumber sparse cell labels to 1..n_group.
!-

subroutine compress_groups (group, n, n_group)

integer group(:), n, n_group
integer, allocatable :: seen(:)
integer ip, hi

hi = maxval(group(1:n))
allocate (seen(hi))
seen = 0
n_group = 0
do ip = 1, n
  if (seen(group(ip)) == 0) then
    n_group = n_group + 1
    seen(group(ip)) = n_group
  endif
  group(ip) = seen(group(ip))
enddo

end subroutine compress_groups

end subroutine fel_impose_noise

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_slice_fill (n_beamlet, beamlet_size, n_period, theta)
!
! Routine to give the quiet phases of a slice that is n_period radiation wavelengths long
! (manual sec-quiet). The slice holds the charge of all its periods, so its
! macroparticles stand over all of them and not in one. The N = n_beamlet * beamlet_size
! macroparticles stand on one even grid over the slice, at (j + 1/2) n_period / N periods
! for j = 0 to N - 1. The charge in any stretch of the slice is then the same to one
! macroparticle, and the sum of exp(-i k z) over the slice is zero to rounding at every
! multiple of the resonant wavenumber over n_period that is not a harmonic.
!
! A beamlet is the beamlet_size grid points whose phases within a period differ by a
! whole number of 2 pi / beamlet_size, taken one from each such phase in grid order. Its
! bunching is therefore zero at every harmonic below beamlet_size, as in a slice of one
! period. Its points stand in several periods of the slice.
!
! The grid splits into beamlets this way when the greatest common divisor of n_period and
! N divides n_beamlet, which holds for the counts an input file states. Otherwise each
! macroparticle keeps its phase in one period and takes a period by its place on that
! period's grid in turn, which leaves the charge even and the sum above at one part in N.
!
! Input:
!   n_beamlet    -- integer: Beamlets in the slice.
!   beamlet_size -- integer: Copies per beamlet.
!   n_period     -- integer: Radiation wavelengths in a slice, window.n_wavelength.
!
! Output:
!   theta(:)     -- real(rp): Phases [rad], 0 to 2 pi n_period, beamlet-contiguous: copy t
!                    of beamlet ib at (ib - 1) * beamlet_size + t.
!-

subroutine fel_slice_fill (n_beamlet, beamlet_size, n_period, theta)

real(rp) theta(:)
integer n_beamlet, beamlet_size, n_period

integer(8) n_tot, j, q, key
integer, allocatable :: seen(:,:)
integer g, i_class, i_copy, i_inst, ib, im, ip
logical on_grid

!

n_tot = int(n_beamlet, 8) * beamlet_size
g = int(n_period, 8)
q = n_tot
do
  if (q == 0) exit
  key = mod(int(g, 8), q)
  g = int(q)
  q = key
enddo

on_grid = (mod(n_beamlet, g) == 0)
if (on_grid) then
  allocate (seen(0:n_beamlet/g - 1, 0:beamlet_size - 1))
  seen = 0
  theta(1:n_tot) = -1
  do j = 0, n_tot - 1

    ! The grid point's phase within a period is q / (2 N) periods. Its class is the phase
    ! modulo 1 / beamlet_size, its copy the multiple of 1 / beamlet_size, and its beamlet
    ! the count of earlier points of that class and copy.

    q = mod((2 * j + 1) * n_period, 2 * n_tot)
    key = mod(q, 2_8 * n_beamlet)
    i_copy = int(q / (2_8 * n_beamlet))
    i_class = int(key / (2 * g))
    if (i_class > ubound(seen, 1)) then
      on_grid = .false.
      exit
    endif
    i_inst = seen(i_class, i_copy)
    seen(i_class, i_copy) = i_inst + 1
    if (i_inst >= g) then
      on_grid = .false.
      exit
    endif
    ip = (i_class * g + i_inst) * beamlet_size + i_copy + 1
    theta(ip) = twopi * real((2 * j + 1) * n_period, rp) / real(2 * n_tot, rp)
  enddo
  if (on_grid) on_grid = all(theta(1:n_tot) >= 0)
endif
if (on_grid) return

! No such split: the one-period phases, each macroparticle in the period its place on
! that period's grid gives in turn.

do ib = 1, n_beamlet
  do im = 0, beamlet_size - 1
    ip = (ib - 1) * beamlet_size + im + 1
    theta(ip) = (ib - 0.5_rp) * twopi / (beamlet_size * n_beamlet) + im * twopi / beamlet_size + &
                twopi * mod((ib - 1) + im * n_beamlet, n_period)
  enddo
enddo

end subroutine fel_slice_fill

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_ran_binomial (n, p) result (k)
!
! Routine to draw a binomial count, the successes in n trials of probability p each, from
! the program's random stream (ran_uniform). The draw is exact in distribution. Where
! n min(p, 1-p) is under 10 the probabilities are summed upward from zero successes
! against one uniform number. Above, it is the transformed rejection of W. Hormann, "The
! generation of binomial random variates", J. Stat. Comput. Simul. 46, 101 (1993),
! algorithm BTRS, which takes about 1.2 pairs of uniform numbers a draw. The counts are
! reals so that n may pass the largest default integer, and are whole to 2^53.
!
! The two comparisons that choose how the draw is made, p against one half and n p
! against ten, are made against half_margin and inversion_below. A caller's p is often a
! ratio of whole numbers in rounded arithmetic, one of two equal weights left or ten
! electrons left for each macroparticle left, and stands a rounding error to either side
! of one half or of ten. Compared with those numbers themselves, such a p took one
! algorithm in a build and the other in another build, and the two builds drew different
! shots from one seed. The two constants are not ratios of whole numbers a load makes.
!
! Input:
!   n -- real(rp): Trials, a whole number.
!   p -- real(rp): Probability of one success, 0 to 1.
!
! Output:
!   k -- real(rp): Successes, a whole number from 0 to n.
!-

function fel_ran_binomial (n, p) result (k)

real(rp) n, p, k, pp, q, r, u, v, us, f, log_q, spq, a, b, c, v_r, alpha, m, h
real(rp), parameter :: half_margin = 0.5_rp + 3.14159265e-10_rp
real(rp), parameter :: inversion_below = 10 - 3.14159265e-7_rp
logical flip

!

k = 0
if (n < 1 .or. p <= 0) return
k = n
if (p >= 1) return

flip = (p > half_margin)
pp = p
if (flip) pp = 1 - p
q = 1 - pp
r = pp / q

if (n * pp < inversion_below) then

  ! log(1 - p) by its series where 1 - p rounds.

  if (pp < 1e-5_rp) then
    log_q = -pp * (1 + pp * (0.5_rp + pp / 3))
  else
    log_q = log(q)
  endif
  call ran_uniform (u)
  k = 0
  f = exp(n * log_q)
  do
    if (u <= f .or. k >= n) exit
    u = u - f
    k = k + 1
    f = f * r * (n - k + 1) / k
  enddo

else
  spq = sqrt(n * pp * q)
  b = 1.15_rp + 2.53_rp * spq
  a = -0.0873_rp + 0.0248_rp * b + 0.01_rp * pp
  c = n * pp + 0.5_rp
  v_r = 0.92_rp - 4.2_rp / b
  alpha = (2.83_rp + 5.1_rp / b) * spq
  m = floor((n + 1) * pp)
  do
    call ran_uniform (u)
    call ran_uniform (v)
    u = u - 0.5_rp
    us = 0.5_rp - abs(u)
    k = floor((2 * a / us + b) * u + c)
    if (us >= 0.07_rp .and. v <= v_r) exit
    if (k < 0 .or. k > n) cycle
    if (us <= 0 .or. v <= 0) cycle

    ! The log of the probability of k over that of the mode m, with the factorials by
    ! Stirling's form and its tail (stirling_tail).

    v = log(v * alpha / (a / us**2 + b))
    h = (m + 0.5_rp) * log((m + 1) / (r * (n - m + 1))) + (n + 1) * log((n - m + 1) / (n - k + 1)) + &
        (k + 0.5_rp) * log(r * (n - k + 1) / (k + 1)) + &
        stirling_tail(m) + stirling_tail(n - m) - stirling_tail(k) - stirling_tail(n - k)
    if (v <= h) exit
  enddo
endif

if (flip) k = n - k

!------------------------------------------------------------------------------
contains

!+
! Function stirling_tail (j) result (tail)
!
! Routine to give log(j!) less (j + 1/2) log(j + 1) - (j + 1) + log(2 pi)/2.
!-

function stirling_tail (j) result (tail)

real(rp) j, tail, jp
real(rp), parameter :: small(0:9) = [0.0810614667953272_rp, 0.0413406959554092_rp, 0.0276779256849983_rp, &
        0.02079067210376509_rp, 0.0166446911898211_rp, 0.0138761288230707_rp, 0.0118967099458917_rp, &
        0.0104112652619720_rp, 0.00925546218271273_rp, 0.00833056343336287_rp]

if (j < 10) then
  tail = small(nint(j))
else
  jp = j + 1
  tail = (1.0_rp / 12 - (1.0_rp / 360 - 1.0_rp / 1260 / jp**2) / jp**2) / jp
endif

end function stirling_tail

end function fel_ran_binomial

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_weight_start (draw, q_total, kept)
!
! Routine to start a load's weight draw (fel_weight_noise). In the sample mode the bunch's
! charge q_total is counted as the nearest whole number of electrons, at least one, and
! the charge of one counted electron is q_total over that number. The loaded charge is
! then q_total exactly. The noise power loaded over the shot noise of q_total/e electrons
! is that charge over e, which is within one part in twice the count of 1.
!
! Input:
!   q_total -- real(rp): The charge the load is to hold, the sum over its slices [C].
!   kept    -- logical: Keep mode? Each group then holds its own charge, and q_total is
!               not read.
!
! Output:
!   draw    -- fel_weight_draw_struct: The state before the first slice.
!-

subroutine fel_weight_start (draw, q_total, kept)

type (fel_weight_draw_struct) draw
real(rp) q_total
logical kept

!

draw = fel_weight_draw_struct()
draw%kept = kept
if (kept .or. q_total <= 0) return
draw%q_total = q_total
draw%q_left = q_total
draw%n_left = max(1.0_rp, anint(q_total / e_charge))
draw%q_unit = q_total / draw%n_left

end subroutine fel_weight_start

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_weight_noise (draw, weight, n, beamlet_size, tally)
!
! Routine to impose the shot noise on one quiet slice through its weights
! (docs/shot-noise.md). Each macroparticle comes to stand for a whole number of electrons,
! drawn as the electrons of a real beam fall: independently, each into a macroparticle
! with a probability in proportion to the weight the quiet load gave it. The phases stay
! the beamlets' evenly spaced ones. The bunching of the slice at every harmonic below the
! beamlet size is then a sum over independent electrons, and its mean square is one over
! their number, at any number. No phase is moved.
!
! In the sample mode the counts of the whole bunch are one multinomial draw, taken in
! order: the slice takes a binomial share of the electrons not yet given, by its share of
! the charge not yet loaded, and each macroparticle a binomial share of what the slice
! has left. The counts of all the slices therefore sum to the bunch's, and a slice's own
! count varies about its mean as the real beam's does.
!
! In the keep mode every group of beamlet_size copies is a particle of the bunch and
! holds its own charge. A group of N electrons, N at least 1, is counted as floor(N) or
! one more, with the probability of floor(N) that makes the mean of one over the count
! 1/N, which is what its noise power goes as. A group under one electron is counted as
! one. The count falls on the copies with equal probability, and the charge of one counted
! electron is the group's charge over its count.
!
! Input:
!   draw         -- fel_weight_draw_struct: The state, from fel_weight_start.
!   weight(:)    -- real(rp): The quiet load's macroparticle charges [C], beamlet-contiguous.
!   n            -- integer: Particles in the slice, a multiple of beamlet_size.
!   beamlet_size -- integer: Copies per beamlet.
!   tally        -- fel_noise_tally_struct: The running sums.
!
! Output:
!   draw         -- fel_weight_draw_struct: With the slice's electrons taken.
!   weight(:)    -- real(rp): Each a whole number of counted electrons' charge [C]. A
!                    macroparticle that drew none has zero.
!   tally        -- fel_noise_tally_struct: The sums with the slice added.
!-

subroutine fel_weight_noise (draw, weight, n, beamlet_size, tally)

type (fel_weight_draw_struct) draw
type (fel_noise_tally_struct) tally
real(rp) weight(:)
integer n, beamlet_size

real(rp) q_slice, n_slice, n_left, q_left, count, n_group, n_floor, u, q_one, power, n_mean
integer ip, ib, im, i0, n_loaded
logical low

!

q_slice = sum(weight(1:n))
n_mean = q_slice / e_charge
power = 0
low = .false.
n_loaded = 0

if (draw%kept) then
  do ib = 1, n / beamlet_size
    i0 = (ib - 1) * beamlet_size
    q_one = sum(weight(i0+1:i0+beamlet_size))
    n_group = q_one / e_charge
    if (q_one <= 0) cycle
    ! A group of a whole number of electrons to rounding is that number, so that it is
    ! counted alike whichever way its charge rounded.

    n_floor = floor(n_group * (1 + 1e-12_rp))
    if (n_floor < 1) then
      count = 1
      power = power + n_group**2
      low = .true.
    else
      call ran_uniform (u)
      count = n_floor
      if (u >= n_floor * (n_floor + 1 - n_group) / n_group) count = n_floor + 1
      power = power + n_group
    endif
    tally%n_counted = tally%n_counted + count
    q_one = q_one / count
    n_left = count
    do im = 1, beamlet_size
      if (im == beamlet_size) then
        count = n_left
      else
        count = fel_ran_binomial (n_left, 1.0_rp / (beamlet_size - im + 1))
      endif
      weight(i0+im) = count * q_one
      n_left = n_left - count
    enddo
    n_loaded = n_loaded + 1
  enddo

elseif (q_slice > 0 .and. draw%n_left > 0) then

  ! The slice's share of the electrons not yet given. The last slice with charge takes
  ! what is left.

  if (draw%q_left - q_slice <= 1e-12_rp * draw%q_total) then
    n_slice = draw%n_left
  else
    n_slice = fel_ran_binomial (draw%n_left, q_slice / draw%q_left)
  endif
  draw%n_left = draw%n_left - n_slice
  draw%q_left = draw%q_left - q_slice
  tally%n_counted = tally%n_counted + n_slice
  tally%q_unit = draw%q_unit
  power = n_mean * draw%q_unit / e_charge

  n_left = n_slice
  q_left = q_slice
  do ip = 1, n
    if (n_left <= 0) then
      count = 0
    elseif (ip == n .or. q_left - weight(ip) <= 1e-12_rp * q_slice) then
      count = n_left
    else
      count = fel_ran_binomial (n_left, weight(ip) / q_left)
    endif
    q_left = q_left - weight(ip)
    n_left = n_left - count
    weight(ip) = count * draw%q_unit
  enddo
  do ib = 1, n / beamlet_size
    if (sum(weight((ib-1)*beamlet_size+1 : ib*beamlet_size)) > 0) n_loaded = n_loaded + 1
  enddo
else
  weight(1:n) = 0
endif

tally%method = fel_noise_weight$
tally%n_slice = tally%n_slice + 1
tally%n_electron = tally%n_electron + n_mean
tally%power = tally%power + power
if (n_loaded > 0) tally%n_beamlet_min = min(tally%n_beamlet_min, n_loaded)
if (n_mean < 1) then
  tally%n_slice_sub = tally%n_slice_sub + 1
elseif (low) then
  tally%n_slice_low = tally%n_slice_low + 1
  tally%n_electron_low = tally%n_electron_low + n_mean
  tally%power_low = tally%power_low + power
endif

end subroutine fel_weight_noise

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_loaded_beamlets (weight, n, beamlet_size, keep, n_keep)
!
! Routine to list the particles of the beamlets that hold charge, in order. The weight
! load leaves a beamlet none of whose copies drew an electron at zero weight, and the
! sample-mode loaders do not load it. A copy at zero weight in a beamlet that holds
! charge stays, so a loaded slice is still whole beamlets.
!
! Input:
!   weight(:)    -- real(rp): Macroparticle charges [C], beamlet-contiguous.
!   n            -- integer: Particles, a multiple of beamlet_size.
!   beamlet_size -- integer: Copies per beamlet.
!
! Output:
!   keep(:)      -- integer, allocatable: Indices of the particles to load, ascending.
!   n_keep       -- integer: How many, a multiple of beamlet_size.
!-

subroutine fel_loaded_beamlets (weight, n, beamlet_size, keep, n_keep)

real(rp) weight(:)
integer n, beamlet_size, n_keep, ib, im
integer, allocatable :: keep(:)

!

if (allocated(keep)) deallocate (keep)
allocate (keep(n))
n_keep = 0
do ib = 1, n / beamlet_size
  if (sum(weight((ib-1)*beamlet_size+1 : ib*beamlet_size)) <= 0) cycle
  do im = 1, beamlet_size
    n_keep = n_keep + 1
    keep(n_keep) = (ib - 1) * beamlet_size + im
  enddo
enddo

end subroutine fel_loaded_beamlets

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_beamlet_count (n_electron, n_beamlet, n_min) result (n_load)
!
! Routine to give the beamlets a slice is loaded with in the sample mode
! (docs/shot-noise.md). A slice of little charge gets fewer, so that no beamlet stands
! for less than n_min electrons. The kick of fel_fawley_noise loads less than the shot
! noise of a beamlet's electrons, and far less below one electron. The slice keeps its
! charge, so its beamlets are heavier. A slice with fewer than n_min electrons in all
! has one beamlet. A slice with no charge at all has none, and is loaded with no
! particles, as the keep mode loads a slice no particle of the bunch falls in.
!
! Input:
!   n_electron -- real(rp): Real electrons in the slice.
!   n_beamlet  -- integer: Beamlets a slice has in the input file, n_particle / beamlet_size.
!   n_min      -- real(rp): Fewest electrons a beamlet may stand for. 0 or less gives
!                  every slice n_beamlet.
!
! Output:
!   n_load     -- integer: Beamlets to load, 0 to n_beamlet.
!-

function fel_beamlet_count (n_electron, n_beamlet, n_min) result (n_load)

real(rp) n_electron, n_min
integer n_beamlet, n_load

!

n_load = n_beamlet
if (n_min <= 0) return
if (n_electron <= 0) then
  n_load = 0
elseif (n_electron < n_min * n_beamlet) then
  n_load = max(1, floor(n_electron / n_min))
endif

end function fel_beamlet_count

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_shot_ratio (n_electron, n_copy, n_harm, harmonic) result (ratio)
!
! Routine to give the noise power the kick of fel_fawley_noise loads on a group, over
! the shot-noise power of the group's electrons (docs/shot-noise.md eq-shot-rh). The
! group is n_copy evenly spaced phases that stand for N electrons, kicked at harmonics
! 1 to n_harm:
!   R_h(N) = (N/M) sum_j cos(2 pi j h/M) exp(-(2 h^2/N) sum_k (1 - cos(2 pi j k/M))/k^2)
! with j = 0 to M-1 and k = 1 to n_harm. Below one electron the kick is the kick at one
! electron, so the ratio is N R_h(1).
!
! Input:
!   n_electron -- real(rp): Real electrons the group stands for.
!   n_copy     -- integer: Phases in the group, M.
!   n_harm     -- integer: Harmonics kicked.
!   harmonic   -- integer: Harmonic h the ratio is wanted at.
!
! Output:
!   ratio      -- real(rp): Loaded power over shot-noise power.
!-

function fel_shot_ratio (n_electron, n_copy, n_harm, harmonic) result (ratio)

real(rp) n_electron, ratio, n_kick, beta
integer n_copy, n_harm, harmonic, j, k

!

ratio = 0
if (n_electron <= 0 .or. n_copy < 1) return
n_kick = max(n_electron, 1.0_rp)
do j = 0, n_copy - 1
  beta = 0
  do k = 1, n_harm
    beta = beta + (1 - cos(twopi * j * k / n_copy)) / real(k, rp)**2
  enddo
  ratio = ratio + cos(twopi * j * harmonic / n_copy) * exp(-2 * harmonic**2 * beta / n_kick)
enddo
ratio = n_electron * ratio / n_copy

end function fel_shot_ratio

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_tally_noise (tally, weight, n, group, n_group, n_harm)
!
! Routine to add one slice to a load's noise tally under the first-order kick: its
! electrons, and the noise power its groups load at the fundamental by fel_shot_ratio.
! A group's phase count is its member count. No random number is drawn.
!
! Input:
!   tally      -- fel_noise_tally_struct: The running sums.
!   weight(:)  -- real(rp): Macroparticle charges [C].
!   n          -- integer: Particle count.
!   group(:)   -- integer: Group index of each particle, 1..n_group.
!   n_group    -- integer: Group count.
!   n_harm     -- integer: Harmonics the noise was imposed at.
!
! Output:
!   tally      -- fel_noise_tally_struct: The sums with the slice added.
!-

subroutine fel_tally_noise (tally, weight, n, group, n_group, n_harm)

type (fel_noise_tally_struct) tally
real(rp) weight(:)
integer n, group(:), n_group, n_harm

real(rp), allocatable :: wgroup(:)
real(rp) n_slice_e, power, n_g, n_last, r_last
integer, allocatable :: member(:)
integer ip, ig, m_last
logical low

!

allocate (wgroup(n_group), member(n_group))
wgroup = 0;  member = 0
do ip = 1, n
  wgroup(group(ip)) = wgroup(group(ip)) + weight(ip)
  member(group(ip)) = member(group(ip)) + 1
enddo

! Beamlets of one weight give the same ratio, so the last one is kept.

n_slice_e = sum(wgroup) / e_charge
power = 0;  low = .false.
n_last = -1;  m_last = -1;  r_last = 0
do ig = 1, n_group
  n_g = wgroup(ig) / e_charge
  if (n_g <= 0) cycle
  if (n_g /= n_last .or. member(ig) /= m_last) then
    n_last = n_g;  m_last = member(ig)
    r_last = fel_shot_ratio (n_g, member(ig), n_harm, 1)
  endif
  power = power + n_g * r_last
  if (n_g < 1) low = .true.
enddo

tally%n_slice = tally%n_slice + 1
tally%n_electron = tally%n_electron + n_slice_e
tally%power = tally%power + power
tally%n_beamlet_min = min(tally%n_beamlet_min, n_group)
tally%method = fel_noise_first_order$
if (n_slice_e < 1) then
  tally%n_slice_sub = tally%n_slice_sub + 1
elseif (low) then
  tally%n_slice_low = tally%n_slice_low + 1
  tally%n_electron_low = tally%n_electron_low + n_slice_e
  tally%power_low = tally%power_low + power
endif

end subroutine fel_tally_noise

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_report_noise (rule, floor_n_lambda, tally, n_min)
!
! Routine to print, once per load, which grouping the shot noise was imposed on, the
! worst quiet floor found before it, and the noise power the load holds against the
! shot noise of its electrons, by how it was imposed (beam.shot_noise_method). A user who did
! not make the beamlets has no other way to know what the noise was drawn on. Under the
! kick from J1 the draws held at the largest bunching a kick gives are stated with the
! share of the charge in their slices. The slices that hold one electron or more and have
! a group under one electron are warned of, with their share of the charge and their level.
!
! Input:
!   rule           -- integer: 1 beamlets, 2 particles sharing coordinates, 3 deposit cells.
!   floor_n_lambda -- real(rp): The worst |b|^2 N_lambda before imposing.
!   tally          -- fel_noise_tally_struct: The load's sums from fel_impose_noise.
!   n_min          -- real(rp), optional: beam.beamlet_min_electrons, where the load makes
!                      its own beamlets. The beamlet lines are printed when present.
!-

subroutine fel_report_noise (rule, floor_n_lambda, tally, n_min)

type (fel_noise_tally_struct) tally
integer rule
real(rp) floor_n_lambda
real(rp), optional :: n_min
integer nl
character(60) what
character(200) lines(8)
character(*), parameter :: r_name = 'fel_report_noise'

!

select case (rule)
case (1);     what = 'the beamlets the loader made'
case (2);     what = 'particles sharing their transverse coordinates'
case (3);     what = 'the occupants of each deposit cell'
case default; what = 'no group (no slice carried charge)'
end select
nl = 2
write (lines(1), '(a, i0, a)') 'Shot noise imposed on ', tally%n_slice, &
      ' slices, one phasor per group, the groups being ' // trim(what) // '.'
write (lines(2), '(a, es10.2)') '  worst quiet floor before imposing, |b|^2 * N_lambda: ', floor_n_lambda

! The same as values, for the stats file (fel_record_mod).

call fel_record_str ('setup', 'noise_groups', 'What the shot noise takes as a group, one phasor each.', trim(what))
call fel_record_real ('setup', 'quiet_floor', '1', 'The worst quiet floor of a slice before the shot noise ' // &
      'is imposed, |b|^2 times the electrons in a wavelength.', floor_n_lambda)
if (tally%n_slice > 0 .and. tally%n_electron > 0) then
  call fel_record_real ('setup', 'shot_noise_ratio', '1', 'The noise power loaded over the shot-noise ' // &
        'power at the fundamental, as the load''s closed form gives it.', tally%power / tally%n_electron)
  call fel_record_int ('setup', 'n_slice_fewer_beamlets', 'The slices loaded with fewer beamlets than ' // &
        'the full count.', tally%n_slice_thin)
endif

if (tally%n_slice > 0 .and. tally%n_electron > 0) then
  nl = nl + 1
  select case (tally%method)
  case (fel_noise_weight$)
    lines(nl) = '  imposed through the weights, a whole number of electrons each (beam.shot_noise_method = "weight").'
  case default
    lines(nl) = '  kick of first order in its size (beam.shot_noise_method = "first_order").'
  end select
  nl = nl + 1
  write (lines(nl), '(a, f7.4)') '  noise power loaded over the shot-noise power, fundamental: ', &
        tally%power / tally%n_electron
  if (tally%method == fel_noise_weight$) then
    nl = nl + 1
    if (tally%q_unit > 0) then
      write (lines(nl), '(a, es13.6, a, es10.2, a)') '  ', tally%n_counted, &
            ' electrons counted, the bunch charge held, the charge of one off the electron''s by', &
            tally%q_unit / e_charge - 1, ' of itself.'
    else
      write (lines(nl), '(a, es13.6, a)') '  ', tally%n_counted, &
            ' electrons counted, every particle of the bunch at its own charge.'
    endif
  endif
  if (tally%method == fel_noise_weight$) then
    if (tally%n_slice_thin > 0) then
      nl = nl + 1
      write (lines(nl), '(a, i0, a, i0)') '  a beamlet that drew no electron is not loaded: ', tally%n_slice_thin, &
            ' slices have fewer beamlets for it, the fewest with any ', min(tally%n_beamlet_min, huge(1) - 1)
    endif
  elseif (present(n_min)) then
    nl = nl + 1
    if (n_min > 0) then
      write (lines(nl), '(a, es9.2, a, i0, a, i0)') '  beamlets of', n_min, &
            ' electrons or more (beam.beamlet_min_electrons): ', tally%n_slice_thin, &
            ' slices have fewer beamlets for it, the fewest ', tally%n_beamlet_min
    else
      lines(nl) = '  every slice has the same beamlets (beam.beamlet_min_electrons = 0).'
    endif
  endif
  if (tally%n_slice_sub > 0) then
    nl = nl + 1
    write (lines(nl), '(a, i0, a)') '  ', tally%n_slice_sub, ' slices hold less than one electron in all.'
  endif
endif
call out_io (s_info$, r_name, lines(1:nl))

if (tally%n_slice_low > 0) then
  call out_io (s_warn$, r_name, '\i0\ slices have a noise group of less than one real electron.', &
               'They hold \es9.2\ of the charge that carries noise, and the noise power loaded', &
               'in them is \f7.4\ of their shot-noise power at the fundamental.', &
               i_array = [tally%n_slice_low], &
               r_array = [tally%n_electron_low / tally%n_electron, tally%power_low / tally%n_electron_low])
endif

end subroutine fel_report_noise

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_quiet_floor (theta, weight, n, hmax) result (floor_b2)
!
! Routine to compute how quiet a load is before noise is imposed on it: the largest
! |b(h)|^2 over h = 1..hmax, weighted, with b(h) = sum w e^{i h theta} / sum w. Times
! N_lambda this is the load's own bunching against the physical level of 1. A load whose
! floor is not far below that cannot carry imposed noise, since the two would add
! (manual sec-noise). The sweep covers every harmonic the load is declared to
! resolve, and not only the imposed ones. An unquiet pattern can park its floor on a
! harmonic the imposition never touches and still corrupt the dynamics.
!
! Input:
!   theta(:)  -- real(rp): Ponderomotive phases.
!   weight(:) -- real(rp): Macroparticle charges [C].
!   n         -- integer: Particle count.
!   hmax      -- integer: Highest harmonic swept.
!
! Output:
!   floor_b2  -- real(rp): max over h of |b(h)|^2. Zero for an empty or chargeless load.
!-

function fel_quiet_floor (theta, weight, n, hmax) result (floor_b2)

real(rp) theta(:), weight(:), floor_b2
integer n, hmax
real(rp) br, bi, wsum
integer ih, ip

!

floor_b2 = 0
wsum = sum(weight(1:n))
if (n < 1 .or. wsum <= 0) return

do ih = 1, max(1, hmax)
  br = 0;  bi = 0
  do ip = 1, n
    br = br + weight(ip) * cos(ih * theta(ip))
    bi = bi + weight(ip) * sin(ih * theta(ip))
  enddo
  floor_b2 = max(floor_b2, (br**2 + bi**2) / wsum**2)
enddo

end function fel_quiet_floor

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_transverse_groups (sl, group, n_group)
!
! Routine to group a slice's particles by their transverse coordinates, exactly. Two
! particles are in one group when x, px, y, py and pz all agree to the bit. Copies made
! by a loader look like that, and nothing else does. The groups are the independent
! transverse samples of the slice. Shot noise is imposed on them when the loader did not
! make the beamlets itself.
!
! Input:
!   sl        -- fel_slice_struct: The slice.
!
! Output:
!   group(:)  -- integer, allocatable: Group index of each particle, 1..n_group.
!   n_group   -- integer: Group count.
!-

subroutine fel_transverse_groups (sl, group, n_group)

type (fel_slice_struct) sl
integer, allocatable :: group(:)
integer n_group

integer, allocatable :: perm(:)
integer i, j, k, n

!

n = sl%n
if (allocated(group)) deallocate (group)
allocate (group(n), perm(n))
n_group = 0
if (n < 1) return

! Sort an index by the five coordinates, then a linear pass finds equal runs. The sort is
! an insertion sort by blocks of a merge. It is written out here since sim_utils sorts
! on one real key and the key here is five. The cost is n log n on a slice's particles,
! once, at load.

do i = 1, n
  perm(i) = i
enddo
call sort_perm (1, n)

k = perm(1)
n_group = 1
group(k) = 1
do i = 2, n
  j = perm(i)
  if (.not. same_transverse(j, k)) then
    n_group = n_group + 1
    k = j
  endif
  group(j) = n_group
enddo

!------------------------------------------------------------------------------
contains

logical function same_transverse (a, b)
integer a, b
same_transverse = sl%x(a) == sl%x(b) .and. sl%px(a) == sl%px(b) .and. &
                  sl%y(a) == sl%y(b) .and. sl%py(a) == sl%py(b) .and. sl%pz(a) == sl%pz(b)
end function same_transverse

logical function before (a, b)
integer a, b
if (sl%x(a) /= sl%x(b)) then;   before = sl%x(a) < sl%x(b);   return; endif
if (sl%px(a) /= sl%px(b)) then; before = sl%px(a) < sl%px(b); return; endif
if (sl%y(a) /= sl%y(b)) then;   before = sl%y(a) < sl%y(b);   return; endif
if (sl%py(a) /= sl%py(b)) then; before = sl%py(a) < sl%py(b); return; endif
before = sl%pz(a) < sl%pz(b)
end function before

recursive subroutine sort_perm (lo, hi)
integer lo, hi, mid, a, b, c
integer, allocatable :: tmp(:)
if (hi - lo < 1) return
mid = (lo + hi) / 2
call sort_perm (lo, mid)
call sort_perm (mid+1, hi)
allocate (tmp(hi-lo+1))
a = lo;  b = mid + 1;  c = 0
do while (a <= mid .and. b <= hi)
  c = c + 1
  if (before(perm(b), perm(a))) then
    tmp(c) = perm(b);  b = b + 1
  else
    tmp(c) = perm(a);  a = a + 1
  endif
enddo
do while (a <= mid);  c = c + 1;  tmp(c) = perm(a);  a = a + 1;  enddo
do while (b <= hi);   c = c + 1;  tmp(c) = perm(b);  b = b + 1;  enddo
perm(lo:hi) = tmp(1:c)
end subroutine sort_perm

end subroutine fel_transverse_groups

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_m_ind (sl, group, n_group) result (m_ind)
!
! Routine to count a slice's independent transverse samples from its groups:
! (sum_g W_g)^2 / sum_g W_g^2, which is the group count for uniform groups and N_eff for
! singletons. Stored on the slice as m_ind for the coherent source's Gaussianity test.
!
! Input:
!   sl        -- fel_slice_struct: The slice.
!   group(:)  -- integer: Group index of each particle.
!   n_group   -- integer: Group count.
!
! Output:
!   m_ind     -- real(rp): The count. One for an empty slice.
!-

function fel_m_ind (sl, group, n_group) result (m_ind)

type (fel_slice_struct) sl
integer group(:), n_group
real(rp) m_ind
real(rp), allocatable :: wg(:)
integer ip

!

m_ind = 1
if (sl%n < 1 .or. n_group < 1) return
allocate (wg(n_group))
wg = 0
do ip = 1, sl%n
  wg(group(ip)) = wg(group(ip)) + sl%weight(ip)
enddo
if (sum(wg**2) > 0) m_ind = max(1.0_rp, sum(wg)**2 / sum(wg**2))

end function fel_m_ind

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_slice_to_bunch (beam, sl, ele, bunch, err_flag, fold_phi0, ix_slice, kinetic_ok, s_pos, reuse)
!
! Routine to convert a packed slice to a Bmad bunch_struct. The copies are plain, since
! the stored coordinates are coord_struct's. The element's p0c must match the beam's
! normalization. A mismatch is refused and not rescaled, since nothing on this path
! changes the reference momentum.
!
! fold_phi0 is for a dump and nothing else. The chart splits a particle's ponderomotive
! phase into a per-beam reference and a per-particle lag:
!
!   theta_j = phi0 + ks * z_j / beta_j
!
! A beam file carries the lag, since that is what a time coordinate is. The standard
! records have no place for a run's reference phase. So a reader of them starts phi0 at
! zero, and a dump written from z_j alone comes back with every theta short by phi0. The
! next segment's gain is made of the beam's phase against the field's. The field is
! dumped with its absolute phase, so that shift is a real change of state. Without the
! fold a mid-line restart lands 2.1e-2 away on the windowed-composition check
! (docs/reading-output.md).
!
! So a dump writes the lag the whole phase implies, z_j -> beta_j * theta_j / ks. That
! makes the file's time coordinate -theta_j / (ks c), and a phi0 = 0 reader exact for
! what the file states. Genesis stores theta itself and its reader does the same fold.
! convert_genesis.py maps a Genesis theta to the same time, so the two formats agree on
! what a dump means.
!
! Note: Exact for the file is not exact for the run. The fold rebuilds an equal phase at
! another magnitude, off by phi0 times the machine epsilon, and a high-gain segment
! amplifies that. So a continuation takes phi0 and z_j themselves from the checkpoint
! group (fel_write_checkpoint_group), and leaves these records to their readers.
!
! ix_slice places the slice in the bunch, and is for a dump as well. vec(5) is the lag
! inside the slice and says nothing about which slice that is. So a bunch written from
! vec(5) alone piles every slice on one. openPMD's time and timeOffset sum to a
! particle's time. With the placement in neither, a reader that does not walk
! particlePatches sees a bunch one slice long. So the slice's own offset goes on p%t,
! which timeOffset carries, and vec(5) and the file's time record are untouched. Their
! sum is the position along the bunch. The offset field exists to keep the two apart. A
! global time would drown the lag, which is a part in 1e8 of it here, and would drown it
! completely in single precision.
!
! Input:
!   beam        -- fel_beam_struct: The beam (for p0c, phi0 and the chart assertion).
!   sl          -- fel_slice_struct: Slice to convert.
!   ele         -- ele_struct: Element at whose upstream end the coords are initialized.
!   fold_phi0   -- logical, optional: Fold the reference phase into the lag, for a dump?
!                    Default is False, which tracking wants.
!   ix_slice    -- integer, optional: The slice's index in the window. It places the slice
!                    in time at -(ix_slice - 1) * slice_spacing / c (BMAD-STATS-EXT-FEL F3).
!                    If omitted, the slice is placed at the reference, which tracking wants.
!                    The seam hands one slice to a Bmad element, and its own lag is the whole
!                    of its z.
!   kinetic_ok  -- logical, optional: Accept the kinetic px of a frame from inside an
!                    unaveraged segment? The beam is then converted and not refused.
!                    Default is False.
!   s_pos       -- real(rp), optional: Where along ele the coords are initialized, for a
!                    frame taken inside an element. The particle s and reference time are
!                    then the frame's own, interpolated between the element's faces as
!                    fel_frame_attributes interpolates the iteration's time. If omitted,
!                    the coords sit at the upstream end, which tracking wants.
!   reuse       -- logical, optional: Keep the particle array bunch comes with where it
!                    holds the slice and is at most one eighth longer? The particles past
!                    the slice's are then marked lost, which Bmad's tracking skips, and the
!                    caller must not write the bunch to a file. Default is False: the array
!                    has the slice's size exactly.
!
! Output:
!   bunch       -- bunch_struct: The slice as a Bmad bunch.
!   err_flag    -- logical: Set True on error, False otherwise.
!-

subroutine fel_slice_to_bunch (beam, sl, ele, bunch, err_flag, fold_phi0, ix_slice, kinetic_ok, s_pos, reuse)

type (fel_beam_struct) beam
type (fel_slice_struct) sl
type (ele_struct) ele
type (bunch_struct) bunch
real(rp) vec(6), dz_phi0, p0_mc, t_place
real(rp), optional :: s_pos
integer ip, loc
integer, optional :: ix_slice
logical err_flag
logical, optional :: fold_phi0, kinetic_ok, reuse
character(*), parameter :: r_name = 'fel_slice_to_bunch'

!

err_flag = .true.

! The conversion is the same six numbers in either chart. What differs is what the
! caller does next. A caller that hands the bunch to Bmad's tracking needs the averaged
! convention. That is the default here, so a caller that says nothing gets the refusal.
! A caller writing a frame from inside an unaveraged segment does not. The kinetic px is
! the particle's real transverse momentum, which is what an openPMD momentum record
! means. Only a continuation would misread it, and no frame from inside a segment is one
! (manual sec-unaveraged, docs/reading-output.md).

if (.not. logic_option(.false., kinetic_ok)) then
  call fel_assert_averaged_chart (beam, 'fel_slice_to_bunch AT ELEMENT ' // trim(ele%name), err_flag)
  if (err_flag) return
endif
err_flag = .true.

if (abs(ele%value(p0c$) - beam%p0c) > 1e-10_rp * beam%p0c) then
  call out_io (s_error$, r_name, 'ELEMENT p0c \es20.12\ DOES NOT MATCH BEAM p0c \es20.12\ ', &
               'AT ELEMENT: ' // trim(ele%name), r_array = [ele%value(p0c$), beam%p0c])
  return
endif

! A bunch that is kept from one slice to the next keeps its particle array while the
! array holds the slice and is at most one eighth longer than it. A slice's bunch is 224
! bytes a particle, and allocating one for every slice of every element was the part of
! an interlude that grew with the number of threads. The upper bound is for slices of
! unequal size. Bmad's tracking passes over a lost particle but still visits it, so an
! array of the size of the largest slice made every slice of a Gaussian bunch take the
! time of the largest in the three parts of an interlude.

if (allocated(bunch%particle)) then
  if (logic_option(.false., reuse)) then
    if (size(bunch%particle) < sl%n .or. size(bunch%particle) > sl%n + sl%n / 8) deallocate(bunch%particle)
  else
    if (size(bunch%particle) /= sl%n) deallocate(bunch%particle)
  endif
endif
if (.not. allocated(bunch%particle)) allocate(bunch%particle(sl%n))

p0_mc = fel_p0_mc(beam)
dz_phi0 = 0
if (logic_option(.false., fold_phi0)) dz_phi0 = beam%phi0 * beam%wavelength / twopi

! Where this slice sits in the bunch, in time, negative toward the window head (F3). It
! goes on p%t and so timeOffset, never vec(5), so the file's time record is the lag alone.

t_place = 0
if (present(ix_slice)) t_place = -(ix_slice - 1) * beam%slice_spacing / c_light

! Where along the element the particles are. A bunch handed to Bmad's tracking enters at
! the element's upstream face. A frame is taken wherever the comb falls, and its s and
! reference time are the frame's own. init_coord interpolates the reference time between
! the element's faces at s_pos, on the same line fel_frame_attributes stamps on the
! iteration. So the particle records and the file's attributes give one position.

loc = upstream_end$
if (present(s_pos)) then
  loc = inside$
  if (s_pos == ele%s) loc = downstream_end$
  if (s_pos == ele%s_start) loc = upstream_end$
endif

do ip = 1, sl%n
  vec = [sl%x(ip), sl%px(ip), sl%y(ip), sl%py(ip), sl%z(ip), sl%pz(ip)]

  ! z -> beta*theta/ks when folding: beta*phi0/ks added to the lag. See the header.
  if (dz_phi0 /= 0) vec(5) = vec(5) + fel_beta_of(p0_mc, sl%pz(ip)) * dz_phi0

  ! init_coord derives beta, t and state consistently. shift_vec6 is for elements whose
  ! reference momentum changes, and must not touch vec(6) here.
  call init_coord (bunch%particle(ip), vec, ele, loc, electron$, shift_vec6 = .false., s_pos = s_pos)
  bunch%particle(ip)%charge = sl%weight(ip)
  bunch%particle(ip)%ix_user = int(min(sl%id(ip), int(huge(1), 8)))
  bunch%particle(ip)%t = bunch%particle(ip)%t + t_place
enddo

! The particles of an earlier, larger slice.

do ip = sl%n + 1, size(bunch%particle)
  bunch%particle(ip)%state = lost$
enddo

bunch%n_live = sl%n
bunch%charge_live = sum(sl%weight(1:sl%n))

err_flag = .false.

end subroutine fel_slice_to_bunch

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_bunch_to_slice (bunch, ele, sl, err_flag, tracked)
!
! Routine to copy a tracked Bmad bunch back into the packed slice. The copies are plain.
! The phase bookkeeping is one phi0 update per element, done by the caller
! (fel_phi0_advance), since it is per beam and not per particle.
!
! Input:
!   bunch       -- bunch_struct: Tracked bunch. Every particle must be alive.
!   ele         -- ele_struct: Element just tracked through (for the error message).
!   sl          -- fel_slice_struct: Destination slice. The fill count n is unchanged.
!   tracked     -- logical, optional: Is the bunch this slice's own, converted by
!                    fel_slice_to_bunch and tracked? The slice's labels are then left as
!                    they are, since a label above the largest default integer does not
!                    fit a particle's ix_user. Default is False: the labels are the bunch's.
!
! Output:
!   sl          -- fel_slice_struct: Slice with the tracked coordinates copied back.
!   err_flag    -- logical: Set True on error (a lost particle), False otherwise.
!-

subroutine fel_bunch_to_slice (bunch, ele, sl, err_flag, tracked)

type (bunch_struct) bunch
type (ele_struct) ele
type (fel_slice_struct) sl
integer ip
logical err_flag
logical, optional :: tracked
character(*), parameter :: r_name = 'fel_bunch_to_slice'

!

err_flag = .true.

do ip = 1, sl%n
  if (bunch%particle(ip)%state /= alive$) then
    call out_io (s_error$, r_name, 'PARTICLE \i0\ LOST TRACKING THROUGH: ' // trim(ele%name), &
                                   i_array = [ip])
    return
  endif

  sl%x(ip)  = bunch%particle(ip)%vec(1)
  sl%px(ip) = bunch%particle(ip)%vec(2)
  sl%y(ip)  = bunch%particle(ip)%vec(3)
  sl%py(ip) = bunch%particle(ip)%vec(4)
  sl%z(ip)  = bunch%particle(ip)%vec(5)
  sl%pz(ip) = bunch%particle(ip)%vec(6)
  sl%weight(ip) = bunch%particle(ip)%charge
  if (.not. logic_option(.false., tracked)) sl%id(ip) = bunch%particle(ip)%ix_user
enddo

err_flag = .false.

end subroutine fel_bunch_to_slice

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_concat_slices (beam, ele, bunch, beta0, err_flag)
!
! Routine to concatenate all slices into one bunch_struct in global window coordinates.
! So Bmad's whole-bunch machinery (the sr wake) sees the beam head to tail:
!
!   z_global = z_local + beta * (islice-1) * slice_spacing
!
! A higher slice index is the window head (larger Bmad z). The direction and the formula
! are the ones already in use. fel_migrate_slices moves a particle with positive theta
! drift toward higher slice index, the head. It shifts a mover's z by exactly
! -atar*beta*slice_spacing, which makes z_global the migration invariant.
! fel_wake_update's convolution collects current(is+i) from higher indices, the wake
! trailing its source. (An earlier specification guessed the opposite sign. The
! causality check and these two routines pinned it.)
!
! beta0 records each particle's entry beta, slice-major in bunch order, for the exact
! inverse in fel_split_slices. Particles are stored slice-major (slice 1 first).
!
! Note: Nothing downstream may permute bunch%particle storage. Bmad's wake routines
! order through the bunch%ix_z index array and never move particles. So the split can
! address segments by position.
!
! Input:
!   beam        -- fel_beam_struct: The beam to concatenate.
!   ele         -- ele_struct: Element at whose upstream end the coords are initialized.
!
! Output:
!   bunch       -- bunch_struct: All slices as one bunch, slice-major.
!   beta0(:)    -- real(rp), allocatable: Each particle's entry beta, in bunch order.
!   err_flag    -- logical: Set True on error, False otherwise.
!-

subroutine fel_concat_slices (beam, ele, bunch, beta0, err_flag)

type (fel_beam_struct), target :: beam
type (fel_slice_struct), pointer :: sl
type (ele_struct) ele
type (bunch_struct) bunch
real(rp), allocatable :: beta0(:)
real(rp) vec(6), beta, p0_mc
integer is, ip, k, ntot
logical err_flag
character(*), parameter :: r_name = 'fel_concat_slices'

!

err_flag = .true.

if (abs(ele%value(p0c$) - beam%p0c) > 1e-10_rp * beam%p0c) then
  call out_io (s_error$, r_name, 'ELEMENT p0c \es20.12\ DOES NOT MATCH BEAM p0c \es20.12\ ', &
               'AT ELEMENT: ' // trim(ele%name), r_array = [ele%value(p0c$), beam%p0c])
  return
endif

! A Bmad bunch is indexed by a default integer.

if (sum(int(beam%slice(:)%n, 8)) > huge(1)) then
  call out_io (s_error$, r_name, 'A BEAM OF ' // fel_int8_str(sum(int(beam%slice(:)%n, 8))) // &
               ' PARTICLES CANNOT BE ONE BMAD BUNCH,', 'WHICH HOLDS AT MOST ' // int_str(huge(1)) // &
               '. THE WAKE OF ELEMENT ' // trim(ele%name) // ' NEEDS THE WHOLE WINDOW AS ONE BUNCH.')
  return
endif

p0_mc = fel_p0_mc(beam)
ntot = 0
do is = 1, size(beam%slice)
  ntot = ntot + beam%slice(is)%n
enddo

if (allocated(bunch%particle)) then
  if (size(bunch%particle) /= ntot) deallocate(bunch%particle)
endif
if (.not. allocated(bunch%particle)) allocate(bunch%particle(ntot))
if (allocated(beta0)) then
  if (size(beta0) /= ntot) deallocate(beta0)
endif
if (.not. allocated(beta0)) allocate(beta0(ntot))

k = 0
do is = 1, size(beam%slice)
  sl => beam%slice(is)
  do ip = 1, sl%n
    k = k + 1
    beta = fel_beta_of(p0_mc, sl%pz(ip))
    beta0(k) = beta
    vec = [sl%x(ip), sl%px(ip), sl%y(ip), sl%py(ip), &
           sl%z(ip) + beta * (is-1) * beam%slice_spacing, sl%pz(ip)]
    call init_coord (bunch%particle(k), vec, ele, upstream_end$, electron$, shift_vec6 = .false.)
    bunch%particle(k)%charge = sl%weight(ip)
  enddo
enddo

bunch%n_live = ntot
bunch%charge_live = sum(bunch%particle(1:ntot)%charge)

err_flag = .false.

end subroutine fel_concat_slices

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_split_slices (bunch, ele, beam, beta0, hold_theta, err_flag)
!
! Routine to split a concatenated bunch back into the beam's slices: the exact inverse
! of fel_concat_slices. Each particle's entry offset beta0*(islice-1)*slice_spacing is
! subtracted from vec(5), and the segment is copied back into its slice. Slice
! membership is by storage position (slice-major), which Bmad's wake routines never
! permute.
!
! hold_theta rescales the restored z by beta_new/beta_old. So the derived phase
! theta = phi0 + ks*z/beta is untouched by an energy kick. This is Genesis's convention
! for wake energy loss, and fel_wake_apply_slice does the same. It is used when the
! caller applied a pure kick with no transport (the in-wiggler wake). A track1_bunch
! passage uses hold_theta = false. There the element transported vec(5) in Bmad's own
! chart, and the restored z is the tracked z.
!
! Input:
!   bunch       -- bunch_struct: Whole-window bunch after the passage. All alive.
!   ele         -- ele_struct: Element just passed through (for the error message).
!   beam        -- fel_beam_struct: The beam whose slices receive the particles.
!   beta0(:)    -- real(rp), allocatable: Entry betas recorded by fel_concat_slices.
!   hold_theta  -- logical: Rescale z to hold theta fixed through an energy kick?
!
! Output:
!   beam        -- fel_beam_struct: Slices updated with the tracked coordinates.
!   err_flag    -- logical: Set True on error (a lost particle), False otherwise.
!-

subroutine fel_split_slices (bunch, ele, beam, beta0, hold_theta, err_flag)

type (bunch_struct) bunch
type (ele_struct) ele
type (fel_beam_struct), target :: beam
type (fel_slice_struct), pointer :: sl
real(rp), allocatable :: beta0(:)
real(rp) z_loc, beta_new, p0_mc
integer is, ip, k
logical hold_theta, err_flag
character(*), parameter :: r_name = 'fel_split_slices'

!

err_flag = .true.
p0_mc = fel_p0_mc(beam)

k = 0
do is = 1, size(beam%slice)
  sl => beam%slice(is)
  do ip = 1, sl%n
    k = k + 1
    if (bunch%particle(k)%state /= alive$) then
      call out_io (s_error$, r_name, 'PARTICLE \i0\ LOST THROUGH THE WHOLE-BUNCH PASSAGE OF: ' &
                   // trim(ele%name), i_array = [k])
      return
    endif

    z_loc = bunch%particle(k)%vec(5) - beta0(k) * (is-1) * beam%slice_spacing
    if (hold_theta) then
      beta_new = fel_beta_of(p0_mc, bunch%particle(k)%vec(6))
      z_loc = z_loc * beta_new / beta0(k)
    endif

    sl%x(ip)  = bunch%particle(k)%vec(1)
    sl%px(ip) = bunch%particle(k)%vec(2)
    sl%y(ip)  = bunch%particle(k)%vec(3)
    sl%py(ip) = bunch%particle(k)%vec(4)
    sl%z(ip)  = z_loc
    sl%pz(ip) = bunch%particle(k)%vec(6)
  enddo
enddo

err_flag = .false.

end subroutine fel_split_slices

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_migrate_slices_serial (beam, ks, n_moved, charge_dropped, drop_re, drop_im, margin, err_flag)
!
! Routine to move particles between slices when their ponderomotive phase leaves the
! slice window. This is the weighted generalization of Genesis's one4one-only
! Sorting::localSort (manual sec-migration). It works for any beam because each
! particle carries its own charge.
!
! The criterion is Genesis's, in this code's chart. The derived phase
! theta = phi0 + ks*z/beta is Genesis's bounded theta. The slice window is [0, slen)
! with slen = ks*slice_spacing = 2*pi*sample. atar = floor(theta/slen) is the relative
! destination. This is localSort's exact formula: positive theta drift moves toward
! higher slice index, the head of the window. A mover's z shifts by exactly
! -atar*beta*slice_spacing, which changes theta by -atar*2*pi*sample. For integer sample
! the phase seen by every deposition and diagnostic is continuous across the move to
! rounding. So no wrap protocol is needed, since z is unwrapped (module header). sample
! is an integer for that reason.
!
! Removal is Genesis's swap-with-last, and the while-loop re-examines the swapped-in
! particle as localSort does. A particle appended to a higher slice is re-examined when
! the scan reaches that slice. Its adjusted theta then lies inside the window, so it
! stays. One appended to a lower slice waits for the next call, as in Genesis. Particles
! whose destination lies beyond the window are dropped, and their charge is counted into
! charge_dropped. Genesis discards them silently at the world edges (sec-migration).
! The accounting is this port's own, so conservation can be checked.
!
! The routine is serial, and it defines the order the particles of a slice are left in.
! fel_migrate_slices gives the same slices in threads and calls this routine in the one
! case it does not reproduce. A single-slice beam returns at once, since a steady-state
! slice is periodic and migration has no meaning there.
!
! Input:
!   beam        -- fel_beam_struct: The beam.
!   ks          -- real(rp): Radiation wavenumber twopi/wavelength [1/m].
!
! Output:
!   beam             -- fel_beam_struct: Particles re-sliced. Slice fill counts updated.
!   n_moved          -- integer(8): Number of particles moved between slices (this call).
!   charge_dropped   -- real(rp): Charge of particles dropped off the window ends [C].
!   drop_re, drop_im -- real(rp): Weighted phasor sum(w*e^{i theta}) of the dropped
!                        particles, at their phase when dropped. Lets the caller check
!                        exact phase continuity including drops:
!                        S_before = S_after + S_dropped to rounding.
!   margin           -- real(rp): The smallest distance in phase [rad], over every
!                        particle examined, from theta to the nearest slice boundary
!                        k*slen. A particle nearer a boundary than the error in its
!                        reconstructed phase decides its slice differently on either side
!                        of a restart. So a restart comparison has to clear this margin.
!                        Particles dropped off the window count, since a frame written
!                        after the event no longer holds them. Huge when no particle was
!                        examined.
!   err_flag         -- logical: Set True on error, False otherwise.
!-

subroutine fel_migrate_slices_serial (beam, ks, n_moved, charge_dropped, drop_re, drop_im, margin, err_flag)

type (fel_beam_struct), target :: beam
type (fel_slice_struct), pointer :: sl, sd
real(rp) ks, charge_dropped, drop_re, drop_im, margin
integer(8) n_moved
logical err_flag

real(rp) p0_mc, slen, theta, beta, z_new, frac
integer sample
integer ia, ib, il, nslice, atar, idest
character(*), parameter :: r_name = 'fel_migrate_slices_serial'

!

err_flag = .true.
n_moved = 0
charge_dropped = 0
drop_re = 0
drop_im = 0
margin = huge(1.0_rp)

nslice = size(beam%slice)
if (nslice < 2) then
  err_flag = .false.
  return
endif

sample = beam%n_wavelength

p0_mc = fel_p0_mc(beam)
slen = ks * beam%slice_spacing            ! Window length in phase: 2*pi*sample.

do ia = 1, nslice
  sl => beam%slice(ia)
  ib = 1
  do while (ib <= sl%n)
    beta = fel_beta_of(p0_mc, sl%pz(ib))
    theta = beam%phi0 + ks * sl%z(ib) / beta
    atar = int(floor(theta / slen))
    frac = theta / slen - atar
    margin = min(margin, min(frac, 1 - frac) * slen)

    if (atar == 0) then
      ib = ib + 1
      cycle
    endif

    idest = ia + atar

    if (idest < 1 .or. idest > nslice) then
      charge_dropped = charge_dropped + sl%weight(ib)
      drop_re = drop_re + sl%weight(ib) * cos(theta)
      drop_im = drop_im + sl%weight(ib) * sin(theta)
    else
      sd => beam%slice(idest)
      if (sd%n + 1 > size(sd%x)) call fel_slice_reallocate (sd, max(sd%n + 1, (3 * sd%n) / 2))
      sd%n = sd%n + 1
      z_new = sl%z(ib) - atar * beta * beam%slice_spacing
      sd%x(sd%n) = sl%x(ib);   sd%px(sd%n) = sl%px(ib)
      sd%y(sd%n) = sl%y(ib);   sd%py(sd%n) = sl%py(ib)
      sd%z(sd%n) = z_new;      sd%pz(sd%n) = sl%pz(ib)
      sd%weight(sd%n) = sl%weight(ib)
      sd%id(sd%n) = sl%id(ib)
      n_moved = n_moved + 1
    endif

    ! Swap-with-last removal, re-examining the swapped-in particle (localSort's loop).

    il = sl%n
    sl%x(ib) = sl%x(il);   sl%px(ib) = sl%px(il)
    sl%y(ib) = sl%y(il);   sl%py(ib) = sl%py(il)
    sl%z(ib) = sl%z(il);   sl%pz(ib) = sl%pz(il)
    sl%weight(ib) = sl%weight(il)
    sl%id(ib) = sl%id(il)
    sl%n = sl%n - 1
  enddo
enddo

err_flag = .false.

end subroutine fel_migrate_slices_serial

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_migrate_slices (beam, ks, n_moved, charge_dropped, drop_re, drop_im, margin, err_flag)
!
! Routine to move particles between slices when their ponderomotive phase leaves the
! slice window, in threads. The slices it leaves are those of fel_migrate_slices_serial
! to the bit, at any thread count: the same particles in each slice, in the same order.
! That routine's header gives the criterion and the meaning of the outputs.
!
! The serial routine scans the slices upward. In a slice it scans the particles upward,
! and a particle that leaves is replaced by the last particle of the slice, which is then
! examined in its place. A particle sent to a higher slice is appended to it before that
! slice is scanned, and one sent to a lower slice after. The order this leaves is found
! here without the scan:
!
!   1. In threads, a slice lists the positions of its particles that leave, each with its
!      destination. The phase arithmetic is the serial routine's.
!   2. The particles a slice receives from below are counted. Its array at the moment the
!      serial scan would reach it is its own particles followed by those.
!   3. In threads, the scan of a slice is replayed on the list alone. A pointer walks the
!      leaving positions upward and another walks the array's end downward. The replay
!      gives the order the particles leave in and, for each place vacated, the place its
!      replacement is taken from. The particles that leave are copied out in that order
!      and the slice's own replacements are made.
!   4. Each particle that leaves is given its place in its destination, in the order of
!      the serial appends: by source slice, then by the order of leaving. The sums over
!      the dropped particles are taken in the same order, so they have the serial bits.
!   5. In threads, the particles are written to those places.
!
! The serial scan examines a particle received from below a second time, in its new
! slice. Its shifted phase lies in the window to rounding. Where rounding puts it outside,
! the serial scan sends it on, and the replay above does not follow that. Step 1 computes
! the second examination, and if any particle would be sent on, the whole call is made by
! fel_migrate_slices_serial instead.
!
! Input:
!   beam        -- fel_beam_struct: The beam.
!   ks          -- real(rp): Radiation wavenumber twopi/wavelength [1/m].
!
! Output:
!   beam             -- fel_beam_struct: Particles re-sliced. Slice fill counts updated.
!   n_moved          -- integer(8): Number of particles moved between slices (this call).
!   charge_dropped   -- real(rp): Charge of particles dropped off the window ends [C].
!   drop_re, drop_im -- real(rp): Weighted phasor of the dropped particles.
!   margin           -- real(rp): The smallest distance in phase [rad] from a particle
!                        examined to a slice boundary. Huge when none was examined.
!   err_flag         -- logical: Set True on error, False otherwise.
!-

subroutine fel_migrate_slices (beam, ks, n_moved, charge_dropped, drop_re, drop_im, margin, err_flag)

type (fel_beam_struct), target :: beam
type (fel_slice_struct), pointer :: sl, sd
type (fel_migrate_work_struct), allocatable, target :: work(:)
type (fel_migrate_work_struct), pointer :: wk
real(rp) ks, charge_dropped, drop_re, drop_im, margin
integer(8) n_moved
logical err_flag

real(rp) p0_mc, slen, theta, beta, z_new, frac, margin_s
integer sample
integer ia, ib, il, nslice, atar, idest, i, j, k, f, b, n, n_dep, n_need
integer, allocatable :: n_below(:), n_above(:), i_below(:), i_above(:)
logical sent_on

!

err_flag = .true.
n_moved = 0
charge_dropped = 0
drop_re = 0
drop_im = 0
margin = huge(1.0_rp)

nslice = size(beam%slice)
if (nslice < 2) then
  err_flag = .false.
  return
endif

sample = beam%n_wavelength
p0_mc = fel_p0_mc(beam)
slen = ks * beam%slice_spacing            ! Window length in phase: 2*pi*sample.

allocate (work(nslice), n_below(nslice), n_above(nslice), i_below(nslice), i_above(nslice))

! Step 1. The particles that leave each slice.

sent_on = .false.

!$omp parallel do schedule(dynamic, 4) default(shared) &
!$omp     private(ia, ib, sl, wk, beta, theta, atar, frac, idest, z_new, margin_s) &
!$omp     reduction(min: margin) reduction(.or.: sent_on)
do ia = 1, nslice
  sl => beam%slice(ia)
  wk => work(ia)
  margin_s = huge(1.0_rp)
  allocate (wk%pos(max(16, sl%n / 64)), wk%dest(max(16, sl%n / 64)))
  do ib = 1, sl%n
    beta = fel_beta_of(p0_mc, sl%pz(ib))
    theta = beam%phi0 + ks * sl%z(ib) / beta
    atar = int(floor(theta / slen))
    frac = theta / slen - atar
    margin_s = min(margin_s, min(frac, 1 - frac) * slen)
    if (atar == 0) cycle

    idest = ia + atar
    if (idest < 1 .or. idest > nslice) idest = 0
    if (wk%n_mover == size(wk%pos)) then
      call re_allocate (wk%pos, 2 * wk%n_mover)
      call re_allocate (wk%dest, 2 * wk%n_mover)
    endif
    wk%n_mover = wk%n_mover + 1
    wk%pos(wk%n_mover) = ib
    wk%dest(wk%n_mover) = idest

    ! The second examination of a particle sent to a higher slice.

    if (idest > ia) then
      z_new = sl%z(ib) - atar * beta * beam%slice_spacing
      theta = beam%phi0 + ks * z_new / beta
      atar = int(floor(theta / slen))
      frac = theta / slen - atar
      margin_s = min(margin_s, min(frac, 1 - frac) * slen)
      if (atar /= 0) sent_on = .true.
    endif
  enddo
  margin = min(margin, margin_s)
enddo
!$omp end parallel do

if (sent_on) then
  deallocate (work)
  call fel_migrate_slices_serial (beam, ks, n_moved, charge_dropped, drop_re, drop_im, margin, err_flag)
  return
endif

! Step 2. What each slice receives from below and from above.

n_below = 0;  n_above = 0
do ia = 1, nslice
  wk => work(ia)
  do j = 1, wk%n_mover
    idest = wk%dest(j)
    if (idest > ia) then
      n_below(idest) = n_below(idest) + 1
    elseif (idest > 0) then
      n_above(idest) = n_above(idest) + 1
    endif
  enddo
enddo

! Step 3. The replay of each slice's scan, the particles that leave copied out in their
! order, and the slice's own replacements.

!$omp parallel do schedule(dynamic, 4) default(shared) &
!$omp     private(ia, sl, wk, n, k, il, f, b, n_dep, i, j, ib, beta, theta, atar, n_need)
do ia = 1, nslice
  sl => beam%slice(ia)
  wk => work(ia)
  n = sl%n
  k = wk%n_mover

  ! The places of the particles received from below: after the slice's own, unless the
  ! replay moves one into a vacated place.

  allocate (wk%place_below(n_below(ia)))
  do j = 1, n_below(ia)
    wk%place_below(j) = n + j
  enddo

  allocate (wk%order(k), wk%hole(k), wk%from(k))
  il = n + n_below(ia)                    ! The last place of the array.
  f = 1;  b = k
  n_dep = 0
  do while (f <= b)
    n_dep = n_dep + 1
    wk%order(n_dep) = f
    do
      if (il == wk%pos(f)) then           ! The vacated place is the last: nothing replaces it.
        il = il - 1
        exit
      endif
      if (b > f .and. wk%pos(b) == il) then

        ! The last particle leaves too. The serial scan moves it into the vacated place
        ! and sends it on from there.

        n_dep = n_dep + 1
        wk%order(n_dep) = b
        b = b - 1
        il = il - 1
      else
        wk%n_fill = wk%n_fill + 1
        wk%hole(wk%n_fill) = wk%pos(f)
        wk%from(wk%n_fill) = il
        if (il > n) wk%place_below(il - n) = wk%pos(f)
        il = il - 1
        exit
      endif
    enddo
    f = f + 1
  enddo
  wk%n_left = il

  ! The particles that leave, in order, each with the z of its new slice. The phase of a
  ! dropped particle is kept for the sums.

  allocate (wk%x(k), wk%px(k), wk%y(k), wk%py(k), wk%z(k), wk%pz(k), wk%weight(k), wk%id(k), wk%place(k))
  allocate (wk%theta(k))
  do i = 1, k
    j = wk%order(i)
    ib = wk%pos(j)
    beta = fel_beta_of(p0_mc, sl%pz(ib))
    theta = beam%phi0 + ks * sl%z(ib) / beta
    atar = int(floor(theta / slen))
    wk%theta(i) = theta
    wk%x(i) = sl%x(ib);   wk%px(i) = sl%px(ib)
    wk%y(i) = sl%y(ib);   wk%py(i) = sl%py(ib)
    wk%z(i) = sl%z(ib) - atar * beta * beam%slice_spacing
    wk%pz(i) = sl%pz(ib)
    wk%weight(i) = sl%weight(ib)
    wk%id(i) = sl%id(ib)
  enddo

  ! The slice's own replacements. A place is vacated once and a particle moved once, so
  ! their order does not matter. A replacement taken from the particles received from
  ! below is written in step 5.

  do i = 1, wk%n_fill
    ib = wk%hole(i);  il = wk%from(i)
    if (il > n) cycle
    sl%x(ib) = sl%x(il);   sl%px(ib) = sl%px(il)
    sl%y(ib) = sl%y(il);   sl%py(ib) = sl%py(il)
    sl%z(ib) = sl%z(il);   sl%pz(ib) = sl%pz(il)
    sl%weight(ib) = sl%weight(il)
    sl%id(ib) = sl%id(il)
  enddo

  ! Room for what arrives, with a margin so that the next arrivals do not copy the slice.

  n_need = wk%n_left + n_above(ia)
  if (n_need > size(sl%x)) call fel_slice_reallocate (sl, n_need + n_need / 16 + 16)
  sl%n = n_need
enddo
!$omp end parallel do

! Step 4. The place of each particle in its destination, and the sums over the dropped
! particles, both in the order of the serial routine.

i_below = 0;  i_above = 0
do ia = 1, nslice
  wk => work(ia)
  do i = 1, wk%n_mover
    idest = wk%dest(wk%order(i))
    if (idest == 0) then
      charge_dropped = charge_dropped + wk%weight(i)
      drop_re = drop_re + wk%weight(i) * cos(wk%theta(i))
      drop_im = drop_im + wk%weight(i) * sin(wk%theta(i))
      wk%place(i) = 0
    elseif (idest > ia) then
      i_below(idest) = i_below(idest) + 1
      wk%place(i) = work(idest)%place_below(i_below(idest))
      n_moved = n_moved + 1
    else
      i_above(idest) = i_above(idest) + 1
      wk%place(i) = work(idest)%n_left + i_above(idest)
      n_moved = n_moved + 1
    endif
  enddo
enddo

! Step 5. The particles into their places. No two have the same place.

!$omp parallel do schedule(dynamic, 4) default(shared) private(ia, wk, sd, i, ib)
do ia = 1, nslice
  wk => work(ia)
  do i = 1, wk%n_mover
    ib = wk%place(i)
    if (ib == 0) cycle
    sd => beam%slice(wk%dest(wk%order(i)))
    sd%x(ib) = wk%x(i);   sd%px(ib) = wk%px(i)
    sd%y(ib) = wk%y(i);   sd%py(ib) = wk%py(i)
    sd%z(ib) = wk%z(i);   sd%pz(ib) = wk%pz(i)
    sd%weight(ib) = wk%weight(i)
    sd%id(ib) = wk%id(i)
  enddo
enddo
!$omp end parallel do

err_flag = .false.

end subroutine fel_migrate_slices

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_beams_identical (beam_a, beam_b) result (identical)
!
! Routine to say whether two beams hold the same particles in the same slices in the same
! order, every coordinate, weight and label equal to the bit. The migration check compares
! the slices of fel_migrate_slices with those of fel_migrate_slices_serial by it.
!
! Input:
!   beam_a, beam_b -- fel_beam_struct: The two beams.
!
! Output:
!   identical      -- logical: True if they are the same.
!-

function fel_beams_identical (beam_a, beam_b) result (identical)

type (fel_beam_struct), target :: beam_a, beam_b
type (fel_slice_struct), pointer :: sa, sb
integer is, n
logical identical

!

identical = .false.
if (size(beam_a%slice) /= size(beam_b%slice)) return
do is = 1, size(beam_a%slice)
  sa => beam_a%slice(is)
  sb => beam_b%slice(is)
  n = sa%n
  if (sb%n /= n) return
  if (n == 0) cycle
  if (any(sa%x(1:n) /= sb%x(1:n)) .or. any(sa%px(1:n) /= sb%px(1:n))) return
  if (any(sa%y(1:n) /= sb%y(1:n)) .or. any(sa%py(1:n) /= sb%py(1:n))) return
  if (any(sa%z(1:n) /= sb%z(1:n)) .or. any(sa%pz(1:n) /= sb%pz(1:n))) return
  if (any(sa%weight(1:n) /= sb%weight(1:n)) .or. any(sa%id(1:n) /= sb%id(1:n))) return
enddo
identical = .true.

end function fel_beams_identical

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_slice_schedule (beam, dynamic, from_env, share_static, share_dynamic)
!
! Routine to choose the schedule of the loops over slices whose work in a slice follows
! the number of its particles: the particle push, the deposit with its field solve, the
! statistics and the interludes. Those loops carry schedule(runtime), and this routine
! sets what they read.
!
! A static schedule gives each thread a block of adjacent slices. Where the slices hold
! unequal numbers of particles, as in a Gaussian bunch loaded in the electrons mode, the
! threads that hold the tails finish early, and the loop takes the time of the block with
! the most particles. A dynamic schedule hands a thread the next slice when the thread
! becomes free.
!
! Both are modeled with the time of a slice proportional to its number of particles. The
! share of the threads kept at work is the mean number of particles of a thread over the
! largest number that one thread takes. The static blocks are those of the loop. The
! dynamic schedule is modeled by handing each slice, in order, to the thread that holds
! the fewest particles so far. The dynamic schedule is chosen where its share is more
! than 1.05 times that of the static blocks. A window of equal slices keeps the static
! schedule, under which a thread meets the same slices at every step.
!
! No schedule changes a result. A slice is advanced by one thread from its own particles
! and its own plane of the field, and every sum over slices that enters a result is formed
! after the loop in the order of the slices.
!
! Note: Where the environment sets OMP_SCHEDULE the loops follow it, and this routine
! sets nothing. The shares and the choice are computed all the same.
!
! Note: The largest slice bounds the share of the dynamic schedule. A slice is advanced
! by one thread, so the loop takes at least the time of the slice with the most particles.
!
! Input:
!   beam          -- fel_beam_struct: The beam, for the number of particles in each slice.
!
! Output:
!   dynamic       -- logical: True if the dynamic schedule was chosen.
!   from_env      -- logical: True if OMP_SCHEDULE is set, so that the choice was not applied.
!   share_static  -- real(rp): The share of the threads at work under the static schedule.
!   share_dynamic -- real(rp): The share of the threads at work under the dynamic schedule.
!-

subroutine fel_slice_schedule (beam, dynamic, from_env, share_static, share_dynamic)

type (fel_beam_struct) beam
real(rp) share_static, share_dynamic, total, held, most
real(rp), allocatable :: load(:)
integer is, it, js, n_thread, n_slice, n_take, n_len, ios
logical dynamic, from_env

!

n_thread = 1
!$ n_thread = omp_get_max_threads()
n_slice = size(beam%slice)
total = 0
do is = 1, n_slice
  total = total + beam%slice(is)%n
enddo

! The static blocks. Each thread takes n_slice/n_thread adjacent slices, and each of the
! first mod(n_slice, n_thread) threads one more.

most = 0
is = 0
do it = 0, n_thread - 1
  n_take = n_slice / n_thread
  if (it < mod(n_slice, n_thread)) n_take = n_take + 1
  held = 0
  do js = is + 1, is + n_take
    held = held + beam%slice(js)%n
  enddo
  is = is + n_take
  most = max(most, held)
enddo
share_static = 1
if (most > 0) share_static = total / (n_thread * most)

! The dynamic schedule. A thread takes the next slice when it becomes free, and with the
! time of a slice proportional to its particles that is the thread with the fewest so far.

allocate (load(n_thread))
load = 0
do is = 1, n_slice
  it = minloc(load, 1)
  load(it) = load(it) + beam%slice(is)%n
enddo
most = maxval(load)
share_dynamic = 1
if (most > 0) share_dynamic = total / (n_thread * most)

dynamic = (share_dynamic > 1.05_rp * share_static)

call get_environment_variable ('OMP_SCHEDULE', length = n_len, status = ios)
from_env = (ios == 0 .and. n_len > 0)
if (from_env) return

!$ if (dynamic) then
!$   call omp_set_schedule (omp_sched_dynamic, 1)
!$ else
!$   call omp_set_schedule (omp_sched_static, 0)
!$ endif

end subroutine fel_slice_schedule

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_phi0_rate (ks, ku_like, p0_mc) result (rate)
!
! Routine to return dphi0/ds, the advance rate of the common ponderomotive reference
! phase:
!
!   dphi0/ds = ku_like + ks*(1 - 1/beta0)
!
! where ku_like is the undulator wavenumber inside an undulator. In field-free regions it
! is Genesis's drift surrogate ks/(2*gamma0^2). The caller supplies it (manual
! sec-chart). beta0 is the reference beta from p0_mc. With the per-particle
! theta_j = phi0 - ks*tau_j this reproduces Genesis's dtheta/ds = ks*(1 - 1/beta_z) + ku_like
! exactly, because -ks*dtau/ds = -ks*(1/beta_z - 1/beta0).
!
! The 1 - 1/beta0 factor is formed cancellation-free:
! 1 - 1/beta0 = -1/(beta0*(gamma0b^2)*(1+beta0)) with gamma0b^2 = p0_mc^2 + 1.
!
! Input:
!   ks       -- real(rp): Radiation wavenumber twopi/wavelength [1/m].
!   ku_like  -- real(rp): Undulator wavenumber, or the drift surrogate ks/(2*gamma0^2) [1/m].
!   p0_mc    -- real(rp): Reference momentum p0/(m_e c). See fel_p0_mc.
!
! Output:
!   rate     -- real(rp): dphi0/ds [rad/m].
!-

function fel_phi0_rate (ks, ku_like, p0_mc) result (rate)

real(rp) ks, ku_like, p0_mc, rate
real(rp) gamma0b_sq, beta0

!

gamma0b_sq = p0_mc**2 + 1
beta0 = p0_mc / sqrt(gamma0b_sq)
rate = ku_like - ks / (beta0 * gamma0b_sq * (1 + beta0))

end function fel_phi0_rate

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_n_wavelength (spacing, wavelength, err_flag) result (n)
!
! Routine to recover the wavelengths per slice from a spacing in metres.
!
! The input file states this as an integer and the code carries it as one. A dump does not.
! openPMD and Genesis's own format both record the spacing and not what it is a multiple
! of. So a beam read from a dump recovers the integer here, once, and every consumer
! reads it afterwards. A spacing that is not a whole number of wavelengths is refused.
! The slice ring rotates by one index per slice of slippage, which is exact only for a
! whole number. A run that silently rounded would drift a fraction of a wavelength per
! slice.
!
! Input:
!   spacing     -- real(rp): Slice spacing [m].
!   wavelength  -- real(rp): Radiation wavelength [m].
!
! Output:
!   err_flag    -- logical: Set True if the spacing is not a whole number of wavelengths.
!   n           -- integer: Wavelengths per slice.
!-

function fel_n_wavelength (spacing, wavelength, err_flag) result (n)

real(rp) spacing, wavelength, ratio
integer n
logical err_flag
character(*), parameter :: r_name = 'fel_n_wavelength'

!

n = 1
err_flag = .true.
if (wavelength <= 0 .or. spacing <= 0) then
  call out_io (s_error$, r_name, 'A SLICE SPACING AND A WAVELENGTH MUST BOTH BE POSITIVE: ' // &
               '\2es14.6\ ', r_array = [spacing, wavelength])
  return
endif

ratio = spacing / wavelength
n = nint(ratio)
if (n < 1 .or. abs(ratio - n) > 1e-9_rp * ratio) then
  call out_io (s_error$, r_name, 'THE SLICE SPACING IS NOT A WHOLE NUMBER OF WAVELENGTHS:', &
               'SPACING \es16.8\ m OVER WAVELENGTH \es16.8\ m IS \es16.8\ .', &
               'SLIPPAGE ROTATES THE SLICE RING BY ONE INDEX PER SLICE, WHICH IS EXACT ONLY', &
               'FOR A WHOLE NUMBER.', r_array = [spacing, wavelength, ratio])
  return
endif

err_flag = .false.

end function fel_n_wavelength

!------------------------------------------------------------------------------
!+
! Subroutine fel_slice_diag (beam, sl, ks, diag)
!
! Routine to compute the per-slice beam diagnostics, weighted. These are Genesis's
! DiagBeam::calc definitions with 1/N generalized to w_j/sum(w). The variances are
! two-pass (manual sec-numerics). Uniform weights reproduce Genesis exactly up to
! the regrouped arithmetic. Positions and sizes are of x and y directly. mean_px and
! mean_py are in Bmad's normalization P/p0. Multiply by fel_p0_mc for Genesis's
! gamma*beta. The routine also gives N_eff and the derived current.
!
! Input:
!   beam    -- fel_beam_struct: The beam (for phi0, p0c, and slice_spacing).
!   sl      -- fel_slice_struct: Slice to analyze.
!   ks      -- real(rp): Radiation wavenumber twopi/wavelength [1/m].
!
! Output:
!   diag    -- fel_slice_diag_struct: The weighted diagnostics. Zeroed if the slice
!               carries no charge.
!-

subroutine fel_slice_diag (beam, sl, ks, diag)

type (fel_beam_struct) beam
type (fel_slice_struct) sl
type (fel_slice_diag_struct) diag
real(rp) ks
real(rp) g1, g2, x1, x2, y1, y2, px1, py1, br, bi, wsum, w2sum, w, gam, theta, beta, p_mc, p0_mc
integer ip

!

g1 = 0; g2 = 0; x1 = 0; x2 = 0; y1 = 0; y2 = 0; px1 = 0; py1 = 0
br = 0; bi = 0; wsum = 0; w2sum = 0
p0_mc = fel_p0_mc(beam)

do ip = 1, sl%n
  w = sl%weight(ip)
  p_mc = p0_mc * (1 + sl%pz(ip))         ! gamma and theta's beta = P/gamma share one
  gam = sqrt(p_mc**2 + 1)                ! sqrt. Bit-identical to fel_gamma_of/fel_theta.
  beta = p_mc / gam
  theta = beam%phi0 + ks * sl%z(ip) / beta

  wsum = wsum + w
  w2sum = w2sum + w*w
  x1 = x1 + w * sl%x(ip)
  y1 = y1 + w * sl%y(ip)
  g1 = g1 + w * gam
  px1 = px1 + w * sl%px(ip)
  py1 = py1 + w * sl%py(ip)
  br = br + w * cos(theta)
  bi = bi + w * sin(theta)
enddo

if (wsum <= 0) then
  diag = fel_slice_diag_struct()
  return
endif

g1 = g1/wsum
x1 = x1/wsum
y1 = y1/wsum

! Second pass for the variances (manual sec-numerics). The one-pass
! <v^2> - <v>^2 form loses sigma to cancellation once the mean is large against the
! spread. For gamma ~ 1e4 with sigma ~ 1e-3 the one-pass noise is of order sigma itself.
! It showed as spurious sigma_gamma jitter under uniform wake kicks.

do ip = 1, sl%n
  w = sl%weight(ip)
  gam = fel_gamma_of(p0_mc, sl%pz(ip))
  g2 = g2 + w * (gam - g1)**2
  x2 = x2 + w * (sl%x(ip) - x1)**2
  y2 = y2 + w * (sl%y(ip) - y1)**2
enddo

diag%mean_energy = g1 * m_electron
diag%sigma_energy = sqrt(g2/wsum) * m_electron
diag%mean_x = x1
diag%sigma_x = sqrt(x2/wsum)
diag%mean_y = y1
diag%sigma_y = sqrt(y2/wsum)
diag%mean_px = px1/wsum
diag%mean_py = py1/wsum
diag%bunching = sqrt((br/wsum)**2 + (bi/wsum)**2)
diag%bunching_phase = atan2(bi/wsum, br/wsum)
diag%n_eff = wsum*wsum / w2sum
diag%current = c_light * wsum / beam%slice_spacing

end subroutine fel_slice_diag

end module fel_beam_mod
