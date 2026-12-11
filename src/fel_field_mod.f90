!+
! Module fel_field_mod
!
! Types for the field set. Each field of the set carries its own slippage state and
! escape bank, and the reductions of its planes that are kept for the stats record.
!
! The types have a module of their own so fel_track_mod and fel_device_mod can both take
! the set as an array of fel_field_struct. Passing a component section instead, such as
! ffield(:)%wf, makes the compiler pack a temporary of allocatable arrays and deep-free
! it on return. fel_track_mod re-exports these types.
!-

module fel_field_mod

use wavefront_mod

implicit none

!+
! Struct fel_loop_choice_struct
!
! The threads at work in one loop over the slices that passes over the planes of the
! field record, and the state of the trial that chooses their number from the times of
! the first steps of the loop (fel_loop_choice_set, fel_loop_trial).
!
! The states of the trial follow one another. In fel_trial_idle$ the loop has not run. In
! fel_trial_warm$ the first steps pass with every thread at work. In fel_trial_ref$ the
! steps with every thread at work are timed. In fel_trial_settle$ one step passes on a
! smaller number of threads, and in fel_trial_try$ the steps on that number are timed. In
! fel_trial_again$ the larger number is timed once more, before the smaller is kept.
! fel_trial_done$ holds the number chosen. fel_trial_off$ is a loop without a trial,
! whose number of threads something else set.
!-

integer, parameter :: fel_trial_off$ = 0, fel_trial_idle$ = 1, fel_trial_warm$ = 2, fel_trial_ref$ = 3
integer, parameter :: fel_trial_settle$ = 4, fel_trial_try$ = 5, fel_trial_done$ = 6, fel_trial_again$ = 7

! What set the threads at work: nothing yet, the key of [run], the environment variable
! LUCIFER_PLANE_THREADS, the trial, a schedule under which every thread stays at work, or
! a run of one thread or of fewer slices than threads.

integer, parameter :: fel_loop_from_none$ = 0, fel_loop_from_input$ = 1, fel_loop_from_env$ = 2
integer, parameter :: fel_loop_from_trial$ = 3, fel_loop_from_schedule$ = 4, fel_loop_from_slices$ = 5
character(12), parameter :: fel_loop_from_name(0:5) = [character(12) :: 'none', 'input', 'environment', &
                                                       'trial', 'schedule', 'slices']

integer, parameter :: fel_trial_n_max$ = 16     ! Numbers of threads that a trial can time.

type fel_loop_choice_struct
  integer :: n_work = 0         ! Threads at work in the next step. 0: every thread of the run.
  integer :: from = fel_loop_from_none$    ! What set n_work.
  integer :: state = fel_trial_off$        ! State of the trial.
  integer :: n_step = 0         ! Steps of the loop counted in this state.
  integer :: n_best = 0         ! Threads of the shortest step so far.
  real(rp) :: t_best = 0        ! That step [s].
  real(rp) :: t_try = 0         ! Shortest step on the number of threads on trial [s].
  real(rp) :: t_settle = 0      ! The untimed step that followed the change to that number [s].
  logical :: more = .false.     ! Has the number on trial been given its further steps?
  integer :: n_try = 0          ! The number on trial, while the larger number is timed again.
  real(rp) :: t_again = 0       ! Shortest step on the larger number, timed again [s].
  integer :: n_tried = 0        ! Numbers of threads timed so far.
  integer :: threads(fel_trial_n_max$) = 0     ! Those numbers, in the order of the trial.
  real(rp) :: seconds(fel_trial_n_max$) = 0    ! The shortest step of each [s].
end type

!+
! Struct fel_slip_struct
!
! Slippage state of one field record: Genesis's Field::first and Field::accuslip, and
! the two run facts they need. One per wavefront.
!
! The default is steady state. With timerun false, fel_apply_slippage does nothing, as
! in Genesis, and with first = 0, fel_field_index is the identity.
!-

type fel_slip_struct
  logical :: timerun = .false.  ! Time-dependent run? False: slippage is a no-op.
  integer :: first = 0          ! Rotation offset of the field record, 0-based (Field::first).
  real(rp) :: accuslip = 0      ! Accumulated slippage [radiation wavelengths] (Field::accuslip).
  real(rp) :: ramp_slip = 0     ! Under the spectral propagator, the slippage applied since
                                !   the last whole slice crossed [radiation wavelengths], the
                                !   ramp's own count (fel_spectral_apply). The field is never
                                !   behind the beam, so accuslip stays 0 there.
  integer :: sample = 1         ! Wavelengths per slice (Control::sample), the beam's
                                !   n_wavelength. An integer by construction.
  real(rp) :: u_escaped = 0     ! Energy [J] slippage carried out of the window, summed
                                !   over every zero-filled slice. The ledger's escape
                                !   column: E_beam + U_window + U_escaped closes without
                                !   wakes.
  logical :: by_plane = .false. ! Do the loops over slices take the slices in the order of
                                !   their planes of this record (fel_loop_slice)? Set by
                                !   fel_track_und_step. It changes no result.
  type (fel_loop_choice_struct) :: solve_loop   ! Threads at work in the loops of the field
                                !   solve over the slices (fel_loop_plan), and the trial
                                !   that chooses them. Read from the record of the
                                !   fundamental. It changes no result.
  type (fel_loop_choice_struct) :: stats_loop   ! The same for the loop of the stats record.
end type

!+
! Struct fel_loop_struct
!
! A loop over the slices in which fewer threads are at work than the run has
! (fel_loop_plan, fel_loop_unit). The loop of OpenMP runs over units. A unit is one slice
! where every thread is at work. Otherwise it is one thread of the run, and it holds the
! slices that this thread takes or none.
!-

type fel_loop_struct
  integer :: n_slice = 0        ! Slices that the loop takes.
  integer :: n_thread = 1       ! Threads of the run.
  integer :: n_work = 1         ! Threads at work in the loop.
  integer :: n_unit = 0         ! Units, the trip count of the loop of OpenMP.
end type

!+
! Struct fel_bank_struct
!
! Scratch carrier for the slices one fel_apply_slippage call carries out of the window.
! The caller passes it for the light itself (keep_escaped_field), and not only its
! energy. It is reset and refilled each call.
!
! The caller drains it at once (fel_drain_bank), so plane holds one grid plane per
! rotation of the call: about 1 inside an undulator and about 10 over an interlude.
! The drain copies the planes into held, a block of as many planes as the run has
! threads, and the block goes to file when it is full (fel_flush_bank). So the bank
! holds a plane a thread whatever the length of the pulse.
!-

type fel_bank_struct
  complex(wf_rp), allocatable :: plane(:,:,:)    ! Transmitted planes, in transmission order.
  complex(wf_rp), allocatable :: plane_y(:,:,:)  ! Ey planes, allocated when Ey is live.
  integer :: n = 0                               ! How many this call transmitted.
  complex(wf_rp), allocatable :: held(:,:,:)     ! The block of drained planes not yet in the file.
  complex(wf_rp), allocatable :: held_y(:,:,:)   ! Its Ey planes, allocated when Ey is live.
  integer :: n_held = 0                          ! How many the block holds.
  logical :: lit = .false.                       ! A plane with light has left the window.
end type

! The largest plane of a field record whose reductions for the stats record are taken by
! the thread that solves the plane (fel_field_stat_arm) [bytes]. It is 2 MB, the plane of
! a grid of 362 points. With the reductions taken there, the thread time of the field
! solve and of the stats record together was measured 2 to 12 percent shorter for a plane
! of 1.05 MB, 256 points, at every number of threads. For a plane of 2.36 MB, 384 points,
! it was within 2 percent of the other order, shorter or longer by the number of threads.
! For a plane of 4.19 MB, 512 points, it was 5 percent longer at 32 threads of a computer
! of 128 cores, where the field solve lost more than the record gained, and 2 percent
! shorter at 128 threads (docs/performance.md).

integer(8), parameter :: fel_stat_plane_bytes$ = 2097152_8

!+
! Struct fel_plane_stat_struct
!
! The reductions that the stats record takes of one plane of a field record, kept from
! the solve of the plane to the record of the same step.
!
! The thread that solved the plane takes them while the plane is in its cache
! (fel_field_stat_take), and fel_stats_record reads them where nothing has written the
! plane since (fel_field_stat_kept). They are the numbers that fel_stats_record computes
! from the plane, since both call fel_field_diag and wavefront_params_of_plane on the
! same plane with the same arguments.
!-

type fel_plane_stat_struct
  integer(8) :: token = 0                  ! stat_token of the field when they were taken. 0: none kept.
  real(rp) :: power = 0                    ! fel_field_diag's power [W].
  real(rp) :: on_axis = 0                  ! fel_field_diag's on-axis intensity [W/m^2].
  type (wavefront_params_struct) :: pms    ! wavefront_params_of_plane of the plane of Ex.
  type (wavefront_params_struct) :: pms_y  ! The same of the plane of Ey, where Ey is live.
  real(rp) :: p_in = 0                     ! power_inside of the plane of Ex [W].
  real(rp) :: p_in_y = 0                   ! power_inside of the plane of Ey [W].
  logical :: err = .false.                 ! err_flag of the call for Ex.
  logical :: err_y = .false.               ! err_flag of the call for Ey.
end type

!+
! Struct fel_field_struct
!
! One radiation field of the walk's field set: its harmonic number, its wavefront and
! its own slippage state and escape bank. The walk carries an ordered set of these, as
! Genesis carries vector<Field*>, and the fundamental is always entry 1.
!
! The ponderomotive phase, the phi0 advance and the slippage schedule are all defined
! against the fundamental. A harmonic field couples through fc(h) and the phase
! h*theta, and diffracts at its own wavelength: wf%wavelength = fundamental / harm.
! Every field shares the time window. So the slippage state of every field advances in
! fundamental wavelengths, Genesis's one Control::sample, and the records rotate in
! lockstep.
!-

type fel_field_struct
  integer :: harm = 1               ! Harmonic number h (Field::harm).
  integer :: n_wavelength = 1       ! Wavelengths per plane of the record: the window's slice under
                                    !   the slice propagator, a whole multiple of it under the
                                    !   spectral one (fel_field_sample, field.n_wavelength).
  integer :: n_per = 1              ! Beam slices per plane, n_wavelength over the beam's.
  type (wavefront_struct) :: wf
  type (fel_slip_struct) :: slip
  type (fel_bank_struct) :: bank
  complex(wf_rp), allocatable :: pad(:,:,:)    ! The spectral propagator's pad beyond the
  complex(wf_rp), allocatable :: pad_y(:,:,:)  !   head, one plane a slot (fel_spectral_mod).
  type (fel_plane_stat_struct), allocatable :: stat(:)  ! The reductions kept of each plane of
                                    !   the record, by its index there (fel_field_stat_arm).
  integer(8) :: stat_token = 0      ! Count of the steps for which they were asked. It marks the
                                    !   reductions of one step.
  logical :: stat_on = .false.      ! Does the stats record follow this step, so that the thread
                                    !   that solves a plane takes its reductions?
  logical :: stat_angles = .false.  ! with_angles of that record.
  real(rp) :: stat_theta_cut = 0    ! theta_cut of that record [rad].
end type

end module fel_field_mod
