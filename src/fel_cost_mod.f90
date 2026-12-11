!+
! Module fel_cost_mod
!
! Work count and wall clock estimate of a run, made before it tracks. The rates come
! from one machine (docs/performance.md).
!
! The count is exact. After the setup pass the slices, the macroparticles, the
! integration steps and the grid points are all known. Their product is the work.
! The estimate is not exact, and the line that prints it names the machine it is for.
!
! The model has two terms. The particle push is linear in particle-steps. The field
! solve is a transform that goes as ngrid^2 log2(ngrid) per slice per step, whatever the
! particle count. A deposit linear in particle-steps sits beside it. The 512 and 8192
! particle rows of docs/performance.md separate the two terms: the push moves by a factor
! of 14 between them and the transform by 8 percent.
!
! Under the spectral propagator (fel_spectral_mod) a third term counts what that mode
! adds: the pad's planes in the transverse transform, and the passes along tau, each a
! transform pair over every line of the window and the pad, two a step and the
! interludes' own (fel_cost_passes).
!
! The rates below are per thread. The page's tables were taken at twelve threads. The
! thread scan there gives a serial fraction of 2.1 percent. The parallelism is over
! slices, so the effective thread count is the smaller of the thread and slice counts.
! A window of one slice gets nothing from threads.
!
! tests/scripts/fit_cost_rates.py fits the rates from the logs of the runs the page
! records: sixteen runs, three particle counts and two slice counts at five thread
! counts. The worst residual on the walk is 16.5 percent over that set, on the thread
! sweep's four- and eight-thread rows, where one serial fraction cannot carry a sweep
! whose efficiency is 92 percent at four threads and 94 at twelve. The footer of every
! run prints the walk beside the estimate.
!
! Note: The rates hold for the recording machine and line. Another machine or another
! line can differ.
!-

module fel_cost_mod

use fel_struct
!$ use omp_lib

implicit none

! The recording machine and the day the rates were fitted, printed with the estimate.

character(*), parameter :: fel_cost_machine$ = 'Apple M3 Max, 12 cores, 2026-11-15'

! Fitted from the phase profile and the particles-against-the-grid tables of
! docs/performance.md (production build, gfortran 15.3), divided out to one thread. The
! source filter is on in every run of those tables since it is the default. The filter
! adds a forward transform of the source per field per step, which the measurement of
! 2026-09-07 put at 58 percent of the transform rate, with the push and the deposit
! left alone. The transform's rate is that of the recorded plan on a power-of-two grid
! (run.fft_plan = 'wisdom', wavefront_wisdom_mod). Under the estimated plan, which another
! grid or another FFTW runs, a 256-point transform takes 2.2 times as long on twelve
! threads, and the estimate does not carry that.

real(rp), parameter :: fel_cost_push$ = 1.67e-7_rp     ! s per particle-step.
real(rp), parameter :: fel_cost_deposit$ = 5.15e-9_rp  ! s per particle-step.
real(rp), parameter :: fel_cost_solve$ = 1.82e-9_rp    ! s per grid point per log2(ngrid) per step.

! The spectral propagator's pass along tau (fel_spectral_apply): a gather of every line
! of the window and its pad across the stack's stride, a transform pair of n_t points
! along tau, n_t the field's planes plus the pad, and a scatter. The rate is the seconds
! one pass takes per point of the transforms, per log2(n_t), at one thread. It is
! measured on the SASE tier (docs/spectral-field.md, the cost table): the field phase of
! the spectral run less the slice run's at one thread, less the transverse transform pair
! the pad's planes add at fel_cost_solve$, over the points the two passes a step
! transform. tests/scripts/spectral_field.py's cost subcommand makes that fit from its
! own rows and prints the rate, and fel_cost_passes below counts the passes a run makes.
! The rate was taken on 2026-11-04 from the run the page records, 32 planes and a pad of
! 16 on a 255 by 255 grid over 1068 steps.

real(rp), parameter :: fel_cost_tau$ = 6.72e-10_rp  ! s per point per log2(n_t) per pass.

! The thread scan's serial fraction, and the share of the walk the push and the solve
! own. The share is 73.1, 74.7 and 78.3 percent over a factor of 16 in particles per
! slice at 96 slices and 81.7 percent at 504 slices. The rest holds the drain of the
! escaped-field bank, which was about 2 s on each of those runs whatever its slice
! count when the constants were fit and is about 0.6 s on twelve threads since
! fel_flush_bank takes the moments of the planes on all threads, and the stats, which
! grow with the slices. The fit takes one constant over the set.

real(rp), parameter :: fel_cost_serial$ = 0.0355_rp
real(rp), parameter :: fel_cost_walk_share$ = 0.812_rp

! The device against the CPU, from the device table of docs/performance.md. The largest
! window there is 7.2 times the twelve-thread CPU. The smallest input file gives the host
! dispatch floor: 0.038 s over 89 steps.
! The four device points cannot carry a two-term fit of their own. The two largest share
! a particle count per slice and the smallest is the floor. So the device takes the CPU
! model divided by the ratio, plus the floor.
!
! Note: The ratio runs from 4.7 to 7.2 over the device table. This is the least certain
! term, and the printed estimate names the backend.

real(rp), parameter :: fel_cost_device$ = 7.2_rp
real(rp), parameter :: fel_cost_dispatch$ = 4.3e-4_rp  ! s per step, host side.
integer, parameter :: fel_cost_device_threads$ = 12    ! The CPU thread count that ratio is against.

! The device's own rate for the passes along tau under the spectral propagator, seconds
! of device time per point per log2 of the transform's length per pass, in place of the
! CPU model's fel_cost_tau$ divided by the ratio above, since the pass is a different
! kernel there (tau_pass in lucifer_metal.mm). Fitted on 2026-11-05 from the spectral
! rows of the device table of docs/performance.md: the device busy seconds of the
! 24-slice and the 96-slice SASE windows under the spectral propagator at one plane a
! slice, less the same windows' under the slice propagator, over the count
! fel_cost_estimate takes, 1.9e-11 and 1.2e-11, the constant their mean. The two differ
! by the pad's transverse transforms, 16 planes beside 24 and beside 96, which the
! difference of busy seconds holds with the pass. The fit of 2026-11-04, 6.2e-11 and
! 6.4e-11, was of the pass whose indices were formed at run time. The pulse file's
! writing is outside the estimate on either backend.

real(rp), parameter :: fel_cost_tau_device$ = 1.5e-11_rp

contains

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_cost_count (run, nstep, n_particle, n_pstep, n_gpt, ngrid, nstep_unavg, nrec_unavg)
!
! Routine to count the work of a run from the state the setup pass built.
! The count is exact since every number is known before the first step.
!
! Input:
!   run         -- fel_run_struct: The run, after fel_setup_schedule.
!
! Output:
!   nstep       -- integer: FEL integration steps, summed over the segments the walk
!                    covers. An unaveraged segment counts its substeps, since it
!                    integrates and deposits on each.
!   n_particle  -- integer(8): Macroparticles in the window.
!   n_pstep     -- real(rp): Particle-steps, the product of the two. Real since it
!                    passes 2^31 on an ordinary time-dependent run.
!   n_gpt       -- real(rp): Transverse grid points the field solve touches per step,
!                    over the field's planes of the window and over every member and
!                    polarization of the field set.
!   ngrid       -- integer: Transverse points on a side of one grid.
!   nstep_unavg -- integer: How many of nstep are unaveraged substeps.
!   nrec_unavg  -- integer, optional: The record steps those substeps make up, which is
!                    how often an unaveraged segment runs the spectral propagator's passes.
!-

subroutine fel_cost_count (run, nstep, n_particle, n_pstep, n_gpt, ngrid, nstep_unavg, nrec_unavg)

type (fel_run_struct), target :: run
type (branch_struct), pointer :: branch
type (ele_struct), pointer :: ele
real(rp) n_pstep, n_gpt, lambda_w
integer, optional :: nrec_unavg
integer(8) n_particle
integer nstep, ngrid, nstep_unavg, ie, n_ele, nsub, n_grid(3), npol

!

! Only the elements the walk covers, as bounded by run.track_start and track_end.
! For example, an input file that stops after the second segment counts two segments.

branch => run%lat%branch(0)
nstep = 0;  nstep_unavg = 0
if (present(nrec_unavg)) nrec_unavg = 0
do ie = run%i_start, run%i_end
  if (.not. run%is_fel(ie)) cycle
  ele => branch%ele(ie)
  n_ele = max(1, nint(ele%value(num_steps$)))

  ! An unaveraged segment resolves the quiver. Its integration step is a fraction of a
  ! period, and it pushes and deposits on every substep. fel_unavg_setup builds the same
  ! count from the same two numbers.

  if (run%fel_mode(ie) == unaveraged$) then
    lambda_w = ele%value(l_period$)
    nsub = 1
    if (lambda_w > 0) nsub = max(1, nint((ele%value(l$) / n_ele) * &
                                         run%global%unaveraged_steps_per_period / lambda_w))
    nstep_unavg = nstep_unavg + n_ele * nsub
    nstep = nstep + n_ele * nsub
    if (present(nrec_unavg)) nrec_unavg = nrec_unavg + n_ele
  else
    nstep = nstep + n_ele
  endif
enddo

n_particle = sum(int(run%fbeam%slice%n, 8))
n_pstep = real(n_particle, rp) * nstep

n_grid = wavefront_shape(run%ffield(1)%wf)
ngrid = n_grid(1)
npol = 1
if (run%two_pol) npol = 2
n_gpt = real(run%nfield, rp) * n_grid(1) * n_grid(2) * run%n_harm * npol

end subroutine fel_cost_count

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_cost_passes (run, n_int_kernel, n_int_slip)
!
! Routine to count the passes the spectral propagator makes outside the undulator
! steps, as fel_track_line_mod makes them. An interlude element the walk tracks takes
! one kernel pass a piece (fel_spectral_drift), the pieces fel_interlude_pieces cuts it
! into under the bmad interlude model and one under Genesis's, and its slippage in slip
! passes of at most one plane each (fel_spectral_slip). An undulator's steps take their
! two passes a step, which fel_cost_estimate counts from nstep, and an undulator whose
! last step carries a slippage of its own takes that slippage's passes, counted here.
! An element the walk passes over (fel_element_inert) takes none.
!
! Input:
!   run          -- fel_run_struct: The run, after fel_setup_schedule.
!
! Output:
!   n_int_kernel -- integer: Kernel passes outside the undulator steps.
!   n_int_slip   -- integer: Slip passes outside the undulator steps' own.
!-

subroutine fel_cost_passes (run, n_int_kernel, n_int_slip)

type (fel_run_struct), target :: run
type (branch_struct), pointer :: branch
type (ele_struct), pointer :: ele, wake_src
integer n_int_kernel, n_int_slip, ie, n_piece, sample

!

branch => run%lat%branch(0)
sample = max(1, run%ffield(1)%slip%sample)
n_int_kernel = 0;  n_int_slip = 0

do ie = run%i_start, run%i_end
  ele => branch%ele(ie)
  if (run%is_fel(ie)) then
    n_int_slip = n_int_slip + slip_passes(run%ele_slip(ie))
    cycle
  endif
  wake_src => fel_interlude_wake (ele)
  if (fel_element_inert (ele, wake_src)) cycle
  n_piece = 1
  if (run%global%interlude_model == 'bmad' .and. .not. associated(wake_src)) then
    n_piece = fel_interlude_pieces(run%global%interlude_ds_step, ele%value(l$))
  endif
  n_int_kernel = n_int_kernel + n_piece
  n_int_slip = n_int_slip + n_piece * slip_passes(run%ele_slip(ie) / n_piece)
enddo

!------------------------------
contains

function slip_passes (slippage) result (n)
real(rp) slippage
integer n
n = 0
if (slippage > 0) n = max(1, ceiling(slippage / sample - 1e-9_rp))
end function slip_passes

end subroutine fel_cost_passes

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_cost_estimate (run, secs, backend)
!
! Routine to estimate the wall clock of a run's walk on the recording machine.
!
! The estimate covers the walk, which is the tracking. The parse, the beam and field
! build and the final dumps are outside it. They are 1 percent of the walk on the runs
! of docs/performance.md.
!
! Input:
!   run     -- fel_run_struct: The run, after fel_setup_schedule.
!
! Output:
!   secs    -- real(rp): Estimated walk seconds.
!   backend -- character(*): 'CPU' or the device name, whichever the estimate is for.
!-

subroutine fel_cost_estimate (run, secs, backend)

type (fel_run_struct), target :: run
real(rp) secs, n_pstep, n_gpt, t_one, speedup, pts_plane, n_tau, t_tau
integer(8) n_particle
integer nstep, ngrid, nstep_unavg, nrec_unavg, n_rec, n_omp, n_eff, n_t, n_pad
integer n_int_kernel, n_int_slip
character(*) backend

!

call fel_cost_count (run, nstep, n_particle, n_pstep, n_gpt, ngrid, nstep_unavg, nrec_unavg)

! One thread, the two terms. Every member and plane of the field set is already in n_gpt,
! and each has the same log2(ngrid).

t_one = (fel_cost_push$ + fel_cost_deposit$) * n_pstep
if (ngrid > 1) t_one = t_one + fel_cost_solve$ * n_gpt * log(real(ngrid, rp)) / log(2.0_rp) * nstep

! The spectral propagator, which a window of one slice does not run: the transverse
! transform pair on the pad's planes at every step and on the window and the pad at every
! interlude kernel pass, at the solve's rate, and the passes along tau, two a step and the
! interludes' own, each a transform pair over every line of the window and the pad. An
! unaveraged segment runs its two passes once a record step and not once a substep
! (fel_unavg_step), and its remainder pass transforms the window and the pad transversely
! as an interlude's kernel pass does.

n_tau = 0
t_tau = 0
if (run%spectral%on .and. run%nfield > 1) then
  call fel_cost_passes (run, n_int_kernel, n_int_slip)
  n_pad = run%spectral%n_pad
  n_t = run%nfield + n_pad
  n_rec = nstep - nstep_unavg + nrec_unavg
  pts_plane = n_gpt / run%nfield
  t_one = t_one + fel_cost_solve$ * pts_plane * log(real(ngrid, rp)) / log(2.0_rp) * &
                  (real(n_pad, rp) * (nstep - nstep_unavg) + real(n_t, rp) * (n_int_kernel + nrec_unavg))
  n_tau = pts_plane * n_t * log(real(n_t, rp)) / log(2.0_rp) * (2.0_rp * n_rec + n_int_kernel + n_int_slip)
  t_tau = fel_cost_tau$ * n_tau
  t_one = t_one + t_tau
endif

n_omp = 1
!$ n_omp = omp_get_max_threads()
n_eff = max(1, min(n_omp, run%nslice))
speedup = 1 / (fel_cost_serial$ + (1 - fel_cost_serial$) / n_eff)

! The device: the CPU model over the ratio, with the passes along tau at the device's
! own rate in place of the CPU's, plus the dispatch floor.

if (run%dev%on) then
  backend = trim(run%global%device)
  speedup = 1 / (fel_cost_serial$ + (1 - fel_cost_serial$) / fel_cost_device_threads$)
  secs = ((t_one - t_tau) / speedup / fel_cost_device$ + fel_cost_tau_device$ * n_tau) / fel_cost_walk_share$ + &
         fel_cost_dispatch$ * nstep
else
  backend = 'CPU'
  secs = t_one / speedup / fel_cost_walk_share$
endif

end subroutine fel_cost_estimate

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_cost_secs_str (secs) result (str)
!
! Routine to write a number of seconds for a human.
! fel_si_str is not used. Its bare-unit row leaves two spaces before the unit. And its
! prefixes would put a short run in milliseconds beside a line in seconds.
!
! Input:
!   secs -- real(rp): Seconds.
!
! Output:
!   str  -- character(16): The number and its unit, left justified.
!-

function fel_cost_secs_str (secs) result (str)

real(rp) secs
character(16) str

!

if (secs >= 1) then
  write (str, '(f0.1, a)') secs, ' s'
else
  write (str, '(f6.3, a)') secs, ' s'    ! f0.3 drops the leading zero.
  str = adjustl(str)
endif

end function fel_cost_secs_str

end module fel_cost_mod
