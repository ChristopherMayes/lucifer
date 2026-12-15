!+
! Module fel_fp32_mod
!
! The single-precision particle path, and the lockstep instrument that compares it with
! the FP64 path (docs/performance.md, docs/validation.md). Apple GPUs have no FP64. So a
! single-precision form of the averaged FEL advance exists, with its divergence from the
! FP64 path recorded, before any kernel is written. Nothing outside the instrument reads
! the FP32 state, and the FP64 path is untouched. This module is an instrument and not a
! production mode.
!
! The FP32 state is the packed six-vector (x, px, y, py, dzr, pz), 24 bytes per particle.
! dzr is the longitudinal residual of the split z = z_ref + dzr, with z_ref one FP64
! number per slice. Storing Bmad's z absolutely in FP32 fails silently: the per-step
! increment rounds to zero and bunching never forms. So the residual form is required,
! and the runtime guard below watches it.
!
! The reference must also move. The beam's common z drift is secular, and with a static
! reference the residual grows until its ulp swallows the physics. With a static
! reference the guard refuses the steady-state example (docs/validation.md,
! val-fp32-lockstep). So z_ref refreshes to the slice's FP64 mean each step, one host
! number per slice. In freerun mode fel_fp32_renorm rebases the persistent residuals
! across the reference move, the same operation slice migration uses.
!
! Reformulations, each forced by an FP32 quantum and each below FP64 notice:
!
!   energy   The working variable is goff = gamma - gamma0. The conversion is
!            goff = pz * p0_mc^2/gamma0, exact to O(1/gamma^2) ~ 4e-9, below FP32
!            resolution. Absolute FP32 gamma has a quantum of 1.35e-3 at these
!            energies against a per-step change of 3.0e-4, and sqrt(gamma^2 - 1)
!            loses the 1 entirely (the quantum of gamma^2 is about 15).
!   phase    The working variable is delta = theta - phi0, formed as ks * dzr
!            (the 1/beta corrections are ~4e-9 of theta, below FP32 resolution and
!            part of what the instrument's rows include). The phase factor is
!            e^{-i theta} = e^{-i phi0} * e^{-i delta}: the base rotator is one FP64
!            evaluation per slice, the per-particle sincos is FP32 on the small
!            angle. This is the angle-addition form a device kernel would use.
!   detuning The FP64 ODE forms sqrt(1 - btper0/gamma^2), which is 1 minus ~1.3e-8:
!            in FP32 that is exactly 1 and the phase equation loses the energy
!            dependence completely. The FP32 ODE forms the detuning as the
!            difference 0.5*ks*(qres - q) with q = btper0/gamma^2 and
!            qres = 2*ku/ks, so the resonant cancellation happens between two
!            small like quantities. The remaining floor is btper0's own FP32
!            representation, and the recorded levels carry it.
!
! The instrument runs both precisions from a shared state at fel_advance's own sequence
! point. The FP64 slice is copied before its advance, the twin advances the FP32 image of
! that copy, and the comparison reads both results before anything else touches the
! slice. In lockstep mode the FP32 state is rebuilt from FP64 every step, so a wrong
! formula shows as a jump and not as growth. In freerun mode dzr, pz and the FP32 field
! record persist across steps. The deposit feeds the twin's own field and the gather
! reads it, so the twin is a complete single-precision run beside the FP64 one. The
! transverse coordinates are refreshed from FP64 in both modes, since the transverse maps
! stay FP64 and enter rounded.
!
! Note: A freerun window is one slice, and more are refused. The twin keeps no slippage
! rotation of its own, and slippage moves light between slices.
!
! The source phasor sum(w * awloc * e^{-i theta}) is compared at the same point. The
! production deposit runs one FP64 transverse half-step later, which is precision-neutral
! between the two sides.
!
! Everything here is safe inside the caller's parallel slice loop. The twin touches only
! its slice's state and its slice's row of the divergence arrays, so the instrument's own
! output is identical at any thread count.
!-

module fel_fp32_mod

use fel_beam_mod
use wavefront_mod
use, intrinsic :: iso_c_binding

implicit none

integer, parameter :: fel_fp32_nq$ = 9   ! x, px, y, py, pz, theta, phasor, source, field.

! The fewest particles a slice holds for its median to enter the residual guard
! (fel_fp32_step_close): 32 beamlets of the default size. A median of 32 samples falls
! under the floor by chance less than once in 1e7 slice-steps while a tenth of the samples
! do, and a median of 16 six times in 1e5 (docs/performance.md).
integer, parameter :: fel_fp32_guard_n$ = 256

#ifdef LUCIFER_HAVE_FFTW3F

! The single-precision transform's plan cache, threadprivate for the reason
! wavefront_mod's is. The axis of parallelism is the slice and not the transform, so
! every thread needs its own plans and its own aligned buffer. FFTW's new-array execute
! rule makes running a plan on a differently aligned array undefined. So the buffer is
! FFTW's own allocation, and the transform runs on it and not on the caller's array.
!
! The planner is not thread safe where the executor is. So the build of a thread's cache
! holds a named lock, and fel_fp32_fft_plan_threads fills every thread's cache before the
! slice loops start. Four threads planning at once segfault inside the library. This is
! the arrangement of wavefront_fft2_plan_threads, for the same reason.
!
! The plans are FFTW_ESTIMATE, so which thread's plan runs cannot move a digit.
! FFTW_MEASURE chooses by timing and is nondeterministic at the ulp level, as
! wavefront_mod also records.

type (c_ptr), private, save :: f32_plan_f = c_null_ptr
type (c_ptr), private, save :: f32_plan_b = c_null_ptr
type (c_ptr), private, save :: f32_buf_p = c_null_ptr
complex(c_float_complex), private, pointer, save :: f32_buf(:,:) => null()
integer, private, save :: f32_ng = 0
!$OMP threadprivate(f32_plan_f, f32_plan_b, f32_buf_p, f32_buf, f32_ng)

! The twin's transform along tau under the spectral propagator (fel_fp32_spectral_pass),
! one line of the window and its pad at a time, cached as the plane's transform is.

type (c_ptr), private, save :: f32_plan1_f = c_null_ptr
type (c_ptr), private, save :: f32_plan1_b = c_null_ptr
type (c_ptr), private, save :: f32_buf1_p = c_null_ptr
complex(c_float_complex), private, pointer, save :: f32_buf1(:) => null()
integer, private, save :: f32_n1 = 0
!$OMP threadprivate(f32_plan1_f, f32_plan1_b, f32_buf1_p, f32_buf1, f32_n1)

#endif

! The field twin transforms with FFTW's single-precision interface, and not every
! toolchain carries it. The conda environment does. The off-site distribution builds FFTW
! from source in double precision only. The build detects the library and defines
! LUCIFER_HAVE_FFTW3F when it is there (lucifer/CMakeLists.txt). Without it the
! instrument refuses at setup. Transforming in another precision would report a
! precision the run did not use.

#ifdef LUCIFER_HAVE_FFTW3F
logical, parameter :: fel_fp32_have_fftw3f$ = .true.
#else
logical, parameter :: fel_fp32_have_fftw3f$ = .false.
#endif

character(8), parameter :: fel_fp32_qname(fel_fp32_nq$) = &
      [character(8) :: 'x', 'px', 'y', 'py', 'pz', 'theta', 'phasor', 'source', 'field']

!+
! Struct fel_fp32_slice_struct
!
! One slice's packed FP32 particle set: the six-vector plus the working longitudinal
! chart the twin evolves. Allocated to the slice's fill count at first use.
!-

type fel_fp32_slice_struct
  real(sp), allocatable :: x(:), px(:), y(:), py(:)   ! Transverse, Bmad conventions.
  real(sp), allocatable :: dzr(:)                     ! z residual off z_ref [m].
  real(sp), allocatable :: pz(:)                      ! (p - p0)/p0, already an offset.
  real(rp) :: z_ref = 0                               ! The slice's FP64 z reference [m].
end type

!+
! Struct fel_fp32_unavg_slice_struct
!
! One slice's packed single-precision state for the unaveraged twin. The chart is the
! mode's own: ux and uy are the kinetic transverse momenta with the undulator quiver in
! them, so they carry a common offset of order aw and not a spread. dtaur is the lag's
! residual off tau_ref, and goff is gamma - gamma0. Both offsets are forced, and the
! quanta that force them are in fel_fp32_unavg_slice's header.
!-

type fel_fp32_unavg_slice_struct
  real(sp), allocatable :: xx(:), yy(:)      ! Transverse position [m].
  real(sp), allocatable :: ux(:), uy(:)      ! Kinetic transverse momenta, quiver included.
  real(sp), allocatable :: dtaur(:)          ! Lag residual off tau_ref [m].
  real(sp), allocatable :: goff(:)           ! gamma - gamma0.
  real(rp) :: tau_ref = 0                    ! The slice's FP64 lag reference [m].
end type

!+
! Struct fel_fp32_unavg_struct
!
! What the unaveraged twin's arithmetic needs that does not change inside a step: the
! undulator, the references the two offset charts hang off, and the constants of the
! slippage identity. Single precision throughout, since a device kernel would upload
! these once and read them the same way.
!-

type fel_fp32_unavg_struct
  real(sp) :: aw = 0, ku = 0, cos_t = 1, sin_t = 0
  real(sp) :: ax = 0, ay = 0                 ! The element's offset [m].
  real(sp) :: kxb = 0, kyb = 0               ! Bmad's kx and the field's ky [1/m].
  real(sp) :: kick_bx = 0, kick_by = 0       ! The kicks as a uniform field [1/m].
  logical :: field_general = .false.         ! Any of the three: the general field.
  real(sp) :: gam0 = 0                       ! The reference goff hangs off.
  real(sp) :: beta0 = 0                      ! p0_mc / gamma0, the slippage identity's rb.
  real(sp) :: g0inv2 = 0                     ! 1 / gamma0^2, its b.
  logical :: helical = .false.
end type

!+
! Struct fel_fp32_struct
!
! The instrument's run state: mode, the per-slice FP32 sets, the per-step divergence
! table the parallel loop fills and the serial epilogue reduces, and the guard and
! worst-case accumulators the footer and the check read.
!-

type fel_fp32_struct
  logical :: on = .false.
  logical :: freerun = .false.       ! dzr, pz and the field persist across steps.
  logical :: mutate = .false.        ! Check hook: truncate dzr harder so the check can fail.
  integer :: iu = 0                  ! The .fp32.txt stream.
  integer :: istep = 0               ! Steps instrumented.
  type (fel_fp32_slice_struct), allocatable :: sl32(:)
  real(rp), allocatable :: div_slice(:,:)    ! (nq, nslice): this step, filled in parallel.
  real(rp), allocatable :: ulp_slice(:)      ! (nslice): median per-step |d delta| in ulps.
  integer, allocatable :: n_guard(:)         ! (nslice): particles that median was taken over.
  real(rp) :: worst(fel_fp32_nq$) = 0        ! Run-level worst per quantity.
  real(rp) :: ulp_min = huge(1.0_rp)         ! Run-level worst (smallest) guard statistic.
  logical :: checked = .false.               ! A configuration check ran (first step).
  ! The field twin: one FP32 field record per beam slice. In lockstep it is the FP64
  ! record rounded each step before the solve. In freerun it carries, fed by its own
  ! deposit, and the particle twin gathers from it.
  complex(sp), allocatable :: e32(:,:,:)     ! (ngrid, ngrid, nslice).
  complex(sp), allocatable :: k32(:,:)       ! The propagator, rounded from the FP64 kernel.
  real(rp) :: k32_key(4) = -1                ! (ngrid, dgrid, ks, dz) the rounding matches.
  ! Under the spectral propagator the twin's record carries the pad too, rounded as e32
  ! is, and the step's constants wait for a close after the walk's own kernel pass
  ! (fel_spectral_twin_close).
  complex(sp), allocatable :: pad32(:,:,:)   ! (ngrid, ngrid, n_pad).
  real(rp) :: scl_w = 0                      ! The step's deposit scale.
  real(rp) :: gridmax = 0                    ! The grid's half extent [m].
  real(rp), allocatable :: pow32(:), pow64(:)   ! Post-solve field power sums, this step.
  ! The unaveraged twin's per-slice sets, allocated only where that mode runs.
  type (fel_fp32_unavg_slice_struct), allocatable :: un32(:)
  real(rp), allocatable :: bmag32(:), bmag64(:) ! |phasor|/charge, this step (bunching).
end type

contains

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_setup (fp32, mode, mutate, nslice, bucket_shift, out_root, err_flag)
!
! Routine to arm the instrument from the input knob and open the .fp32.txt stream. '' or
! 'off' leaves it dark. 'lockstep' rebuilds the FP32 state from FP64 every step.
! 'freerun' lets the longitudinal state carry across steps. The key table refuses any
! other mode as the input file is read.
!
! Input:
!   mode         -- character(*): run.fp32_check.
!   mutate       -- logical: run.fp32_mutate. Coarsen the twin's state so the check
!                     can fail?
!   nslice       -- integer: Slice count.
!   bucket_shift -- real(rp): The slice bucket [m], for the renormalization round trip.
!   out_root     -- character(*): Output root for the stream file.
!
! Output:
!   fp32         -- fel_fp32_struct: Armed (or left dark).
!   err_flag     -- logical: Set True on a refusal. False otherwise.
!-

subroutine fel_fp32_setup (fp32, mode, mutate, nslice, bucket_shift, out_root, err_flag)

type (fel_fp32_struct) fp32
character(*) mode, out_root
logical mutate, err_flag
integer nslice
real(rp) bucket_shift
real(sp), allocatable :: rres(:), rorig(:)
real(rp) renorm_worst
integer i, nprobe
character(*), parameter :: r_name = 'fel_fp32_setup'

!

err_flag = .false.

select case (mode)
case ('', 'off')
  return
case ('lockstep')
  fp32%freerun = .false.
case ('freerun')
  fp32%freerun = .true.
end select

! The field twin's transform is FFTW's own single-precision interface, so a build
! without that library cannot run the instrument in either role and says so here.

if (.not. fel_fp32_have_fftw3f$) then
  call out_io (s_error$, r_name, 'FP32_CHECK NEEDS THE SINGLE-PRECISION FFTW (libfftw3f), AND THIS BUILD', &
        'DOES NOT CARRY IT. THE FIELD TWIN TRANSFORMS WITH FFTW''S OWN fftwf INTERFACE,', &
        'AND ANOTHER PRECISION WOULD MEASURE SOMETHING OTHER THAN WHAT IT REPORTS.')
  err_flag = .true.
  return
endif

! Freerun carries the FP32 field, and the field twin keeps one record per beam slice with
! no slippage bookkeeping of its own. A multi-slice freerun would hold each slice's light
! fixed where the real dynamics rotate it across slices.

if (fp32%freerun .and. nslice > 1) then
  call out_io (s_error$, r_name, 'FP32_CHECK = "freerun" CARRIES THE FP32 FIELD AND COVERS A', &
        'SINGLE-SLICE WINDOW ONLY: SLIPPAGE MOVES LIGHT BETWEEN SLICES AND THE TWIN', &
        'KEEPS NO ROTATION OF ITS OWN. USE "lockstep" FOR A TIME-DEPENDENT WINDOW.')
  err_flag = .true.
  return
endif

fp32%on = .true.
fp32%mutate = mutate
allocate (fp32%sl32(nslice))
allocate (fp32%div_slice(fel_fp32_nq$, nslice))
allocate (fp32%un32(nslice))     ! The unaveraged twin fills its own sets at first use.
allocate (fp32%ulp_slice(nslice), fp32%n_guard(nslice))
fp32%n_guard = 0
allocate (fp32%pow32(nslice), fp32%pow64(nslice), fp32%bmag32(nslice), fp32%bmag64(nslice))
fp32%pow32 = 0;  fp32%pow64 = 0;  fp32%bmag32 = 0;  fp32%bmag64 = 0

open (newunit = fp32%iu, file = trim(out_root) // '.fp32.txt', action = 'write')
write (fp32%iu, '(a)') '# FP32 lockstep instrument: per-step worst relative divergence per quantity,'
write (fp32%iu, '(a)') '# FP32 twin against the FP64 path from a shared state at fel_advance. theta is'
write (fp32%iu, '(a)') '# absolute [rad], guard_ulp is the median per-step residual phase increment in'
write (fp32%iu, '(a)') '# ulps of the residual (the silent-z guard: small means FP32 cannot resolve the'
write (fp32%iu, '(a)') '# step and the run refuses).'
write (fp32%iu, '(a)') '# An unaveraged segment writes one row a record step, its twin having advanced'
write (fp32%iu, '(a)') '# every substep of that step, and px and py are its own chart, the undulator'
write (fp32%iu, '(a)') '# quiver included: those rows are a worst per-particle difference, which sees a'
write (fp32%iu, '(a)') '# common offset. Two columns carry that mode''s own quantities: source holds'
write (fp32%iu, '(a)') '# the energy its kicks moved against the FP64 step''s, scaled by the turnover'
write (fp32%iu, '(a)') '# rather than by the near-cancelling net, and field holds the twin''s record'
write (fp32%iu, '(a)') '# after every substep''s transform pair, propagator and source add, relative to'
write (fp32%iu, '(a)') '# the FP64 field''s norm. Its guard watches the lag residual, whose margin is'
write (fp32%iu, '(a)') '# the one that moves with the window.'
write (fp32%iu, '(a, l1)') '# freerun = ', fp32%freerun

! Migration in the residual representation is a bucket renormalization: a mover's
! residual re-references to the new slice origin by the FP64 bucket shift. The round
! trip (shift out and back) is taken here on residuals spanning the slice, in ulps of the
! residual, and written beside the run's own levels.

nprobe = 4097
allocate (rres(nprobe), rorig(nprobe))
do i = 1, nprobe
  rres(i) = real((real(i-1, rp) / (nprobe-1) - 0.5_rp) * bucket_shift, sp)
enddo
rorig = rres
call fel_fp32_renorm (rres, bucket_shift)
call fel_fp32_renorm (rres, -bucket_shift)
renorm_worst = 0
do i = 1, nprobe
  renorm_worst = max(renorm_worst, real(abs(rres(i) - rorig(i)), rp) / &
                     max(real(spacing(max(abs(rorig(i)), real(bucket_shift, sp))), rp), tiny(1.0_rp)))
enddo
write (fp32%iu, '(a, es13.4, a, es13.4, a)') '# renorm_roundtrip_ulp ', renorm_worst, &
      '   (bucket shift ', bucket_shift, ' m)'
write (fp32%iu, '(a)') '#   step          x            px           y            py           pz         theta        phasor       source        field      guard_ulp'

end subroutine fel_fp32_setup

!--------------------------------------------------------------------------------
!--------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_field_prep (fp32, nx, ny)
!
! Routine to allocate the twin's field record before a slice loop reaches it.
!
! The record is one array for the whole window, and fel_fp32_twin_slice runs under the
! slice loop's OMP parallel do. So the loop cannot be what first touches it. Allocated
! there on first use, two threads can find it unallocated at once and both allocate it.
! A bounds-checked build then stops with no message on stdout (docs/changelog.md). The grid
! is not known at fel_fp32_setup, which is why this routine is separate.
!
! Input:
!   fp32 -- fel_fp32_struct: The instrument, after fel_fp32_setup.
!   nx   -- integer: Transverse grid points in x.
!   ny   -- integer: Transverse grid points in y.
!
! Output:
!   fp32 -- fel_fp32_struct: With e32 allocated and zeroed.
!-

subroutine fel_fp32_field_prep (fp32, nx, ny)

type (fel_fp32_struct) fp32
integer nx, ny

!

if (allocated(fp32%e32)) return
allocate (fp32%e32(nx, ny, size(fp32%sl32)))
fp32%e32 = 0

end subroutine fel_fp32_field_prep

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_pad_round (fp32, pad)
!
! Routine to round the spectral propagator's pad into the twin's record, as lockstep
! rounds the window's planes before the step. A window of one slice has no pad, and the
! twin then carries none.
!
! Input:
!   pad(:,:,:) -- complex(wf_rp), allocatable: The FP64 pad, unallocated where the
!                   window has none (fel_field_struct).
!
! Output:
!   fp32 -- fel_fp32_struct: %pad32 the pad rounded, or deallocated.
!-

subroutine fel_fp32_pad_round (fp32, pad)

type (fel_fp32_struct) fp32
complex(wf_rp), allocatable :: pad(:,:,:)

!

if (.not. allocated(pad)) then
  if (allocated(fp32%pad32)) deallocate (fp32%pad32)
  return
endif

if (allocated(fp32%pad32)) then
  if (any(shape(fp32%pad32) /= shape(pad))) deallocate (fp32%pad32)
endif
if (.not. allocated(fp32%pad32)) allocate (fp32%pad32(size(pad, 1), size(pad, 2), size(pad, 3)))
fp32%pad32 = cmplx(pad, kind = sp)

end subroutine fel_fp32_pad_round

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_renorm (dzr, shift)
!
! Routine to re-reference FP32 residuals across a bucket boundary: the migration
! operation in the split representation. The shift is FP64 (it is the slice bucket,
! exactly beta * slice_spacing) and rounds once into the residual's own precision.
!
! Input:
!   dzr(:) -- real(sp): Residuals off the old reference.
!   shift  -- real(rp): The bucket shift [m], signed.
!
! Output:
!   dzr(:) -- real(sp): Residuals off the new reference.
!-

subroutine fel_fp32_renorm (dzr, shift)

real(sp) dzr(:)
real(rp) shift

dzr = dzr - real(shift, sp)

end subroutine fel_fp32_renorm

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_fp32_faw (x, y, kx, ky, ax, ay, cos_t, sin_t) result (value)
!
! Routine to evaluate the FP64 comparison side's transverse roll-off. This is faw of
! fel_track_mod on loose scalars instead of on an fel_und_struct, which the instrument
! and the device seam do not carry. The CPU twin and the device twin both compare
! against it, so the expression is transcribed once.
!
! Input:
!   x, y            -- real(rp): Transverse position [m].
!   kx, ky          -- real(rp): Natural-focusing roll-off [1/m^2].
!   ax, ay          -- real(rp): Undulator field offset [m].
!   cos_t, sin_t    -- real(rp): Wiggle-plane tilt.
!
! Output:
!   value           -- real(rp): aw(x,y)/aw, the rolled-off factor.
!-

function fel_fp32_faw (x, y, kx, ky, ax, ay, cos_t, sin_t) result (value)

real(rp) x, y, kx, ky, ax, ay, cos_t, sin_t
real(rp) value, ddx, ddy, ddt

!

ddx = x - ax
ddy = y - ay
if (sin_t /= 0) then
  ddt = cos_t * ddx + sin_t * ddy
  ddy = -sin_t * ddx + cos_t * ddy
  ddx = ddt
endif
value = 1 + 0.5_rp * (kx * ddx*ddx + ky * ddy*ddy)

end function fel_fp32_faw

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_deposit64 (src, x, y, theta, wgt, scl_w, gridmax, dgrid, &
!                                   kx2, ky2, ax, ay, cos_t, sin_t)
!
! Routine to add one particle's FP64 source deposit, with fel_field_step's own
! expressions: part = sqrt(faw2) * scl_w * wgt with faw2 = 1 + kx*dx^2 + ky*dy^2 (no
! half, which is Genesis's own roll-off transcribed), cpart = (sin theta + i cos theta)
! * part, and a bilinear scatter onto the lower-left cell and its three neighbours.
!
! The FP32 source row is compared against this deposit, in both of the instrument's
! roles: the CPU field twin and the device twin. It transcribes a convention, so it lives
! here once. A second copy would have to be found and changed whenever fel_field_step's
! deposit changes.
!
! Input:
!   src(:,:)        -- complex(rp): The accumulating source grid.
!   x, y            -- real(rp): Transverse position [m].
!   theta           -- real(rp): Ponderomotive phase [rad].
!   wgt             -- real(rp): Charge weight over gamma [C].
!   scl_w           -- real(rp): The deposit scale of fel_field_step.
!   gridmax, dgrid  -- real(rp): Grid half width and spacing [m].
!   kx2, ky2        -- real(rp): faw2's roll-off coefficients [1/m^2].
!   ax, ay          -- real(rp): Undulator field offset [m].
!   cos_t, sin_t    -- real(rp): Wiggle-plane tilt.
!
! Output:
!   src(:,:)        -- complex(rp): This particle's contribution added.
!-

subroutine fel_fp32_deposit64 (src, x, y, theta, wgt, scl_w, gridmax, dgrid, &
                               kx2, ky2, ax, ay, cos_t, sin_t)

complex(rp) src(:,:)
real(rp) x, y, theta, wgt, scl_w, gridmax, dgrid, kx2, ky2, ax, ay, cos_t, sin_t
real(rp) f2, ppart, wwx, wwy, sth, cth, ddx, ddy, ddt
complex(rp) cpart
integer jx, jy

!

if (.not. (x > -gridmax .and. x < gridmax .and. y > -gridmax .and. y < gridmax)) return
wwx = (x + gridmax) / dgrid
wwy = (y + gridmax) / dgrid
jx = int(floor(wwx));  jy = int(floor(wwy))
wwx = 1 + real(jx, rp) - wwx
wwy = 1 + real(jy, rp) - wwy
jx = jx + 1;  jy = jy + 1
ddx = x - ax;  ddy = y - ay
if (sin_t /= 0) then
  ddt = cos_t * ddx + sin_t * ddy
  ddy = -sin_t * ddx + cos_t * ddy
  ddx = ddt
endif
f2 = 1 + kx2 * ddx*ddx + ky2 * ddy*ddy
ppart = sqrt(f2) * scl_w * wgt
sth = sin(theta);  cth = cos(theta)
cpart = cmplx(sth, cth, rp) * ppart
src(jx,   jy)   = src(jx,   jy)   + (wwx * wwy) * cpart
src(jx+1, jy)   = src(jx+1, jy)   + ((1-wwx) * wwy) * cpart
src(jx,   jy+1) = src(jx,   jy+1) + (wwx * (1-wwy)) * cpart
src(jx+1, jy+1) = src(jx+1, jy+1) + ((1-wwx) * (1-wwy)) * cpart

end subroutine fel_fp32_deposit64

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_median (v, nn, med)
!
! Routine to find the median of the first nn entries, reordering them in place. The sort
! is a heapsort: O(n log n), no recursion, no degenerate case. This runs per slice per
! step in both of the instrument's roles, so it must be cheap and must terminate on any
! input. The sift is inlined twice because a contained procedure cannot hold one of its
! own.
!
! Input:
!   v(:)  -- real(rp): The values. Reordered in place.
!   nn    -- integer: How many of them count.
!
! Output:
!   v(:)  -- real(rp): Reordered.
!   med   -- real(rp): The median.
!-

subroutine fel_fp32_median (v, nn, med)

real(rp) v(:), med, tmp
integer nn, i, iend, root, child

!

if (nn < 1) then
  med = 0
  return
endif

do i = nn/2, 1, -1
  root = i
  do while (2*root <= nn)
    child = 2*root
    if (child < nn) then
      if (v(child+1) > v(child)) child = child + 1
    endif
    if (v(root) >= v(child)) exit
    tmp = v(root);  v(root) = v(child);  v(child) = tmp
    root = child
  enddo
enddo

do iend = nn, 2, -1
  tmp = v(1);  v(1) = v(iend);  v(iend) = tmp
  root = 1
  do while (2*root <= iend - 1)
    child = 2*root
    if (child < iend - 1) then
      if (v(child+1) > v(child)) child = child + 1
    endif
    if (v(root) >= v(child)) exit
    tmp = v(root);  v(root) = v(child);  v(child) = tmp
    root = child
  enddo
enddo

if (mod(nn, 2) == 1) then
  med = v((nn+1)/2)
else
  med = 0.5_rp * (v(nn/2) + v(nn/2+1))
endif

end subroutine fel_fp32_median

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_twin_slice (fp32, is, x0, y0, px0, py0, z0, pz0, sl, beam, &
!                                    exfld, dx, dy, gridmax, aw, ku, kx, ky, ax, ay, &
!                                    cos_t, sin_t, rtmp, delz, xks, xku, phi0, phi0_new)
!
! Routine to advance one slice's FP32 twin from the shared pre-advance state and fill
! this slice's divergence row. The x0.. arrays are the FP64 state exactly as fel_advance
! received it, and sl is the slice after the FP64 advance. The twin mirrors
! fel_advance's arithmetic under the module header's reformulations. It covers the
! fundamental field only and no collective terms, and the setup refusals hold that.
!
! This runs inside the caller's parallel loop. Everything written is indexed by is.
!-

subroutine fel_fp32_twin_slice (fp32, is, x0, y0, px0, py0, z0, pz0, sl, beam, &
                                exfld, dx, dy, gridmax, aw, ku, kx, ky, ax, ay, &
                                cos_t, sin_t, rtmp, delz, xks, xku, phi0, phi0_new)

type (fel_fp32_struct), target :: fp32
type (fel_fp32_slice_struct), pointer :: t
type (fel_slice_struct) sl
type (fel_beam_struct) beam
integer is
real(rp) x0(:), y0(:), px0(:), py0(:), z0(:), pz0(:)
complex(rp) exfld(:,:)     ! The FP64 field record. The gather reads the FP32 record
                           !   fp32%e32(:,:,is), which lockstep rounded from this one.
real(rp) dx, dy, gridmax, aw, ku, kx, ky, ax, ay, cos_t, sin_t, rtmp, delz, xks, xku
real(rp) phi0, phi0_new

! FP32 constants of the step, converted once.

real(sp) aw32, ku32, kx32, ky32, ax32, ay32, ct32, st32, rt32, dz32, ks32, gam032
real(sp) e032, p032, qres32, gmax32, dxg32, dyg32, cret32
complex(sp) base32

! FP32 per-particle working set.

real(sp) x, y, px, py, pz, dzr, goff, delta, gam, awloc, btpar, px_g, py_g
real(sp) s_d, c_d, d_new
complex(sp) cpart, rpart, p32sum
complex(rp) p64sum, e_ip
real(rp) wsum
real(rp) gamma0, p0_mc, theta64, beta64, p_mc64, aw64loc, ulp_med, phi_ref, zref_new
real(rp) dstat(fel_fp32_nq$), sc(fel_fp32_nq$)
real(rp), allocatable :: incr(:)
integer ip, n
logical on_grid

!

t => fp32%sl32(is)
n = sl%n
p0_mc = fel_p0_mc(beam)
gamma0 = fel_gamma0(beam)

! fp32%e32 spans the window rather than this slice, so fel_fp32_field_prep allocates it
! before the caller's slice loop and this routine only writes its own slice's page.

if (.not. fp32%freerun .or. all(fp32%e32(:,:,is) == 0)) then
  fp32%e32(:,:,is) = cmplx(exfld, kind=sp)
endif

if (.not. allocated(t%x)) then
  allocate (t%x(n), t%px(n), t%y(n), t%py(n), t%dzr(n), t%pz(n))
  t%z_ref = sum(z0(1:n)) / n
  t%pz = real(pz0(1:n), sp)
  t%dzr = real(z0(1:n) - t%z_ref, sp)
endif

! The shared state: transverse always from FP64, since the transverse maps stay FP64.
! Longitudinal from FP64 in lockstep mode, and carried in freerun mode. The FP64
! reference moves to the slice mean each step in both modes, one host number per slice.
! In freerun the persistent residuals rebase across the move, the renormalization the
! migration path uses.

t%x = real(x0(1:n), sp);   t%px = real(px0(1:n), sp)
t%y = real(y0(1:n), sp);   t%py = real(py0(1:n), sp)
if (fp32%freerun) then
  zref_new = sum(z0(1:n)) / n
  call fel_fp32_renorm (t%dzr, zref_new - t%z_ref)
  t%z_ref = zref_new
else
  t%z_ref = sum(z0(1:n)) / n
  t%pz = real(pz0(1:n), sp)
  t%dzr = real(z0(1:n) - t%z_ref, sp)
endif

! The fp32_mutate hook: a deliberately coarser residual. The recorded level must then
! move, so the check can fail.

if (fp32%mutate) t%dzr = anint(t%dzr / (256 * spacing(t%dzr))) * (256 * spacing(t%dzr))

! Step constants. e0 = p0^2/gamma0 converts pz to goff = gamma - gamma0, exact to
! O(1/gamma^2) ~ 4e-9 (module header). qres = 2*ku/ks is the resonance in the
! detuning difference. cret = phi0_new - phi0 is the chart-return base, small.

aw32 = real(aw, sp);  ku32 = real(ku, sp);  kx32 = real(kx, sp);  ky32 = real(ky, sp)
ax32 = real(ax, sp);  ay32 = real(ay, sp);  ct32 = real(cos_t, sp);  st32 = real(sin_t, sp)
rt32 = real(rtmp, sp);  dz32 = real(delz, sp);  ks32 = real(xks, sp)
gam032 = real(gamma0, sp);  p032 = real(p0_mc, sp)
e032 = real(p0_mc**2 / gamma0, sp)
qres32 = real(2 * xku / xks, sp)
gmax32 = real(gridmax, sp);  dxg32 = real(dx, sp);  dyg32 = real(dy, sp)
! The chart return is z_ref-free: theta and dzr are both referenced to phi_ref, so the
! reference cancels and cret stays the small per-step phase advance.

cret32 = real(phi0_new - phi0, sp)
phi_ref = phi0 + xks * t%z_ref
base32 = cmplx(cmplx(cos(phi_ref), -sin(phi_ref), rp), kind=sp)   ! e^{-i(phi0 + ks z_ref)}, FP64 once.

allocate (incr(n))
p32sum = 0
p64sum = 0
wsum = 0
dstat = 0

do ip = 1, n

  x = t%x(ip);  y = t%y(ip);  px = t%px(ip);  py = t%py(ip)
  pz = t%pz(ip);  dzr = t%dzr(ip)

  goff = pz * e032
  delta = ks32 * dzr
  gam = gam032 + goff

  awloc = faw32(x, y)
  px_g = px * p032
  py_g = py * p032
  btpar = 1 + px_g*px_g + py_g*py_g + aw32*aw32*awloc*awloc

  call gather32 (x, y, cpart, on_grid)
  if (on_grid) then
    rpart = rt32 * awloc * conjg(cpart)
  else
    rpart = 0
  endif

  call rk32 (goff, delta)

  ! Chart return, the reformulated forms: pz from goff through e0, the residual from
  ! delta with the beta corrections below FP32 resolution (module header).

  d_new = delta
  pz = goff / e032
  dzr = -(cret32 - d_new) / ks32

  incr(ip) = abs(real(d_new - ks32 * t%dzr(ip), rp))
  t%pz(ip) = pz
  t%dzr(ip) = dzr

  ! The FP32 side of the source phasor, at this same sequence point.

  call sincos32 (d_new, s_d, c_d)
  p32sum = p32sum + real(sl%weight(ip), sp) * awloc * base32 * cmplx(c_d, -s_d, sp)

  ! The FP64 comparison values, from the slice fel_advance just advanced.

  p_mc64 = p0_mc * (1 + sl%pz(ip))
  beta64 = p_mc64 / sqrt(p_mc64**2 + 1)
  theta64 = (phi0_new - phi0) + xks * sl%z(ip) / beta64 - xks * t%z_ref   ! delta convention.
  aw64loc = fel_fp32_faw (sl%x(ip), sl%y(ip), kx, ky, ax, ay, cos_t, sin_t)
  e_ip = cmplx(cos(phi_ref + theta64), -sin(phi_ref + theta64), rp)
  p64sum = p64sum + sl%weight(ip) * aw64loc * e_ip
  wsum = wsum + sl%weight(ip) * aw64loc

  ! Divergences: representation for the transverse set, arithmetic for the rest.

  dstat(1) = max(dstat(1), abs(real(x, rp) - x0(ip)))
  dstat(2) = max(dstat(2), abs(real(px, rp) - px0(ip)))
  dstat(3) = max(dstat(3), abs(real(y, rp) - y0(ip)))
  dstat(4) = max(dstat(4), abs(real(py, rp) - py0(ip)))
  dstat(5) = max(dstat(5), abs(real(pz, rp) - sl%pz(ip)))
  dstat(6) = max(dstat(6), abs(real(d_new, rp) - theta64))
enddo

! Scales: relative where a scale exists, absolute radians for theta.

sc(1) = maxval(abs(x0(1:n))) + 1e-30_rp
sc(2) = maxval(abs(px0(1:n))) + 1e-30_rp
sc(3) = maxval(abs(y0(1:n))) + 1e-30_rp
sc(4) = maxval(abs(py0(1:n))) + 1e-30_rp
sc(5) = maxval(abs(sl%pz(1:n))) + 1e-30_rp
sc(6) = 1

! The phasor scale is the slice's full charge weight, not |P64|: before bunching forms
! the phasor is a noise-level sum and a relative error against it means nothing. On
! this scale the row is the error in the bunching factor itself.

sc(7) = wsum + 1e-30_rp

fp32%div_slice(1:6, is) = dstat(1:6) / sc(1:6)
fp32%div_slice(7, is) = abs(cmplx(p32sum, kind=rp) - p64sum) / sc(7)

! The bunching magnitudes, refreshed every step so run end holds the exit values.

fp32%bmag64(is) = abs(p64sum) / sc(7)
fp32%bmag32(is) = abs(cmplx(p32sum, kind=rp)) / sc(7)

! The guard statistic: the median per-step phase-residual increment in ulps of the
! residual's own magnitude. The silent failure is this number reaching zero.

call fel_fp32_median (incr, n, ulp_med)
fp32%ulp_slice(is) = ulp_med / max(real(spacing(maxval(abs(ks32 * t%dzr(1:n)))), rp), tiny(1.0_rp))
fp32%n_guard(is) = n

!------------------------------------------------------------------------------
contains

! The FP32 image of faw (fel_track_mod), the same expressions in sp.

function faw32 (xx, yy) result (value)
real(sp) xx, yy, value, ddx, ddy, ddt
ddx = xx - ax32
ddy = yy - ay32
if (st32 /= 0) then
  ddt = ct32 * ddx + st32 * ddy
  ddy = -st32 * ddx + ct32 * ddy
  ddx = ddt
endif
value = 1 + 0.5_sp * (kx32 * ddx*ddx + ky32 * ddy*ddy)
end function faw32

! The FP32 gather: fel_grid_weights_pre's expressions in sp, the four corner values
! converted to FP32 before the blend, as a resident FP32 field would hold them.

subroutine gather32 (xx, yy, cp, ong)
real(sp) xx, yy, wwx, wwy
complex(sp) cp
logical ong
integer jx, jy
if (xx > -gmax32 .and. xx < gmax32 .and. yy > -gmax32 .and. yy < gmax32) then
  wwx = (xx + gmax32) / dxg32
  wwy = (yy + gmax32) / dyg32
  jx = int(floor(wwx));  jy = int(floor(wwy))
  wwx = 1 + real(jx, sp) - wwx
  wwy = 1 + real(jy, sp) - wwy
  jx = jx + 1;  jy = jy + 1

  ! FP32 rounding at the outer boundary can land one cell past where the FP64 form
  ! stops. That is an off-grid particle at this precision, and it counts as one.

  if (jx < 1 .or. jy < 1 .or. jx+1 > size(exfld,1) .or. jy+1 > size(exfld,2)) then
    cp = 0
    ong = .false.
    return
  endif
  cp =      fp32%e32(jx,   jy,   is) * wwx * wwy
  cp = cp + fp32%e32(jx+1, jy,   is) * (1-wwx) * wwy
  cp = cp + fp32%e32(jx,   jy+1, is) * wwx * (1-wwy)
  cp = cp + fp32%e32(jx+1, jy+1, is) * (1-wwx) * (1-wwy)
  ong = .true.
else
  cp = 0
  ong = .false.
endif
end subroutine gather32

! The FP32 image of fel_runge_kutta on (goff, delta), the same stage structure.

subroutine rk32 (g, d)
real(sp) g, d
real(sp) k2gg, k2pp, k3gg, k3pp, stpz
k2gg = 0;  k2pp = 0
call ode32 (g, d, k2gg, k2pp)
stpz = 0.5_sp * dz32
g = g + stpz * k2gg;  d = d + stpz * k2pp
k3gg = k2gg;  k3pp = k2pp
k2gg = 0;  k2pp = 0
call ode32 (g, d, k2gg, k2pp)
g = g + stpz * (k2gg - k3gg);  d = d + stpz * (k2pp - k3pp)
k3gg = k3gg / 6;  k3pp = k3pp / 6
k2gg = k2gg * (-0.5_sp);  k2pp = k2pp * (-0.5_sp)
call ode32 (g, d, k2gg, k2pp)
stpz = dz32
g = g + stpz * k2gg;  d = d + stpz * k2pp
k3gg = k3gg - k2gg;  k3pp = k3pp - k2pp
k2gg = k2gg * 2;  k2pp = k2pp * 2
call ode32 (g, d, k2gg, k2pp)
g = g + stpz * (k3gg + k2gg / 6.0_sp)
d = d + stpz * (k3pp + k2pp / 6.0_sp)
end subroutine rk32

! The FP32 image of fel_ode under the detuning reformulation (module header):
! k2pp gains 0.5*ks*(qres - q) in place of ks*(1 - 1/btpar0) + ku, whose sqrt
! argument is exactly 1 in FP32. b0 is 1 to FP32 resolution and is not formed.

subroutine ode32 (g, d, kg, kp)
real(sp) g, d, kg, kp
real(sp) s_t, c_t, gam_l, q_l, btper
complex(sp) ctmp
call sincos32 (d, s_t, c_t)
ctmp = rpart * (base32 * cmplx(c_t, -s_t, sp))
gam_l = gam032 + g
btper = btpar + (-2.0_sp / ks32) * real(ctmp, sp)
q_l = btper / (gam_l * gam_l)
kp = kp + 0.5_sp * ks32 * (qres32 - q_l)
kg = kg + aimag(ctmp) / gam_l
end subroutine ode32

! The FP32 pair, plain intrinsics on the small angle.

subroutine sincos32 (a, s, c)
real(sp) a, s, c
s = sin(a)
c = cos(a)
end subroutine sincos32

end subroutine fel_fp32_twin_slice

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_field_twin (fp32, is, sl, beam, exfld_post, scl_w, &
!                                    dx, gridmax, kx2, ky2, ax, ay, cos_t, sin_t, xks, exp_k2)
!
! Routine to run one slice's FP32 field step and fill the source and field rows. It runs
! serially, from the caller's epilogue after the production solve loop. The FP64 record
! already carries this step's solve, and the twin recomputes the same step in FP32 from
! its own field record (rounded pre-solve in lockstep, carried in freerun).
!
! Under the slice propagator the caller passes exp_k2, and the step is the slice's own
! transform pair about the rounded propagator. Under the spectral propagator the twin's
! record was propagated over the whole window and pad by fel_fp32_spectral_pass before
! this is called, so exp_k2 is left out and the step here is the deposit and its add.
!
! The source comparison uses the shared post-step FP64 particle state on both sides, the
! FP32 side through rounded values. So the rows isolate the field arithmetic: the
! deposit's weights, phases and FP32 accumulation, the single-precision transform pair,
! and the rounded propagator. The freerun deposit instead uses the twin's own
! longitudinal state, since there the FP32 field must be fed by the FP32 run.
!
! The deposit expressions mirror fel_field_step exactly: part = sqrt(faw2)*scl_w*w/gamma
! with faw2 = 1 + kx*dx^2 + ky*dy^2 (no half: Genesis's own roll-off, transcribed),
! cpart = (sin theta + i cos theta) * part = i e^{-i theta} * part, bilinear scatter,
! transform, kernel multiply, inverse transform, 1/N, plus 2*source in real space.
!
! Both rows are normalized by the post-solve FP64 field's norm. The source alone can sit
! at noise level on a dark start, and the post-solve field bounds it from below.
!
! Input:
!   exp_k2(:,:) -- complex(rp), optional: The FP64 step propagator the twin rounds. Left
!                    out, the record already carries the step's propagation.
!-

subroutine fel_fp32_field_twin (fp32, is, sl, beam, exfld_post, scl_w, &
                                dx, gridmax, kx2, ky2, ax, ay, cos_t, sin_t, xks, exp_k2)

type (fel_fp32_struct), target :: fp32
type (fel_fp32_slice_struct), pointer :: t
type (fel_slice_struct) sl
type (fel_beam_struct) beam
integer is
complex(rp) exfld_post(:,:)
complex(rp), optional :: exp_k2(:,:)
real(rp) scl_w, dx, gridmax, kx2, ky2, ax, ay, cos_t, sin_t, xks

complex(rp), allocatable :: s64(:,:)
complex(sp), allocatable :: s32(:,:)
complex(sp) cbase
real(rp) p0_mc, p_mc, gam, beta, theta, phi_dep, enorm
real(rp) w_s, w_f
real(sp) x_s, y_s, pz_s, gam_s, del_s
real(sp) scl32, gmax32, dx32, kx32, ky32, ax32, ay32, ct32, st32, gam032, p032, e032, ks32
integer ip, ix, iy, ng, n

!

t => fp32%sl32(is)
n = sl%n
ng = size(exfld_post, 1)
p0_mc = fel_p0_mc(beam)

allocate (s64(ng, ng), s32(ng, ng))
s64 = 0
s32 = 0

scl32 = real(scl_w, sp);  gmax32 = real(gridmax, sp);  dx32 = real(dx, sp)
kx32 = real(kx2, sp);  ky32 = real(ky2, sp);  ax32 = real(ax, sp);  ay32 = real(ay, sp)
ct32 = real(cos_t, sp);  st32 = real(sin_t, sp)
gam032 = real(fel_gamma0(beam), sp);  p032 = real(p0_mc, sp)
e032 = real(p0_mc**2 / fel_gamma0(beam), sp)
ks32 = real(xks, sp)

! The deposit phase base, FP64 once per slice: i e^{-i(phi0 + ks z_ref)}, so the
! per-particle FP32 angle is the small residual phase, the particle twin's convention.

phi_dep = beam%phi0 + xks * t%z_ref
cbase = cmplx(cmplx(sin(phi_dep), cos(phi_dep), rp), kind=sp)   ! i e^{-i phi} = (sin phi + i cos phi).

do ip = 1, n

  ! The FP64 side, fel_field_step's own expressions on the post-step state.

  p_mc = p0_mc * (1 + sl%pz(ip))
  gam = sqrt(p_mc**2 + 1)
  beta = p_mc / gam
  theta = beam%phi0 + xks * sl%z(ip) / beta
  call fel_fp32_deposit64 (s64, sl%x(ip), sl%y(ip), theta, sl%weight(ip) / gam, &
                           scl_w, gridmax, dx, kx2, ky2, ax, ay, cos_t, sin_t)

  ! The FP32 side. Lockstep compares the field arithmetic from the same shared state, so
  ! it rounds the FP64 particle. Freerun feeds the field from the twin's own run, so it
  ! uses the twin's longitudinal state, with the transverse rounded at this sequence
  ! point (the transverse maps stay FP64).

  x_s = real(sl%x(ip), sp)
  y_s = real(sl%y(ip), sp)
  if (fp32%freerun) then
    del_s = ks32 * t%dzr(ip)
    pz_s = t%pz(ip)
  else
    del_s = real(theta - phi_dep, sp)
    pz_s = real(sl%pz(ip), sp)
    ! The fp32_mutate hook reaches the field side here. In lockstep the deposit reads the
    ! rounded FP64 state, so the residual coarsening alone would not move these rows, and
    ! the check needs them to move.
    if (fp32%mutate) del_s = anint(del_s / (256 * spacing(del_s))) * (256 * spacing(del_s))
  endif
  gam_s = gam032 + pz_s * e032
  call dep32 (x_s, y_s, del_s, real(sl%weight(ip), sp) / gam_s)
enddo

! Transform, propagate, add: the FP64 record already holds the production result, and
! the twin applies the same step to its FP32 record with the single-precision transform
! and the rounded propagator. Under the spectral propagator the record was propagated
! before this call, and the add alone is left.

if (present(exp_k2)) then
  call fel_fp32_kernel_cache (fp32, exp_k2, ng)
  call fft32_solve (fp32%e32(:,:,is), fp32%k32, ng)
endif
fp32%e32(:,:,is) = fp32%e32(:,:,is) + 2 * s32

! The rows, both against the post-solve FP64 field's norm.

enorm = sqrt(sum(real(exfld_post, rp)**2 + aimag(exfld_post)**2)) + 1e-30_rp
w_s = 0
w_f = 0
do iy = 1, ng
  do ix = 1, ng
    w_s = w_s + abs(cmplx(s32(ix,iy), kind=rp) - s64(ix,iy))**2
    w_f = w_f + abs(cmplx(fp32%e32(ix,iy,is), kind=rp) - exfld_post(ix,iy))**2
  enddo
enddo
fp32%div_slice(8, is) = sqrt(w_s) * 2 / enorm     ! As the field sees it: the source adds times 2.
fp32%div_slice(9, is) = sqrt(w_f) / enorm

! The exit observables, kept fresh every step so the last step's values are the run's.

fp32%pow64(is) = sum(real(exfld_post, rp)**2 + aimag(exfld_post)**2)
fp32%pow32(is) = sum(real(real(fp32%e32(:,:,is), rp))**2 + real(aimag(fp32%e32(:,:,is)), rp)**2)

!------------------------------------------------------------------------------
contains

subroutine dep32 (xx, yy, del, wg)
real(sp) xx, yy, del, wg, ppart, wwx, wwy, ddx, ddy, ddt, ss_l, cc_l
complex(sp) cp_l
integer jx, jy
if (.not. (xx > -gmax32 .and. xx < gmax32 .and. yy > -gmax32 .and. yy < gmax32)) return
wwx = (xx + gmax32) / dx32
wwy = (yy + gmax32) / dx32
jx = int(floor(wwx));  jy = int(floor(wwy))
wwx = 1 + real(jx, sp) - wwx
wwy = 1 + real(jy, sp) - wwy
jx = jx + 1;  jy = jy + 1
if (jx < 1 .or. jy < 1 .or. jx+1 > ng .or. jy+1 > ng) return
ddx = xx - ax32;  ddy = yy - ay32
if (st32 /= 0) then
  ddt = ct32 * ddx + st32 * ddy
  ddy = -st32 * ddx + ct32 * ddy
  ddx = ddt
endif
ppart = sqrt(1 + kx32 * ddx*ddx + ky32 * ddy*ddy) * scl32 * wg
ss_l = sin(del);  cc_l = cos(del)

! (sin(phi+del) + i cos(phi+del)) = (sin phi + i cos phi) * (cos del - i sin del).

cp_l = cbase * cmplx(cc_l, -ss_l, sp) * ppart
s32(jx,   jy)   = s32(jx,   jy)   + (wwx * wwy) * cp_l
s32(jx+1, jy)   = s32(jx+1, jy)   + ((1-wwx) * wwy) * cp_l
s32(jx,   jy+1) = s32(jx,   jy+1) + (wwx * (1-wwy)) * cp_l
s32(jx+1, jy+1) = s32(jx+1, jy+1) + ((1-wwx) * (1-wwy)) * cp_l
end subroutine dep32

end subroutine fel_fp32_field_twin

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_kernel_cache (fp32, exp_k2, ng)
!
! Routine to hold the FP32 image of the FP64 propagator, rebuilt only when the FP64
! kernel it rounds from changes (keyed by the values themselves: the caller's kernel
! cache already resolves grid, wavelength and step).
!-

subroutine fel_fp32_kernel_cache (fp32, exp_k2, ng)

type (fel_fp32_struct) fp32
complex(rp) exp_k2(:,:)
integer ng
real(rp) key(4)

key = [real(ng, rp), real(exp_k2(1,1), rp), aimag(exp_k2(1,1)), aimag(exp_k2(ng/2+1, ng/2+1))]
if (allocated(fp32%k32)) then
  if (all(fp32%k32_key == key)) return
  deallocate (fp32%k32)
endif
allocate (fp32%k32(ng, ng))
fp32%k32 = cmplx(exp_k2, kind=sp)
fp32%k32_key = key

end subroutine fel_fp32_kernel_cache

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fft32_plan (ng, ok)
!
! Routine to fill the calling thread's single-precision plan cache for an ng by ng
! transform, rebuilding it where the size changed. The cache and the buffer are the
! thread's own, so a caller inside a parallel region touches nothing another thread holds.
!
! The build holds a named lock, since the planner and the allocator carry global state
! where the executor carries none. fel_fp32_fft_plan_threads calls this from every thread
! ahead of the slice loops. A later call from inside a parallel region then finds its own
! cache warm, plans nothing and takes no lock.
!-

subroutine fft32_plan (ng, ok)

use, intrinsic :: iso_c_binding

integer ng
logical ok

#ifdef LUCIFER_HAVE_FFTW3F

include 'fftw3.f03'

!

ok = .true.
if (ng == f32_ng .and. c_associated(f32_plan_f)) return

! One thread at a time builds. Four threads planning at once segfault inside the
! library. The buffer and the two plan handles are this thread's own, and the transforms
! run outside this lock.

!$OMP CRITICAL (fel_fp32_fft_plan_lock)

f32_ng = 0
if (c_associated(f32_plan_f)) call fftwf_destroy_plan (f32_plan_f)
if (c_associated(f32_plan_b)) call fftwf_destroy_plan (f32_plan_b)
if (c_associated(f32_buf_p)) call fftwf_free (f32_buf_p)
f32_plan_f = c_null_ptr;  f32_plan_b = c_null_ptr;  f32_buf_p = c_null_ptr
f32_buf => null()

! fftwf_alloc_complex and fftwf_plan_dft_2d both return null on failure, and a null plan
! reaching fftwf_execute_dft is a crash rather than a diagnosable error.

f32_buf_p = fftwf_alloc_complex (int(ng, c_size_t) * int(ng, c_size_t))
if (c_associated(f32_buf_p)) then
  call c_f_pointer (f32_buf_p, f32_buf, [ng, ng])
  f32_plan_f = fftwf_plan_dft_2d (ng, ng, f32_buf, f32_buf, FFTW_FORWARD,  FFTW_ESTIMATE)
  f32_plan_b = fftwf_plan_dft_2d (ng, ng, f32_buf, f32_buf, FFTW_BACKWARD, FFTW_ESTIMATE)
  if (c_associated(f32_plan_f) .and. c_associated(f32_plan_b)) f32_ng = ng
endif

ok = (f32_ng == ng)

!$OMP END CRITICAL (fel_fp32_fft_plan_lock)

#else

ok = .false.

#endif

end subroutine fft32_plan

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_fft_plan_threads (ng, err_flag)
!
! Routine to warm every thread's single-precision plan cache from this serial context, so
! no FFTW planner call runs beside a transform once the parallel regions start. The shape
! and the reason are those of wavefront_fft2_plan_threads. A build without the
! single-precision library refuses at setup and never reaches here.
!-

subroutine fel_fp32_fft_plan_threads (ng, err_flag)

integer ng
logical err_flag, any_bad, cache_ok
character(*), parameter :: r_name = 'fel_fp32_fft_plan_threads'

!

any_bad = .false.

!$OMP PARALLEL private(cache_ok) reduction(.or.: any_bad)
call fft32_plan (ng, cache_ok)
any_bad = any_bad .or. .not. cache_ok
!$OMP END PARALLEL

err_flag = any_bad
if (any_bad) call out_io (s_error$, r_name, &
      'FFTW COULD NOT PLAN A \i0\ BY \i0\ SINGLE-PRECISION TRANSFORM FOR EVERY THREAD.', &
      'PLEASE REPORT THIS!', i_array = [ng, ng])

end subroutine fel_fp32_fft_plan_threads

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fft32_solve (e, k32, ng)
!
! Routine to apply one field-solve step in single precision: forward transform,
! propagator multiply, inverse transform, 1/N. It uses FFTW's single-precision interface,
! with plans cached per grid size and built with FFTW_ESTIMATE. FFTW_MEASURE picks its
! algorithm by timing and is nondeterministic at the ulp level, as wavefront_mod also
! records. The caller's epilogue runs slices one at a time, so one plan pair and one
! aligned buffer per thread suffice.
!
! A build without the single-precision library compiles the body out, since a call to
! fftwf_execute_dft would fail to link. Setup refuses such a build
! (fel_fp32_have_fftw3f$), so this routine is unreachable there. The message says so
! and does not pretend to a fallback.
!-

subroutine fft32_solve (e, k32, ng)

use, intrinsic :: iso_c_binding

complex(sp) e(:,:), k32(:,:)
integer ng

#ifdef LUCIFER_HAVE_FFTW3F

include 'fftw3.f03'

logical cache_ok
character(*), parameter :: r_name = 'fft32_solve'

!

call fft32_plan (ng, cache_ok)
if (.not. cache_ok) then
  call out_io (s_fatal$, r_name, 'FFTW COULD NOT PLAN A \i0\ BY \i0\ SINGLE-PRECISION TRANSFORM.', &
        'PLEASE REPORT THIS!', i_array = [ng, ng])
  stop 1
endif

f32_buf = e
call fftwf_execute_dft (f32_plan_f, f32_buf, f32_buf)
f32_buf = f32_buf * k32
call fftwf_execute_dft (f32_plan_b, f32_buf, f32_buf)
e = f32_buf / real(ng * ng, sp)

#else

character(*), parameter :: r_name = 'fft32_solve'

! The stop stays, for the reason fel_assert_wiggler_sane records: err_exit's traceback
! bomb does not trap on arm64 and its bare stop exits zero, so a refusal that must be
! seen has to stop with a nonzero status itself.

call out_io (s_fatal$, r_name, 'THE FP32 FIELD TWIN NEEDS THE SINGLE-PRECISION FFTW (libfftw3f),', &
      'WHICH THIS BUILD DOES NOT CARRY. SETUP REFUSES SUCH A RUN, SO REACHING HERE', &
      'IS A BUG. PLEASE REPORT THIS!')
stop 1

#endif

end subroutine fft32_solve

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_fft2 (e, ng, direction)
!
! Routine to transform one plane in place in single precision, unnormalized, forward or
! backward, on the calling thread's cached plan (fft32_plan). fel_fp32_spectral_pass
! runs it on every plane of the twin's window and pad about the pass along tau, where
! fft32_solve runs the pair about one slice's propagator.
!
! Input:
!   e(:,:)    -- complex(sp): The plane.
!   ng        -- integer: Grid points per side.
!   direction -- integer: wf_fft_forward$ or wf_fft_backward$.
!
! Output:
!   e(:,:)    -- complex(sp): The plane transformed.
!-

subroutine fel_fp32_fft2 (e, ng, direction)

use, intrinsic :: iso_c_binding

complex(sp) e(:,:)
integer ng, direction

#ifdef LUCIFER_HAVE_FFTW3F

include 'fftw3.f03'

logical cache_ok
character(*), parameter :: r_name = 'fel_fp32_fft2'

!

call fft32_plan (ng, cache_ok)
if (.not. cache_ok) then
  call out_io (s_fatal$, r_name, 'FFTW COULD NOT PLAN A \i0\ BY \i0\ SINGLE-PRECISION TRANSFORM.', &
        'PLEASE REPORT THIS!', i_array = [ng, ng])
  stop 1
endif

f32_buf = e
if (direction == wf_fft_forward$) then
  call fftwf_execute_dft (f32_plan_f, f32_buf, f32_buf)
else
  call fftwf_execute_dft (f32_plan_b, f32_buf, f32_buf)
endif
e = f32_buf

#else

character(*), parameter :: r_name = 'fel_fp32_fft2'

call out_io (s_fatal$, r_name, 'THE FP32 FIELD TWIN NEEDS THE SINGLE-PRECISION FFTW (libfftw3f),', &
      'WHICH THIS BUILD DOES NOT CARRY. SETUP REFUSES SUCH A RUN, SO REACHING HERE', &
      'IS A BUG. PLEASE REPORT THIS!')
stop 1

#endif

end subroutine fel_fp32_fft2

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fft32_plan1 (n, ok)
!
! Routine to fill the calling thread's single-precision plan cache for a transform of
! length n along tau, remaking it when the length changes, under the lock fft32_plan
! takes and for its reason.
!-

subroutine fft32_plan1 (n, ok)

use, intrinsic :: iso_c_binding

integer n
logical ok

#ifdef LUCIFER_HAVE_FFTW3F

include 'fftw3.f03'

!

ok = .true.
if (n == f32_n1 .and. c_associated(f32_plan1_f)) return

!$OMP CRITICAL (fel_fp32_fft_plan_lock)

f32_n1 = 0
if (c_associated(f32_plan1_f)) call fftwf_destroy_plan (f32_plan1_f)
if (c_associated(f32_plan1_b)) call fftwf_destroy_plan (f32_plan1_b)
if (c_associated(f32_buf1_p)) call fftwf_free (f32_buf1_p)
f32_plan1_f = c_null_ptr;  f32_plan1_b = c_null_ptr;  f32_buf1_p = c_null_ptr
f32_buf1 => null()

f32_buf1_p = fftwf_alloc_complex (int(n, c_size_t))
if (c_associated(f32_buf1_p)) then
  call c_f_pointer (f32_buf1_p, f32_buf1, [n])
  f32_plan1_f = fftwf_plan_dft_1d (n, f32_buf1, f32_buf1, FFTW_FORWARD,  FFTW_ESTIMATE)
  f32_plan1_b = fftwf_plan_dft_1d (n, f32_buf1, f32_buf1, FFTW_BACKWARD, FFTW_ESTIMATE)
  if (c_associated(f32_plan1_f) .and. c_associated(f32_plan1_b)) f32_n1 = n
endif

ok = (f32_n1 == n)

!$OMP END CRITICAL (fel_fp32_fft_plan_lock)

#else

ok = .false.

#endif

end subroutine fft32_plan1

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_fft1 (line, n, direction)
!
! Routine to transform one line along tau in place in single precision, unnormalized,
! forward or backward, on the calling thread's cached plan (fft32_plan1).
!
! Input:
!   line(:)   -- complex(sp): The line, the window's planes then the pad's at one
!                  transverse point.
!   n         -- integer: Its length.
!   direction -- integer: wf_fft_forward$ or wf_fft_backward$.
!
! Output:
!   line(:)   -- complex(sp): The line transformed.
!-

subroutine fel_fp32_fft1 (line, n, direction)

use, intrinsic :: iso_c_binding

complex(sp) line(:)
integer n, direction

#ifdef LUCIFER_HAVE_FFTW3F

include 'fftw3.f03'

logical cache_ok
character(*), parameter :: r_name = 'fel_fp32_fft1'

!

call fft32_plan1 (n, cache_ok)
if (.not. cache_ok) then
  call out_io (s_fatal$, r_name, 'FFTW COULD NOT PLAN A SINGLE-PRECISION TRANSFORM OF \i0\ .', &
        'PLEASE REPORT THIS!', i_array = [n])
  stop 1
endif

f32_buf1 = line(1:n)
if (direction == wf_fft_forward$) then
  call fftwf_execute_dft (f32_plan1_f, f32_buf1, f32_buf1)
else
  call fftwf_execute_dft (f32_plan1_b, f32_buf1, f32_buf1)
endif
line(1:n) = f32_buf1

#else

character(*), parameter :: r_name = 'fel_fp32_fft1'

call out_io (s_fatal$, r_name, 'THE FP32 FIELD TWIN NEEDS THE SINGLE-PRECISION FFTW (libfftw3f),', &
      'WHICH THIS BUILD DOES NOT CARRY. SETUP REFUSES SUCH A RUN, SO REACHING HERE', &
      'IS A BUG. PLEASE REPORT THIS!')
stop 1

#endif

end subroutine fel_fp32_fft1

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_spectral_pass (fp32, nz, ax, err_flag)
!
! Routine to put the twin's record, the window's nz planes and the pad's, through the
! spectral propagator's kernel pass in single precision (fel_spectral_mod, apply_component
! and correct_component): the forward transverse transform of every plane, on every line
! of the transverse spectrum the forward transform along tau, the factors, and the
! inverse, then the inverse transverse transform of every plane and the scale by n_t and
! by ngrid^2, in that order. The factor table is the FP64 one the caller built, the
! kernel's or the remainder's, rounded here, so the FP32 pass sees the numbers the FP64
! pass saw. It runs serially, from the caller's epilogue.
!
! Input:
!   fp32     -- fel_fp32_struct: %e32 the window's planes, %pad32 the pad's (unallocated
!                 where the window has none).
!   nz       -- integer: The window's planes.
!   ax(:,:)  -- complex(rp): The factor table, (ngrid, nz + n_pad), a column per
!                 wavenumber along tau and a row per transverse mode.
!
! Output:
!   fp32     -- fel_fp32_struct: %e32 and %pad32 propagated.
!   err_flag -- logical: Set True if the table does not match the record. False otherwise.
!-

subroutine fel_fp32_spectral_pass (fp32, nz, ax, err_flag)

type (fel_fp32_struct), target :: fp32
integer nz
complex(rp) ax(:,:)
logical err_flag

complex(sp), allocatable :: a32(:,:), line(:)
integer ng, nt, n_pad, j, ix, iy, m
character(*), parameter :: r_name = 'fel_fp32_spectral_pass'

!

err_flag = .true.
ng = size(fp32%e32, 1)
n_pad = 0
if (allocated(fp32%pad32)) n_pad = size(fp32%pad32, 3)
nt = nz + n_pad
if (size(ax, 1) /= ng .or. size(ax, 2) /= nt .or. nz > size(fp32%e32, 3)) then
  call out_io (s_error$, r_name, 'THE FACTOR TABLE DOES NOT MATCH THE TWIN''S RECORD. PLEASE REPORT THIS!')
  return
endif

allocate (a32(ng, nt), line(nt))
a32 = cmplx(ax, kind = sp)

do j = 1, nt
  if (j <= nz) then
    call fel_fp32_fft2 (fp32%e32(:,:,j), ng, wf_fft_forward$)
  else
    call fel_fp32_fft2 (fp32%pad32(:,:,j-nz), ng, wf_fft_forward$)
  endif
enddo

do iy = 1, ng
  do ix = 1, ng
    line(1:nz) = fp32%e32(ix, iy, 1:nz)
    if (n_pad > 0) line(nz+1:nt) = fp32%pad32(ix, iy, 1:n_pad)
    call fel_fp32_fft1 (line, nt, wf_fft_forward$)
    do m = 1, nt
      line(m) = line(m) * (a32(ix, m) * a32(iy, m))
    enddo
    call fel_fp32_fft1 (line, nt, wf_fft_backward$)
    fp32%e32(ix, iy, 1:nz) = line(1:nz) / real(nt, sp)
    if (n_pad > 0) fp32%pad32(ix, iy, 1:n_pad) = line(nz+1:nt) / real(nt, sp)
  enddo
enddo

do j = 1, nt
  if (j <= nz) then
    call fel_fp32_fft2 (fp32%e32(:,:,j), ng, wf_fft_backward$)
    fp32%e32(:,:,j) = fp32%e32(:,:,j) / real(ng*ng, sp)
  else
    call fel_fp32_fft2 (fp32%pad32(:,:,j-nz), ng, wf_fft_backward$)
    fp32%pad32(:,:,j-nz) = fp32%pad32(:,:,j-nz) / real(ng*ng, sp)
  endif
enddo

err_flag = .false.

end subroutine fel_fp32_spectral_pass

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_step_close (fp32, err_flag)
!
! Routine to reduce the step's per-slice divergences, write the row, and run the guard.
! It runs serially, after the caller's parallel loop. The guard refuses when the median
! per-step residual increment falls below 32 ulps of the residual in a slice of
! fel_fp32_guard_n$ particles or more. Below that the FP32 representation absorbs the
! physics silently (docs/performance.md).
!-

subroutine fel_fp32_step_close (fp32, err_flag)

type (fel_fp32_struct) fp32
logical err_flag
real(rp) row(fel_fp32_nq$), gulp
integer iq
character(*), parameter :: r_name = 'fel_fp32_step_close'

!

err_flag = .false.
fp32%istep = fp32%istep + 1

do iq = 1, fel_fp32_nq$
  row(iq) = maxval(fp32%div_slice(iq, :))
  fp32%worst(iq) = max(fp32%worst(iq), row(iq))
enddo

! The guard is read on the slices of fel_fp32_guard_n$ particles or more. The copies of
! a beamlet share its energy, so a slice of a few beamlets has a few samples of the
! increment, and its median can fall under the floor by chance while the window's
! granularity is sound. The sample mode loads such slices where the charge is small
! (fel_beamlet_count). When no slice has that many particles the guard is read on all.

if (any(fp32%n_guard >= fel_fp32_guard_n$)) then
  gulp = minval(fp32%ulp_slice, mask = fp32%n_guard >= fel_fp32_guard_n$)
else
  gulp = minval(fp32%ulp_slice)
endif
fp32%ulp_min = min(fp32%ulp_min, gulp)

write (fp32%iu, '(i8, 10es13.4)') fp32%istep, row, gulp

if (gulp < 32) then
  call out_io (s_error$, r_name, 'FP32 RESIDUAL GUARD: THE MEDIAN PER-STEP PHASE INCREMENT IS \es10.2\ ULPS', &
        'OF THE RESIDUAL, BELOW THE FLOOR OF 32. AT THIS GRANULARITY FP32 ABSORBS THE PHYSICS', &
        'SILENTLY AND A RUN LOOKS CLEAN WITH NO BUNCHING, SO THE RUN IS REFUSED.', &
        r_array = [gulp])
  err_flag = .true.
endif

end subroutine fel_fp32_step_close

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_close (fp32)
!
! Routine to write the run summary block and close the stream.
!-

subroutine fel_fp32_close (fp32)

type (fel_fp32_struct) fp32
real(rp) pw
integer iq

!

if (.not. fp32%on) return
if (fp32%iu == 0) return

write (fp32%iu, '(a)') '#'
do iq = 1, fel_fp32_nq$
  write (fp32%iu, '(2a, es13.4)') 'worst_', trim(fel_fp32_qname(iq)), fp32%worst(iq)
enddo
write (fp32%iu, '(a, es13.4)') 'guard_ulp_min ', fp32%ulp_min

! The end-to-end exit observables: the last step's field power and bunching, FP32 against
! FP64. In freerun this is the whole-run compounding a device port is judged against. In
! lockstep it restates the last per-step rows.

if (allocated(fp32%pow64)) then
  pw = 0
  do iq = 1, size(fp32%pow64)
    if (fp32%pow64(iq) > 0) pw = max(pw, abs(fp32%pow32(iq) - fp32%pow64(iq)) / fp32%pow64(iq))
  enddo
  write (fp32%iu, '(a, es13.4)') 'endtoend_power_rel ', pw
  write (fp32%iu, '(a, es13.4)') 'endtoend_power_total_rel ', &
        abs(sum(fp32%pow32) - sum(fp32%pow64)) / max(sum(fp32%pow64), tiny(1.0_rp))
  write (fp32%iu, '(a, es13.4)') 'endtoend_bunching_abs ', maxval(abs(fp32%bmag32 - fp32%bmag64))
endif
write (fp32%iu, '(a, i0)') 'steps ', fp32%istep
close (fp32%iu)
fp32%iu = 0

end subroutine fel_fp32_close

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_unavg_bfield (aw, ku, helical, cos_t, sin_t, x, y, g, gp, c_u, s_u,
!                                                                               bx, by, bz)
!
! Routine to evaluate fel_unavg_bfield in single precision, term for term. Nothing here
! needs a reformulation. The arguments are of order one and the products carry no
! cancellation. ku*y reaches 4e-3 on the checked input files, so cosh and sinh are evaluated
! where they are well conditioned.
!-

subroutine fel_fp32_unavg_bfield (aw, ku, helical, cos_t, sin_t, x, y, g, gp, c_u, s_u, bx, by, bz)

real(sp) aw, ku, cos_t, sin_t, x, y, g, gp, c_u, s_u, bx, by, bz
real(sp) a0, fperp, xl, yl, bt
logical helical

!

xl = x;  yl = y
if (sin_t /= 0) then
  xl =  cos_t * x + sin_t * y
  yl = -sin_t * x + cos_t * y
endif

if (helical) then
  a0 = aw
  fperp = 1 + (ku**2 / 4) * (xl*xl + yl*yl)
  bx = -a0 * (gp * s_u + g * ku * c_u) * fperp
  by =  a0 * (gp * c_u - g * ku * s_u) * fperp
  bz =  a0 * g * (ku**2 / 2) * (s_u * xl - c_u * yl)
else
  a0 = sqrt(2.0_sp) * aw
  bx = 0
  by = a0 * (gp * c_u - g * ku * s_u) * cosh(ku * yl)
  bz = -a0 * g * c_u * ku * sinh(ku * yl)
endif

if (sin_t /= 0) then
  bt = cos_t * bx - sin_t * by
  by = sin_t * bx + cos_t * by
  bx = bt
endif

end subroutine fel_fp32_unavg_bfield

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_unavg_bfield_general (u, x, y, g, gp, c_u, s_u, bx, by, bz)
!
! Routine to evaluate fel_unavg_bfield_general in single precision, term for term: the
! offset, Bmad's kx with its ky, and the kick field. Its arguments are of order one as
! the plain form's are.
!-

subroutine fel_fp32_unavg_bfield_general (u, x, y, g, gp, c_u, s_u, bx, by, bz)

type (fel_fp32_unavg_struct) u
real(sp) x, y, g, gp, c_u, s_u, bx, by, bz
real(sp) a0, fperp, xl, yl, bt, ds_fac, ckx, skx, chy, shy

!

xl = x - u%ax;  yl = y - u%ay
if (u%sin_t /= 0) then
  bt =  u%cos_t * xl + u%sin_t * yl
  yl = -u%sin_t * xl + u%cos_t * yl
  xl = bt
endif

if (u%helical) then
  a0 = u%aw
  fperp = 1 + (u%ku**2 / 4) * (xl*xl + yl*yl)
  bx = -a0 * (gp * s_u + g * u%ku * c_u) * fperp
  by =  a0 * (gp * c_u - g * u%ku * s_u) * fperp
  bz =  a0 * g * (u%ku**2 / 2) * (s_u * xl - c_u * yl)
else
  a0 = sqrt(2.0_sp) * u%aw
  ds_fac = gp * c_u - g * u%ku * s_u
  ckx = cos(u%kxb * xl);  skx = sin(u%kxb * xl)
  chy = cosh(u%kyb * yl);  shy = sinh(u%kyb * yl)
  bx = -a0 * ds_fac * (u%kxb / u%kyb) * skx * shy
  by =  a0 * ds_fac * ckx * chy
  bz = -a0 * g * c_u * (u%ku**2 / u%kyb) * ckx * shy
endif

if (u%sin_t /= 0) then
  bt = u%cos_t * bx - u%sin_t * by
  by = u%sin_t * bx + u%cos_t * by
  bx = bt
endif

bx = bx + u%kick_bx
by = by + u%kick_by

end subroutine fel_fp32_unavg_bfield_general

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_unavg_ode (y, fq, goff, u, dyds)
!
! Routine to evaluate unavg_ode in single precision. The four transverse lines
! transcribe directly. The fifth does not, and it is the one the mode lives on.
!
! The rate is dtau/ds = gamma/u_s - 1/beta0. Both terms are one to within 1.3e-8,
! and their difference is the slippage, 1.9e-9 on the checked input file. In single precision
! a number near one has a quantum of 1.19e-7. So the answer is 0.016 of one quantum, and
! the naive difference is exactly zero: the slippage disappears and with it the physics.
! On a real mid-segment state the naive form is wrong by the whole of the answer
! (docs/validation.md, val-unaveraged-fp32).
!
! The identity 1/ra - 1/rb = (a - b) / (ra*rb*(ra + rb)), with ra = u_s/gamma,
! rb = beta0, a = 1 - ra^2 and b = 1 - rb^2, moves the cancellation into a - b. That is a
! difference of two small like quantities and carries no ones at all. It is exact and
! not a series, so there is no truncation to budget for. It has the same shape as the
! averaged twin's detuning (this module's header). unavg_ode forms the rate in double
! precision without the difference of the two terms as well, by the two terms less one.
!-

subroutine fel_fp32_unavg_ode (y, fq, goff, u, dyds)

type (fel_fp32_unavg_struct) u
real(sp) y(5), fq(4), goff, dyds(5)
real(sp) bx, by, bz, gam, us, ra, aa

!

gam = u%gam0 + goff
if (u%field_general) then
  call fel_fp32_unavg_bfield_general (u, y(1), y(2), fq(1), fq(2), fq(3), fq(4), bx, by, bz)
else
  call fel_fp32_unavg_bfield (u%aw, u%ku, u%helical, u%cos_t, u%sin_t, &
                              y(1), y(2), fq(1), fq(2), fq(3), fq(4), bx, by, bz)
endif
us = sqrt(gam*gam - 1.0_sp - y(3)*y(3) - y(4)*y(4))

dyds(1) = y(3) / us
dyds(2) = y(4) / us
dyds(3) = by - y(4) * bz / us
dyds(4) = -bx + y(3) * bz / us

aa = (1.0_sp + y(3)*y(3) + y(4)*y(4)) / (gam*gam)
ra = us / gam
dyds(5) = (aa - u%g0inv2) / (ra * u%beta0 * (ra + u%beta0))

end subroutine fel_fp32_unavg_ode

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_fp32_unavg_push (h, n, t, u, fq)
!
! Routine to do unavg_push_all in single precision: one RK4 magnetic push of the slice
! over h. The particle loop is outermost where the FP64 routine has the stage loop
! outermost. That is a cache choice there and changes no arithmetic, since each
! particle's four stages depend on that particle alone.
!-

subroutine fel_fp32_unavg_push (h, n, t, u, fq)

type (fel_fp32_unavg_slice_struct) t
type (fel_fp32_unavg_struct) u
real(sp) h, fq(4,4)
real(sp) y0(5), yt(5), k1(5), k2(5), k3(5), k4(5)
integer n, ip

!

do ip = 1, n
  y0 = [t%xx(ip), t%yy(ip), t%ux(ip), t%uy(ip), t%dtaur(ip)]
  call fel_fp32_unavg_ode (y0, fq(:,1), t%goff(ip), u, k1)
  yt = y0 + (h/2) * k1
  call fel_fp32_unavg_ode (yt, fq(:,2), t%goff(ip), u, k2)
  yt = y0 + (h/2) * k2
  call fel_fp32_unavg_ode (yt, fq(:,3), t%goff(ip), u, k3)
  yt = y0 + h * k3
  call fel_fp32_unavg_ode (yt, fq(:,4), t%goff(ip), u, k4)
  t%xx(ip)    = y0(1) + (h/6) * (k1(1) + 2*k2(1) + 2*k3(1) + k4(1))
  t%yy(ip)    = y0(2) + (h/6) * (k1(2) + 2*k2(2) + 2*k3(2) + k4(2))
  t%ux(ip)    = y0(3) + (h/6) * (k1(3) + 2*k2(3) + 2*k3(3) + k4(3))
  t%uy(ip)    = y0(4) + (h/6) * (k1(4) + 2*k2(4) + 2*k3(4) + k4(4))
  t%dtaur(ip) = y0(5) + (h/6) * (k1(5) + 2*k2(5) + 2*k3(5) + k4(5))
enddo

end subroutine fel_fp32_unavg_push

end module fel_fp32_mod
