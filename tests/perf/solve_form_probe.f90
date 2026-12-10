!+
! Module solve_form_pass_mod
!
! The three passes over a field plane that the averaged field solve makes outside its
! transforms with the source filter on, for solve_form_probe. Each is the loop of the
! routine of the same purpose in src/fel_field_solve_mod.f90 (fel_solve_copy,
! fel_solve_filter_propagate_add, fel_solve_normalize), with the complex products written
! in real and imaginary parts. The file is compiled with -ffp-contract=off as that
! module is.
!-

module solve_form_pass_mod

use, intrinsic :: iso_c_binding

implicit none

integer, parameter :: rp = C_DOUBLE

contains

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine form_copy (n, w, e)
!
! Routine to copy a plane into a work array, w = e.
!
! Input:
!   n      -- integer: The plane's points.
!   e(n)   -- complex(rp): The plane.
!
! Output:
!   w(n)   -- complex(rp): Its copy.
!-

subroutine form_copy (n, w, e)

integer n, i
complex(rp) w(n), e(n)

!

do i = 1, n
  w(i) = e(i)
enddo

end subroutine form_copy

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine form_filter_propagate_add (n, w, k, s, sigmoid, p)
!
! Routine to multiply a transform by the propagator and add the filtered source,
! w = w * k + p * (s * sigmoid).
!
! Input:
!   n           -- integer: The plane's points.
!   w(n)        -- complex(rp): The transform of the plane.
!   k(n)        -- complex(rp): The propagator.
!   s(n)        -- complex(rp): The transform of the source.
!   sigmoid(n)  -- real(rp): The sigmoid of the source filter.
!   p           -- complex(rp): The factor on the source.
!
! Output:
!   w(n)        -- complex(rp): The transform after the step.
!-

subroutine form_filter_propagate_add (n, w, k, s, sigmoid, p)

integer n, i
complex(rp) w(n), k(n), s(n), p
real(rp) sigmoid(n), wr, wi, kr, ki, sr, si, pr, pi_

!

pr = real(p, rp);  pi_ = aimag(p)

do i = 1, n
  wr = real(w(i), rp);  wi = aimag(w(i))
  kr = real(k(i), rp);  ki = aimag(k(i))
  sr = real(s(i), rp) * sigmoid(i);  si = aimag(s(i)) * sigmoid(i)
  w(i) = cmplx((wr * kr - wi * ki) + (pr * sr - pi_ * si), (wr * ki + wi * kr) + (pr * si + pi_ * sr), rp)
enddo

end subroutine form_filter_propagate_add

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine form_normalize (n, e, w, rn)
!
! Routine to write a plane back from its inverse transform, e = w / rn.
!
! Input:
!   n      -- integer: The plane's points.
!   w(n)   -- complex(rp): The inverse transform.
!   rn     -- real(rp): The transform's points.
!
! Output:
!   e(n)   -- complex(rp): The plane.
!-

subroutine form_normalize (n, e, w, rn)

integer n, i
complex(rp) e(n), w(n)
real(rp) rn

!

do i = 1, n
  e(i) = cmplx(real(w(i), rp) / rn, aimag(w(i)) / rn, rp)
enddo

end subroutine form_normalize

end module

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Program solve_form_probe
!
! Program to time one step of the averaged field solve on the planes of a field record
! in five forms of its transforms, for tests/perf/solve_form_table.sh. It holds no
! particles and no physics: the planes, the propagator, the sigmoid and the source are
! smooth numbers, and a step of a plane is the zero and the fill of the source, its
! transform, and the transform of the plane, the pass that multiplies and adds, and the
! inverse transform.
!
!   solve_form_probe <points> <planes> <steps> <rounds> [patient | measure | estimate]
!                    [<wisdom file>]
!
! The forms:
!   in_place  The plane is copied into a buffer of the thread, both transforms run in
!             place there, and a last pass divides by the points and writes the plane.
!             This is the form of fel_field_step.
!   out       The forward transform reads the plane and writes the buffer, the inverse
!             transform reads the buffer and writes the plane, and the propagator and the
!             factor on the source carry the division by the points.
!   out_dest  As out, with the forward plan allowed to overwrite its input.
!   out_bwd   The copy in and the forward transform in place, the inverse transform
!             written to the plane.
!   out_fwd   The forward transform read from the plane, the inverse transform in place
!             and the last pass.
!
! The threads take the planes under a static schedule, as the program's threads keep
! theirs, and each thread has two buffers that FFTW allocates. The plans are made once,
! by measurement unless the fifth argument says otherwise, and every thread runs them on
! its own arrays. Where a wisdom file is named, the plans are taken from it where it holds
! them and it is written again after the planning, so that the runs of one grid at several
! numbers of threads have the same plans. The scratch array of the out-of-place plans is given the alignment
! that fftw_alignment_of states for a plane of the record, which is what a plan requires
! of another array. A record whose planes differ in alignment is named and the
! out-of-place forms are then not valid for it.
!
! The rounds run the forms in turn, in reversed order in the even rounds. One step of a
! form passes untimed before its timed steps. A line of the output is the points, the
! threads, the planes, the round, the form, the wall time of the timed steps, and the
! time summed over the threads in the transforms and in everything else, in seconds.
! The last number of a line is the sum of |e|^2 over the record after the steps, which
! the forms give alike to rounding.
!-

program solve_form_probe

use solve_form_pass_mod
use omp_lib

implicit none

include 'fftw3.f03'

interface
  integer(C_INT) function plane_alignment (p) bind(C, name = 'fftw_alignment_of')
    import
    type(C_PTR), value :: p
  end function plane_alignment
end interface

integer, parameter :: n_form = 5
character(8), parameter :: form_name(n_form) = [character(8) :: 'in_place', 'out', 'out_dest', 'out_bwd', 'out_fwd']

complex(rp), allocatable, target :: e(:,:,:), kern(:,:), kern_n(:,:)
complex(rp), pointer, contiguous :: buf(:,:), src(:,:), scratch(:,:), plan_buf(:,:)
complex(rp) p, p_n
real(rp), allocatable :: sigmoid(:,:), start_re(:,:), start_im(:,:)
real(rp) rn, x, y, phase, t_0, t_1, t_2, t_fft, t_rest, t_wall, e_sum
type(C_PTR) c_buf, c_src, c_scratch, c_plan_buf, plan_fwd, plan_bwd, plan_fwd_out, plan_bwd_out, plan_fwd_dest
integer(C_INT) flags, align_e, align_buf, wisdom_read
integer(C_INTPTR_T) address
integer n, nn, n_plane, n_step, n_round, n_thread, ir, jf, i_form, is, k, i, j, ia
logical same_alignment
character(32) arg
character(1024) wisdom_file

! The arguments.

if (command_argument_count() < 4) then
  print '(a)', 'Usage: solve_form_probe <points> <planes> <steps> <rounds> [patient | measure | estimate] [<wisdom file>]'
  stop 2
endif

call get_command_argument (1, arg);  read (arg, *) n
call get_command_argument (2, arg);  read (arg, *) n_plane
call get_command_argument (3, arg);  read (arg, *) n_step
call get_command_argument (4, arg);  read (arg, *) n_round

flags = FFTW_MEASURE
if (command_argument_count() >= 5) then
  call get_command_argument (5, arg)
  if (arg == 'patient')  flags = FFTW_PATIENT
  if (arg == 'estimate') flags = FFTW_ESTIMATE
endif

wisdom_file = ''
if (command_argument_count() >= 6) call get_command_argument (6, wisdom_file)

nn = n * n
rn = real(nn, rp)
n_thread = omp_get_max_threads()
p = (2.0_rp, 0.0_rp)
p_n = p / rn

! The tables: a propagator of unit modulus, its copy divided by the points, a sigmoid,
! and the plane that every plane of the record starts from.

allocate (e(n, n, n_plane), kern(n, n), kern_n(n, n), sigmoid(n, n), start_re(n, n), start_im(n, n))

do j = 1, n
  do i = 1, n
    x = real(min(i - 1, n - i + 1), rp) / n
    y = real(min(j - 1, n - j + 1), rp) / n
    kern(i, j) = cmplx(cos(40 * (x*x + y*y)), -sin(40 * (x*x + y*y)), rp)
    sigmoid(i, j) = 1 / (1 + exp(60 * (x*x + y*y - 0.1_rp)))
    x = (i - 0.5_rp * n) / n
    y = (j - 0.5_rp * n) / n
    start_re(i, j) = exp(-80 * (x*x + y*y))
    start_im(i, j) = 0.1_rp * exp(-120 * (x*x + y*y))
  enddo
enddo

kern_n = kern / rn

! The alignment that FFTW states for the planes of the record and for a buffer of its own.

align_e = plane_alignment(c_loc(e(1, 1, 1)))
same_alignment = .true.
do k = 2, n_plane
  if (plane_alignment(c_loc(e(1, 1, k))) /= align_e) same_alignment = .false.
enddo

c_plan_buf = fftw_alloc_complex(int(nn, C_SIZE_T))
call c_f_pointer (c_plan_buf, plan_buf, [n, n])
align_buf = plane_alignment(c_plan_buf)

c_scratch = fftw_alloc_complex(int(nn + 8, C_SIZE_T))
address = transfer(c_scratch, address) + align_e
call c_f_pointer (transfer(address, c_scratch), scratch, [n, n])
if (plane_alignment(c_loc(scratch(1, 1))) /= align_e) same_alignment = .false.

print '(a, i0, a, i0, a, i0, a, i0, a, i0, a, l1)', '# points ', n, ' planes ', n_plane, ' threads ', n_thread, &
      ' alignment of a plane ', align_e, ' of a buffer ', align_buf, ' planes alike ', same_alignment

! The plans. Note the order of the dimensions, the slowest first, which a square grid
! does not show.

wisdom_read = 0
if (wisdom_file /= '') wisdom_read = fftw_import_wisdom_from_filename(trim(wisdom_file) // C_NULL_CHAR)

t_0 = omp_get_wtime()
plan_fwd      = fftw_plan_dft_2d(n, n, plan_buf, plan_buf, FFTW_FORWARD,  flags)
plan_bwd      = fftw_plan_dft_2d(n, n, plan_buf, plan_buf, FFTW_BACKWARD, flags)
plan_fwd_out  = fftw_plan_dft_2d(n, n, scratch,  plan_buf, FFTW_FORWARD,  flags)
plan_bwd_out  = fftw_plan_dft_2d(n, n, plan_buf, scratch,  FFTW_BACKWARD, flags)
plan_fwd_dest = fftw_plan_dft_2d(n, n, scratch,  plan_buf, FFTW_FORWARD,  ior(flags, FFTW_DESTROY_INPUT))
print '(a, f0.2, a, l1)', '# the plans took ', omp_get_wtime() - t_0, ' s, wisdom file read ', (wisdom_read /= 0)

if (wisdom_file /= '') then
  if (fftw_export_wisdom_to_filename(trim(wisdom_file) // C_NULL_CHAR) == 0) print '(2a)', '# no wisdom written to ', trim(wisdom_file)
endif

call print_plan ('# plan in place, forward:', plan_fwd)
call print_plan ('# plan out of place, forward:', plan_fwd_out)
call print_plan ('# plan out of place, backward:', plan_bwd_out)
print '(a)', '# columns: points threads planes round form wall transforms rest sum'

! Each thread keeps its two buffers for the whole run, as a thread of the program does.

!$OMP parallel private(c_buf, c_src, buf, src, ir, jf, i_form, is, k, i, j, ia, phase, t_1, t_2) &
!$OMP          shared(t_0, t_fft, t_rest, t_wall, e_sum)

c_buf = fftw_alloc_complex(int(nn, C_SIZE_T));  call c_f_pointer (c_buf, buf, [n, n])
c_src = fftw_alloc_complex(int(nn, C_SIZE_T));  call c_f_pointer (c_src, src, [n, n])
buf = 0
src = 0

do ir = 1, n_round
  do jf = 1, n_form

    i_form = jf
    if (mod(ir, 2) == 0) i_form = n_form + 1 - jf

    ! The record is written again by the threads that work on it.

    !$OMP do schedule(static)
    do k = 1, n_plane
      do j = 1, n
        do i = 1, n
          e(i, j, k) = cmplx(start_re(i, j), mod(k, 7) * start_im(i, j), rp)
        enddo
      enddo
    enddo
    !$OMP end do

    !$OMP single
    t_fft = 0;  t_rest = 0
    !$OMP end single

    do is = 0, n_step

      !$OMP single
      if (is == 1) t_0 = omp_get_wtime()
      !$OMP end single

      !$OMP do schedule(static) reduction(+: t_fft, t_rest)
      do k = 1, n_plane

        ! The source: zeroed, 2048 cells filled, and transformed where it lies.

        t_1 = omp_get_wtime()
        src = 0
        do ia = 1, 2048
          phase = 1.0e-3_rp * ia
          src(1 + mod(37 * ia, n - 1), 1 + mod(91 * ia + k, n - 1)) = cmplx(sin(phase), cos(phase), rp) * 1.0e-6_rp
        enddo
        t_2 = omp_get_wtime();  if (is > 0) t_rest = t_rest + (t_2 - t_1);  t_1 = t_2
        call fftw_execute_dft (plan_fwd, src, src)
        t_2 = omp_get_wtime();  if (is > 0) t_fft = t_fft + (t_2 - t_1);  t_1 = t_2

        ! The forward transform of the plane into the buffer.

        select case (i_form)
        case (1, 4)
          call form_copy (nn, buf, e(:, :, k))
          t_2 = omp_get_wtime();  if (is > 0) t_rest = t_rest + (t_2 - t_1);  t_1 = t_2
          call fftw_execute_dft (plan_fwd, buf, buf)
        case (2, 5)
          call fftw_execute_dft (plan_fwd_out, e(1, 1, k), buf)
        case (3)
          call fftw_execute_dft (plan_fwd_dest, e(1, 1, k), buf)
        end select
        t_2 = omp_get_wtime();  if (is > 0) t_fft = t_fft + (t_2 - t_1);  t_1 = t_2

        ! The pass, and the inverse transform back to the plane.

        select case (i_form)
        case (1, 5)
          call form_filter_propagate_add (nn, buf, kern, src, sigmoid, p)
          t_2 = omp_get_wtime();  if (is > 0) t_rest = t_rest + (t_2 - t_1);  t_1 = t_2
          call fftw_execute_dft (plan_bwd, buf, buf)
          t_2 = omp_get_wtime();  if (is > 0) t_fft = t_fft + (t_2 - t_1);  t_1 = t_2
          call form_normalize (nn, e(:, :, k), buf, rn)
          t_2 = omp_get_wtime();  if (is > 0) t_rest = t_rest + (t_2 - t_1)
        case default
          call form_filter_propagate_add (nn, buf, kern_n, src, sigmoid, p_n)
          t_2 = omp_get_wtime();  if (is > 0) t_rest = t_rest + (t_2 - t_1);  t_1 = t_2
          call fftw_execute_dft (plan_bwd_out, buf, e(1, 1, k))
          t_2 = omp_get_wtime();  if (is > 0) t_fft = t_fft + (t_2 - t_1)
        end select

      enddo
      !$OMP end do

    enddo

    !$OMP single
    t_wall = omp_get_wtime() - t_0
    e_sum = 0
    !$OMP end single

    !$OMP do schedule(static) reduction(+: e_sum)
    do k = 1, n_plane
      e_sum = e_sum + sum(real(e(:, :, k), rp)**2 + aimag(e(:, :, k))**2)
    enddo
    !$OMP end do

    !$OMP single
    print '(4(i0, 1x), a, 3(1x, f0.4), 1x, es22.15)', n, n_thread, n_plane, ir, trim(form_name(i_form)), &
          t_wall, t_fft, t_rest, e_sum
    !$OMP end single

  enddo
enddo

call fftw_free (c_buf)
call fftw_free (c_src)

!$OMP end parallel

!------------------------------------------------------------------------------
contains

!+
! Subroutine print_plan (label, plan)
!
! Routine to print a plan as FFTW writes it, through the unit of the other lines, so
! that the lines of a log stand in the order in which they were written.
!-

subroutine print_plan (label, plan)

character(*) label
type(C_PTR) plan, c_text
character(kind = C_CHAR), pointer :: text(:)
integer n_char

!

print '(a)', label
c_text = fftw_sprint_plan(plan)
if (.not. c_associated(c_text)) return

call c_f_pointer (c_text, text, [100000])
n_char = 0
do while (text(n_char + 1) /= C_NULL_CHAR)
  n_char = n_char + 1
enddo
print '(100000a1)', text(1:n_char)

end subroutine print_plan

end program solve_form_probe
